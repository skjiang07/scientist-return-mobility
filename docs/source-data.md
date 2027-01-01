# Reading Source Data

[Overview](../README.md) · [Figure and table crosswalk](crosswalk.md) · [Validation](validation.md)

## What is in the workbook?

The [workbook inputs](../paper/workbook/data.json) contain aggregate values. The [layout script](../paper/workbook/book.mjs) constructs the workbook and its formulas. All 42 worksheet names and the reference fingerprints are in [sheets.json](../paper/workbook/sheets.json).

| Sheets | Count | Where to look in the repository |
| --- | ---: | --- |
| Guide | 1 | Reading conventions and linked summaries in the layout script |
| Holm tests | 1 | [39 tests with worksheet row numbers](../paper/figure_data/Multiplicity.csv) and the two [Holm calculations](../paper/multiplicity.py) |
| Planned tests | 1 | [Main comparisons](../results/main_comparisons.csv), [adjustments](../results/corrected_p_values.csv) and `primary` and `adjusted` in the workbook inputs |
| Pairs, Flows | 2 | `cells` for 75 country and period combinations, `flows` for the 25 countries. Pairs are counts aggregated within cells. |
| Fit and return, Geography tests | 2 | `fit`, `depart`, `geo` and `cuts` |
| Human review, Calibration | 2 | `audit27`, grouped summaries of the first assessment |
| Fig 1 to Fig 4, Fig S1 to Fig S11 | 15 | `figs` and [15 figure CSVs](../paper/figure_data/), 695 rows in total |
| T1 Exchange, N17 Scales, N30 to N32, N34 to N38, N40 Checks | 11 | `notes31` and the corresponding [comparison CSVs](../paper/figure_data/), 578 rows in total. The key is historical. |
| Further estimates | 1 | `supp`, 174 entries for selected supplementary results. The first value identifies the table. |
| T46 Topic fit through T49 Thresholds | 6 | `extra` with a header and rows for each sheet |

To read a figure, replace the space in its sheet name with an underscore. For example, `Fig 3` maps to [Fig_3.csv](../paper/figure_data/Fig_3.csv). The aggregate sources identified in the figure and note sheets are present in this checkout. The 16 entries for the four-by-four matrix in S7a illustrate a feasible assignment. They are not participant records.

To export all 42 worksheets from the accompanying workbook, use a new folder. The checker validates the original file before writing cached values to UTF-8 CSVs. It leaves the workbook unchanged. Text that could be interpreted as a spreadsheet formula is escaped in the exports.

```sh
python run.py workbook --file /path/to/03_Source_Data.xlsx --csv-out ../source_sheets
```

If you have only the repository, the following example reads the source rows for the paired change in Figure 3e. No spreadsheet software is required.

```python
import csv
from pathlib import Path

path = Path("paper/figure_data/Multiplicity.csv")
with path.open(encoding="utf-8-sig", newline="") as stream:
    rows = list(csv.DictReader(stream))
for row in rows:
    if row["Panel"] == "3e":
        print(row["Comparison"], row["Estimate"], row["Holm across 39"])
```

## Outcomes and units

- **Baseline B** is the second observed year with affiliations confined to the host country. **Confirmation L** is the second of two consecutive calendar years with affiliations confined to the origin country and publication corroboration. The first confirmation fixes the return year even when the region cannot be resolved. Annual rates use people still at risk. Early and later returns have `L − B` of 2 to 5 and 6 to 10 years, respectively.
- **O**, **A** and **D** partition the returnees with both regions located. O lists a former institution, A lists a different institution in the former region, and D lists one in a different region of the origin country. The identifier, group and site rules can reclassify O and A. They leave D unchanged.
- **Au** and **Du** indicate the subset with no recorded prior link to the receiving group under the analysis rule. We count earlier affiliations and co-authors’ affiliations on joint papers. An unrecorded link may still exist.
- **Research hubs** are the top fifth of active regions in each origin country, rounded up. The ranking uses author-years over the five years before each baseline period. `H` and `U` denote hub and other origins in the regional comparisons.
- **People** gives a row-specific denominator. Some methods use a sum of matching weights. Consult [people_in_comparisons.csv](../results/people_in_comparisons.csv) for counts and support. The same people may appear in multiple rows. Do not sum across specifications.
- **Estimate**, **Lower** and **Upper** use the scale in **Unit**. A percentage of 17.8 is stored as 17.8. The abbreviation `pp` means percentage points. Distinguish pointwise confidence limits, simulation ranges and feasible bounds using **Interval or bounds**. Blank cells indicate unavailable or inapplicable values.

## Four comparisons that use different denominators

1. **Observed and excess shares.** In Figure 1, 4,060 of 5,858 local returnees listed a former institution (69.3%). The ratio of institutional to regional excess is 31.44 / 34.96, or 89.9% using unrounded values. It compares differences from a common exchange benchmark. It does not identify why particular people returned.
2. **Exchanging destinations.** The contribution of A under the all-route exchange is 3.51 pp. Holding O fixed changes the permitted assignments. With the original broad domains this gives 7.97 pp across all 10,595 returnees. Exchanging within narrower fields gives 7.14 pp on the same denominator. Restricting the denominator to the 6,255 eligible people gives 12.10 pp. The last two rows imply the same number of excess matches. See [Table 80 inputs](../observability/results/scale_bridge.csv).
3. **Hubs and topic coverage.** Figure 3a uses observed minus expected, while 3b uses observed divided by expected. The two comparisons rank regions differently when expected shares differ. Panel d compares two exchanges on the same 2,227 people. Panel e compares topic coverage in other domestic regions for the same 10,595 scientists. Its paired change equals the equal-count gap minus the all-organization gap. It has its own uncertainty estimate. Coverage describes research activity, with no direct observations of vacancies or job offers.
4. **Prediction gains.** Figure 4a uses 3,384 people with suitable peers. Panels b to d compare predictions for the same 3,041 returnees. The organizational model conditions on the observed region. One score unit represents a reduction of 0.001 in mean log loss. Each relative reduction divides the change by its own baseline loss. The contrast in relative gains is 1.42 pp. Panel e fits separate models to 670 local and 2,373 other-region returnees. Two additional non-local cases qualify here. The paired gain difference and the separate non-local gain both round to 26.86 units. The direct contrast between the two separate route gains is 24.89 units.

## Inference

For the three planned comparisons, the largest probability across the three institution definitions enters a separate Holm correction. In Table 1, the row labels give the adjusted tests and the individual estimates retain their pointwise markings.

For Figures 3 and 4 and Supplementary Tables 74 and 75, **Figure stars** use **Holm within**. These exploratory families contain 18 and 21 two-sided tests. **Holm across 39** pools both families. The two percentages in Figure 4c rescale other estimates. Only the paired difference adds a test there. The paired coverage change in Figure 3e also enters both adjustments. These families were defined after inspection of earlier results.

| Comparison | Raw P | Within figure | Across 39 | Star shown |
| --- | ---: | ---: | ---: | --- |
| Figure 3a, hub minus other regional excess | 0.00695 | 0.03475 | 0.11815 | `*` |
| Figure 3d, initial excess gap | 0.01244 | 0.04976 | 0.19904 | `*` |
| Figure 3e, change in the coverage gap | 0.00001 | 0.00014 | 0.00032 | `***` |
| Figure 4c, difference in relative gains | 0.000014 | 0.00025 | 0.00039 | `***` |
| Figure 4e, local organizational gain | 0.00619 | 0.08051 | 0.11148 | None |

The [ledger](../paper/figure_data/Multiplicity.csv) retains full precision. Thresholds are `*` for P < 0.05, `**` for P < 0.01 and `***` for P < 0.001, using the probability specified for each display. Confidence intervals are pointwise. A pointwise interval can exclude its null even when the adjusted test gives no star.

## Country coverage

For the paired score contrast, 21 of 25 country means are positive in the [pooled summary](../paper/tables/nested_dispersion.csv). The [country file](../paper/tables/nested_by_country.csv) omits cells with fewer than ten eligible returnees, leaving 20 countries with 3,018 people in this comparison. Figure S10 uses the 17 countries with at least 30 people. Sixteen of these country means are positive. These signs describe the distribution of the pooled result.
