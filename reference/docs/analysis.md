# Regional matching and topic coverage

See the [article crosswalk](../../docs/crosswalk.md) for current figures and [Source Data](../../docs/source-data.md) for the workbook. Entries below describe the exchange and coverage analyses. Archived filenames containing panel letters retain their original names.

| Question | Source code | Saved results or checks |
| --- | --- | --- |
| Construct country histories, confirm return, code institutions and links | [Preparation 01 to 09](../../prepare/) | [Source inventory](../../prepare/source_files.csv) and [baseline tables](../../results/) |
| Fig. 1. Partition local returns into O and A under one exchange | [routes_and_excess.py](../../analysis/routes_and_excess.py) | [Fig. 1](../../paper/figure_data/Fig_1.csv) |
| Table 1. Exclude O and disallow a former institution for all remaining assignments | [main_comparisons.py](../../analysis/main_comparisons.py), [common.py](../../analysis/common.py) | [Main comparisons](../current/aggregate/main_comparisons.csv) |
| Fig. 3c. Bar previously linked institutions and preserve individual fit | [Topic exposure](../analysis/topics/score24.py), [allowed edge definitions](../analysis/topics/exchange24.py), [solver](../analysis/topics/exact24.py), [observed masks](../analysis/opportunities/matched28.py) | [Specialty and support](../current/aggregate/specialty.csv), [Fig. 3](../../paper/figure_data/Fig_3.csv) |
| Fig. 3d. Compare hub and other origins on the same support | [Cells](../analysis/opportunities/prep30.py), [paired contrasts](../analysis/opportunities/paired31.py), [inference](../analysis/opportunities/stats30.py) | [Direct gaps](../current/aggregate/direct_gap.csv), [alternate partitions and coverage](../current/aggregate/standardised_cohort.csv) |
| Fig. 3e,f. Hold the researcher fixed and vary domestic regions | [Profiles in other regions](../analysis/opportunities/crosslookup30.py), [count equalization](../analysis/opportunities/pair_scale30.py) | [Paired estimates](../current/aggregate/paired_regions.csv), [country results](../current/aggregate/coverage_countries.csv), [coverage changes](../current/aggregate/coverage_changes.csv) |
| Fig. 2. Early and late returns | [Timing](../../analysis/time_since_departure.py), [differences](../../analysis/main_comparisons.py), [sensitivity](../analysis/history/replication/timing20.py) | [Fig. 2](../../paper/figure_data/Fig_2.csv) |
| Fig. S9. Origins, destinations and concentration | [Flows](../analysis/geography/flows25.py), [concentration](../analysis/geography/spread25.py), [fixed departure sample](../analysis/geography/signs26.py) | [Fig. S9](../../paper/figure_data/Fig_S9.csv), [concentration tables](../current/charts/source/table/) |
| Figs. S1 to S5. Other cohorts, addresses, alternatives, fields and countries | [Original comparisons](../../analysis/), [addresses](../../addresses/), [early extensions](../analysis/history/replication/) | [Plot inputs](../current/charts/data/) |
| Fig. S6 and Notes 28 and 29. Initial institutional classifications | [First assessment and calibration](../analysis/assessments/) | [Fig. S6](../../paper/figure_data/Fig_S6.csv) |
| Fig. S7 and Notes 29 and 30. Which assignments can change? | [Support](../analysis/opportunities/support29.py), [partitions](../analysis/opportunities/partition30.py), [comparisons](../analysis/opportunities/contrasts30.py) | [Fig. S7](../../paper/figure_data/Fig_S7.csv), [Note 30](../../paper/figure_data/N30_Exchanges.csv) |
| Note 31. Observed routes and coverage in the departure region | [Coverage](../analysis/opportunities/opportunities30.py), [observed responses](../analysis/opportunities/behaviour30.py), [route totals](../analysis/opportunities/routes30.py) | [Note 31](../../paper/figure_data/N31_Coverage.csv), [associations](../current/aggregate/return_associations.csv) |
| Fig. S8 and Note 32. Two-way calibration of observed O and A | [Sample design](../analysis/assessments/draw29.py), [scoring](../analysis/assessments/score29.py) | [Fig. S8](../../paper/figure_data/Fig_S8.csv), [Note 32](../../paper/figure_data/N32_Assessment.csv) |

## Reading Table 1 and Figure 3

Table 1 and Figure 3c,d compare observed and reassigned destinations. Panels 3e,f describe earlier research activity across the other domestic regions for the same scientist.

| Panel | Population | Comparison |
| --- | --- | --- |
| Table 1 | 6,255 under the identifier rule, with smaller sets under broader rules | The eligible people and exchange are reconstructed for each definition. |
| 3c | 5,048 for the first two estimates | A destination offered for exchange must have no recorded prior link to the scientist. An additional restriction preserves that scientist’s category of topic fit. |
| 3d | 2,227 in 13 countries under field balance | Balance hub and other origins by the smaller side of each country, period and field. The expected gap uses the same weights and people. |
| 3e,f | 10,595 people in 25 countries | Remove each scientist’s region of departure. Count eligible organizations in each remaining region. Compare all organizations and the exact expectation for equal counts across the same pairs. |

For panel 3d, `obs` is the observed return rate, `expected_supply` is the expectation with all restrictions and `real` is their difference. `coarse` omits the count and size bands. `change` compares the two excesses on identical support. H and U denote hub and other origins. Within a country, baseline period and field, destinations are exchanged separately by hub status. Balancing across origins comes after this calculation.

In `standardised_cohort.csv`, select `pool=main`, `groups=field` and `reps=1000` to inspect the same 2,227 people. The quantity `two` is the share of people with at least one previous topic represented at two or more unlinked local groups. This uses the departure region. The paper-weighted measure in panels 3e and 3f omits the departure region. These are different quantities. The statistical comparison called `delta_within` subtracts the excess gap for random groups that preserve the regional mix from the actual excess gap.

## Plotting and verification

From the repository root, use `python run.py check` or `python run.py figures --out ../article_figures`. The [current figure code](../../paper/draw.py) draws Figures 3 and 4 and Supplementary Figure 10. The [affiliations script](../../figures/affiliations_before_return.py) draws Supplementary Figure 11. It reuses plotting functions from [draw31.py](../current/scripts/draw31.py). The latter also draws Supplementary Figures 7 and 8. The earlier scripts [draw_main.py](../current/charts/draw_main.py), [draw_si.py](../current/charts/draw_si.py) and [draw_s6.py](../current/charts/draw_s6.py) supply the other panels. The [top-level runner](../../run.py) assigns the final article numbers.

The [aggregate checks](../current/scripts/replication31.py) and [independent partition checks](../current/exchange_check/verify_aggregate.py) use the Python standard library. For each simulation, the public `country_totals.csv` retains the size and contribution of each cluster. Labels are omitted and rows are ordered by size and contribution. No calculation in the partition check needs a named cluster.

The coverage exercises and restricted exchanges are exploratory. The plans and amendments document the sequence of the analyses. They were not a prospective preregistration.

## Post hoc support checks

[Archived random masks](../analysis/replay_fit_masks.py), [fit restrictions](../analysis/fit_audit.py), [joint support](../analysis/support_audit.py), [attainable extrema](../analysis/feasible_limits.py) and [directed cycles](../analysis/check_cycles.py) diagnose when the local outcome can change under a complete exchange. The scripts leave the original sample definition intact. [Summary checks](../current/scripts/support_check.py) verify the identities against the source estimates. See the [interpretation guide](limits.md) before interpreting the additions.
