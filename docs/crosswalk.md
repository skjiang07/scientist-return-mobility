# Article crosswalk

[Overview](../README.md) · [Column definitions and interpretation](source-data.md) · [Reproduction](reproduction.md)

Use the labels in [paper/figure_data](../paper/figure_data/). They follow the article, including the order of the main figures. Each CSV names its source table and a row or column selector. The [Source Data guide](source-data.md) explains which estimates use pointwise tests and which use adjusted probabilities.

## Main displays

| Display | Read first | Program or check |
| --- | --- | --- |
| [Figure 1](../paper/figure_data/Fig_1.csv) | [Route counts and the exchange of all destinations](../results/routes_and_excess.csv). Panel b illustrates the exchange. | [Decomposition](../analysis/routes_and_excess.py) · [Country estimates](../results/excess_by_country.csv) |
| [Table 1](../paper/figure_data/T1_Exchange.csv) | For the upper block use [the decomposition](../results/routes_and_excess.csv). The linked CSV covers the restricted exchange outside O. The timing and hub rows are in [main comparisons](../results/main_comparisons.csv), with [planned adjustments](../results/corrected_p_values.csv). | [Main comparisons](../analysis/main_comparisons.py) · [Exchange rules](../analysis/common.py) · [Change of denominator](../observability/results/scale_bridge.csv) |
| [Figure 2](../paper/figure_data/Fig_2.csv) | [Annual risk sets](../results/yearly_rates.csv), [timing contrasts](../reference/current/charts/data/C2_time_contrasts.csv) and [common sample](../reference/current/charts/data/C2_common_pool.csv) | [Timing](../analysis/time_since_departure.py) · [Alternative comparisons](../reference/analysis/history/replication/timing20.py) |
| [Figure 3a,b](../paper/figure_data/N17_Scales.csv) | [Absolute differences and ratios](../reference/current/charts/data/hub_scales_official.csv) | [Scales](../reference/analysis/history/replication/scale20.py) · [Uncertainty and display](../paper/draw.py) |
| [Figure 3c,d](../paper/figure_data/Fig_3.csv) | [Individual topic fit](../reference/current/aggregate/specialty.csv), [balanced comparisons](../reference/current/aggregate/direct_gap.csv) and [feasible exchanges](../paper/figure_data/N34_Support.csv) | [Restricted matching](../reference/analysis/opportunities/matched28.py) · [Paired comparison](../reference/analysis/opportunities/paired31.py) · [Support](../reference/current/scripts/support_check.py) |
| [Figure 3e,f](../paper/figure_data/Fig_3.csv) | [Same-person coverage](../reference/current/aggregate/paired_regions.csv), [country estimates](../reference/current/aggregate/coverage_countries.csv) and [paired changes](../reference/current/aggregate/coverage_changes.csv) | [Count equalization](../reference/analysis/opportunities/pair_scale30.py) |
| [Figure 4a](../paper/figure_data/N35_Peers.csv) | [Local return to an unlinked organization](../paper/tables/primary_contrasts.csv) and [peer substitutions](../paper/tables/random_profile.csv) | [Peer sets](../extension/scripts/donor33.py) · [Prediction](../extension/scripts/predict33.py) · [Random substitutions](../extension/scripts/random33.py) |
| [Figure 4b–d](../paper/figure_data/Fig_4.csv) | [Stage losses](../paper/tables/nested_stage.csv) and [paired differences](../paper/tables/nested_contrast.csv) | [Destinations](../extension/scripts/space33.py) · [Nested prediction](../extension/scripts/split33.py) · [Subgroups](../extension/scripts/nesthet33.py) |
| [Figure 4e](../paper/figure_data/Fig_4.csv) | [Separate gains](../paper/tables/conditional_effects.csv), [losses and ranks](../paper/tables/conditional_performance.csv) and [route contrasts](../paper/tables/conditional_route_contrast.csv) | [Route-specific prediction](../extension/scripts/choice33.py) |

The current [display code](../paper/draw.py) and [runner](../run.py) join the component analyses. All 39 exploratory tests are in [Multiplicity.csv](../paper/figure_data/Multiplicity.csv). Check their worksheet references with [Python](../paper/verify.py) or [base R](../paper/holm_check.R).

## Supplementary figures

| Figure data | Question | Main inputs |
| --- | --- | --- |
| [S1](../paper/figure_data/Fig_S1.csv) | Do the comparisons change across observation windows or interval methods? | [Alternative samples](../results/narrower_comparisons.csv) |
| [S2](../paper/figure_data/Fig_S2.csv) | How sensitive are classifications to the addresses on papers? | [Address summaries](../results/printed_addresses.csv) · [Automated readings](../results/printed_address_readings.csv) |
| [S3](../paper/figure_data/Fig_S3.csv) | What do tighter exchanges and unresolved destinations permit? | [Bounds](../results/unknown_regions.csv) |
| [S4](../paper/figure_data/Fig_S4.csv) | How do the contrasts vary by country, domain and period? | [Subgroup estimates](../reference/current/charts/data/domain_period_country.csv) |
| [S5](../paper/figure_data/Fig_S5.csv) | How do hub comparisons change with scale and support? | [Count and size](../results/number_of_institutions.csv) · [Overlap](../reference/current/charts/data/C3_supply_overlap.csv) |
| [S6](../paper/figure_data/Fig_S6.csv) | What did readers classify in the first assessment? | [Grouped counts and calibration](../reference/current/charts/table/) |
| [S7](../paper/figure_data/Fig_S7.csv) | How much can change under restricted assignments? | [Aggregate simulation checks](../reference/current/exchange_check/) · Panel a is an illustration. |
| [S8](../paper/figure_data/Fig_S8.csv) | How sensitive is the comparison to reclassification in both directions? | [Pooled counts](../reference/current/aggregate/counts.csv) · [Weighted endpoints](../reference/current/aggregate/weighted_bounds.csv) |
| [S9](../paper/figure_data/Fig_S9.csv) | How does regional concentration change? | [Flows and concentration](../reference/current/charts/source/table/) |
| [S10](../paper/figure_data/Fig_S10.csv) | How do paired gains vary across origins? | [Released country rows](../paper/tables/nested_by_country.csv) · [All-country summary](../paper/tables/nested_dispersion.csv) |
| [S11](../paper/figure_data/Fig_S11.csv) | What affiliations were recorded before confirmation? | [Annual listings](../results/yearly_affiliations.csv) · [Institutional shares](../results/clean_break.csv) |

## Supplementary notes and tables

Numbers in this table refer to the supplement. Some notes explain an analysis or show a figure without adding a table. The [workbook input](../paper/workbook/data.json) contains the selected estimates on the `Further estimates` sheet. Its `supp` rows identify the original table, specification and file name. Some historical source files are available only as selected estimates or code.

| Notes | Tables | Evidence and methods |
| --- | --- | --- |
| 1 | 1–3 | [Cohort construction](../prepare/), [sample steps](../results/sample_steps.csv), [origins](../results/sample_by_country.csv), [domains](../results/sample_by_field.csv) |
| 2–3 | 4–5 | [Eligible samples](../results/people_in_comparisons.csv), [cluster inference](../analysis/common.py), [three planned tests](../results/corrected_p_values.csv) |
| 4–5 | 6–8 | [Route decomposition](../results/routes_and_excess.csv), [annual rates](../results/yearly_rates.csv), [timing](../results/time_since_departure.csv) |
| 6–7 | 9–12 | [Earlier links](../results/earlier_links.csv), [narrower comparisons](../results/narrower_comparisons.csv), [hub estimates](../results/hub_comparisons.csv) |
| 8–11 | 13–16 | [Address checks](../addresses/), [co-authorship](../results/coauthors.csv), [other samples](../results/narrower_comparisons.csv), [missing regions](../results/unknown_regions.csv) |
| 12 | 17 | [Earlier results](../reference/analysis/history/historical_inputs/) and [retrospective check of 16 tests](../reference/analysis/history/replication/old20.py) |
| 13–16 | 18–24 | [Selection, assignment support and timing](../reference/analysis/history/replication/), [ORCID summaries](../results/orcid_job_histories.csv), [co-author shares](../results/coauthors_shares.csv) |
| 17–20 | 25–28 | [Scales](../paper/figure_data/N17_Scales.csv), [overlap](../reference/current/charts/data/C3_supply_overlap.csv), [departures](../reference/current/charts/table/departure_exact.csv), [assessments](../reference/analysis/assessments/). Note 20 accompanies S4. |
| 21 | 29–30 | [Topic restrictions](../reference/analysis/topics/) and `Further estimates` rows S29 and S30 |
| 22–23 | 31, 32a, 32b, 33–34 | [Destination benchmarks and concentration](../reference/analysis/geography/), [flow summaries](../reference/current/charts/source/table/), `Pairs`, `Flows` and `Geography tests` |
| 24–27 | 35–42 | [Place and employment checks](../reference/current/charts/table/), [selection](../reference/analysis/geography/selection26.py), [destination models](../reference/analysis/geography/joint25.py), [contacts](../reference/analysis/geography/contact26.py), `Further estimates` rows S35 to S42 |
| 28 | 43–45 | [First assessment](../reference/analysis/assessments/scope27.md), [grouped results](../reference/current/charts/table/), `Human review` and `Calibration` |
| 29 | 46–49 | [Support checks](../reference/current/benchmarks/table/), [classification sensitivity](../reference/current/charts/table/reverse_limits.csv), six workbook sheets from `T46 Topic fit` to `T49 Thresholds` |
| 30 | 50–51 | [Partition comparisons](../paper/figure_data/N30_Exchanges.csv), [independent recalculation](../reference/current/exchange_check/verify_aggregate.py) |
| 31 | 52–57 | [Coverage and routes](../paper/figure_data/N31_Coverage.csv), [opportunity calculations](../reference/analysis/opportunities/) |
| 32–33 | 58–60 | [Expanded assessment](../paper/figure_data/N32_Assessment.csv), [design](../reference/analysis/assessments/design_lock.md), [scoring](../reference/analysis/assessments/score29.py). Note 33 accompanies S9. |
| 34 | 61–62 | [Assignment support](../paper/figure_data/N34_Support.csv), [feasible bounds](../reference/analysis/feasible_limits.py) |
| 35–36 | 63–68 | [Peers](../paper/figure_data/N35_Peers.csv), [destinations](../paper/figure_data/N36_Destinations.csv), [model code](../extension/scripts/) |
| 37–38 | 69–73 | [Country, domain and period checks](../paper/figure_data/N37_Subgroups.csv), [route composition](../paper/figure_data/N38_Routes.csv) |
| 39 | 74–75 | [Unadjusted and adjusted probabilities](../paper/figure_data/Multiplicity.csv), [Holm calculations](../paper/multiplicity.py) |
| 40 | 76–80 | [Affiliations and earlier screens](../observability/README.md), [corroboration and exchange rules](../paper/figure_data/N40_Checks.csv) |

The [estimate ledger](../paper/New_estimates.csv) identifies 132 rows in Tables 63 to 73 by file and selection criteria. It excludes Tables 61 and 62, which use the separate support export.

## A note on earlier file names

Within `reference/current/legacy_panels/`, the earlier timing display supplies current Figure 2, the redistribution display supplies S9, and the restricted exchange supplies part of Table 1. Archived identifiers `panel_b` and `panel_c` in the support checks map to current Figures 3c and 3d. Earlier numbers in the baseline demonstration and dated plans remain historical. For current filenames use `python run.py figures`.

The accompanying typesetting source calls S4 `OriginComparisons.pdf`, S5 `HubComparisons.pdf` and S11 `AffiliationsBeforeReturn.pdf`. The public renderer and the article figure collection use `FigS4.pdf`, `FigS5.pdf` and `FigS11.pdf`, respectively.
