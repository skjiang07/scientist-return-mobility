# Reference analyses

Start at the [repository root](../README.md) for the current article. This directory contains the historical calculations and the aggregate building blocks for the regional comparisons. The root runner maps their intermediate panel names to the current figures.

| Task | Location |
| --- | --- |
| Locate the article panels | [Current crosswalk](../docs/crosswalk.md) and [exchange and coverage methods](docs/analysis.md) |
| Inspect restricted exchanges, topic activity and aggregate assessments | [Aggregate inputs](current/aggregate/) |
| Inspect the regional distribution and baseline chart inputs | [Chart data](current/charts/data/) and [geography](current/charts/source/table/) |
| Recalculate the partition statistics without the participant data | [Verification code](current/exchange_check/verify_aggregate.py) |
| Rebuild cohorts and restricted exchanges with pinned inputs | [Private replay instructions](docs/rebuild.md) |
| Interpret support and feasible bounds | [Methods and limitations](docs/limits.md) |
| Distinguish the earlier replay from the release checks | [Historical record](docs/validation.md) and [current validation](../docs/validation.md) |

The country labels in `current/exchange_check/01_exchanges/country_totals.csv` are omitted. Its rows hold a simulation key, cluster size and contribution. The keys are needed for the pooled checks. They do not identify scientists.
