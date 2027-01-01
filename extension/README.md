# Peer profiles and destination predictions

[Reproduction steps](../docs/reproduction.md) · [Current Figure 4 data](../paper/figure_data/Fig_4.csv) · [All released predictions](../paper/tables/)

The [plan](docs/plan.md) dates the original prediction checks. The subsequent [extensions](docs/extension.md), [same-sample comparisons](docs/same_sample.md) and [subgroup checks](docs/diversity_groups.md) describe the order of the analyses. These files retain their historical labels.

Use [requirements.txt](requirements.txt) for the replay. The [environment record](environment-observed.md) documents the original setup. [rerun.py](rerun.py) expects a private, version-matched input folder and a new workspace outside this repository. See the guide above for the two input options.

After a completed replay, run this read-only check from the repository root.

```sh
python extension/compare.py --tables /protected/new-prediction/tables
```

The [comparison](compare.py) reads the 41 named tables only. It excludes country prediction cells with fewer than ten eligible returnees before comparing those results to the public table. It checks the order of the rows and columns, and uses absolute and relative tolerances of `1e-7` for numbers. No private values are written. The output directory from the analysis also contains individual records. Keep it private.

The [public runner](../run.py) uses the validated aggregates to render the final figures. The earlier report and intermediate figure layouts have been retired.
