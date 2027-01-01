# Scientists’ return to former institutions and regions

**How often does a scientist return to a former region through a different institution?** This repository contains the analysis code and aggregate results for a study of international research mobility across 25 origin countries. The study follows affiliations reported on publications. A return is confirmed by two consecutive calendar years of publications with affiliations confined to the origin country.

The main cohort comprises **83,957** scientists with baseline years from 1998 to 2014. Within ten years, **18,666** had a confirmed return. Both regions could be identified for **10,595**. Of these, 4,060 listed a former institution (O), 1,798 listed a different institution in the same region (A), and 4,737 returned to a different region (D). These counts use the identifier definition of an institution.

[Find a figure or table](docs/crosswalk.md) · [Read the Source Data](docs/source-data.md) · [Rebuild from original inputs](docs/reproduction.md) · [Check the release](docs/validation.md)

## Start here

From the repository root, use Python 3.12 with assertions enabled. This command needs only the standard library and the checked-in aggregates. It makes no network requests.

```sh
python run.py check
```

The check verifies the release files, follows the cohort through each denominator, tests exchange calculations, checks 1,273 rows against the Source Data inputs and recomputes both Holm adjustments for Figures 3 and 4. It ends with `PASS`. The [independent R check](paper/holm_check.R) is optional.

```sh
Rscript --vanilla paper/holm_check.R
```

If you have the accompanying Source Data workbook, check all 42 sheets, including the formulas and cached results. Add [the CSV export option](docs/source-data.md) to save one file per sheet. Supply the original file. Opening and resaving it in a spreadsheet editor can change the stored formulas.

```sh
python run.py workbook --file /path/to/03_Source_Data.xlsx
```

## Reproduce the figures

Install the plotting dependencies in a separate environment. Arial Regular and Bold must be available to Matplotlib. The font files are distributed separately by their rights holder.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r reference/requirements-figures.txt
python run.py figures --out ../article_figures
```

Choose a new output directory. `PDF/` contains 15 vector figures, `PNG_300dpi/` contains their previews, and `CSV/` contains 27 checked data tables. The program verifies text, page dimensions, vector drawing operations and embedded Arial. Pixel-level checks cover two documented builds. See [rendering and numerical checks](docs/validation.md).

## Follow the evidence

| Article item | What is being compared? | Data |
| --- | --- | --- |
| Figure 1 and Table 1 | Local returns through a former or different institution, and the excess over an exchange of destinations | [Routes](paper/figure_data/Fig_1.csv) · [Restricted exchange](paper/figure_data/T1_Exchange.csv) · [Denominators](observability/results/scale_bridge.csv) |
| Figure 2 | Timing of the first confirmed return and changes in regional and institutional matching | [Timing](paper/figure_data/Fig_2.csv) · [Annual risk sets](results/yearly_rates.csv) |
| Figure 3 | Differences between research hubs and other regions on absolute and relative scales, and coverage of earlier research topics | [Regional comparisons](paper/figure_data/Fig_3.csv) · [Three institution rules](paper/figure_data/N17_Scales.csv) |
| Figure 4 | What personal research topics add to predictions of the region and of the organization within the observed region | [Prediction gains](paper/figure_data/Fig_4.csv) · [Paired contrasts](paper/tables/nested_contrast.csv) |
| Supplementary Figures 1 to 11, Notes 1 to 40 and Tables 1 to 80 | Alternative definitions, uncertainty, geographic redistribution, record checks and subgroup results | [Full crosswalk](docs/crosswalk.md) · [All figure data](paper/figure_data/) · [Multiple testing](paper/figure_data/Multiplicity.csv) |

Two distinctions matter when interpreting these results. The share of observed local returns involving a former institution uses local returnees as its denominator. The institutional share of **excess** uses the difference between observed and expected local returns. Likewise, the region and organization scores in Figure 4 share a sample of 3,041 people. The separate route models use 3,043. The [reading guide](docs/source-data.md) explains both comparisons and the star conventions.

## What can be reproduced?

- **With this checkout** you can verify aggregate results, recompute selected statistics and render every current figure. The [synthetic demonstration](BASELINE.md#quick-start) exercises the earlier analysis pipeline with invented records. Its figure numbers are historical.
- **With the versioned source files** you can rebuild publication histories, estimate exchanges, fit prediction models and rerun the affiliation screens in private workspaces. Start with the [input inventory](prepare/source_files.csv) and [reproduction guide](docs/reproduction.md).
- **With restricted materials** some historical assessment and employment checks require additional inputs. The repository excludes linked individual histories, extracted addresses, reader submissions, sampling keys and case-level model outputs. Aggregate checks cannot establish employment transitions, preferences or the independence of ratings.

The [analysis history](plan/plan.md), [prediction plan](extension/docs/plan.md) and [observation checks](observability/design.md) document when analyses were introduced. Several analyses followed inspection of earlier results. The study was not preregistered.

## Licences

The [MIT licence](LICENSE) covers the code. The [results licence](LICENSE-results.md) describes the terms for the original tables in `results/` and credits data providers. Reuse of external data remains subject to the providers’ terms. No publication microdata, boundary files or font files are redistributed.
