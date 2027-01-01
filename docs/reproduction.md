# Reproduction guide

[Overview](../README.md) · [Article crosswalk](crosswalk.md) · [Validation](validation.md)

Use a fresh checkout with Python 3.12. Commands below assume a shell on macOS or Linux and start at the repository root. Keep Python assertions enabled. The source pipelines create individual-level files. Give them private working directories outside this repository and any public sync folder.

## 1. Published numbers and figures

These commands use aggregate inputs. After the dependencies are installed, the programs do not contact external services.

```sh
python run.py check
python run.py workbook --file /path/to/03_Source_Data.xlsx
Rscript --vanilla paper/holm_check.R
```

Only the second command needs the author-supplied workbook. The R command is optional and uses base R. To generate the figures use the [plotting setup](../README.md#reproduce-the-figures). Run `python run.py figures --out ../article_figures` in the plotting environment. The path must be new. The runner isolates the earlier drawing programs in a temporary directory.

The [workbook checker](../paper/workbook/verify.py) reads the original XLSX as a ZIP archive. It needs no Excel installation. The optional [layout script](../paper/workbook/book.mjs) was used to create the workbook. If you already have Node.js and access to `@oai/artifact-tool`, copy `book.mjs` and `data.json` into a new local directory where that module is available, then run `node book.mjs` there. It writes `Source_Data.xlsx` and previews. Validate the result from the repository root. This authoring dependency is unnecessary for the checks and figures. The [aggregate CSVs](../paper/figure_data/) and [worksheet inputs](../paper/workbook/data.json) can be read with standard tools.

## 2. Synthetic baseline demonstration

The [demo](../demo/run_demo.py) generates 9,000 fictional scientists, runs the baseline analyses and compares 1,000 estimates with [expected_output.csv](../demo/expected_output.csv). Its plots follow baseline numbering. Use it to test the analysis environment. Real study estimates come from the other workflows.

```sh
python -m venv ../return-demo
source ../return-demo/bin/activate
python -m pip install -r requirements.txt
python demo/run_demo.py ../synthetic_output
deactivate
```

## 3. Publication histories and restricted exchanges

The [baseline guide](../BASELINE.md) and [source inventory](../prepare/source_files.csv) describe the raw sources and projection. The main analysis uses the 14 October 2026 OpenAlex snapshot, with publication windows through 2024. Geographic assignment draws on GeoNames, geoBoundaries and Eurostat GISCO. The organizational grouping uses Research Organization Registry release 2.14. Selected sensitivity analyses use Global Human Settlement Layer functional urban areas and the 2026 ORCID public data file. The dataset releases and comparisons use different input sets.

Read the [reference workflow](../reference/docs/rebuild.md) before starting. It needs the matching projected publication parts, aligned topic archive, geographic inputs and institution records. A live API query cannot supply a file aligned to the pinned part order. The public release includes the programs, with no guarantee that each externally hosted input remains obtainable. The historical workflows used several directory conventions.

```sh
python -m venv ../return-reference
source ../return-reference/bin/activate
python -m pip install -r reference/requirements.txt
DATA=/protected/input
WORK=/protected/new-reference
python reference/analysis/replay.py --data "$DATA" --work "$WORK" --stage all --jobs 1
python reference/analysis/replay_routes.py --work "$WORK"
deactivate
```

The reference workflow rebuilds profiles, estimates and simulation partitions and compares the generated results with their aggregate references. The [detailed commands](../reference/docs/rebuild.md) also cover support diagnostics and archived masks. The documented reference environment is in [requirements-tested.txt](../reference/requirements-tested.txt). Only reuse working directories and serialized inputs that you trust.

## 4. Peer and destination predictions

Use a separate environment for the [prediction code](../extension/scripts/). The recorded versions in [the historical environment](../extension/environment-observed.md) describe the original platform. The first two stages of the reference replay must have produced `profiles.ok` and `estimates.ok`.

```sh
python -m venv ../return-prediction
source ../return-prediction/bin/activate
python -m pip install -r extension/requirements.txt
python extension/rerun.py --reuse-replay /protected/new-reference --work /protected/new-prediction --jobs 1
python extension/compare.py --tables /protected/new-prediction/tables
deactivate
```

Alternatively, supply `--data /protected/input` in place of `--reuse-replay /protected/new-reference` to run the prerequisite stages within a new private work area. The [runner](../extension/rerun.py) fits and checks the prediction models. It deliberately omits earlier draft graphics and an internal report. Use `run.py figures` for the article displays. [Matched analysis rows](../paper/tables/) are the released aggregate extracts. The private replay produces more rows, including small-country summaries that are omitted from the release.

## 5. Publication records before confirmation

Use the baseline analysis environment and the five prepared intermediates described in [observability/README.md](../observability/README.md). When using the reference workflow, check for the requisite files under its `private/` directory.

```sh
python observability/replay.py --work /protected/prepared-baseline --out /protected/new-observation-tables
```

This command regenerates the eight tables for Supplementary Note 40 and Figure S11 and checks them against the [five baseline outputs](../results/) and [three additional summaries](../observability/results/).

## Limits on redistribution

The public files contain software, study plans, synthetic test material, numerical references and aggregate results. Keep the following materials in a separate controlled location.

- Original publication records, employment histories, researcher identifiers, exact addresses and author-level links.
- Reader forms, any free-text evidence, assignment keys, private randomization files and individual automated classifications.
- Raw inputs, intermediate tables, credentials, local logs and generated exports that have not passed disclosure review.

The [assessment code](../reference/analysis/assessments/) explains sampling and calibration. Its historical intake steps require the restricted source files. A match between aggregate tables cannot establish rating provenance. Some simulations retain only the cluster sizes and contributions necessary to reproduce their statistics. The public country-level prediction table and the plotted subsample also have different thresholds. See the [Source Data guide](source-data.md).
