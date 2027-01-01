# Baseline analysis and synthetic demonstration

> **Historical instructions.** The figure numbers and status notes below belong to the original implementation. For the current paper use the [article guide](README.md) and [crosswalk](docs/crosswalk.md). The synthetic demonstration exercises the baseline pipeline only.


This repository holds the code, the plan of the final analysis, the checks and the aggregate results of a study of
scientists who moved abroad and came back. The study asks where in their home country they return to: the institution
they left, another institution in the same region, or another region. Observed returns are compared with the returns
expected when the destinations are exchanged at random among similar returnees.

The data come from the publication records of [OpenAlex](https://openalex.org/) (release of 14 October 2026): 133,860
scientists from 25 countries who left in 1998-2019. The main sample has 10,595 people who left in 1998-2014 and came
back within ten years to a region that is known.

## Quick start

From the repository root, use a separate environment. The demo needs no data. It invents 9,000 scientists, runs all analysis scripts, draws six figures and compares the
estimates with [demo/expected_output.csv](demo/expected_output.csv).

```bash
python -m pip install -r requirements.txt
python demo/run_demo.py
```

It takes about half a minute on a laptop with ten cores. The last line is `DEMO PASSED`. The files are in `demo/output/`.

The figures listed under [From the paper to the code](#from-the-paper-to-the-code) can be drawn from the tables in
`results/`, also without the data:

```bash
python figures/make_figures.py
python figures/affiliations_before_return.py
```

## Contents

| Folder | Content |
| --- | --- |
| `prepare/` | Steps 0 to 10, from the public source files to tables with one row per person, year or paper |
| `analysis/` | All comparisons, intervals and descriptive tables |
| `addresses/` | Reading of the addresses printed on papers, by a program and by an AI model |
| `checks/` | A second count of the main numbers, written separately |
| `figures/` | The figures listed under [From the paper to the code](#from-the-paper-to-the-code) |
| `demo/` | Invented scientists, and one script that runs the analysis on them |
| `plan/` | Plan of the final analysis with all later changes |
| `results/` | Aggregate results behind these figures and tables, with a [description of the columns](results/README.md) |
| `settings.py` | The folders used by all scripts |

## From the paper to the code

This table preserves the original program labels. Use the [article crosswalk](docs/crosswalk.md) to locate the current displays.

The numbers of the figures, tables and notes are those of the version of the paper of 29 December 2026.

| In the paper | Table in `results/` | Script |
| --- | --- | --- |
| **Main comparisons** | | |
| C1: people who do not go back to the former institution return to its region more often than expected | `main_comparisons` (ids `C1.`) | `analysis/main_comparisons.py` |
| C2: with time, the excess for the institution falls more than the excess for the region | `main_comparisons` (ids `C2.`) | `analysis/main_comparisons.py` |
| C3: returnees from research hubs more often come back through another institution | `main_comparisons` (ids `C3.`) | `analysis/main_comparisons.py` |
| **Figures and Table 1** | | |
| Table 1 | `main_comparisons`, `people_in_comparisons`, `corrected_p_values`, `routes_and_excess`, `number_of_institutions` | `analysis/main_comparisons.py`, `sample_description.py`, `routes_and_excess.py`, `number_of_institutions.py` |
| Fig. 1 | `routes_and_excess`, `excess_by_country` | `analysis/routes_and_excess.py`, `sample_description.py` |
| Fig. 2 | `yearly_rates`, `main_comparisons`, `people_in_comparisons`, `time_since_departure`, `orcid_job_histories` | `analysis/time_since_departure.py`, `main_comparisons.py`, `sample_description.py`, `orcid.py` |
| Fig. 3 | `main_comparisons`, `narrower_comparisons`, `earlier_links`, `coauthors_shares` | `analysis/main_comparisons.py`, `narrower_comparisons.py`, `earlier_links.py`, `coauthors.py` |
| Fig. 4 | `hub_comparisons`, `main_comparisons`, `printed_addresses`, `number_of_institutions`, `hub_difference_by_country` | `analysis/hubs.py`, `main_comparisons.py`, `number_of_institutions.py`, `sample_description.py`, `addresses/05_comparisons.py` |
| **Supplementary tables** | | |
| 1 | `sample_steps`, `sample_numbers` | `prepare/07_movers_and_hubs.py`, `analysis/sample_description.py` |
| 2, 3 | `sample_by_country` and `regions_by_country`, `sample_by_field` | `analysis/sample_description.py` |
| 4 | `main_comparisons`, `people_in_comparisons` | `analysis/main_comparisons.py`, `sample_description.py` |
| 5 | `main_comparisons`, `interval_coverage` | `analysis/main_comparisons.py`, `interval_coverage.py` |
| 6 | `routes_and_excess` | `analysis/routes_and_excess.py` |
| 7, 8 | `yearly_rates`, `time_since_departure`, `orcid_job_histories`, `people_in_comparisons` | `analysis/time_since_departure.py`, `orcid.py`, `sample_description.py` |
| 9 | `earlier_links` | `analysis/earlier_links.py` |
| 10, 11 | `narrower_comparisons` | `analysis/narrower_comparisons.py` |
| 12 | `hub_comparisons`, `main_comparisons`, `number_of_institutions` | `analysis/hubs.py`, `main_comparisons.py`, `number_of_institutions.py` |
| 13 | `printed_addresses`, `printed_address_readings`, `reader_quality` | `addresses/` |
| 14 | `coauthors`, `coauthors_shares` | `analysis/coauthors.py` |
| 15 | `main_comparisons`, `routes_and_excess`, `narrower_comparisons` | `analysis/main_comparisons.py`, `routes_and_excess.py`, `narrower_comparisons.py` |
| 16 | `unknown_regions` | `analysis/hubs.py` |
| 17 | [tests of earlier rounds](reference/analysis/history/replication/old20.py), separate from this baseline run | |
| **Supplementary figures** | | |
| 1 | `main_comparisons`, `narrower_comparisons` | `analysis/main_comparisons.py`, `narrower_comparisons.py` |
| 2 | `printed_address_readings`, `printed_addresses`, `former_institution_in_address`, `main_comparisons` | `addresses/05_comparisons.py`, `analysis/main_comparisons.py` |
| 3 | `narrower_comparisons`, `unknown_regions` | `analysis/narrower_comparisons.py`, `hubs.py` |
| **Text** | | |
| Papers that appear late under an old address (Note 5) | `late_papers` | `analysis/late_papers.py` |
| Job histories from ORCID (Note 5) | `orcid_job_histories`, `orcid_records` | `prepare/10_orcid_histories.py`, `analysis/orcid.py` |

### Added on 31 December 2026: affiliations before the confirmed return

A scientist abroad can list an institution of the home country before the return is confirmed. `analysis/clean_break.py`
counts these listings for every year and route. It then repeats the main results for the returnees who listed no
institution of their home country from the baseline year to two (or three) years before the confirmed return. The
analysis was added after all other results were known (change 20 of the [plan](plan/plan.md)). Its table and figure
numbers are those of the supplement of 31 December 2026.

| In the supplement of 31 December | Table in `results/` | Script |
| --- | --- | --- |
| Table 43 and Fig. 6a-c: institutions listed in each year before the return | `yearly_affiliations` | `analysis/clean_break.py` |
| Table 44: institutions listed in the whole interval | `affiliations_before_return`, `affiliation_records` | `analysis/clean_break.py` |
| Table 45 and Fig. 6d: main results with and without such a listing | `clean_break`, `clean_break_counts` | `analysis/clean_break.py` |
| Fig. 6 | `yearly_affiliations`, `clean_break` | `figures/affiliations_before_return.py` |

## Terms

| Term | Meaning |
| --- | --- |
| Route O | return to a former institution (one of the last two years at home) |
| Route A | return to another institution in the former region |
| Route D | return to another region |
| `identifier`, `group`, `site` | three rules for "same institution": same OpenAlex number; also same group of organisations in the region; also same point on the map |
| `main`, `second` | main sample (left 1998-2014, return within ten years) and second sample (left 2015-2019, return within five years) |
| `five_years` | everyone who came back within five years, all years of leaving |
| Early, late | return after two to five years, after six to ten years |
| Research hub | one of the fifth of a country's regions with the most active authors |
| `systems` | countries of origin that enter a comparison |
| `clean2`, `clean3` | no institution of the home country listed from the baseline year (the second year abroad) to two or three years before the year in which the return is confirmed |

## Requirements

Python 3.12 with the packages in [requirements.txt](requirements.txt). The versions listed there were used for all
results. The code was run on macOS 27 (Apple M4, ten cores, 24 GB of memory); other systems were not tested. No special
hardware is needed. The [command line program of AWS](https://aws.amazon.com/cli/) is the easiest way to get the OpenAlex
tables; no account is needed.

The full run needs about 120 GB of disk space for the source files and 5 GB for the private files.

## Full run from the source files

**1. Get the source files.** All are public. [prepare/source_files.csv](prepare/source_files.csv) lists them with version,
address and licence, and with a checksum for all files except those of OpenAlex, whose sizes and row counts are in its
manifest. Save each file under the name in the column `file`: the geoBoundaries files have longer names on the server.

| Source | Files | Size |
| --- | --- | --- |
| OpenAlex, authors, institutions and fields | tables of the snapshot | 51 GB |
| OpenAlex, works | six columns, read by `prepare/00_download_works.py` | 10 GB |
| GeoNames, geoBoundaries, Eurostat NUTS 2024 | cities, regions and boundaries | 0.2 GB |
| Research Organization Registry, version 2.14 | data file | 0.04 GB |
| ORCID public data file 2026 | summaries | 57 GB |

```bash
for table in authors institutions fields; do
  aws s3 sync --no-sign-request s3://openalex/data/parquet/$table $RETURN_RAW/openalex/parquet/$table
done
aws s3 cp --no-sign-request s3://openalex/data/parquet/manifest.json $RETURN_RAW/openalex/parquet/
```

OpenAlex replaces its snapshot with every release. The numbers of the study belong to the release of 14 October 2026.

**2. Set the folders.** Every folder has an environment variable, see [settings.py](settings.py). The scripts write tables
to `results/` and overwrite the published ones, unless `RETURN_RESULTS` names another folder.

```bash
export RETURN_RAW=/data/raw            # source files, with the subfolders of settings.py
export RETURN_WORK=/data/private       # files with one row per person: never share them
export RETURN_RESULTS=/data/results    # keeps the published tables unchanged
```

**3. Prepare the data** (about 12 minutes for steps 1 to 9, about 25 for step 10; the time of the download in step 0
depends on the connection).

```bash
for step in prepare/*.py; do python "$step" || break; done
```

**4. Read the printed addresses.** The first script reads about 36 GB of the OpenAlex works table from the public bucket
and stores only the rows it needs. An AI model answers the cases between the third and the fourth script; its
instructions are in [addresses/instructions_for_model.txt](addresses/instructions_for_model.txt).

```bash
python addresses/01_download_addresses.py
python addresses/02_read_with_program.py
python addresses/03_cases_for_model.py
python addresses/04_answers_of_model.py
python addresses/05_comparisons.py
```

**5. Run the analysis, the checks and the figures** (about 11 minutes, less when several scripts run at the same time).
`main_comparisons.py` comes before `sample_description.py`; the order of the others is free.

```bash
for name in main_comparisons sample_description routes_and_excess time_since_departure hubs number_of_institutions \
    narrower_comparisons earlier_links coauthors late_papers orcid interval_coverage clean_break; do
  python analysis/$name.py || break
done
python checks/recount.py
python checks/recount_clean_break.py
python figures/make_figures.py
python figures/affiliations_before_return.py
```

All random numbers have fixed seeds, so a second run gives the same tables.

## Scope of this baseline run

- **Records of persons.** Author and ORCID numbers, publication and job histories, printed addresses and the answers of
  the AI model by case stay private, because together they would show the careers of individuals. The scripts create the
  files anew from the public sources, except for the answers of the AI model.
- **Earlier rounds of analysis.** The baseline run excludes the 16 historical tests in Supplementary Table 17. The [archived check](reference/analysis/history/replication/old20.py) is separate.
- **Human assessment.** The original run preceded completion of the ratings. The current [initial](paper/figure_data/Fig_S6.csv) and [expanded](paper/figure_data/Fig_S8.csv) assessments use grouped summaries. See the [validation record](docs/validation.md) for their scope.

## Tests

- **Demo.** The demo above ends with `DEMO PASSED`.
- **Second full run.** Steps 1 to 10, the reading of the addresses and all analysis scripts were run twice from the source
  files, the second time from a fresh copy of this repository. Both runs gave the same tables. The two downloads
  (`prepare/00_download_works.py`, `addresses/01_download_addresses.py`) were not repeated in full; the first was tested on
  one file, the second without a connection.
- **Corrections.** Changes 15 and 19 of the [plan](plan/plan.md) correct two errors of the first analysis. After them all
  analysis scripts were run again. The tables in `results/` come from this last run.
- **Second count.** [checks/recount.py](checks/recount.py) was written separately and shares no function with the analysis
  scripts. It counts the sample, the routes, the hub comparison and the papers published from home again and finds no
  difference from the tables.
- **Analysis added on 31 December.** `analysis/clean_break.py` was run twice on the private files of the second full
  run, the second time from a fresh copy of this repository. Both runs gave the same tables.
  [checks/recount_clean_break.py](checks/recount_clean_break.py) was written separately from a description of the
  definitions. It counts again every number of the four descriptive tables and, under the identifier rule, the routes,
  the observed and expected shares and the share due to former institutions in every group of `clean_break` (814
  numbers), and finds no difference. When any one of these numbers is changed in the tables, it reports the change.
  Intervals, P values, the comparison C1 and the group and site rules are not counted again. The numbers of this
  analysis in the paper and the supplement agree with the tables. In the demo the invented people list an institution
  of their home country no earlier than two years before the confirmed return, and every institution has a country.
  The demo therefore shows that the script runs and gives the same numbers on another computer; it does not test the
  definitions of this analysis.
- **Numbers in the paper.** All 1,465 numbers that the paper and the supplement of 29 December take from result tables
  agree with the tables in `results/`. Supplementary Table 17 (earlier rounds) is not part of this comparison.

## Licence

The code is under the [MIT licence](LICENSE). The tables in `results/` are under
[CC BY 4.0](LICENSE-results.md), which also names the sources. The source files keep their own licences.
