# Rebuilding the publication analyses

Run the article commands in the [repository root](../../README.md) for the current figures. The protected reconstruction below uses paths relative to `reference/`. From the root, change to this directory with `cd reference`. Choose a new private work directory outside the checkout. The complete workflow requires the exact snapshot and aligned topic shards.

## Inputs

Use Python 3.12, install `requirements.txt` and use a filesystem that supports symbolic links. The replay uses an existing file layout. Replace `/study/data` with a path to the data directory and `/private/run-1` with a new path on a private volume. Keep both outside the repository. The work directory will contain linked individual records. Limit access and reserve space for intermediate data. No data are uploaded or downloaded by the replay scripts.

| Location under the data directory | Contents |
| --- | --- |
| `openalex_snapshot_2026-10-14/parquet/` | Frozen manifest, author, institution and field files |
| `feasibility_2026-12-22/openalex_works_projected/` | 1,898 Parquet parts from the same snapshot, numbered 0000 to 1897 |
| `feasibility_2026-12-22/geography/` | GeoNames, NUTS and country boundaries |
| `nhb_design_2026-12-22/ROR/` | October 2026 Research Organization Registry release |
| `nhb_fit_2026-12-23/01_topics_and_boundaries.zip` | Aligned study archive, with topic identifiers in the order of the work parts |

The [baseline source inventory](../../prepare/source_files.csv) records versions, names and provenance. See the [original instructions](../../BASELINE.md) for the projected fields. The [source utilities](../analysis/source/) document how additional topic fields were obtained from historical OpenAlex objects. These separate utilities may contact the data provider if invoked. Their use depends on access to the old object versions. The aligned archive is an input prepared for this study. The profile step checks its SHA-256 digest against `4787d653d6ecbaf399ed655bacbd3a2e0d2b0fec9b3b26cdbffb748de3a49134`. It also checks work identifiers as it reads the shards. New snapshots or different row orderings cannot be substituted.

## Run in order

```bash
python -m pip install -r requirements.txt
DATA=/study/data
WORK=/private/run-1
python analysis/replay.py --data "$DATA" --work "$WORK" --stage profiles
python analysis/replay.py --data "$DATA" --work "$WORK" --stage estimates
python analysis/replay.py --data "$DATA" --work "$WORK" --stage partitions --jobs 4
python analysis/replay.py --data "$DATA" --work "$WORK" --stage compare
python analysis/replay_routes.py --work "$WORK"
python analysis/fit_audit.py --work "$WORK"
python analysis/support_audit.py --work "$WORK"
python analysis/check_cycles.py --work "$WORK"
python analysis/feasible_limits.py --work "$WORK"
```

The default `--stage all` combines the first four replay steps and requires a new working directory. Use `--jobs 1` for a serial run. Jobs affect only the independent simulations. Leave Python assertions enabled. Run a single step again only if the preceding step succeeded on the same data and code. Logs are written under `$WORK/logs`. The archive is read locally and the source files remain intact. Only use a workspace you created with these scripts. Intermediate binary data include Python pickles.

1. **Profiles.** Run preparation scripts 01 through 09 on a working copy of the original analysis code. Build the main and later cohorts. Identify former institutions, earlier professional links and primary topics. Compute activity at other organizations excluding the study movers. The assignment solver is tested on small instances for which the exact answer is known.
2. **Estimates.** Recompute the restricted exchanges, profile coverage, regional comparisons, associations with observed returns and checks of the feasible assignments. The [historical checks](../current/benchmarks/table/) provide reference estimates for assertions. Two saved comparison tables are copied to the private workspace for cross-checking.
3. **Partitions.** Compute 12 combinations of population, partition rule and simulation count. Estimate the contrasts and the observed and expected hub gaps. The 1,999 draws use a separate sequence from the 1,000 draws. Inference uses country-level contributions. A simulated partition is not a sampled country.
4. **Compare.** Compare the new outputs to the stored regional matching, coverage and partition tables. Numeric tolerances are set to `1e-7` for absolute and relative differences. Separate routines below cover the original route analyses and diagnostic summaries.
5. **Routes.** Rebuild the distribution of local and regional flows, concentration, original route and timing comparisons. A separate folder uses links to the profile output and writes its own results. This command can run any time after the profile step.
6. **Support diagnostics.** The final four commands are additional author-review checks of Figures 3c and 3d. They were developed after the figures were finalized. Keep replay products private until each has been checked for disclosure risk. The cycle check writes no individual records. See [Interpretation and access](limits.md).

To verify the earlier 120-mask comparison for Figure 3c against the saved simulations, run `python analysis/replay_fit_masks.py --work "$WORK"` after profiles. The command uses the original analytic settings and generates two files in the private table directory.

## Scope

The replay targets the central publication-based results and the new regional comparisons. It is not an automated reproduction of every historical sensitivity analysis. Some archival programs were run under earlier directory conventions. The [analysis map](analysis.md) identifies the scripts and saved results. For historical checks, keep the environment variables and versioned input requirements of the relevant program separate from the replay.

Individual address records, individual employment histories, the aligned archive, assessment forms and the case-level sampling frame are not part of this repository. ORCID comparisons, institutional review and older historical checks with external dependencies are outside the replay. The optional workbook check in the repository root uses the aggregate workbook supplied with the article. Neither the published aggregates nor the synthetic demonstration can recreate decisions about individual cases.

## Historical conventions

In the scripts for the original assessments, `P` refers to the protected project root. The neutral subdirectory names `initial_assessment`, `initial_key`, `short_key`, `analysis_archive` and `printed_addresses` designate the materials described in the assessment plans. The updated workflow reads none of these directories. The historical archive and study keys remain external requirements for those scripts. The initial study has a separate scope and scoring scheme from the expanded review.
