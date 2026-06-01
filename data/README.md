# data/

The de-identified analysis tables go here. They are **not** committed to this
repository (see the project README, "Data availability").

## How to get the data

Request the de-identified data bundle from the corresponding author. It is a
single zip containing the files below. Unpack it here so that, for example,
`data/msd_long.csv` exists, then run `bash ../run_all.sh`.

## Expected files

| File | Contents |
|------|----------|
| `msd_long.csv` | One row per sample × analyte: concentration (pg/mL), QC flags, below-LOD flag, derived clinical intervals. |
| `msd_wide.csv` | One row per sample, 39 analytes as columns, plus metadata. |
| `metadata.csv` | Per-patient clinical variables (phenotype, drug, age, sex, SCORTEN, %BSA, outcomes). |
| `paired_samples.csv` | BFS↔plasma pairings with day-difference. |
| `sample_timeline.csv` | Per-sample timing (days from onset). |
| `qc_summary.csv` | Per-analyte QC (high-CV %, LOD-imputed %). |
| `lod_values.csv` | Per-analyte limit of detection and LOD/2. |
| `drug_halflife.csv`, `rdw_hgb.csv` | Drug half-lives; RDW/hemoglobin ratios. |
| `data_dictionary.json` | Column definitions and analysis rules. |

## De-identification

The bundle is produced by `scripts/deidentify.py`. Removed: medical record
numbers, all calendar dates (admit/discharge/onset/death/sampling/collection),
free-text treatment and comorbidity notes. Timing is preserved only as
days-from-onset intervals, which is all the analysis uses. Patient identifiers
are study codes with no external key. Maximum age in the cohort is 82
(no age ≥ 90).
