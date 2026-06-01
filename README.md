# Local cytokine responses in SJS/TEN — analysis code

Reproducible analysis code for the manuscript *"Local Cytokine Responses Help
Define the Immunopathogenesis of Stevens-Johnson Syndrome and Toxic Epidermal
Necrolysis"* (Campbell et al.). MSD 39-plex cytokine profiling of blister fluid
supernatant (BFS) and plasma across acute SJS/TEN, partial-thickness burns,
recovered SJS/TEN, and other SCAR.

This repository contains the **code, the published figures and tables, and the
manuscript's exact numbers**. Patient-level data are not published here (see
**Data availability** below).

## What's here

```
analysis/
  generate_figures.R     Main publication pipeline: reads data/, writes the
                         manuscript figures (Fig1–4, FigS1–S3) and Tables S1–S4.
                         *** This script reproduces every number in the paper. ***
  gen_tables.R           Emits the LaTeX rows + the headline counts (BFS vs burn,
                         compartmentalization, mortality) used in the text.
  outputs/               Generated figures (PDF) and Tables S1–S4 (CSV).
reports/
  31_…_final.Rmd         Supporting exploratory analyses (R Markdown), one per
  32_…_final.Rmd         comparison: BFS SJS/TEN vs burn, paired BFS–plasma
  33,33b,34,35,36,36b    compartmentalization, plasma acute vs recovered/controls,
                         prognostic (mortality/severity), longitudinal, other-SCAR.
pipeline/
  msd_analysis_pipeline_final.py   Raw MSD Excel exports -> the analysis tables.
single_cell/             Methods + Spearman results for the cytokine ↔ single-cell
                         integration (Figure 3E; cell-typing performed separately).
scripts/deidentify.py    How the shared data bundle is de-identified.
data/                    Drop the de-identified data bundle here (not committed).
```

## Reproducing the manuscript figures and numbers

1. Obtain the de-identified data bundle (see **Data availability**) and unzip it
   into `data/` so that `data/msd_long.csv`, `data/msd_wide.csv`, etc. are present.
2. Install dependencies: R ≥ 4.5 with the packages in
   `analysis/R_package_versions.txt` (and `SESSION_INFO.txt` for exact versions),
   Python ≥ 3.10 with pandas/numpy/scipy if re-running the pipeline.
3. Run everything:

   ```bash
   bash run_all.sh
   ```

   or piecemeal:

   ```bash
   cd analysis && Rscript generate_figures.R   # figures + Tables S1–S4
   cd analysis && Rscript gen_tables.R          # manuscript table rows + counts
   cd reports  && Rscript -e 'rmarkdown::render("32_paired_bfs_plasma_final.Rmd")'
   ```

The headline numbers regenerate exactly: BFS vs burn 13 analytes enriched
(IFN-γ 65×, IL-17C 40×, IP-10 25×); 36/39 analytes compartmentalized with 34
BFS-enriched (granzyme B 167×, IL-8 96×, IL-6 55×, IL-1α 741×; n=15 patients,
28 pairs); plasma acute vs recovered 16/39 elevated (IP-10 55×, IL-6 53×,
IL-1α 32×).

### A note on fold-change in the exploratory reports

`analysis/` (Tables S1–S4) is the **authoritative** source for the manuscript's
fold-changes, computed as the **ratio of group medians**. The exploratory
`reports/` use a different summary (2^log2 fold-change) and so display different
fold magnitudes for the same comparisons (e.g. IFN-γ ≈ 92× there vs 65× in the
paper). Both are valid descriptions of the same data; cite Tables S1–S4 for the
paper's values.

## Single-cell integration (Figure 3E)

Cytokine concentrations were correlated with blister-fluid single-cell cell-type
proportions (Spearman). Cell typing and QC of the single-cell libraries were
performed separately (see manuscript Methods and Gibson et al. 2024); the derived
correlation statistics are in `single_cell/`.

## Data availability

Patient-level data are not published in this repository. A **de-identified**
dataset (medical record numbers and all calendar dates removed; timing retained
only as days-from-onset intervals) sufficient to reproduce every figure and table
is available from the corresponding author on reasonable request. Place it in
`data/` and run as above. Rendered HTML reports are not committed because they
embed patient-level values; regenerate them locally once the bundle is in `data/`.

## License

Code under MIT (see `LICENSE`). Figures and tables under CC-BY-4.0.
