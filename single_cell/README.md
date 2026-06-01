# Single-cell integration (Figure 3E)

Cytokine ↔ single-cell integration for the paired blister-fluid samples.

## Method

Single-cell RNA-seq libraries (Gibson et al. 2024, plus newly collected paired
samples processed identically) were QC-filtered to exclude predicted doublets and
dead/dying cells (elevated mitochondrial content), then annotated into eight cell
types: CD8⁺ T, NK, CD4⁺ T, monocytes, macrophages, dendritic cells, neutrophils,
and pDC/B cells. Cell-type proportions were computed per patient by pooling
(summing) cell counts across that patient's libraries.

For each of the 23 analytes whose encoding gene was detectable in the scRNA-seq
data, Spearman rank correlations were computed between BFS cytokine concentration
and cell-type proportion across the paired patients (n = 12). The analysis is
exploratory; no multiple-testing correction was applied.

## Files

| File | Contents |
|------|----------|
| `spearman_correlation_QC.xlsx` | ρ and p for every analyte × cell-type pair (QC-filtered), as used for Figure 3E. |

The single-cell cell-typing and per-patient cell counts were generated separately
from the R pipeline in this repository and are not reproduced here. The cytokine
side of the input is the de-identified `data/` bundle.
