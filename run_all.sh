#!/usr/bin/env bash
# Reproduce all manuscript figures, tables, and exploratory reports.
# Requires the de-identified data bundle unpacked into ./data/ first.
set -euo pipefail
cd "$(dirname "$0")"

if [ ! -f data/msd_long.csv ]; then
  echo "ERROR: data/msd_long.csv not found."
  echo "Unpack the de-identified data bundle into ./data/ first (see README)."
  exit 1
fi

echo ">> Publication figures + Tables S1-S4"
( cd analysis && Rscript generate_figures.R )

echo ">> Manuscript table rows + headline counts"
( cd analysis && Rscript gen_tables.R > outputs/manuscript_table_rows.tex )

echo ">> Exploratory reports (HTML)"
( cd reports && for f in *_final.Rmd; do
    echo "   rendering $f"
    Rscript -e "rmarkdown::render('$f', quiet=TRUE)"
  done )

echo ">> Done. Figures/tables in analysis/outputs/, reports in reports/*.html"
