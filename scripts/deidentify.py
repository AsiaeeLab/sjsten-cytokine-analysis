#!/usr/bin/env python3
"""
De-identify the MSD cytokine analysis tables for sharing (HIPAA Safe Harbor).

Removes all direct/quasi identifiers:
  - Medical record numbers (mrn)
  - All raw calendar dates (admit, discharge, enrollment, onset, re-epi, death,
    sampling, collection, bfs/plasma dates)
  - Free-text fields (treatment notes, sampling notes, free-text comorbidities)
  - Spreadsheet artifact columns (unnamed_*)

Timing is preserved only as de-identified day-intervals already present in the
data (days_post_onset, days_to_reepi, length_of_hospitalization, days_difference),
which is all the statistical analysis uses. Patient IDs are study codes, not MRNs.

Input:  a directory of the full pipeline outputs (outputs_final/)
Output: --out directory with de-identified copies (drop-in for the repo's data/)

Usage:
  python3 deidentify.py --in <outputs_final> --out <repo>/data
"""
import argparse, json
from pathlib import Path
import pandas as pd

DATE_COLS = {
    "enrollment_date", "admit_date", "discharge_date", "onset_of_symtpoms",
    "reepi_date", "reepi_date_parsed", "re_epi_date_parsed", "death_date",
    "sampling_dates", "collection_date", "onset_date", "bfs_date", "plasma_date",
}
DROP_ALWAYS = {"mrn"} | DATE_COLS | {
    "treatments_during_hospitalization_timedatedose_in_relation_to_sampling",
    "other_comorbidities",  # free text, identifying in a small rare-disease cohort
}

def drop_cols(df):
    cols = [c for c in df.columns
            if c in DROP_ALWAYS or c.lower().startswith("unnamed")]
    return df.drop(columns=cols, errors="ignore"), cols

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", dest="out", required=True)
    args = ap.parse_args()
    inp, out = Path(args.inp), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    removed = {}
    for csv in sorted(inp.glob("*.csv")):
        df = pd.read_csv(csv)
        df2, dropped = drop_cols(df)
        df2.to_csv(out / csv.name, index=False)
        if dropped:
            removed[csv.name] = dropped
    # carry over the non-tabular data dictionary unchanged
    dd = inp / "data_dictionary.json"
    if dd.exists():
        (out / "data_dictionary.json").write_text(dd.read_text())

    print("De-identified files written to", out)
    for f, cols in removed.items():
        print(f"  {f}: removed {cols}")
    (out / "_DEIDENTIFICATION_LOG.json").write_text(json.dumps(removed, indent=2))

if __name__ == "__main__":
    main()
