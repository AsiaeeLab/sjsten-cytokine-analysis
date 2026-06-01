#!/usr/bin/env python3
"""
Prepare a reproducible "final" input Excel file from the latest collaborator-provided workbook.

Why this exists
---------------
We repeatedly received updated Excel workbooks where:
  - new metadata columns were added (e.g., drug half-life),
  - but previous manual fixes regressed (PTID typos, missing healthy controls),
  - and column positions shifted (breaking hard-coded column ranges).

To avoid future "Excel drift" breaking the pipeline, this script:
  1) Treats the collaborator file as upstream truth,
  2) Applies a small, transparent patch set programmatically,
  3) Writes a dated, versioned "final input" workbook,
  4) Writes a patch log and simple audit summary to inputs/.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd


UPSTREAM_DEFAULT = "updated_AMIR_MSD FULL COHORT_MASTER DATA SHEET FOR ALL PLATES.xlsx"
METADATA_SHEET = "SamplesTimelinesDemographics"


@dataclass(frozen=True)
class PatchResult:
    ptid_fixes: List[Tuple[str, str]]
    healthy_controls_added: List[str]
    notes: List[str]


def _normalize_ptid(ptid: object) -> str:
    s = "" if ptid is None else str(ptid)
    return s.strip()


def apply_patches(metadata_df: pd.DataFrame) -> Tuple[pd.DataFrame, PatchResult]:
    df = metadata_df.copy()
    notes: List[str] = []

    if "PTID" not in df.columns:
        raise ValueError("Metadata sheet missing required column 'PTID'.")

    df["PTID"] = df["PTID"].map(_normalize_ptid)
    # Treat empty / 'nan' sentinel strings as missing and drop these rows.
    df.loc[df["PTID"].str.lower().isin(["", "nan", "nat", "none"]), "PTID"] = pd.NA
    before = len(df)
    df = df.dropna(subset=["PTID"]).copy()
    after = len(df)
    if after != before:
        notes.append(f"Dropped {before - after} rows without PTID in metadata sheet.")

    # Fix known PTID typo seen in collaborator updates.
    ptid_fixes: List[Tuple[str, str]] = []
    typo_map: Dict[str, str] = {
        "171900-_01_01": "171900_01_01",
    }
    for wrong, correct in typo_map.items():
        mask = df["PTID"] == wrong
        if mask.any():
            df.loc[mask, "PTID"] = correct
            ptid_fixes.append((wrong, correct))
    if ptid_fixes:
        notes.append(f"Fixed {len(ptid_fixes)} known PTID typos: {ptid_fixes}")

    # Restore healthy controls if absent (these exist in MSD plate sheets).
    healthy_controls_added: List[str] = []
    required_hc = [
        # Values from prior documented fixes (DATA_UPDATE_2026-01-15.md)
        {"PTID": "30069", "DRUG": "HEALTHY CONTROL", "PHENOTYPE": "HEALTHY CONTROL", "AGE": 40, "SEX": "F"},
        {"PTID": "30075", "DRUG": "HEALTHY CONTROL", "PHENOTYPE": "HEALTHY CONTROL", "AGE": 28, "SEX": "F"},
    ]

    existing_ptids = set(df["PTID"].dropna().astype(str))
    for row in required_hc:
        if row["PTID"] in existing_ptids:
            continue

        # Build a new row with matching columns; fill unknowns as NA.
        new_row = {c: pd.NA for c in df.columns}
        for k, v in row.items():
            if k in new_row:
                new_row[k] = v

        df = pd.concat([df, pd.DataFrame([new_row])], ignore_index=True)
        healthy_controls_added.append(row["PTID"])

    if healthy_controls_added:
        notes.append(f"Added missing healthy controls: {healthy_controls_added}")

    # Basic sanity: keep PTID unique by first occurrence; log if duplicates exist.
    dup_count = int(df["PTID"].duplicated().sum())
    if dup_count:
        notes.append(f"WARNING: Found {dup_count} duplicated PTID rows; keeping first occurrence.")
        df = df.drop_duplicates(subset=["PTID"], keep="first").reset_index(drop=True)

    return df, PatchResult(ptid_fixes=ptid_fixes, healthy_controls_added=healthy_controls_added, notes=notes)


def write_patch_log(
    output_md: Path,
    upstream_path: Path,
    output_path: Path,
    patch_result: PatchResult,
    upstream_meta: pd.DataFrame,
    patched_meta: pd.DataFrame,
) -> None:
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    lines: List[str] = []
    lines.append(f"# Final Input Excel Patch Log\n")
    lines.append(f"- Date: {ts}")
    lines.append(f"- Upstream file: `{upstream_path.name}`")
    lines.append(f"- Patched output: `{output_path.name}`\n")

    lines.append("## Summary\n")
    if patch_result.ptid_fixes:
        lines.append(f"- PTID typo fixes: {len(patch_result.ptid_fixes)}")
        for wrong, correct in patch_result.ptid_fixes:
            lines.append(f"  - `{wrong}` → `{correct}`")
    else:
        lines.append("- PTID typo fixes: 0")

    lines.append(f"- Healthy controls added: {len(patch_result.healthy_controls_added)}")
    if patch_result.healthy_controls_added:
        lines.append(f"  - {', '.join('`'+x+'`' for x in patch_result.healthy_controls_added)}")

    if patch_result.notes:
        lines.append("\n## Notes\n")
        for n in patch_result.notes:
            lines.append(f"- {n}")

    lines.append("\n## Metadata shape\n")
    lines.append(f"- Upstream rows/cols: {len(upstream_meta)}/{len(upstream_meta.columns)}")
    lines.append(f"- Patched rows/cols: {len(patched_meta)}/{len(patched_meta.columns)}\n")

    output_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--upstream", default=UPSTREAM_DEFAULT)
    parser.add_argument("--output-dir", default="inputs")
    parser.add_argument("--date", default=datetime.now().strftime("%Y-%m-%d"))
    args = parser.parse_args()

    upstream_path = Path(args.upstream)
    if not upstream_path.exists():
        raise SystemExit(f"Upstream Excel file not found: {upstream_path}")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    output_xlsx = out_dir / f"final_input_{args.date}.xlsx"
    patch_log = out_dir / f"final_input_patchlog_{args.date}.md"

    xl = pd.ExcelFile(upstream_path)
    sheets = xl.sheet_names
    if METADATA_SHEET not in sheets:
        raise SystemExit(f"Expected metadata sheet '{METADATA_SHEET}' not found. Sheets: {sheets}")

    # Read all sheets as DataFrames
    data_by_sheet: Dict[str, pd.DataFrame] = {}
    for s in sheets:
        data_by_sheet[s] = pd.read_excel(upstream_path, sheet_name=s)

    upstream_meta = data_by_sheet[METADATA_SHEET]
    patched_meta, patch_result = apply_patches(upstream_meta)
    data_by_sheet[METADATA_SHEET] = patched_meta

    # Write output workbook
    with pd.ExcelWriter(output_xlsx, engine="openpyxl") as writer:
        for s in sheets:
            data_by_sheet[s].to_excel(writer, sheet_name=s, index=False)

    write_patch_log(
        patch_log,
        upstream_path=upstream_path,
        output_path=output_xlsx,
        patch_result=patch_result,
        upstream_meta=upstream_meta,
        patched_meta=patched_meta,
    )

    print(f"Wrote patched Excel: {output_xlsx}")
    print(f"Wrote patch log: {patch_log}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
