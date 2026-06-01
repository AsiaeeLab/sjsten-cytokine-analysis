#!/usr/bin/env python3
"""
Extract sample collection dates from plate map sheets in the Excel file.
Dates are written in the column headers like "PLASMA 4/17/2018" or "BFS 5/20/24"
"""

import pandas as pd
import re
from datetime import datetime

excel_file = "MSD FULL COHORT_MASTER DATA SHEET FOR ALL PLATES_1.xlsx"

# Get onset dates from demographics
demo = pd.read_excel(excel_file, sheet_name='SamplesTimelinesDemographics')
demo['onset_date'] = pd.to_datetime(demo['ONSET OF SYMTPOMS'], errors='coerce')

# Create onset date lookup
onset_lookup = dict(zip(demo['PTID'], demo['onset_date']))

print("="*80)
print("EXTRACTING COLLECTION DATES FROM PLATE MAP")
print("="*80)

all_samples = []

# Process all plate map sheets
for set_num in range(1, 4):
    for plate_num in range(1, 7):
        sheet_name = f'set {set_num} plate {plate_num} of 6'

        try:
            # Read with header=0 to get column names
            df = pd.read_excel(excel_file, sheet_name=sheet_name, header=0)

            print(f"\n{sheet_name}:")
            print(f"  Columns: {list(df.columns[:20])}")  # Show first 20 columns

            # Look for columns with sample type + date pattern
            for col in df.columns:
                col_str = str(col)

                # Pattern 1: "PLASMA 4/17/2018" or "BFS 5/20/24"
                match = re.search(r'(PLASMA|BFS)\s+(\d{1,2}/\d{1,2}/\d{2,4})', col_str, re.IGNORECASE)

                if match:
                    sample_type = match.group(1).upper()
                    date_str = match.group(2)

                    try:
                        # Try parsing with different formats
                        if len(date_str.split('/')[-1]) == 2:
                            collection_date = pd.to_datetime(date_str, format='%m/%d/%y')
                        else:
                            collection_date = pd.to_datetime(date_str, format='%m/%d/%Y')

                        print(f"    Found {sample_type} date column: {col_str} -> {collection_date.date()}")

                        # Get sample IDs from the NEXT column (pattern from screenshot)
                        col_idx = df.columns.get_loc(col)
                        if col_idx + 1 < len(df.columns):
                            sample_col = df.columns[col_idx + 1]
                            sample_ids = df[sample_col].dropna().unique()

                            for sample_id in sample_ids:
                                sample_id_str = str(sample_id).strip()
                                if sample_id_str and sample_id_str != 'nan':
                                    # Extract patient ID
                                    # Pattern: "150754_207" or "131836-064" etc.
                                    patient_match = re.match(r'^([^_\s]+[-_]?\d+)', sample_id_str)
                                    if patient_match:
                                        patient_id = patient_match.group(1).replace('_', '-')

                                        # Get onset date
                                        onset_date = onset_lookup.get(patient_id)

                                        if pd.notna(onset_date) and pd.notna(collection_date):
                                            days_post_onset = (collection_date - onset_date).days

                                            all_samples.append({
                                                'patient_id': patient_id,
                                                'sample_id': sample_id_str,
                                                'sample_type': sample_type,
                                                'onset_date': onset_date,
                                                'collection_date': collection_date,
                                                'days_post_onset': days_post_onset,
                                                'set': set_num,
                                                'plate': plate_num
                                            })
                    except Exception as e:
                        print(f"    Error parsing date {date_str}: {e}")

        except Exception as e:
            print(f"  Error reading {sheet_name}: {e}")

# Create DataFrame
if all_samples:
    timeline_df = pd.DataFrame(all_samples)

    # Remove duplicates (same sample might appear on multiple plates)
    timeline_df = timeline_df.drop_duplicates(subset=['patient_id', 'sample_id', 'sample_type'])

    print("\n" + "="*80)
    print("RESULTS SUMMARY")
    print("="*80)
    print(f"Total samples with dates extracted: {len(timeline_df)}")
    print(f"\nBy sample type:")
    print(timeline_df.groupby('sample_type').size())
    print(f"\nDays post-onset statistics:")
    print(timeline_df['days_post_onset'].describe())

    # Save
    timeline_df.to_csv('outputs/sample_timeline_from_platemap.csv', index=False)
    print(f"\n✓ Saved to outputs/sample_timeline_from_platemap.csv")

    # Show some examples
    print(f"\nFirst 10 samples:")
    print(timeline_df.head(10)[['patient_id', 'sample_id', 'sample_type', 'collection_date', 'days_post_onset']])
else:
    print("\n⚠ No samples found with collection dates!")
