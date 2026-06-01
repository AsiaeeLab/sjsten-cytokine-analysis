#!/usr/bin/env python3
"""
Comprehensive extraction of ALL sample collection dates from demographics sheet.
Handles both underscore and dash in patient IDs.
"""

import pandas as pd
import re
from datetime import datetime

excel_file = "MSD FULL COHORT_MASTER DATA SHEET FOR ALL PLATES_1.xlsx"

print("="*80)
print("EXTRACTING ALL TIMELINE DATA FROM DEMOGRAPHICS")
print("="*80)

# Read demographics sheet - ALL ROWS
demo = pd.read_excel(excel_file, sheet_name='SamplesTimelinesDemographics')

print(f"Total rows in demographics: {len(demo)}")

# Parse onset dates
demo['onset_date'] = pd.to_datetime(demo['ONSET OF SYMTPOMS'], errors='coerce')

# Normalize patient IDs to use dashes (to match wide_df format)
demo['patient_id_normalized'] = demo['PTID'].str.replace('_', '-', regex=False)

# Get all unnamed columns (where sample collection dates are)
unnamed_cols = [col for col in demo.columns if 'Unnamed' in str(col)]

print(f"Found {len(unnamed_cols)} unnamed columns to parse")

all_samples = []

# Iterate through each patient row
for idx, row in demo.iterrows():
    patient_id_orig = row['PTID']

    if pd.isna(patient_id_orig):
        continue

    patient_id = str(patient_id_orig).replace('_', '-')  # Normalize to dash format
    onset_date = row['onset_date']
    phenotype = row['PHENOTYPE']

    if pd.isna(onset_date):
        print(f"  WARNING: Patient {patient_id} has no onset date, skipping")
        continue

    # Check all unnamed columns for sample collection dates
    for col in unnamed_cols:
        val = row[col]

        if pd.isna(val):
            continue

        sample_type = None
        collection_date = None

        # Check if value is already a datetime object (from Excel)
        if isinstance(val, pd.Timestamp):
            # Plain date without sample type prefix → defaults to PLASMA
            sample_type = 'PLASMA'
            collection_date = val
        else:
            val_str = str(val).strip()

            # Pattern 1: "PLASMA 4/17/2018" or "BFS 5/20/24" (explicit sample type)
            match = re.search(r'(PLASMA|BFS)\s+(\d{1,2}/\d{1,2}/\d{2,4})', val_str, re.IGNORECASE)

            if match:
                sample_type = match.group(1).upper()
                date_str = match.group(2)

                try:
                    # Parse date with different formats
                    if '/' in date_str:
                        parts = date_str.split('/')
                        if len(parts[-1]) == 2:
                            collection_date = pd.to_datetime(date_str, format='%m/%d/%y')
                        else:
                            collection_date = pd.to_datetime(date_str, format='%m/%d/%Y')
                except Exception as e:
                    print(f"  ERROR parsing date for {patient_id}: {val_str} - {e}")
                    continue
            else:
                # Pattern 2: Plain date string like "08/09/2017" → defaults to PLASMA
                try:
                    collection_date = pd.to_datetime(val_str, errors='coerce')
                    if pd.notna(collection_date):
                        sample_type = 'PLASMA'
                except:
                    continue

        # If we successfully parsed a date, add to samples
        if sample_type and pd.notna(collection_date):
            days_post_onset = (collection_date - onset_date).days

            all_samples.append({
                'patient_id': patient_id,
                'phenotype': phenotype,
                'sample_type': sample_type,
                'onset_date': onset_date,
                'collection_date': collection_date,
                'days_post_onset': days_post_onset
            })

# Create DataFrame
timeline_df = pd.DataFrame(all_samples)

print("\n" + "="*80)
print("EXTRACTION RESULTS")
print("="*80)
print(f"Total samples with timeline data: {len(timeline_df)}")
print(f"Unique patients: {timeline_df['patient_id'].nunique()}")
print(f"\nBy sample type:")
print(timeline_df.groupby('sample_type').size())
print(f"\nDays post-onset statistics:")
print(timeline_df['days_post_onset'].describe())

# Save
timeline_df.to_csv('outputs/sample_timeline.csv', index=False)
print(f"\n✓ Saved to outputs/sample_timeline.csv")

# Show examples by patient
print(f"\nSamples per patient (first 20 patients):")
patient_counts = timeline_df.groupby('patient_id').size().sort_values(ascending=False)
print(patient_counts.head(20))
