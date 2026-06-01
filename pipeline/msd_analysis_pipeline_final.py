#!/usr/bin/env python3
"""
MSD Cytokine Analysis Pipeline (FINAL) - 2026-02-09

This script is the **final, reproducible** pipeline intended for publication-quality outputs.

It is derived from the v2 pipeline but updated to:
- Use a patched "final input" Excel workbook created from the collaborator upstream file
- Be robust to metadata column drift (no hard-coded A:V ranges)
- Include drug half-life metadata (0/1, <20h vs ≥20h)
- Preserve the two-frame time logic: mechanistic acute (≤28d) vs prognostic baseline plasma (≤7d)

Updates from v1/v2:
- LOD/2 imputation for below-detection-limit values
- New clinical variables (BSA severity, re-epithelialization, outcomes)
- Timeline extraction with days_post_onset
- Acute phase definition (28 days)
- Paired sample identification
"""

import pandas as pd
import numpy as np
import json
import warnings
from pathlib import Path
from datetime import datetime
import re

warnings.filterwarnings('ignore')

# =============================================================================
# LOD VALUES (extracted from STD8 concentrations)
# =============================================================================

LOD_VALUES = {
    'Eotaxin': 0.090332,
    'Eotaxin-3': 0.958252,
    'GM-CSF': 0.065918,
    'Granzyme B': 0.107727,
    'IFN-γ': 0.086060,
    'IL-10': 0.023499,
    'IL-12/IL-23 p40': 0.215454,
    'IL-12p70': 0.030945,
    'IL-13': 0.032593,
    'IL-15': 0.050110,
    'IL-16': 0.182495,
    'IL-17A/F': 0.366211,
    'IL-17B': 0.084839,
    'IL-17C': 0.153198,
    'IL-17D': 0.501099,
    'IL-1RA': 0.063477,
    'IL-1α': 0.006531,
    'IL-1β': 0.035217,
    'IL-2': 0.086060,
    'IL-4': 0.013428,
    'IL-5': 0.053772,
    'IL-6': 0.045837,
    'IL-7': 0.053772,
    'IL-8': 0.036804,
    'IL-9': 0.095215,
    'IL17A': 0.449219,
    'IL3': 0.183716,
    'IP-10': 0.109863,
    'MCP-1': 0.023621,
    'MCP-4': 0.022827,
    'MDC': 0.287476,
    'MIP-1α': 0.038635,
    'MIP-1β': 0.037354,
    'Perforin': 12.145996,
    'TARC': 0.047485,
    'TNF-α': 0.022522,
    'TNF-β': 0.041931,
    'TSLP': 0.028992,
    'VEGF-A': 0.101318,
}

# Also create version with encoded characters (as they appear in Excel)
LOD_VALUES_ENCODED = {
    'IFN-Î³': LOD_VALUES['IFN-γ'],
    'IL-1Î±': LOD_VALUES['IL-1α'],
    'IL-1Î²': LOD_VALUES['IL-1β'],
    'MIP-1Î±': LOD_VALUES['MIP-1α'],
    'MIP-1Î²': LOD_VALUES['MIP-1β'],
    'TNF-Î±': LOD_VALUES['TNF-α'],
    'TNF-Î²': LOD_VALUES['TNF-β'],
}
LOD_VALUES.update(LOD_VALUES_ENCODED)


class MSDAnalysisPipelineFinal:
    """
    MSD Cytokine Analysis Pipeline (FINAL)

    Key features:
    - LOD/2 imputation for below-detection values
    - New clinical variables from updated data file
    - Timeline extraction with acute phase definition
    """

    def __init__(self, excel_file, output_dir='outputs_final', config=None):
        self.excel_file = excel_file
        self.output_dir = Path(output_dir)

        # Default configuration
        self.config = {
            'cv_threshold': 20,
            'log_epsilon': 1e-3,
            'acute_days_threshold': 28,  # 4 weeks per meeting decision
            'baseline_days_threshold': 7,  # Prognostic baseline window (≤7 days from onset)
            'paired_days_threshold': 2,   # Days for paired BFS-Plasma
            'bsa_severity_threshold': 10, # BSA% cutoff for severity
            'fdr_method': 'fdr_bh',
            'min_samples_per_group': 5,
        }
        if config:
            self.config.update(config)

        # Data containers
        self.msd_data = None
        self.metadata = None
        self.long_table = None
        self.wide_table = None
        self.timeline = None
        self.lod_imputation_count = {}

        # Create output directories (kept self-contained under the chosen output_dir)
        self.plots_dir = self.output_dir / 'plots'
        self.results_dir = self.output_dir / 'results'
        self.logs_dir = self.output_dir / 'logs'
        for dir_name in [self.output_dir, self.plots_dir, self.results_dir, self.logs_dir]:
            Path(dir_name).mkdir(parents=True, exist_ok=True)

        # Initialize log
        self.log_file = self.logs_dir / 'analysis_log.txt'
        self._log(f"Pipeline FINAL initialized at {datetime.now()}")
        self._log(f"Excel file: {excel_file}")
        self._log(f"Configuration: {json.dumps(self.config, indent=2)}")

    def _log(self, message):
        """Write message to log file and print"""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        log_message = f"[{timestamp}] {message}"
        print(log_message)
        with open(self.log_file, 'a') as f:
            f.write(log_message + '\n')

    def _standardize_column_names(self, df):
        """Convert column names to snake_case"""
        def to_snake_case(name):
            name = str(name).strip()
            name = re.sub(r'[^\w\s]', '', name)
            name = re.sub(r'\s+', '_', name)
            name = name.lower()
            name = re.sub(r'_+', '_', name)
            return name.strip('_')
        df.columns = [to_snake_case(col) for col in df.columns]
        return df

    def _normalize_cytokine_name(self, name):
        """Normalize cytokine names (handle encoding issues)"""
        replacements = {
            'Î³': 'γ', 'Î±': 'α', 'Î²': 'β',
            'IFN-Î³': 'IFN-γ',
            'IL-1Î±': 'IL-1α',
            'IL-1Î²': 'IL-1β',
            'MIP-1Î±': 'MIP-1α',
            'MIP-1Î²': 'MIP-1β',
            'TNF-Î±': 'TNF-α',
            'TNF-Î²': 'TNF-β',
        }
        for old, new in replacements.items():
            name = name.replace(old, new)
        return name

    # =========================================================================
    # STEP 1: Read and discover sheet structure
    # =========================================================================
    def step1_read_and_discover(self):
        self._log("\n" + "="*80)
        self._log("STEP 1: Reading and discovering sheet structure")
        self._log("="*80)

        xl = pd.ExcelFile(self.excel_file)
        sheet_names = xl.sheet_names
        self._log(f"Total sheets found: {len(sheet_names)}")

        msd_sheets = []
        metadata_sheet = None
        plate_map_sheet = None

        for sheet in sheet_names:
            try:
                df = pd.read_excel(self.excel_file, sheet_name=sheet, nrows=5)
                col_names = [str(c).lower() for c in df.columns]

                if 'ptid' in col_names or 'phenotype' in col_names:
                    metadata_sheet = sheet
                    self._log(f"  ✓ Metadata sheet: {sheet}")
                    continue
                elif sheet.lower() == 'plate maps':
                    plate_map_sheet = sheet
                    self._log(f"  ✓ Plate map sheet: {sheet}")
                    continue
            except:
                pass

            try:
                df = pd.read_excel(self.excel_file, sheet_name=sheet, header=1, nrows=5)
                col_names = [str(c).lower() for c in df.columns]

                has_plate = 'plate name' in ' '.join(col_names)
                has_sample = 'sample' in ' '.join(col_names)
                has_assay = 'assay' in ' '.join(col_names)
                has_calc = 'calc' in ' '.join(col_names) and 'conc' in ' '.join(col_names)

                if has_plate and has_sample and has_assay and has_calc:
                    msd_sheets.append(sheet)
                    self._log(f"  ✓ MSD export sheet: {sheet}")
            except:
                pass

        self._log(f"\nSummary: {len(msd_sheets)} MSD sheets, 1 metadata sheet")

        self.msd_sheet_names = msd_sheets
        self.metadata_sheet_name = metadata_sheet
        self.plate_map_sheet_name = plate_map_sheet

        return msd_sheets, metadata_sheet

    # =========================================================================
    # STEP 2: Load MSD data from all plates
    # =========================================================================
    def step2_load_msd_data(self):
        self._log("\n" + "="*80)
        self._log("STEP 2: Loading MSD data from all plates")
        self._log("="*80)

        all_msd_data = []

        for sheet in self.msd_sheet_names:
            df = pd.read_excel(self.excel_file, sheet_name=sheet, header=1)
            df = self._standardize_column_names(df)

            match = re.search(r'set (\d+) plate (\d+) of (\d+)', sheet.lower())
            if match:
                df['set_id'] = int(match.group(1))
                df['plate_number'] = int(match.group(2))
            else:
                df['set_id'] = np.nan
                df['plate_number'] = np.nan

            df['source_sheet'] = sheet
            all_msd_data.append(df)
            self._log(f"  Loaded {sheet}: {len(df)} rows")

        self.msd_data = pd.concat(all_msd_data, ignore_index=True)
        self._log(f"\nTotal MSD records: {len(self.msd_data)}")
        self._log(f"Unique samples: {self.msd_data['sample'].nunique()}")
        self._log(f"Unique assays: {self.msd_data['assay'].nunique()}")

        return self.msd_data

    # =========================================================================
    # STEP 3: Load and process metadata with new clinical variables
    # =========================================================================
    def step3_load_metadata(self):
        self._log("\n" + "="*80)
        self._log("STEP 3: Loading metadata with new clinical variables")
        self._log("="*80)

        # Read metadata - columns A through V (includes new clinical columns)
        # IMPORTANT: Do not hard-code a column range (e.g. A:V).
        # Collaborator updates can insert columns (e.g., drug half-life), shifting positions.
        # We read the full sheet and rely on column *names* instead.
        df = pd.read_excel(self.excel_file, sheet_name=self.metadata_sheet_name)

        original_columns = df.columns.tolist()
        df = self._standardize_column_names(df)

        self._log(f"Original columns: {original_columns}")
        self._log(f"Standardized columns: {list(df.columns)}")

        # Remove rows without PTID
        df_before = len(df)
        df = df[df['ptid'].notna()].copy()
        df_after = len(df)
        self._log(f"Metadata records: {df_after} (removed {df_before - df_after} rows without PTID)")

        # Normalize patient IDs
        df['patient_id'] = df['ptid'].astype(str).str.replace('_', '-')

        # Categorize phenotypes
        if 'phenotype' in df.columns:
            df['phenotype_category'] = df['phenotype'].apply(self._categorize_phenotype)
            self._log(f"Phenotype categories: {df['phenotype_category'].value_counts().to_dict()}")

        # Process BSA% Detached
        # NOTE: Across file versions, this field has appeared in two forms:
        #   (A) Binary: 0/<10% vs 1/≥10% (meeting 2026-01-16)
        #   (B) Percent: 0–100 (% detached)
        #
        # We support both:
        #   - If max <= 1, treat as binary coding
        #   - Else treat as percent and apply ≥10% threshold for severity
        #
        # BSA is only clinically meaningful for SJS/TEN patients.
        if 'bsa_detached' in df.columns:
            df['bsa_detached_raw'] = df['bsa_detached'].replace({'unk': np.nan, 'UNK': np.nan})
            df['bsa_detached_numeric'] = pd.to_numeric(df['bsa_detached_raw'], errors='coerce')
            bsa_max = df['bsa_detached_numeric'].max(skipna=True)
            if pd.notna(bsa_max) and bsa_max <= 1:
                df['bsa_severe'] = df['bsa_detached_numeric'].apply(
                    lambda x: True if pd.notna(x) and float(x) == 1.0 else
                             (False if pd.notna(x) and float(x) == 0.0 else np.nan)
                )
                self._log("Interpreting BSA% Detached as binary 0/1 coding (<10% vs ≥10%).")
            else:
                threshold = float(self.config.get('bsa_severity_threshold', 10))
                df['bsa_severe'] = df['bsa_detached_numeric'].apply(
                    lambda x: True if pd.notna(x) and float(x) >= threshold else
                             (False if pd.notna(x) else np.nan)
                )
                self._log(f"Interpreting BSA% Detached as percent; severe if ≥{threshold}%.")
            # Set BSA fields to NA for non-SJS/TEN phenotypes (clinically meaningless)
            if 'phenotype_category' in df.columns:
                non_sjs_mask = df['phenotype_category'] != 'SJS/TEN'
                df.loc[non_sjs_mask, 'bsa_detached_numeric'] = np.nan
                df.loc[non_sjs_mask, 'bsa_severe'] = np.nan
                self._log(f"Set BSA fields to NA for {non_sjs_mask.sum()} non-SJS/TEN patients")
            self._log(f"BSA severity (derived): {df['bsa_severe'].value_counts(dropna=False).to_dict()}")

        # Drug half-life (0 = <20h, 1 = ≥20h) if present
        # In the Excel sheet this appears as 'DRUG HALFLIFE' and becomes 'drug_halflife' after standardization.
        if 'drug_halflife' in df.columns:
            df['drug_halflife_raw'] = df['drug_halflife']
            df['drug_halflife'] = pd.to_numeric(df['drug_halflife_raw'], errors='coerce')
            # keep as-is; downstream R reports will treat 0/1 as categories
            self._log(f"Drug half-life (0/1) availability: {df['drug_halflife'].notna().sum()} / {len(df)} rows")

        # Process dates
        date_cols = ['onset_of_symtpoms', 'enrollment_date', 'admit_date', 'discharge_date']
        for col in date_cols:
            if col in df.columns:
                df[col] = pd.to_datetime(df[col], errors='coerce')

        # Process Re-Epi Date (complex)
        if 'reepi_date' in df.columns:
            df = self._process_reepi_date(df)

        # Process Patient Outcome
        if 'patient_outcome' in df.columns:
            df = self._process_patient_outcome(df)

        # Calculate length of hospitalization if not present
        if 'length_of_hospitalization' not in df.columns and 'admit_date' in df.columns and 'discharge_date' in df.columns:
            df['length_of_hospitalization'] = (df['discharge_date'] - df['admit_date']).dt.days

        self.metadata = df

        # Save metadata
        output_path = self.output_dir / 'metadata.csv'
        df.to_csv(output_path, index=False)
        self._log(f"Saved metadata to: {output_path}")

        return self.metadata

    def _categorize_phenotype(self, phenotype):
        """Categorize phenotype into major groups"""
        if pd.isna(phenotype):
            return 'UNKNOWN'

        phenotype_str = str(phenotype).upper()

        if 'HEALTHY CONTROL' in phenotype_str or 'HEALTHY' in phenotype_str:
            return 'HEALTHY'
        elif 'RECOVERED' in phenotype_str:
            return 'RECOVERED'
        elif 'SUPERFICIAL PARTIAL THICKNESS' in phenotype_str or \
             'BURN' in phenotype_str or 'TBSA' in phenotype_str:
            return 'BURN'
        elif 'GBFDE' in phenotype_str:
            return 'FDE'
        elif 'SJS/TEN' in phenotype_str or 'SJS' in phenotype_str or 'TEN' in phenotype_str:
            return 'SJS/TEN'
        elif 'DRESS' in phenotype_str:
            return 'DRESS'
        elif 'FDE' in phenotype_str:
            return 'FDE'
        elif 'EM' in phenotype_str:
            return 'EM'
        else:
            return 'OTHER'

    def _process_reepi_date(self, df):
        """Process Re-Epithelialization Date column"""
        self._log("  Processing Re-Epi Date...")

        df['re_epi_notes'] = df['reepi_date'].astype(str)
        df['re_epi_date_parsed'] = pd.NaT
        df['fully_resolved'] = np.nan
        df['reepi_censored'] = np.nan

        for idx, row in df.iterrows():
            val = row['reepi_date']

            if pd.isna(val):
                continue

            # Check if it's already a datetime
            if isinstance(val, (pd.Timestamp, datetime)):
                df.loc[idx, 're_epi_date_parsed'] = val
                df.loc[idx, 'fully_resolved'] = True
                df.loc[idx, 'reepi_censored'] = False
                continue

            val_str = str(val).strip()

            # Check for death/non-resolution indicators
            if 'TOD' in val_str.upper() or 'not' in val_str.lower() or 'open' in val_str.lower():
                df.loc[idx, 'fully_resolved'] = False
                df.loc[idx, 'reepi_censored'] = True
                continue

            # Check for LTAC discharge
            if 'LTAC' in val_str.upper():
                df.loc[idx, 'fully_resolved'] = False
                df.loc[idx, 'reepi_censored'] = True
                continue

            # Try to parse as date
            try:
                parsed_date = pd.to_datetime(val_str, errors='coerce')
                if pd.notna(parsed_date):
                    df.loc[idx, 're_epi_date_parsed'] = parsed_date
                    df.loc[idx, 'fully_resolved'] = True
                    df.loc[idx, 'reepi_censored'] = False
            except:
                pass

        # Calculate days to re-epithelialization
        if 'onset_of_symtpoms' in df.columns:
            df['days_to_reepi'] = (df['re_epi_date_parsed'] - df['onset_of_symtpoms']).dt.days

        resolved_count = df['fully_resolved'].sum()
        censored_count = df['reepi_censored'].sum()
        self._log(f"    Fully resolved: {resolved_count}, Censored: {censored_count}")

        return df

    def _process_patient_outcome(self, df):
        """Process Patient Outcome column"""
        self._log("  Processing Patient Outcome...")

        # Initialize as NA (unknown), not False
        df['deceased'] = np.nan
        df['death_date'] = pd.NaT

        for idx, row in df.iterrows():
            val = row['patient_outcome']

            if pd.isna(val):
                # Keep as NA - unknown outcome
                continue

            val_str = str(val).strip().lower()

            if 'deceased' in val_str or 'dead' in val_str:
                df.loc[idx, 'deceased'] = True

                # Try to extract date
                date_match = re.search(r'(\d{1,2}/\d{1,2}/\d{2,4})', str(row['patient_outcome']))
                if date_match:
                    try:
                        df.loc[idx, 'death_date'] = pd.to_datetime(date_match.group(1))
                    except:
                        pass
            elif 'alive' in val_str or 'recovered' in val_str or 'discharged' in val_str:
                df.loc[idx, 'deceased'] = False
            # Otherwise keep as NA

        deceased_count = (df['deceased'] == True).sum()
        alive_count = (df['deceased'] == False).sum()
        unknown_count = df['deceased'].isna().sum()
        self._log(f"    Deceased: {deceased_count}, Alive: {alive_count}, Unknown: {unknown_count}")

        return df

    # =========================================================================
    # STEP 4: Parse samples and extract IDs
    # =========================================================================
    def step4_parse_samples(self):
        self._log("\n" + "="*80)
        self._log("STEP 4: Parsing sample identifiers")
        self._log("="*80)

        def parse_sample(sample_str):
            sample_str = str(sample_str).strip()

            # Pattern 1: "PATIENT_ID PN" (plasma with explicit timepoint)
            match = re.match(r'^(.+?)\s+P(\d+)$', sample_str)
            if match:
                patient_id = match.group(1).strip()
                timepoint = 'P' + match.group(2)
                sample_type = 'PLASMA'
                return patient_id, timepoint, sample_type

            # Pattern 2: "PATIENT_ID B" or "PATIENT_ID BN" (BFS)
            match = re.match(r'^(.+?)\s+B(\d*)$', sample_str)
            if match:
                patient_id = match.group(1).strip()
                timepoint_num = match.group(2)
                timepoint = 'P' + timepoint_num if timepoint_num else 'P0'
                sample_type = 'BFS'
                return patient_id, timepoint, sample_type

            # Pattern 3: "PATIENT_ID P" (plasma, no number)
            if sample_str.endswith(' P'):
                patient_id = sample_str[:-2].strip()
                return patient_id, 'P0', 'PLASMA'

            # Pattern 4: No suffix - assume PLASMA, P0
            return sample_str, 'P0', 'PLASMA'

        # Apply parsing
        parsed = self.msd_data['sample'].apply(parse_sample)
        self.msd_data['patient_id'] = [p[0] for p in parsed]
        self.msd_data['timepoint_label'] = [p[1] for p in parsed]
        self.msd_data['sample_type'] = [p[2] for p in parsed]

        # Filter out standards
        n_before = len(self.msd_data)
        self.msd_data = self.msd_data[~self.msd_data['patient_id'].str.contains('STD', na=False)]
        n_after = len(self.msd_data)
        self._log(f"Filtered out {n_before - n_after} standard measurements")

        # Normalize patient IDs (underscore to dash)
        self.msd_data['patient_id'] = self.msd_data['patient_id'].str.replace('_', '-')

        # Handle B/B1 labeling inconsistencies in Set 2
        self._log("Normalizing B/B1 labeling inconsistencies...")
        set2_bfs = self.msd_data[
            (self.msd_data['set_id'] == 2) & (self.msd_data['sample_type'] == 'BFS')
        ].copy()

        timepoint_by_patient = set2_bfs.groupby('patient_id')['timepoint_label'].apply(set).to_dict()
        problematic_patients = [
            pid for pid, tps in timepoint_by_patient.items()
            if 'P0' in tps and 'P1' in tps
        ]

        if problematic_patients:
            self._log(f"  Found {len(problematic_patients)} patients with B/B1 inconsistency")
            mask = (
                (self.msd_data['set_id'] == 2) &
                (self.msd_data['sample_type'] == 'BFS') &
                (self.msd_data['patient_id'].isin(problematic_patients)) &
                (self.msd_data['timepoint_label'] == 'P0')
            )
            self.msd_data.loc[mask, 'timepoint_label'] = 'P1'
            self._log(f"  Corrected {mask.sum()} measurements")

        # Handle "PATIENT_ID P" ambiguity (plasma samples with bare "P" suffix)
        # These are typos - if a patient has both P0 and P1 plasma samples but P0 has
        # very few analytes (< 10), the P0 is likely a duplicate of P1.
        self._log("Checking for 'PATIENT_ID P' parsing ambiguities...")
        plasma_df = self.msd_data[self.msd_data['sample_type'] == 'PLASMA'].copy()
        plasma_counts = plasma_df.groupby(['patient_id', 'timepoint_label']).size().reset_index(name='n_analytes')

        # Find patients with both P0 and P1 plasma
        patients_with_both = plasma_counts.pivot(index='patient_id', columns='timepoint_label', values='n_analytes')
        if 'P0' in patients_with_both.columns and 'P1' in patients_with_both.columns:
            ambiguous = patients_with_both[
                (patients_with_both['P0'].notna()) &
                (patients_with_both['P1'].notna()) &
                (patients_with_both['P0'] < 10)  # P0 has suspiciously few analytes
            ].index.tolist()

            if ambiguous:
                self._log(f"  Found {len(ambiguous)} patients with ambiguous 'P' plasma labels: {ambiguous}")
                # Merge P0 into P1 (these are likely the same sample, P0 is a typo)
                mask = (
                    (self.msd_data['sample_type'] == 'PLASMA') &
                    (self.msd_data['patient_id'].isin(ambiguous)) &
                    (self.msd_data['timepoint_label'] == 'P0')
                )
                self.msd_data.loc[mask, 'timepoint_label'] = 'P1'
                self._log(f"  Corrected {mask.sum()} measurements (merged P0 -> P1)")

        self._log(f"\nSample type distribution:")
        for stype, count in self.msd_data['sample_type'].value_counts().items():
            self._log(f"  {stype}: {count} measurements")

        return self.msd_data

    # =========================================================================
    # STEP 5: LOD/2 imputation and replicate QC
    # =========================================================================
    def step5_lod_imputation_and_qc(self):
        self._log("\n" + "="*80)
        self._log("STEP 5: LOD/2 imputation and replicate QC")
        self._log("="*80)

        cv_threshold = self.config['cv_threshold']

        # Track original NaN counts by assay
        nan_by_assay = self.msd_data.groupby('assay')['calc_conc_mean'].apply(
            lambda x: x.isna().sum()
        ).to_dict()

        # Apply LOD/2 imputation
        self._log("Applying LOD/2 imputation for below-detection values...")
        self.msd_data['below_lod'] = False
        self.msd_data['original_value'] = self.msd_data['calc_conc_mean'].copy()

        for assay in self.msd_data['assay'].unique():
            assay_key = self._normalize_cytokine_name(str(assay))
            # Get LOD for this assay
            lod = LOD_VALUES.get(assay)
            if lod is None:
                # Try normalized name
                normalized = self._normalize_cytokine_name(assay)
                lod = LOD_VALUES.get(normalized)

            if lod is None:
                self._log(f"  WARNING: No LOD found for {assay}")
                continue

            lod_half = lod / 2
            mask = (self.msd_data['assay'] == assay) & (self.msd_data['calc_conc_mean'].isna())
            n_imputed = mask.sum()

            if n_imputed > 0:
                self.msd_data.loc[mask, 'calc_conc_mean'] = lod_half
                self.msd_data.loc[mask, 'below_lod'] = True
                self.lod_imputation_count[assay_key] = self.lod_imputation_count.get(assay_key, 0) + int(n_imputed)

        # Report imputation
        total_imputed = sum(self.lod_imputation_count.values())
        self._log(f"\nTotal values imputed with LOD/2: {total_imputed}")
        self._log("Top 10 cytokines by imputation count:")
        for assay, count in sorted(self.lod_imputation_count.items(), key=lambda x: -x[1])[:10]:
            self._log(f"  {assay}: {count}")

        # QC flagging
        self.msd_data['qc_flag'] = ''
        self.msd_data.loc[self.msd_data['calc_conc_cv'] > cv_threshold, 'qc_flag'] = 'high_cv'

        # Aggregate replicates
        group_cols = ['patient_id', 'timepoint_label', 'sample_type', 'assay', 'plate_name']

        agg_dict = {
            'calc_conc_mean': 'first',
            'calc_conc_cv': 'first',
            'calc_concentration': 'mean',
            'qc_flag': 'first',
            # If either replicate was below LOD, treat the aggregated measurement as below LOD.
            'below_lod': 'max',
            'dilution': 'first',
            'set_id': 'first',
            'plate_number': 'first',
            'sample': 'first',
        }

        self.msd_data_agg = self.msd_data.groupby(group_cols).agg(agg_dict).reset_index()
        self._log(f"\nAggregated data: {len(self.msd_data_agg)} unique sample-assay combinations")

        # Save LOD values
        lod_df = pd.DataFrame([
            {'cytokine': k, 'lod': v, 'lod_half': v/2}
            for k, v in LOD_VALUES.items() if not any(c in k for c in ['Î'])
        ])
        lod_df.to_csv(self.output_dir / 'lod_values.csv', index=False)
        self._log(f"Saved LOD values to {self.output_dir / 'lod_values.csv'}")

        return self.msd_data_agg

    # =========================================================================
    # STEP 6: Extract timeline data
    # =========================================================================
    def step6_extract_timeline(self):
        self._log("\n" + "="*80)
        self._log("STEP 6: Extracting sample timeline data")
        self._log("="*80)

        # Read full demographics sheet including sampling date columns
        demo_full = pd.read_excel(self.excel_file, sheet_name=self.metadata_sheet_name)

        # Get columns that might contain sampling dates (named and unnamed after SAMPLING DATES)
        # IMPORTANT: Compute sampling_cols BEFORE adding derived columns (onset_date, patient_id)
        # to avoid those columns being picked up as sampling date sources.
        # IMPORTANT: Preserve column order to maintain chronological sequence.
        # Also restrict to columns starting at the actual "SAMPLING DATES" header,
        # not earlier columns like "Treatments...in relation to sampling".
        sampling_cols = []
        found_sampling_dates = False
        for col in demo_full.columns:
            if str(col).upper().strip() == 'SAMPLING DATES':
                found_sampling_dates = True
            if found_sampling_dates:
                sampling_cols.append(col)

        # Also include unnamed columns (in order) that come after SAMPLING DATES
        unnamed_cols = [col for col in demo_full.columns if 'Unnamed' in str(col)]
        for col in unnamed_cols:
            if col not in sampling_cols:
                sampling_cols.append(col)

        # Parse onset dates and patient IDs (added AFTER sampling_cols computed)
        demo_full['onset_date'] = pd.to_datetime(demo_full['ONSET OF SYMTPOMS'], errors='coerce')
        demo_full['patient_id'] = demo_full['PTID'].astype(str).str.replace('_', '-')

        self._log(f"Found {len(sampling_cols)} potential sampling date columns (order preserved)")

        all_samples = []

        for idx, row in demo_full.iterrows():
            patient_id_orig = row['PTID']
            if pd.isna(patient_id_orig):
                continue

            patient_id = str(patient_id_orig).replace('_', '-')
            onset_date = row['onset_date']
            phenotype = row.get('PHENOTYPE', None)

            # Track timepoint indices separately for BFS and PLASMA
            bfs_timepoint_idx = 0
            plasma_timepoint_idx = 0

            for col in sampling_cols:
                val = row[col]
                if pd.isna(val):
                    continue

                sample_type = None
                collection_date = None

                if isinstance(val, (pd.Timestamp, datetime)):
                    sample_type = 'PLASMA'
                    collection_date = val
                else:
                    val_str = str(val).strip()

                    # Pattern: "PLASMA 4/17/2018" or "BFS 5/20/24"
                    match = re.search(r'(PLASMA|BFS)\s+(\d{1,2}/\d{1,2}/\d{2,4})', val_str, re.IGNORECASE)
                    if match:
                        sample_type = match.group(1).upper()
                        date_str = match.group(2)
                        try:
                            parts = date_str.split('/')
                            if len(parts[-1]) == 2:
                                collection_date = pd.to_datetime(date_str, format='%m/%d/%y')
                            else:
                                collection_date = pd.to_datetime(date_str, format='%m/%d/%Y')
                        except:
                            continue

                if sample_type and pd.notna(collection_date):
                    days_post_onset = None
                    if pd.notna(onset_date):
                        days_post_onset = (collection_date - onset_date).days

                    # Assign timepoint_label based on sample type and order
                    if sample_type == 'BFS':
                        timepoint_label = f'P{bfs_timepoint_idx}'
                        bfs_timepoint_idx += 1
                    else:  # PLASMA
                        timepoint_label = f'P{plasma_timepoint_idx}'
                        plasma_timepoint_idx += 1

                    all_samples.append({
                        'patient_id': patient_id,
                        'phenotype': phenotype,
                        'sample_type': sample_type,
                        'timepoint_label': timepoint_label,
                        'onset_date': onset_date,
                        'collection_date': collection_date,
                        'days_post_onset': days_post_onset,
                        'acute_sample': days_post_onset <= self.config['acute_days_threshold'] if days_post_onset is not None else None
                    })

        self.timeline = pd.DataFrame(all_samples)

        # Sort by patient, sample_type, and collection_date to ensure consistent ordering
        if len(self.timeline) > 0:
            self.timeline = self.timeline.sort_values(
                ['patient_id', 'sample_type', 'collection_date']
            ).reset_index(drop=True)

            # Attach phenotype_category from metadata for downstream flagging
            if self.metadata is not None and 'phenotype_category' in self.metadata.columns:
                phenotype_map = self.metadata[['patient_id', 'phenotype_category']].drop_duplicates()
                self.timeline = self.timeline.merge(phenotype_map, on='patient_id', how='left')

            # Re-assign timepoint labels based on sorted order within each patient+sample_type group.
            #
            # IMPORTANT: BFS timepoints in the MSD sample names often start at B1 (→ P1) rather than B (→ P0).
            # To align timeline-derived timepoints with MSD sample naming, we offset indices by the minimum
            # observed timepoint in the MSD data for each patient+sample_type (typically 0 or 1).
            min_timepoint_by_type = {}
            if self.msd_data is not None and 'sample_type' in self.msd_data.columns and 'timepoint_label' in self.msd_data.columns:
                tp = (
                    self.msd_data[['patient_id', 'sample_type', 'timepoint_label']]
                    .drop_duplicates()
                    .copy()
                )
                if len(tp) > 0:
                    tp['tp_num'] = pd.to_numeric(
                        tp['timepoint_label'].astype(str).str.extract(r'P(\d+)', expand=False),
                        errors='coerce'
                    )
                    min_timepoint_by_type = (
                        tp.dropna(subset=['tp_num'])
                        .groupby(['patient_id', 'sample_type'])['tp_num']
                        .min()
                        .astype(int)
                        .to_dict()
                    )

            base_idx = self.timeline.groupby(['patient_id', 'sample_type']).cumcount()
            offset = pd.Series(0, index=self.timeline.index, dtype=int)
            if min_timepoint_by_type:
                offset = (
                    self.timeline[['patient_id', 'sample_type']]
                    .apply(lambda r: min_timepoint_by_type.get((r['patient_id'], r['sample_type']), 0), axis=1)
                    .astype(int)
                )

            self.timeline['timepoint_label'] = (base_idx + offset).map(lambda x: f'P{int(x)}')

            # NOTE: Baseline/prognostic flags are computed on *measured* samples downstream (step 7),
            # after the timeline merge, so that we never label a non-assayed date as the baseline.

        self._log(f"Extracted {len(self.timeline)} sample timeline records")
        self._log(f"Unique patients with timeline: {self.timeline['patient_id'].nunique()}")

        if 'days_post_onset' in self.timeline.columns and len(self.timeline) > 0:
            self._log(f"Days post-onset range: {self.timeline['days_post_onset'].min()} to {self.timeline['days_post_onset'].max()}")
            acute_count = self.timeline['acute_sample'].sum()
            self._log(f"Acute samples (≤{self.config['acute_days_threshold']} days): {acute_count}")
            # Baseline/prognostic counts are computed on measured samples and reported in reports (RMDs).

        # Save timeline
        self.timeline.to_csv(self.output_dir / 'sample_timeline.csv', index=False)
        self._log(f"Saved timeline to {self.output_dir / 'sample_timeline.csv'}")

        return self.timeline

    # =========================================================================
    # STEP 7: Build long table with metadata
    # =========================================================================
    def step7_build_long_table(self):
        self._log("\n" + "="*80)
        self._log("STEP 7: Building long (tidy) table")
        self._log("="*80)

        long_df = self.msd_data_agg.copy()

        # Rename columns
        long_df = long_df.rename(columns={
            'calc_conc_mean': 'value_pg_ml',
            'calc_conc_cv': 'replicate_cv'
        })

        # Normalize cytokine names
        long_df['assay'] = long_df['assay'].apply(self._normalize_cytokine_name)

        # Join with metadata
        meta_cols = ['patient_id', 'phenotype', 'phenotype_category', 'bsa_detached_numeric',
                     'bsa_severe', 'age', 'sex', 'scorten', 'deceased', 'fully_resolved',
                     'days_to_reepi', 'length_of_hospitalization', 'drug_halflife']
        meta_subset = self.metadata[[c for c in meta_cols if c in self.metadata.columns]].copy()

        long_df = long_df.merge(meta_subset, on='patient_id', how='left')

        # Join with timeline for days_post_onset
        # CRITICAL: Merge on patient_id + sample_type + timepoint_label to avoid row duplication
        if self.timeline is not None and len(self.timeline) > 0:
            timeline_cols = ['patient_id', 'sample_type', 'timepoint_label', 'days_post_onset', 'acute_sample', 'collection_date']
            timeline_subset = self.timeline[[c for c in timeline_cols if c in self.timeline.columns]].drop_duplicates()

            long_df = long_df.merge(
                timeline_subset,
                on=['patient_id', 'sample_type', 'timepoint_label'],
                how='left'
            )

        # Create sample_instance_id (needed for sample-level flagging and outputs)
        long_df['sample_instance_id'] = (
            long_df['patient_id'] + '::' +
            long_df['timepoint_label'] + '::' +
            long_df['sample_type']
        )

        # ---------------------------------------------------------------------
        # Compute prognostic baseline flags on *measured* samples (not on the raw
        # demographics timeline) to avoid labeling non-assayed dates as baseline.
        # ---------------------------------------------------------------------
        baseline_days = int(self.config.get('baseline_days_threshold', 7))
        sample_level = (
            long_df[['sample_instance_id', 'patient_id', 'sample_type', 'phenotype_category', 'days_post_onset']]
            .drop_duplicates('sample_instance_id')
            .copy()
        )
        has_days = sample_level['days_post_onset'].notna()
        sample_level['within_7d'] = np.where(
            has_days & (sample_level['days_post_onset'] <= baseline_days), True,
            np.where(has_days, False, np.nan)
        )
        sample_level['baseline_plasma_7d'] = np.where(
            (sample_level['sample_type'] == 'PLASMA')
            & (sample_level['phenotype_category'] == 'SJS/TEN')
            & (sample_level['within_7d'] == True),
            True,
            np.where(sample_level['sample_type'] == 'PLASMA', False, np.nan)
        )

        # Earliest measured plasma per patient (by days_post_onset)
        sample_level['earliest_plasma_measured'] = False
        plasma_candidates = sample_level[(sample_level['sample_type'] == 'PLASMA') & (sample_level['days_post_onset'].notna())]
        if len(plasma_candidates) > 0:
            earliest_idx = plasma_candidates.sort_values(['patient_id', 'days_post_onset']).groupby('patient_id').head(1).index
            sample_level.loc[earliest_idx, 'earliest_plasma_measured'] = True

        # Earliest prognostic baseline plasma per patient (≤7d, SJS/TEN)
        sample_level['baseline_plasma_7d_earliest'] = False
        baseline_candidates = sample_level[(sample_level['baseline_plasma_7d'] == True) & (sample_level['days_post_onset'].notna())]
        if len(baseline_candidates) > 0:
            earliest_base_idx = baseline_candidates.sort_values(['patient_id', 'days_post_onset']).groupby('patient_id').head(1).index
            sample_level.loc[earliest_base_idx, 'baseline_plasma_7d_earliest'] = True

        long_df = long_df.merge(
            sample_level[['sample_instance_id', 'within_7d', 'baseline_plasma_7d', 'earliest_plasma_measured', 'baseline_plasma_7d_earliest']],
            on='sample_instance_id',
            how='left'
        )

        # Select and order columns
        output_cols = [
            'sample_instance_id', 'patient_id', 'timepoint_label', 'sample_type',
            'phenotype', 'phenotype_category', 'assay', 'value_pg_ml',
            'replicate_cv', 'qc_flag', 'below_lod', 'set_id', 'plate_number', 'plate_name',
            'bsa_detached_numeric', 'bsa_severe', 'scorten', 'age', 'sex', 'drug_halflife',
            'days_post_onset', 'acute_sample', 'within_7d', 'baseline_plasma_7d',
            'earliest_plasma_measured', 'baseline_plasma_7d_earliest', 'collection_date',
            'deceased', 'fully_resolved', 'days_to_reepi', 'length_of_hospitalization'
        ]
        output_cols = [c for c in output_cols if c in long_df.columns]
        long_df = long_df[output_cols]

        self.long_table = long_df

        self._log(f"Long table shape: {long_df.shape}")
        self._log(f"Unique samples: {long_df['sample_instance_id'].nunique()}")

        # DATA INTEGRITY CHECK: Verify no duplicate (sample_instance_id, assay) pairs
        dup_check = long_df.groupby(['sample_instance_id', 'assay']).size()
        max_dups = dup_check.max()
        if max_dups > 1:
            self._log(f"  WARNING: Found {(dup_check > 1).sum()} duplicate (sample_instance_id, assay) pairs!")
            self._log(f"  Max duplicates: {max_dups}")
            # Deduplicate by keeping first occurrence
            long_df = long_df.drop_duplicates(subset=['sample_instance_id', 'assay'], keep='first')
            self._log(f"  Deduplicated to {len(long_df)} rows")
            self.long_table = long_df
        else:
            self._log(f"  ✓ Data integrity check passed: No duplicate (sample_instance_id, assay) pairs")

        # Standardize boolean columns to "True"/"False" strings for CSV consistency
        bool_cols = [
            'acute_sample', 'below_lod', 'bsa_severe', 'deceased', 'fully_resolved',
            'within_7d', 'baseline_plasma_7d', 'earliest_plasma_measured', 'baseline_plasma_7d_earliest'
        ]
        for col in bool_cols:
            if col in long_df.columns:
                # Convert to string "True"/"False", preserving NA
                def _bool_str(x):
                    if pd.isna(x):
                        return ''
                    if isinstance(x, str):
                        xl = x.strip().lower()
                        if xl == 'true':
                            return 'True'
                        if xl == 'false':
                            return 'False'
                    if x in [1, 1.0, True]:
                        return 'True'
                    if x in [0, 0.0, False]:
                        return 'False'
                    return ''
                long_df[col] = long_df[col].apply(_bool_str)

        # Save CSV
        long_df.to_csv(self.output_dir / 'msd_long.csv', index=False)

        # Convert problematic columns for parquet
        long_df_parquet = long_df.copy()
        for col in ['scorten', 'age', 'bsa_detached_numeric', 'days_post_onset', 'days_to_reepi', 'length_of_hospitalization']:
            if col in long_df_parquet.columns:
                long_df_parquet[col] = pd.to_numeric(long_df_parquet[col], errors='coerce')

        long_df_parquet.to_parquet(self.output_dir / 'msd_long.parquet', index=False)
        self._log(f"Saved long table to {self.output_dir}")

        return self.long_table

    # =========================================================================
    # STEP 8: Build wide table
    # =========================================================================
    def step8_build_wide_table(self):
        self._log("\n" + "="*80)
        self._log("STEP 8: Building wide table")
        self._log("="*80)

        # Pivot
        wide_df = self.long_table.pivot_table(
            index='sample_instance_id',
            columns='assay',
            values='value_pg_ml',
            aggfunc='first'
        ).reset_index()

        # Merge metadata
        meta_cols = ['sample_instance_id', 'patient_id', 'timepoint_label', 'sample_type',
                     'phenotype', 'phenotype_category', 'bsa_detached_numeric', 'bsa_severe',
                     'scorten', 'age', 'sex', 'drug_halflife',
                     'days_post_onset', 'acute_sample', 'within_7d',
                     'baseline_plasma_7d', 'earliest_plasma_measured', 'baseline_plasma_7d_earliest',
                     'collection_date', 'deceased', 'fully_resolved', 'days_to_reepi',
                     'length_of_hospitalization',
                     'set_id', 'plate_number']
        meta_cols = [c for c in meta_cols if c in self.long_table.columns]
        sample_meta = self.long_table[meta_cols].drop_duplicates('sample_instance_id')

        wide_df = wide_df.merge(sample_meta, on='sample_instance_id', how='left')

        # Reorder columns
        cytokine_cols = [c for c in wide_df.columns if c not in meta_cols]
        ordered_cols = [c for c in meta_cols if c in wide_df.columns] + cytokine_cols
        wide_df = wide_df[ordered_cols]

        self.wide_table = wide_df

        self._log(f"Wide table shape: {wide_df.shape}")
        self._log(f"Samples: {len(wide_df)}, Cytokines: {len(cytokine_cols)}")

        # Standardize boolean columns to "True"/"False" strings for CSV consistency
        bool_cols = [
            'acute_sample', 'bsa_severe', 'deceased', 'fully_resolved', 'has_paired_sample',
            'within_7d', 'baseline_plasma_7d', 'earliest_plasma_measured', 'baseline_plasma_7d_earliest'
        ]
        for col in bool_cols:
            if col in wide_df.columns:
                def _bool_str(x):
                    if pd.isna(x):
                        return ''
                    if isinstance(x, str):
                        xl = x.strip().lower()
                        if xl == 'true':
                            return 'True'
                        if xl == 'false':
                            return 'False'
                    if x in [1, 1.0, True]:
                        return 'True'
                    if x in [0, 0.0, False]:
                        return 'False'
                    return ''
                wide_df[col] = wide_df[col].apply(_bool_str)

        # Save CSV
        wide_df.to_csv(self.output_dir / 'msd_wide.csv', index=False)

        # Convert problematic columns for parquet
        wide_df_parquet = wide_df.copy()
        for col in ['scorten', 'age', 'bsa_detached_numeric', 'days_post_onset', 'days_to_reepi']:
            if col in wide_df_parquet.columns:
                wide_df_parquet[col] = pd.to_numeric(wide_df_parquet[col], errors='coerce')

        wide_df_parquet.to_parquet(self.output_dir / 'msd_wide.parquet', index=False)
        self._log(f"Saved wide table to {self.output_dir}")

        return self.wide_table

    # =========================================================================
    # STEP 9: Identify paired BFS-Plasma samples
    # =========================================================================
    def step9_identify_paired_samples(self):
        self._log("\n" + "="*80)
        self._log("STEP 9: Identifying paired BFS-Plasma samples")
        self._log("="*80)

        if self.wide_table is None or len(self.wide_table) == 0:
            self._log("Wide table not available, skipping paired sample identification")
            return None

        if 'collection_date' not in self.wide_table.columns:
            self._log("No collection_date column in wide table, skipping paired sample identification")
            return None

        threshold = self.config['paired_days_threshold']

        # Compute pairs from the observed sample instances (avoids generating pairs for non-existent sample IDs).
        df = self.wide_table[
            ['sample_instance_id', 'patient_id', 'sample_type', 'timepoint_label', 'collection_date']
        ].copy()
        df['collection_date'] = pd.to_datetime(df['collection_date'], errors='coerce')
        df = df[df['sample_type'].isin(['BFS', 'PLASMA'])].copy()

        paired_samples = []
        pair_id = 0

        for patient_id, patient_df in df.groupby('patient_id'):
            bfs_df = patient_df[(patient_df['sample_type'] == 'BFS') & patient_df['collection_date'].notna()]
            plasma_df = patient_df[(patient_df['sample_type'] == 'PLASMA') & patient_df['collection_date'].notna()]

            if bfs_df.empty or plasma_df.empty:
                continue

            for _, bfs_row in bfs_df.iterrows():
                for _, plasma_row in plasma_df.iterrows():
                    days_diff = abs((bfs_row['collection_date'] - plasma_row['collection_date']).days)
                    if days_diff <= threshold:
                        paired_samples.append({
                            'pair_id': pair_id,
                            'patient_id': patient_id,
                            'bfs_sample_instance_id': bfs_row['sample_instance_id'],
                            'plasma_sample_instance_id': plasma_row['sample_instance_id'],
                            'bfs_timepoint': bfs_row['timepoint_label'],
                            'plasma_timepoint': plasma_row['timepoint_label'],
                            'bfs_date': bfs_row['collection_date'].date().isoformat(),
                            'plasma_date': plasma_row['collection_date'].date().isoformat(),
                            'days_difference': int(days_diff)
                        })
                        pair_id += 1

        paired_df = pd.DataFrame(paired_samples)

        if len(paired_df) > 0:
            self._log(f"Found {len(paired_df)} paired BFS-Plasma sample pairs (≤{threshold} days)")
            self._log(f"From {paired_df['patient_id'].nunique()} unique patients")

            # Save paired samples with sample_instance_id mapping
            paired_df.to_csv(self.output_dir / 'paired_samples.csv', index=False)
            self._log(f"Saved paired samples to {self.output_dir / 'paired_samples.csv'}")

            # Add has_paired_sample flag to wide table (sample-level, not patient-level)
            # A sample can be in multiple pairs, so we just flag if it's in ANY pair
            bfs_ids = set(paired_df['bfs_sample_instance_id'].unique())
            plasma_ids = set(paired_df['plasma_sample_instance_id'].unique())
            paired_sample_ids = bfs_ids | plasma_ids

            self.wide_table['has_paired_sample'] = self.wide_table['sample_instance_id'].isin(paired_sample_ids)

            paired_count = self.wide_table['has_paired_sample'].sum()
            self._log(f"Flagged {paired_count} sample instances as paired")

            self.wide_table.to_csv(self.output_dir / 'msd_wide.csv', index=False)
        else:
            self._log("No paired samples found within threshold")
            self.wide_table['has_paired_sample'] = False
            self.wide_table.to_csv(self.output_dir / 'msd_wide.csv', index=False)

        return paired_df

    # =========================================================================
    # STEP 10: QC summary and save config
    # =========================================================================
    def step10_qc_summary(self):
        self._log("\n" + "="*80)
        self._log("STEP 10: Generating QC summary")
        self._log("="*80)

        # High CV by cytokine
        high_cv_by_assay = (
            self.long_table[self.long_table['qc_flag'].str.contains('high_cv', na=False)]
            .groupby('assay').size().reset_index(name='n_high_cv')
        )
        total_by_assay = self.long_table.groupby('assay').size().reset_index(name='n_total')

        qc_by_assay = high_cv_by_assay.merge(total_by_assay, on='assay', how='right').fillna(0)
        qc_by_assay['percent_high_cv'] = 100 * qc_by_assay['n_high_cv'] / qc_by_assay['n_total']

        # Add LOD imputation counts (sample-assay level).
        # NOTE: self.lod_imputation_count is tracked at the raw MSD-row level (replicates), so it can overcount.
        below_lod_series = self.long_table.get('below_lod', pd.Series(False, index=self.long_table.index))
        below_lod_bool = below_lod_series.fillna(False)
        if below_lod_bool.dtype != bool:
            below_lod_bool = below_lod_bool.astype(str).str.lower().eq('true')
        below_lod_by_assay = below_lod_bool.groupby(self.long_table['assay']).sum().to_dict()

        qc_by_assay['n_lod_imputed'] = qc_by_assay['assay'].map(lambda x: int(below_lod_by_assay.get(x, 0)))
        qc_by_assay['n_lod_imputed_raw'] = qc_by_assay['assay'].map(lambda x: int(self.lod_imputation_count.get(x, 0)))
        qc_by_assay['percent_lod_imputed'] = 100 * qc_by_assay['n_lod_imputed'] / qc_by_assay['n_total']

        qc_by_assay = qc_by_assay.sort_values('percent_high_cv', ascending=False)

        self._log("\nTop 10 cytokines by high CV rate:")
        for _, row in qc_by_assay.head(10).iterrows():
            self._log(f"  {row['assay']}: {row['percent_high_cv']:.1f}% high CV, {row['percent_lod_imputed']:.1f}% LOD imputed")

        # Save QC summary
        qc_by_assay.to_csv(self.output_dir / 'qc_summary.csv', index=False)

        # Save config
        config_path = self.output_dir / 'config.json'
        with open(config_path, 'w') as f:
            json.dump(self.config, f, indent=2)
        self._log(f"Saved config to {config_path}")

        # Save data dictionary
        data_dict = {
            "description": "MSD Cytokine Analysis Data Dictionary v2",
            "date_created": datetime.now().isoformat(),
            "lod_imputation": "NaN values replaced with LOD/2 (half lower limit of detection)",
            "acute_definition": f"≤{self.config['acute_days_threshold']} days from symptom onset",
            "baseline_definition": f"SJS/TEN plasma collected ≤{self.config['baseline_days_threshold']} days from onset (prognostic baseline)",
            "severity_definition": "BSA severity coded as binary: 0 = <10% detached, 1 = ≥10% detached",
            "paired_definition": f"BFS and Plasma collected within {self.config['paired_days_threshold']} days",
            "columns": {
                "value_pg_ml": "Cytokine concentration (pg/mL), with LOD/2 imputation for below-detection",
                "below_lod": "TRUE if value was below detection limit and imputed with LOD/2",
                "days_post_onset": "Days from symptom onset to sample collection",
                "acute_sample": f"TRUE if days_post_onset ≤ {self.config['acute_days_threshold']}",
                "within_7d": f"TRUE if days_post_onset ≤ {self.config['baseline_days_threshold']} (any phenotype/sample)",
                "baseline_plasma_7d": f"TRUE if PLASMA sample from SJS/TEN ≤ {self.config['baseline_days_threshold']} days",
                "earliest_plasma_measured": "TRUE if earliest measured plasma sample for patient (by days_post_onset)",
                "baseline_plasma_7d_earliest": f"TRUE if earliest measured SJS/TEN baseline plasma (≤{self.config['baseline_days_threshold']}d)",
                "bsa_severe": "TRUE if severe (binary coding: 1 = ≥10% detached), FALSE if 0 = <10%, NA if unknown",
                "fully_resolved": "TRUE if patient achieved full re-epithelialization",
                "reepi_censored": "TRUE if re-epithelialization was censored (death/discharge)",
            }
        }

        dict_path = self.output_dir / 'data_dictionary.json'
        with open(dict_path, 'w') as f:
            json.dump(data_dict, f, indent=2)
        self._log(f"Saved data dictionary to {dict_path}")

        return qc_by_assay

    # =========================================================================
    # RUN FULL PIPELINE
    # =========================================================================
    def run_full_pipeline(self):
        """Run all pipeline steps"""
        self._log("\n" + "="*80)
        self._log("RUNNING FULL PIPELINE (FINAL)")
        self._log("="*80)

        self.step1_read_and_discover()
        self.step2_load_msd_data()
        self.step3_load_metadata()
        self.step4_parse_samples()
        self.step5_lod_imputation_and_qc()
        self.step6_extract_timeline()
        self.step7_build_long_table()
        self.step8_build_wide_table()
        self.step9_identify_paired_samples()
        self.step10_qc_summary()

        self._log("\n" + "="*80)
        self._log("PIPELINE FINAL COMPLETE")
        self._log("="*80)
        self._log(f"Output files saved to {self.output_dir}/")

        # Print summary statistics
        self._log("\nSUMMARY STATISTICS:")
        self._log(f"  Total samples: {self.wide_table['sample_instance_id'].nunique()}")
        self._log(f"  - PLASMA: {len(self.wide_table[self.wide_table['sample_type'] == 'PLASMA'])}")
        self._log(f"  - BFS: {len(self.wide_table[self.wide_table['sample_type'] == 'BFS'])}")
        self._log(f"  Total cytokines: {len([c for c in self.wide_table.columns if c not in ['sample_instance_id', 'patient_id', 'timepoint_label', 'sample_type', 'phenotype', 'phenotype_category', 'bsa_detached_numeric', 'bsa_severe', 'scorten', 'age', 'sex', 'drug_halflife', 'days_post_onset', 'acute_sample', 'within_7d', 'baseline_plasma_7d', 'earliest_plasma_measured', 'baseline_plasma_7d_earliest', 'collection_date', 'deceased', 'fully_resolved', 'days_to_reepi', 'length_of_hospitalization', 'set_id', 'plate_number', 'has_paired_sample']])}")
        self._log(f"  LOD/2 imputations: {sum(self.lod_imputation_count.values())}")


def main():
    """Main entry point"""
    excel_file = "inputs/final_input_2026-02-09.xlsx"

    # Check file exists
    if not Path(excel_file).exists():
        print(f"ERROR: File not found: {excel_file}")
        print("Please ensure the corrected file exists.")
        return

    # Run pipeline
    pipeline = MSDAnalysisPipelineFinal(excel_file, output_dir='outputs_final')
    pipeline.run_full_pipeline()

    print("\n" + "="*80)
    print("PIPELINE EXECUTION COMPLETE!")
    print("="*80)
    print("\nGenerated files in outputs_final/:")
    print("  - msd_long.csv / .parquet")
    print("  - msd_wide.csv / .parquet")
    print("  - metadata.csv")
    print("  - sample_timeline.csv")
    print("  - paired_samples.csv")
    print("  - lod_values.csv")
    print("  - qc_summary.csv")
    print("  - config.json")
    print("  - data_dictionary.json")


if __name__ == "__main__":
    main()
