# =============================================================================
# clean.py — Data Pipeline: HPMD filter + HPSA merge
# STAT 230A Final Project, Spring 2026
#
# PURPOSE:
#   Filters the HUD Homelessness Prediction Model Dataset (HPMD) to California,
#   merges county-level HRSA mental health HPSA scores onto each CoC, and
#   outputs the merged panel dataset for downstream cleaning in clean.R.
#
# STEPS:
#   1. Load the CoC-to-county crosswalk and filter to California
#   2. Load the HPMD and filter to California rows
#   3. Load HRSA HPSA designations and aggregate to county level
#   4. Join HPSA scores onto crosswalk, then aggregate to CoC level
#   5. Merge CoC-level HPSA scores onto the HPMD California panel
#   6. Validate output and save to data/hpmd_ca_allyears_with_mh.csv
#
# INPUT FILES (all in data/):
#   05b_analysis_file_update.csv —> full HPMD panel (all states, all years)
#   county_coc_match.csv —> HUD CoC-to-county crosswalk (Byrne 2020)
#   BCD_HPSA_FCT_DET_MH.csv —> HRSA mental health HPSA designations
#
# OUTPUT:
#   data/hpmd_ca_allyears_with_mh.csv  — 304 rows x ~336 cols
#   (This is the input to clean.R)
#
# USAGE:
#   Run from the project root:
#       python code/clean.py
# =============================================================================

import pandas as pd
import os
import sys

DATA_DIR = "data"

# =============================================================================
# 1. Load crosswalk and filter to California
# =============================================================================

print("Step 1: Loading CoC-to-county crosswalk...")

xwalk = pd.read_csv(
    os.path.join(DATA_DIR, "county_coc_match.csv"),
    encoding="latin-1",
    dtype={"county_fips": str}
)

# Zero-pad FIPS codes to 5 digits (e.g. "6001" -> "06001")
xwalk["county_fips"] = xwalk["county_fips"].str.zfill(5)

# California FIPS codes start with "06"
ca_xwalk = xwalk[xwalk["county_fips"].str.startswith("06", na=False)].copy()

print(f"\tCA county-CoC pairs: {len(ca_xwalk)}")
print(f"\tUnique CA CoCs: {ca_xwalk['coc_number'].nunique()}")
print(f"\tUnique CA counties: {ca_xwalk['county_fips'].nunique()}")

# Flag counties that span multiple CoCs (relevant for HPSA score assignment)
split_counties = (
    ca_xwalk.groupby("county_fips")["coc_number"]
    .count()
    .reset_index(name="n_cocs")
    .query("n_cocs > 1")
)
split_coc_numbers = (
    split_counties
    .merge(ca_xwalk[["county_fips", "coc_number"]], on="county_fips")
    ["coc_number"]
    .unique()
)
print(f"\tCounties split across multiple CoCs: {len(split_counties)}")
print(f"\tCoCs affected by split counties: {len(split_coc_numbers)}\n")

# =============================================================================
# 2. Load HPMD and filter to California
# =============================================================================

print("Step 2: Loading HPMD dataset and filtering to California...")

hpmd = pd.read_csv(
    os.path.join(DATA_DIR, "05b_analysis_file_update.csv"),
    low_memory=False
)

hpmd_ca = hpmd[hpmd["state_abr"] == "CA"].copy()

print(f"\tFull HPMD shape: {hpmd.shape}")
print(f"\tCA rows: {len(hpmd_ca)}")
print(f"\tCA CoCs: {hpmd_ca['cocnumber'].nunique()}")
print(f"\tYears: {sorted(hpmd_ca['year'].unique())}")

# Confirm expected panel structure
obs_per_year = hpmd_ca.groupby("year").size()
print(f"  Obs per year:\n{obs_per_year.to_string()}\n")

if len(hpmd_ca) != 304:
    print(f"\tWARNING: Expected 304 CA rows, got {len(hpmd_ca)}")
if hpmd_ca["cocnumber"].nunique() != 38:
    print(f"\tWARNING: Expected 38 CA CoCs, got {hpmd_ca['cocnumber'].nunique()}")

# =============================================================================
# 3. Load HRSA HPSA designations and aggregate to county level
# =============================================================================

print("Step 3: Loading HRSA HPSA mental health designations...")

hpsa = pd.read_csv(
    os.path.join(DATA_DIR, "BCD_HPSA_FCT_DET_MH.csv"),
    low_memory=False
)

# Keep only active California designations
hpsa_ca = hpsa[
    (hpsa["Primary State Abbreviation"] == "CA") &
    (hpsa["HPSA Status"] == "Designated")
].copy()

# Extract and zero-pad county FIPS
fips_col = "State and County Federal Information Processing Standard Code"
hpsa_ca["county_fips"] = hpsa_ca[fips_col].astype(str).str.zfill(5)
hpsa_ca = hpsa_ca[hpsa_ca["county_fips"].str.startswith("06", na=False)]

print(f"\tActive CA HPSA mental health designations: {len(hpsa_ca)}")
print(f"\tUnique CA counties with HPSA designation:  {hpsa_ca['county_fips'].nunique()}")

# Aggregate to county level — take max score across all designations in county
mh_by_county = (
    hpsa_ca
    .groupby("county_fips")
    .agg(
        hpsa_score_max = ("HPSA Score", "max"),
        hpsa_shortage_sum =("HPSA Shortage", "sum"),    # hpsa_shortage_sum computed for reference; not used in final merge
        n_hpsa_designations=("HPSA ID", "count")
    )
    .reset_index()
)
mh_by_county["hpsa_designated"] = 1

# Left join onto all CA counties so we catch any without designations
all_ca_fips = ca_xwalk[["county_fips"]].drop_duplicates()
mh_by_county = all_ca_fips.merge(mh_by_county, on="county_fips", how="left")

# Fill counties with no designation (score = 0, not designated)
mh_by_county["hpsa_score_max"] = mh_by_county["hpsa_score_max"].fillna(0)
mh_by_county["hpsa_designated"] = mh_by_county["hpsa_designated"].fillna(0).astype(int)
mh_by_county["n_hpsa_designations"] = mh_by_county["n_hpsa_designations"].fillna(0).astype(int)

print("\tCounty-level HPSA summary:")
print(f"\t{mh_by_county[['hpsa_score_max']].describe().to_string()}\n")

# =============================================================================
# 4. Aggregate HPSA scores from county level to CoC level
# =============================================================================

print("Step 4: Aggregating HPSA scores to CoC level...")

xwalk_mh = ca_xwalk.merge(mh_by_county, on="county_fips", how="left")

# For each CoC, take the max HPSA score across all counties it covers.
# Using max() is conservative — reflects the worst shortage in any part of the CoC.
# Note: for CoCs spanning multiple counties (split counties), this aggregation
# is imperfect; flagged via has_split_county below.
mh_by_coc = (
    xwalk_mh
    .groupby("coc_number")
    .agg(
        hpsa_score_max = ("hpsa_score_max", "max"),
        hpsa_designated_any = ("hpsa_designated", "max"),
        n_counties = ("county_fips", "count")
    )
    .reset_index()
)

# Flag CoCs that cover counties split across multiple CoCs
# (HPSA assignment is ambiguous for these)
mh_by_coc["has_split_county"] = (
    mh_by_coc["coc_number"].isin(split_coc_numbers).astype(int)
)

print(f"\tCoC-level HPSA scores computed for {len(mh_by_coc)} CoCs")
print(f"\tHPSA score range: {mh_by_coc['hpsa_score_max'].min()} - {mh_by_coc['hpsa_score_max'].max()}")
print(f"\tCoCs with has_split_county=1: {mh_by_coc['has_split_county'].sum()}\n")

# =============================================================================
# 5. Merge CoC-level HPSA scores onto the HPMD California panel
# =============================================================================

print("Step 5: Merging HPSA scores onto HPMD California panel...")

hpmd_ca_enriched = hpmd_ca.merge(
    mh_by_coc[["coc_number", "hpsa_score_max", "hpsa_designated_any", "has_split_county"]],
    left_on = "cocnumber",
    right_on = "coc_number",
    how = "left"
)

# Drop the redundant coc_number column from the right side of the merge
hpmd_ca_enriched = hpmd_ca_enriched.drop(columns=["coc_number"])

print(f"\tMerged shape: {hpmd_ca_enriched.shape}")
print(f"\tMissing HPSA scores: {hpmd_ca_enriched['hpsa_score_max'].isna().sum()}")

# =============================================================================
# 6. Validate output and save
# =============================================================================

print("\nStep 6: Validating output...")

# Hard checks — script exits if these fail
errors = []

if len(hpmd_ca_enriched) != 304:
    errors.append(f"Expected 304 rows, got {len(hpmd_ca_enriched)}")

if hpmd_ca_enriched["cocnumber"].nunique() != 38:
    errors.append(f"Expected 38 CoCs, got {hpmd_ca_enriched['cocnumber'].nunique()}")

if not all(hpmd_ca_enriched["state_abr"] == "CA"):
    errors.append("Not all rows are California (state_abr != CA)")

if hpmd_ca_enriched["hpsa_score_max"].isna().sum() > 0:
    errors.append(f"Missing HPSA scores: {hpmd_ca_enriched['hpsa_score_max'].isna().sum()} rows")

expected_years = list(range(2010, 2018))
actual_years = sorted(hpmd_ca_enriched["year"].unique())
if actual_years != expected_years:
    errors.append(f"Expected years 2010-2017, got {actual_years}")

if errors:
    print("\nVALIDATION FAILED:")
    for e in errors:
        print(f"  ERROR: {e}")
    sys.exit(1)

print("\tAll validation checks passed:")
print(f"\tRows: {len(hpmd_ca_enriched)} (expected 304)")
print(f"\tCoCs: {hpmd_ca_enriched['cocnumber'].nunique()} (expected 38)")
print(f"\tYears: {actual_years}")
print("\tMissing HPSA: 0")
print(f"\tColumns: {hpmd_ca_enriched.shape[1]}")

# Save
out_path = os.path.join(DATA_DIR, "hpmd_ca_allyears_with_mh.csv")
hpmd_ca_enriched.to_csv(out_path, index=False)

print(f"\nSaved to: {out_path}")
print(f"\tShape: {hpmd_ca_enriched.shape}")
print("\nclean.py complete. Next step: run clean.R")