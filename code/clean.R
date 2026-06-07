# =============================================================================
# clean.R
# STAT 230A Final Project — Spring 2026
#
# PURPOSE:
#    This script loads the merged analysis dataset produced by the Python pipeline (hpmd_ca_allyears_with_mh.csv)
#    and prepares it for EDA & Modeling.
#    It does NOT subset to specific analysis variables that happens during EDA and model building.
#    The goal here is a clean, well-documented dataset that the whole team can work from.
#
# CLEANING STEPS:
#    1. Load the merged dataset
#    2. Drop uninformative column groups:
#        - d_* columns (year-over-year differences, 87.5% missing, not needed)
#        - _xt columns (pre-demeaned versions, we use year FEs instead)
#        - _2012 / _2017 / _diff snapshot columns (redundant with panel data)
#        - ln_* pre-logged columns (we'll log-transform ourselves)
#        - Constant columns (single value across all rows, zero information)
#    3. Add human-readable factor labels for urbanicity codes
#    4. Document units for key variables in comments
#    5. Summarize missingness with a clean table
#    6. Document quality flags and note rows to watch
#    7. Save the cleaned dataset as hpmd_ca_clean.csv
#
# INPUT: data/hpmd_ca_allyears_with_mh.csv  (304 rows x 336 cols)
# OUTPUT: data/hpmd_ca_clean.csv             (304 rows x ~170 cols)
#
# NOTE ON CPI:
#    The dataset includes a cpi_2017 column with annual deflators to convert nominal values to 2017 dollars.
#    Variables like hou_mkt_medrent_acs5yr and econ_labor_medinc_acs5yr are in nominal dollars.
#    Whether to apply the deflator is a modeling decision (flagged here but not applied).
#
# NOTE ON UNITS (key variables):
#    hou_mkt_medrent_acs5yr    — nominal dollars
#    econ_labor_medinc_acs5yr    — nominal dollars
#    econ_labor_medinc_census    — nominal dollars
#    hou_mkt_rentvacancy_acs5yr    — proportion (0 to 1), NOT percent
#    hou_mkt_burden_sev_rent_acs5yr    — proportion (0 to 1), NOT percent
#    econ_labor_pov_acs5yr    — proportion (0 to 1), NOT percent
#    econ_labor_unemp_rate_BLS    — PERCENT (0 to 100), NOT proportion
#    hou_mkt_evict_rate    — percent of renter households evicted
#    env_wea_avgtemp_noaa    — degrees Fahrenheit
#    env_wea_precip_annual_noaa    — inches
#    hpsa_score_max    — integer score 0 to 25 (higher = worse shortage)
#    pit_tot_hless_pit_hud    — raw count of homeless individuals (PIT night)
#    dem_pop_pop_census    — raw population count
#
# MIXED UNITS WARNING:
#    Some rate variables are in proportions (0-1) and others are in percent (0-100).
#    Do NOT mix them in a model without standardizing first.
#    This is handled at modeling time in analysis.R.
# =============================================================================

# =============================================================================
# 0. Setup
# =============================================================================

# This script lives at: stat-230-final-project/code/clean.R
# We use base R throughout to avoid package dependency issues.
# If you have tidyverse installed, you can swap read.csv for read_csv.
#
# RUN FROM PROJECT ROOT:
#   Rscript code/clean.R

# =============================================================================
# 1. Load the data
# =============================================================================

cat("Loading merged dataset...\n")

df <- read.csv("data/hpmd_ca_allyears_with_mh.csv",
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)

cat(sprintf("Loaded: %d rows x %d columns\n", nrow(df), ncol(df)))

# Quick sanity checks — these should all pass
stopifnot(nrow(df) == 304)
stopifnot(length(unique(df$cocnumber)) == 38)
stopifnot(all(df$state_abr == "CA"))
cat("Sanity checks passed: 304 rows, 38 CoCs, all California.\n\n")

# =============================================================================
# 2. Drop uninformative column groups
# =============================================================================

cat("--- Dropping uninformative columns ---\n")
ncols_start <- ncol(df)

# --- 2a. d_* columns (year-over-year differences) ---
# these are pre-computed change scores (e.g., d_hou_mkt_medrent_xt).
# average missingness is 87.5% and they're designed for change-score models, not the cross-sectional + year-FE approach we're using.
d_cols <- grep("^d_", names(df), value = TRUE)
cat(sprintf("\tDropping %d d_* (difference) columns\n", length(d_cols)))
df <- df[, !names(df) %in% d_cols]

# --- 2b. _xt columns (pre-demeaned / time-varying cross-section) ---
# these are already demeaned for use in within-estimator models.
# since we include year fixed effects as dummies in OLS,
# we want the original (un-demeaned) values and will let the model do the partialing out.
xt_cols <- grep("_xt$", names(df), value = TRUE)
cat(sprintf("\tDropping %d _xt (pre-demeaned) columns\n", length(xt_cols)))
df <- df[, !names(df) %in% xt_cols]

# --- 2c. _2012, _2017, _diff snapshot columns ---
# these are cross-sectional snapshots of specific years and change measures baked into the dataset.
# We have the full panel version of each variable already (the time-varying annual values), so these are redundant.
snap_cols <- grep("(_2012|_2017|_diff)$", names(df), value = TRUE)
cat(sprintf(
  "\tDropping %d snapshot/diff columns (_2012, _2017, _diff)\n",
  length(snap_cols)
))
df <- df[, !names(df) %in% snap_cols]

# --- 2d. ln_* pre-logged columns ---
# HUD pre-computed log versions of a few variables.
# we drop these and apply our own log transformations in analysis.R for transparency and consistency across all variables we choose to log-transform.
ln_cols <- grep("^ln_", names(df), value = TRUE)
cat(sprintf("\tDropping %d ln_* (pre-logged) columns\n", length(ln_cols)))
df <- df[, !names(df) %in% ln_cols]

# --- 2e. Constant columns (single value across all rows) ---
# these provide zero information for modeling.
# All California rows means state_abr, state, census_region, census_division, sub_west_coast, and sub_west_census are all constant.
const_cols <- names(df)[sapply(df, function(x) length(unique(x[!is.na(x)])) == 1)]
cat(sprintf(
  "\tDropping %d constant columns: %s\n",
  length(const_cols), paste(const_cols, collapse = ", ")
))
df <- df[, !names(df) %in% const_cols]

ncols_end <- ncol(df)
cat(sprintf(
  "\nColumns after dropping: %d -> %d (removed %d)\n\n",
  ncols_start, ncols_end, ncols_start - ncols_end
))

# =============================================================================
# 3. Add human-readable labels for categorical variables
# =============================================================================

cat("--- Adding factor labels ---\n")

# econ_urb_urbanicity: HUD's urbanicity classification
# 1 = Major City, 2 = Suburban, 3 = Small Metro, 4 = Rural
# source: HUD HPMD data dictionary
df$urbanicity_label <- factor(df$econ_urb_urbanicity,
  levels = c(1, 2, 3, 4),
  labels = c(
    "Major City", "Suburban",
    "Small Metro", "Rural"
  )
)

cat(sprintf(
  "\turbanicity_label: %s\n",
  paste(names(table(df$urbanicity_label)),
    table(df$urbanicity_label),
    sep = "=", collapse = ", "
  )
))

# year as factor (for use as fixed effects in lm())
df$year_factor <- factor(df$year)
cat(sprintf(
  "\tyear_factor: levels %s\n",
  paste(levels(df$year_factor), collapse = ", ")
))

cat("\n")

# =============================================================================
# 4. Missingness summary
# =============================================================================

cat("--- Missingness summary (variables with any missing values) ---\n")

miss_counts <- sort(colSums(is.na(df)), decreasing = TRUE)
miss_pct <- round(miss_counts / nrow(df) * 100, 1)

# only print variables that actually have missing values
has_missing <- miss_counts[miss_counts > 0]
has_missing_pct <- miss_pct[miss_counts > 0]

miss_table <- data.frame(
  variable = names(has_missing),
  n_missing = as.integer(has_missing),
  pct_missing = has_missing_pct,
  row.names = NULL
)

# print top 20 most-missing variables
print(head(miss_table, 20), row.names = FALSE)
cat(sprintf(
  "\nTotal variables with ANY missing values: %d out of %d\n",
  nrow(miss_table), ncol(df)
))

# key variables for our analysis (print their specific missingness)
cat("\nMissingness for key analysis variables:\n")
key_vars <- c(
  "pit_tot_hless_pit_hud",
  "hou_mkt_medrent_acs5yr",
  "hou_mkt_rentvacancy_acs5yr",
  "hou_mkt_burden_sev_rent_acs5yr",
  "hou_mkt_evict_rate",
  "hou_pol_bed_es_hic_hud",
  "hou_pol_bed_th_hic_hud",
  "hpsa_score_max",
  "econ_labor_unemp_rate_BLS",
  "econ_labor_pov_acs5yr",
  "econ_labor_medinc_acs5yr",
  "dem_pop_pop_census",
  "env_wea_avgtemp_noaa",
  "env_wea_precip_annual_noaa"
)

key_miss <- data.frame(
  variable = key_vars,
  n_available = sapply(key_vars, function(v) sum(!is.na(df[[v]]))),
  n_missing = sapply(key_vars, function(v) sum(is.na(df[[v]]))),
  pct_missing = sapply(key_vars, function(v) {
    round(mean(is.na(df[[v]])) * 100, 1)
  }),
  row.names = NULL
)
print(key_miss, row.names = FALSE)

# NOTE: hou_mkt_medrent_acs5yr, hou_mkt_rentvacancy_acs5yr,
# hou_mkt_burden_sev_rent_acs5yr, econ_labor_pov_acs5yr, and
# econ_labor_medinc_acs5yr have only N=76 non-missing observations.
# These are ACS 5-year estimates that fall below reporting thresholds for smaller CoCs.

# Complete case analysis in modeling will reduce the effective sample size (will flag this in the report's limitations section).
cat("\n")

# =============================================================================
# 5. Quality flag summary
# =============================================================================

cat("--- HUD quality flag summary ---\n")

# 'missing' column: HUD's internal missingness flag
# 0 = no issues, 3 = flagged for data quality
cat(sprintf(
  "\tmissing flag: %d rows with value=0 (clean), %d rows with value=3 (flagged)\n",
  sum(df$missing == 0, na.rm = TRUE),
  sum(df$missing == 3, na.rm = TRUE)
))

# odd_flag: marks odd-numbered years (2011, 2013, 2015, 2017)
# unsheltered PIT counts are only required in odd years — this is expected,
# NOT a data quality issue
cat(sprintf(
  "\todd_flag: %d rows flagged (odd years have mandatory unsheltered counts)\n",
  sum(df$odd_flag == 1, na.rm = TRUE)
))

# unbalance_flag: HUD flagged 8 rows where sheltered+unsheltered != total
cat(sprintf(
  "\tunbalance_flag: %d rows flagged for sheltered/unsheltered imbalance\n",
  sum(df$unbalance_flag == 1, na.rm = TRUE)
))

# has_split_county: 8 rows are LA-area CoCs where one county (LA County, FIPS 06037) spans 4 CoCs.
# The HPSA score assignment for these is ambiguous — we used max() across counties but this is worth noting as a limitation.
cat(sprintf(
  "\thas_split_county: %d rows are LA-area CoCs with county/CoC boundary ambiguity\n",
  sum(df$has_split_county == 1, na.rm = TRUE)
))

# print the CoCs with quality concerns
flagged_cocs <- unique(df$cocnumber[df$missing == 3])
if (length(flagged_cocs) > 0) {
  cat(sprintf(
    "\tCoCs with HUD quality flag (missing=3): %s\n",
    paste(flagged_cocs, collapse = ", ")
  ))
}

# we do NOT drop any rows here — filtering decisions are made at modeling time
# so we preserve full transparency about what was and wasn't excluded.
cat("\tNOTE: No rows dropped. Filtering decisions deferred to analysis.R.\n\n")

# =============================================================================
# 6. Basic range checks on key variables
# =============================================================================

cat("--- Range checks on key variables ---\n")
cat("(Confirm units match the header notes above)\n\n")

range_check <- function(df, var, label) {
  x <- df[[var]]
  x <- x[!is.na(x)]
  cat(sprintf(
    "\t%-42s n=%-3d  min=%-10.2f  max=%-10.2f  mean=%.2f\n",
    paste0(label, ":"), length(x), min(x), max(x), mean(x)
  ))
}

range_check(df, "pit_tot_hless_pit_hud", "Total homeless (count)")
range_check(df, "hou_mkt_medrent_acs5yr", "Median rent (dollars)")
range_check(df, "hou_mkt_rentvacancy_acs5yr", "Rental vacancy (proportion)")
range_check(df, "hou_mkt_burden_sev_rent_acs5yr", "Severe rent burden (proportion)")
range_check(df, "hou_mkt_evict_rate", "Eviction rate (percent)")
range_check(df, "econ_labor_unemp_rate_BLS", "Unemployment rate (PERCENT)")
range_check(df, "econ_labor_pov_acs5yr", "Poverty rate (proportion)")
range_check(df, "econ_labor_medinc_acs5yr", "Median income, ACS (dollars)")
range_check(df, "dem_pop_pop_census", "Population (count)")
range_check(df, "env_wea_avgtemp_noaa", "Avg temperature (Fahrenheit)")
range_check(df, "env_wea_precip_annual_noaa", "Annual precipitation (inches)")
range_check(df, "hpsa_score_max", "HPSA shortage score (0-25)")
range_check(df, "hou_pol_bed_es_hic_hud", "Emergency shelter beds (count)")
cat("\n")

# =============================================================================
# 7. Save cleaned dataset
# =============================================================================

out_path <- "data/hpmd_ca_clean.csv"
write.csv(df, out_path, row.names = FALSE)

cat(sprintf("Cleaned dataset saved to: %s\n", out_path))
cat(sprintf("Final dimensions: %d rows x %d columns\n", nrow(df), ncol(df)))
cat("\nclean.R complete.\n")
