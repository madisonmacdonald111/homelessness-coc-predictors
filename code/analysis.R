# =============================================================================
# analysis.R
# PURPOSE:
#   Fit a series of pre-specified regression models predicting the log
#   homelessness RATE (log homeless per capita) at the California CoC level.
#   Models are defined a priori based on theory (we do NOT use VIFs or
#   statistical significance to decide which predictors to include in the
#   primary models). This avoids the problem of selecting a model and doing
#   inference on the same data.
#
#   Per professor feedback:
#   (1) The outcome is log(homeless / population) — a homelessness RATE —
#       which handles the highly heterogeneous CoC population sizes.
#   (2) Models are pre-specified in increasing complexity (M1 → M5).
#       Lasso and stepwise are additional work / robustness checks only.
#   (3) HPSA score interpretation is addressed concretely in the inference
#       section (see the "HPSA POLICY INTERPRETATION" block below).
#
# MODEL LADDER (all include year fixed effects):
#   M1 — Housing only:    eviction rate (+ year FE)
#   M2 — M1 + Shelter:   + emergency shelter beds, transitional housing beds
#   M3 — M2 + Economic:  + unemployment rate, urbanicity
#   M4 — M3 + HPSA:      + hpsa_score_max  ← key addition
#   M5 — M4 + Climate:   + avg temperature, annual precipitation
#
# TWO SAMPLE SPECS (because of the 75% missing ACS problem):
#   SPEC A:   Non-ACS predictors only (n ≈ 295): uses eviction rate, shelter
#             beds, unemployment, HPSA, climate, log pop. Generalizes to all
#             38 CoCs including small/rural ones.
#   SPEC B:   Full predictor set including ACS variables (n ≈ 76): adds
#             median rent, rental vacancy, severe rent burden, poverty rate.
#             Estimates only on larger urban CoCs.
#   We report SPEC A as the primary analysis and SPEC B as a robustness check.
#
# INPUTS: "data/hpmd_ca_clean.csv"
# OUTPUTS:
#        - figures/fig_coef_plot.png
#        - figures/fig_diagnostics.png
#        - figures/fig_leverage.png
#        - figures/fig_lasso_path.png
#        - figures/fig_model_comparison.png
#
# RUN FROM PROJECT ROOT:
#   Rscript code/analysis.R
# =============================================================================

# =============================================================================
# 0. Setup
# =============================================================================

# Install any missing packages
required_packages <- c("sandwich", "lmtest", "car", "glmnet", "modelsummary")
missing_packages <- required_packages[!required_packages %in% installed.packages()[, "Package"]]
if (length(missing_packages) > 0) {
  install.packages(missing_packages, repos = "https://cran.r-project.org")
}

library(sandwich) # vcovHC — EHW robust standard errors (Ding Ch. 6)
library(lmtest) # bptest, coeftest
library(car) # vif, linearHypothesis
library(glmnet) # Lasso and Ridge (Ding Ch. 14–15)
library(modelsummary) # clean model comparison tables

# Berkeley colors (consistent with eda.R)
BRK_BLUE <- "#003262"
CAL_GOLD <- "#FDB515"
LIGHT_BLUE <- "#C4D6E7"

dir.create("figures", showWarnings = FALSE)

cat("=============================================================\n")
cat("analysis.R — STAT 230A Final Project\n")
cat("=============================================================\n\n")

# =============================================================================
# 1. Load data and create analysis variables
# =============================================================================

cat("--- Loading cleaned dataset ---\n")

df <- read.csv("data/hpmd_ca_clean.csv",
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)

# Drop the 5 rows with missing outcome (HUD flagged)
df <- df[!is.na(df$pit_tot_hless_pit_hud), ]
cat(sprintf("Rows after dropping missing outcome: %d\n", nrow(df)))

# === KEY CHANGE per professor feedback ===
#    Outcome is log(homeless / population) : the homelessness RATE.
#    This handles the highly heterogeneous CoC population sizes by modeling
#    what fraction of the population is homeless, not the raw count.
#    Mathematically: log(count/pop) = log(count) - log(pop) so this is
#    equivalent to including log(pop) as a covariate with a constrained
#    coefficient of 1. We model the rate directly for clean interpretation.
#
# === LOG TRANSFORM JUSTIFICATION: ===
# See figures/fig1_outcome_distribution.png (produced in eda.R)
#    The raw PIT count is extremely right-skewed:
#    LA peaks at 57,794 while rural CoCs have as few as 53.
#    The log-transformed version is approximately symmetric and bell-shaped,
#    satisfying the normality assumption more closely (Ding Ch. 5).
# The EDA step came first;
# this transform implements the conclusion drawn from that evidence.

df$homeless_rate <- df$pit_tot_hless_pit_hud / df$dem_pop_pop_census
df$log_rate <- log(df$homeless_rate) # PRIMARY OUTCOME
df$log_pop <- log(df$dem_pop_pop_census) # kept as covariate option
df$log_rent <- log(df$hou_mkt_medrent_acs5yr)
df$year_factor <- factor(df$year)

cat(sprintf("Outcome: log(homeless/population)\n"))
cat(sprintf(
  "\trange: [%.4f, %.4f]\n",
  min(df$log_rate, na.rm = TRUE), max(df$log_rate, na.rm = TRUE)
))
cat(sprintf("\tmean:  %.4f\n\n", mean(df$log_rate, na.rm = TRUE)))


# =============================================================================
# 2. Define two analysis samples
# =============================================================================

# SPEC A: non-ACS predictors only — full panel, generalizes to all 38 CoCs
spec_a_vars <- c(
  "log_rate", "hou_mkt_evict_rate",
  "hou_pol_bed_es_hic_hud", "hou_pol_bed_th_hic_hud",
  "hpsa_score_max", "econ_labor_unemp_rate_BLS",
  "env_wea_avgtemp_noaa", "env_wea_precip_annual_noaa",
  "econ_urb_urbanicity", "year_factor", "cocnumber"
)

df_a <- df[complete.cases(df[, spec_a_vars[spec_a_vars != "cocnumber"]]), ]
cat(sprintf(
  "SPEC A (non-ACS predictors): n = %d rows, %d CoCs\n",
  nrow(df_a), length(unique(df_a$cocnumber))
))

# SPEC B: adds ACS variables — n ≈ 76, larger urban CoCs only
spec_b_vars <- c(
  spec_a_vars,
  "log_rent", "hou_mkt_rentvacancy_acs5yr",
  "hou_mkt_burden_sev_rent_acs5yr",
  "econ_labor_pov_acs5yr"
)

df_b <- df[complete.cases(df[, spec_b_vars[spec_b_vars != "cocnumber"]]), ]
cat(sprintf(
  "SPEC B (+ ACS predictors): n = %d rows, %d CoCs\n\n",
  nrow(df_b), length(unique(df_b$cocnumber))
))

cat("NOTE: SPEC A is the primary analysis. SPEC B is a robustness check.\n")
cat("\tSPEC B estimates only on larger urban CoCs (ACS data missing\n")
cat("\tfor smaller CoCs below Census reporting thresholds).\n\n")

# =============================================================================
# 3. Pre-specified model ladder — SPEC A (primary)
#    Per professor feedback: theoretically-motivated models of increasing
#    complexity. We define these BEFORE looking at results.
#
#    All models include year fixed effects (Ding Ch. 8 — FWL theorem shows
#    this absorbs statewide trends common to all CA CoCs in a given year).
# =============================================================================

cat("=============================================================\n")
cat("PRE-SPECIFIED MODEL LADDER : SPEC A (n ≈ 295, all 38 CoCs)\n")
cat("=============================================================\n\n")

# M1: Housing only: eviction rate is the one housing variable with full
# coverage in SPEC A (the ACS housing variables only have n=76)
# Eviction rate is also directly policy-actionable (moratoria, tenant law)
cat("--- M1: Housing only (eviction rate + year FE) ---\n")
m1 <- lm(log_rate ~ hou_mkt_evict_rate + year_factor,
  data = df_a
)
cat(sprintf(
  "\tn = %d, Adj R2 = %.3f, AIC = %.1f\n\n",
  nobs(m1), summary(m1)$adj.r.squared, AIC(m1)
))

# M2: M1 + shelter capacity
# Emergency shelter beds and transitional housing beds are directly
# policy-actionable: communities can expand capacity
cat("--- M2: M1 + Shelter capacity ---\n")
m2 <- lm(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    year_factor,
  data = df_a
)
cat(sprintf(
  "\tn = %d, Adj R2 = %.3f, AIC = %.1f\n\n",
  nobs(m2), summary(m2)$adj.r.squared, AIC(m2)
))

# M3: M2 + economic and demographic controls
# Unemployment and urbanicity are contextual controls
# partially actionable but slow-moving
# we include them to avoid omitted variable bias
cat("--- M3: M2 + Economic/demographic controls ---\n")
m3 <- lm(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    year_factor,
  data = df_a
)
cat(sprintf(
  "\tn = %d, Adj R2 = %.3f, AIC = %.1f\n\n",
  nobs(m3), summary(m3)$adj.r.squared, AIC(m3)
))

# M4: M3 + HPSA mental health shortage score  ← OUR KEY ADDITION
# This is the model where we can assess the independent contribution of
# mental health service availability after controlling for housing, shelter,
# and economic factors. The HPSA coefficient is our primary quantity of
# interest for drawing policy conclusions.
cat("--- M4: M3 + HPSA mental health shortage score (KEY MODEL) ---\n")
m4 <- lm(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    hpsa_score_max +
    year_factor,
  data = df_a
)
cat(sprintf(
  "\tn = %d, Adj R2 = %.3f, AIC = %.1f\n\n",
  nobs(m4), summary(m4)$adj.r.squared, AIC(m4)
))

# M5: M4 + climate controls
# Temperature and precipitation are NOT policy-actionable — we include them
# as controls to isolate the effect of the actionable predictors.
cat("--- M5: M4 + Climate controls (full SPEC A model) ---\n")
m5 <- lm(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    hpsa_score_max +
    env_wea_avgtemp_noaa + env_wea_precip_annual_noaa +
    year_factor,
  data = df_a
)
cat(sprintf(
  "\tn = %d, Adj R2 = %.3f, AIC = %.1f\n\n",
  nobs(m5), summary(m5)$adj.r.squared, AIC(m5)
))

# print full summary of M4 and M5
cat("--- Full summary of M4 (HPSA model) ---\n")
print(summary(m4))

cat("\n--- Full summary of M5 (full SPEC A model) ---\n")
print(summary(m5))

# =============================================================================
# 4. Robustness check — SPEC B (ACS variables, n ≈ 76)
# =============================================================================

cat("\n=============================================================\n")
cat("ROBUSTNESS CHECK : SPEC B (n ≈ 76, larger urban CoCs only)\n")
cat("=============================================================\n\n")

cat("NOTE: These models add ACS-derived housing predictors (median rent,\n")
cat("\tvacancy rate, severe rent burden, poverty rate). However, these\n")
cat("\tare missing for 228 rows (smaller CoCs below ACS thresholds).\n")
cat("\tTreat these results as suggestive, not definitive.\n\n")

m5b <- lm(
  log_rate ~ log_rent +
    hou_mkt_rentvacancy_acs5yr + hou_mkt_burden_sev_rent_acs5yr +
    hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_pov_acs5yr +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    hpsa_score_max +
    env_wea_avgtemp_noaa + env_wea_precip_annual_noaa +
    year_factor,
  data = df_b
)

cat(sprintf(
  "SPEC B full model: n = %d, Adj R2 = %.3f, AIC = %.1f\n\n",
  nobs(m5b), summary(m5b)$adj.r.squared, AIC(m5b)
))
print(summary(m5b))

# =============================================================================
# 5. Year fixed effects F-test
#    Confirms whether year dummies jointly explain significant variation.
# =============================================================================

cat("\n--- F-test: year fixed effects (Ding Ch. 8) ---\n")
m5_no_year <- lm(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    hpsa_score_max +
    env_wea_avgtemp_noaa + env_wea_precip_annual_noaa,
  data = df_a
)
print(anova(m5_no_year, m5))
cat("If p < 0.05, year fixed effects are jointly significant —> keep them.\n\n")

# =============================================================================
# 6. Heteroskedasticity check + robust standard errors (Ding Ch. 6)
# =============================================================================

cat("--- Breusch-Pagan test for heteroskedasticity (M5) ---\n")
bp_test <- bptest(m5)
print(bp_test)

cat("\n--- EHW robust standard errors (HC1) applied to M5 ---\n")
m5_robust <- coeftest(m5, vcov = vcovHC(m5, type = "HC1"))
print(m5_robust)

# Decide whether to use robust or classical SEs for final inference
use_robust <- bp_test$p.value < 0.05
cat(sprintf(
  "\nBreusch-Pagan p = %.4f — using %s standard errors for inference.\n\n",
  bp_test$p.value,
  ifelse(use_robust, "ROBUST (HC1)", "classical")
))

# Set the variance-covariance function to use throughout
vcov_fn <- if (use_robust) function(m) vcovHC(m, type = "HC1") else vcov

# =============================================================================
# 7. VIF check — Ding 13.2
#    NOTE: We do NOT use VIFs to drop predictors from the primary models.
#    Per professor feedback, VIFs don't tell you which variables matter for
#    predicting the outcome. We use VIFs diagnostically only — to flag
#    whether standard errors may be inflated, and to motivate the Lasso
#    robustness check in the additional work section.
# =============================================================================

cat("--- VIF check for M5 (Ding 13.2) ---\n")
cat("NOTE: VIFs used for diagnostics only, not for model selection.\n")
vif_m5 <- vif(m5)
print(round(vif_m5, 2))
high_vif <- names(vif_m5)[vif_m5 > 10]
if (length(high_vif) > 0) {
  cat(sprintf("\nVIF > 10 flagged for: %s\n", paste(high_vif, collapse = ", ")))
  cat("These coefficients should be interpreted cautiously.\n")
} else {
  cat("No VIFs above 10 -> multicollinearity is not severe in SPEC A.\n")
}
cat("\n")

# =============================================================================
# 8. Select the final model
#    M4 is our primary model for reporting — it includes the HPSA variable
#    (our key contribution) with economic controls and year FE, without
#    climate controls that are not policy-actionable.
#    M5 is reported alongside M4 to show robustness to including climate.
# =============================================================================

m_final <- m4 # primary model for report
cat("=============================================================\n")
cat("FINAL MODEL: M4\n")
cat("\tlog(homeless/population) ~ eviction_rate + shelter_beds_es +\n")
cat("\t\tshelter_beds_th + unemployment_rate + urbanicity +\n")
cat("\t\thpsa_score_max + year_factor\n")
cat(sprintf("\tn = %d, Adj R2 = %.3f\n", nobs(m_final), summary(m_final)$adj.r.squared))
cat("=============================================================\n\n")

# =============================================================================
# 9. Inference on final model (Ding Ch. 5–6)
# =============================================================================

cat("--- Final model coefficients with 95% CIs ---\n")
final_cis <- coefci(m_final, vcov = vcov_fn(m_final), level = 0.95)
final_coef <- coeftest(m_final, vcov = vcov_fn(m_final))
print(cbind(round(final_coef[, 1:4], 4), round(final_cis, 4)))

cat("\n--- Joint F-test: are policy-actionable predictors jointly significant? ---\n")
cat("Testing: hpsa_score_max = hou_pol_bed_es_hic_hud = hou_pol_bed_th_hic_hud = 0\n")
print(linearHypothesis(m_final,
  c(
    "hpsa_score_max = 0",
    "hou_pol_bed_es_hic_hud = 0",
    "hou_pol_bed_th_hic_hud = 0"
  ),
  vcov. = vcov_fn(m_final)
))

# =============================================================================
# 10. HPSA SCORE POLICY INTERPRETATION
#     Per professor feedback: what does a 1-unit change in HPSA score mean
#     concretely? How would policymakers think about intervening?
#
#     The HPSA score (0–25) is a composite federal designation computed from:
#       - Population-to-psychiatrist ratio (primary driver)
#       - % population below poverty line
#       - Travel time to nearest mental health provider
#       - Infant mortality rate (as proxy for health need)
#
#     In our California sample, all CoCs score between 12 and 24 —
#     meaning all are formally designated high-shortage areas.
#
#     What does a 1-point increase mean practically?
#     The HRSA data shows that designated CA areas have formal ratios ranging
#     from ~37,000:1 to ~144,000:1 (population per psychiatrist), far above
#     the federal adequacy threshold of 30,000:1. A 1-point increase in HPSA
#     score corresponds roughly to a worsening in one or more of these
#     components (most likely a higher population-to-provider ratio).
#     HRSA data shows the median shortage in CA designated areas is ~1.7 FTE
#     psychiatrists (meaning adding ~2 FTEs would move a county toward
#     de-designation, typically a 2–4 point score reduction).
#
#     In the REPORT, we note:
#     "A 1-point increase in HPSA score is associated with a [beta×100]%
#     increase in the homelessness rate, holding other factors constant.
#     The practical policy implication is that moving from a high-shortage
#     to a lower-shortage designation, which typically requires adding
#     1–3 FTE psychiatrists per county, corresponds to a [2-4 × beta × 100]%
#     reduction in predicted homelessness rate. Given California's current
#     shortage of ~2,800 mental health providers statewide, targeted
#     investments in under-served CoCs could have meaningful effects."
# =============================================================================

cat("\n--- HPSA coefficient interpretation ---\n")
hpsa_coef <- coef(m_final)["hpsa_score_max"]
hpsa_ci <- final_cis["hpsa_score_max", ]
cat(sprintf("\tHPSA coefficient: %.4f\n", hpsa_coef))
cat(sprintf("\t95%% CI: [%.4f, %.4f]\n", hpsa_ci[1], hpsa_ci[2]))
cat(sprintf("\tInterpretation: A 1-point increase in HPSA score is\n"))
cat(sprintf(
  "\tassociated with a %.2f%% change in the homelessness rate\n",
  hpsa_coef * 100
))
cat(sprintf(
  "\t(95%% CI: %.2f%% to %.2f%%)\n",
  hpsa_ci[1] * 100, hpsa_ci[2] * 100
))
cat(sprintf("\tA 3-point improvement (typical de-designation effect) implies\n"))
cat(sprintf(
  "\tapproximately %.2f%% change in predicted homelessness rate.\n\n",
  hpsa_coef * 3 * 100
))

# =============================================================================
# 11. Model comparison table (Ding 13.4 — AIC, BIC, adj R^2)
# =============================================================================

cat("--- Model comparison table ---\n")

modelsummary(
  list(
    "M1: Housing" = m1,
    "M2: +Shelter" = m2,
    "M3: +Economic" = m3,
    "M4: +HPSA (final)" = m4,
    "M5: +Climate" = m5,
    "M5b: SPEC B" = m5b
  ),
  vcov = vcov_fn,
  stars = TRUE,
  gof_map = c("nobs", "adj.r.squared", "AIC", "BIC"),
  coef_omit = "year_factor",
  output = "default",
  title = "Model Comparison: Prespecified Model Ladder"
)

# =============================================================================
# 12. Coefficient plot for final model (M4)
# =============================================================================

cat("--- Coefficient plot for M4 (final model) ---\n")

# Extract coefficients and CIs, exclude year FE dummies and intercept
coef_df <- data.frame(
  term = names(coef(m_final)),
  estimate = coef(m_final),
  lower = final_cis[, 1],
  upper = final_cis[, 2]
)
coef_df <- coef_df[!grepl("year_factor|Intercept", coef_df$term), ]

# Label whether each predictor is policy-actionable
coef_df$actionable <- ifelse(
  coef_df$term %in% c(
    "hpsa_score_max", "hou_pol_bed_es_hic_hud",
    "hou_pol_bed_th_hic_hud", "hou_mkt_evict_rate"
  ),
  "Policy-actionable", "Control variable"
)

# Human-readable labels
coef_df$label <- c(
  hou_mkt_evict_rate = "Eviction rate (%)",
  hou_pol_bed_es_hic_hud = "Emergency shelter beds",
  hou_pol_bed_th_hic_hud = "Transitional housing beds",
  econ_labor_unemp_rate_BLS = "Unemployment rate (%)",
  econ_urb_urbanicity = "Urbanicity (1=city, 4=rural)",
  hpsa_score_max = "HPSA shortage score (0-25)"
)[coef_df$term]

coef_df <- coef_df[order(coef_df$estimate), ]
coef_df$label <- factor(coef_df$label, levels = coef_df$label)

png("figures/fig_coef_plot.png", width = 4000, height = 2000, res = 450)
par(mar = c(4, 14, 3, 2), family = "sans")
plot(coef_df$estimate, seq_len(nrow(coef_df)),
  xlim = range(c(coef_df$lower, coef_df$upper)) * 1.1,
  xlab = "Coefficient (outcome: log homelessness rate)",
  ylab = "",
  main = "M4 Coefficients with 95% Confidence Intervals\n(year fixed effects omitted)",
  pch = 19,
  col = ifelse(coef_df$actionable == "Policy-actionable",
    BRK_BLUE, "gray50"
  ),
  yaxt = "n",
  cex = 1.2,
  cex.main = 0.9
)
abline(v = 0, lty = 2, col = "gray70")
segments(coef_df$lower, seq_len(nrow(coef_df)),
  coef_df$upper, seq_len(nrow(coef_df)),
  col = ifelse(coef_df$actionable == "Policy-actionable",
    BRK_BLUE, "gray50"
  ),
  lwd = 2
)
axis(2,
  at = seq_len(nrow(coef_df)), labels = coef_df$label,
  las = 2, cex.axis = 0.8
)
legend("bottomright",
  legend = c("Policy-actionable", "Control variable"),
  col = c(BRK_BLUE, "gray50"),
  pch = 19, lwd = 2, bty = "n", cex = 0.85
)
dev.off()
cat("Saved figures/fig_coef_plot.png\n\n")

# =============================================================================
# 13. Diagnostic plots (Ding Ch. 11)
# =============================================================================

cat("--- Diagnostic plots for M4 ---\n")

png("figures/fig_diagnostics.png", width = 2800, height = 2100, res = 450)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
plot(m_final,
  which = 1:4,
  col = adjustcolor(BRK_BLUE, alpha.f = 0.5),
  pch = 19,
  cex = 0.7,
  id.n = 0
)
dev.off()
cat("Saved figures/fig_diagnostics.png\n\n")

# Leverage and Cook's distance (Ding Ch. 11)
cat("--- Leverage and Cook's distance ---\n")
lev <- hatvalues(m_final)
cooks <- cooks.distance(m_final)
n_obs <- nobs(m_final)
p_par <- length(coef(m_final))

df_a$high_lev <- lev > 2 * p_par / n_obs
df_a$high_cook <- cooks > 4 / n_obs

flagged <- df_a[
  df_a$high_lev | df_a$high_cook,
  c("cocnumber", "year", "high_lev", "high_cook")
]
flagged <- flagged[!duplicated(flagged$cocnumber), ]
cat("CoCs flagged as high-leverage or high-influence:\n")
print(flagged)

png("figures/fig_leverage.png", width = 2800, height = 1600, res = 450)
par(mar = c(5, 5, 2, 10))

plot(lev, cooks,
  xlab = "Leverage",
  ylab = "Cook's Distance",
  main = "",
  pch = 19,
  col = adjustcolor(BRK_BLUE, alpha.f = 0.4),
  cex = 0.8,
  cex.axis = 0.85,
  cex.lab = 0.95
)

abline(v = 2 * p_par / n_obs, lty = 2, col = CAL_GOLD, lwd = 1.8)
abline(h = 4 / n_obs, lty = 3, col = "#003262", lwd = 1.8)

if (nrow(flagged) > 0) {
  flagged_idx <- which(df_a$cocnumber %in% flagged$cocnumber)
  points(lev[flagged_idx], cooks[flagged_idx],
    pch = 19, col = CAL_GOLD, cex = 1.1
  )

  # Only label the two most extreme points to avoid overlap:
  # highest Cook's distance and highest leverage
  top_cook <- flagged_idx[which.max(cooks[flagged_idx])]
  top_lev <- flagged_idx[which.max(lev[flagged_idx])]
  label_idx <- unique(c(top_cook, top_lev))

  text(lev[label_idx], cooks[label_idx],
    labels = paste0(
      df_a$cocnumber[label_idx],
      " (", df_a$year[label_idx], ")"
    ),
    pos = 3, cex = 0.65, col = "#003262"
  )
}

legend(
  x = par("usr")[2] + 0.004,
  y = par("usr")[4],
  legend = c(
    "Leverage threshold",
    "Cook's threshold",
    "Flagged observation"
  ),
  lty = c(2, 3, NA),
  pch = c(NA, NA, 19),
  col = c(CAL_GOLD, "#003262", CAL_GOLD),
  lwd = c(1.8, 1.8, NA),
  bty = "n",
  cex = 0.75,
  xpd = TRUE
)

dev.off()
cat("Saved figures/fig_leverage.png\n\n")

# Sensitivity check: refit M4 excluding the 5 flagged CoC-year observations
cat("--- Sensitivity check: M4 without flagged observations ---\n")
flagged_ids <- paste(flagged$cocnumber, flagged$year)
df_a_clean <- df_a[!paste(df_a$cocnumber, df_a$year) %in% flagged_ids, ]

m4_clean <- lm(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    hpsa_score_max +
    year_factor,
  data = df_a_clean
)

cat(sprintf(
  "Full sample (n = %d): eviction rate = %.4f, HPSA = %.4f\n",
  nobs(m_final),
  coef(m_final)["hou_mkt_evict_rate"],
  coef(m_final)["hpsa_score_max"]
))
cat(sprintf(
  "Excl. flagged (n = %d): eviction rate = %.4f, HPSA = %.4f\n",
  nobs(m4_clean),
  coef(m4_clean)["hou_mkt_evict_rate"],
  coef(m4_clean)["hpsa_score_max"]
))
cat("If coefficients are similar, flagged observations are not driving results.\n\n")

# =============================================================================
# 14. Lasso — additional work / robustness (Ding Ch. 15)
# =============================================================================

cat("--- Lasso (additional work — Ding Ch. 15) ---\n")

X_a <- model.matrix(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    hpsa_score_max + env_wea_avgtemp_noaa +
    env_wea_precip_annual_noaa + year_factor,
  data = df_a
)[, -1]
y_a <- df_a$log_rate

set.seed(230)
cv_lasso <- cv.glmnet(X_a, y_a, alpha = 1, nfolds = 10)

cat(sprintf(
  "lambda.min = %.4f | lambda.1se = %.4f\n",
  cv_lasso$lambda.min, cv_lasso$lambda.1se
))
cat("\nCoefficients at lambda.1se (sparser model):\n")
print(coef(cv_lasso, s = "lambda.1se"))

lasso_colors <- c(
  BRK_BLUE, # eviction rate
  "#4A9B8E", # ES beds
  "#8B5A9E", # TH beds
  "#C05C2A", # unemployment
  "#2A7AB5", # urbanicity
  CAL_GOLD, # HPSA score
  "#7A9E3B", # avg temp
  "#A63C6E", # precipitation
  rep("gray80", 7) # year FE dummies
)

lasso_labels <- c(
  "Eviction rate", "ES beds", "TH beds",
  "Unemployment", "Urbanicity", "HPSA score",
  "Avg temp", "Precipitation",
  paste0("Year ", 2011:2017)
)

png("figures/fig_lasso_path.png", width = 6000, height = 2000, res = 450)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 9), oma = c(0, 0, 0, 0))

plot(cv_lasso,
  cex.axis = 0.85,
  cex.lab  = 0.95
)
title("Lasso: CV error vs. log(\u03bb)", cex.main = 0.95, line = 2.5)

plot(cv_lasso$glmnet.fit,
  xvar = "lambda",
  main = "",
  col = lasso_colors,
  lwd = c(2, 1, 1, 1, 1, 2.5, 1, 1, rep(0.8, 7)),
  cex.axis = 0.85,
  cex.lab = 0.95
)
title("Lasso: Coefficient paths", cex.main = 0.95, line = 2.5)
abline(v = log(cv_lasso$lambda.1se), lty = 2, col = "gray30", lwd = 1.5)
text(
  x = log(cv_lasso$lambda.1se),
  y = par("usr")[4] * 0.95,
  labels = expression(lambda["1SE"]),
  pos = 4, cex = 0.75, col = "gray30"
)

legend(
  x = par("usr")[2] + 0.2,
  y = par("usr")[4],
  legend = lasso_labels[1:8],
  col = lasso_colors[1:8],
  lwd = c(2, 1, 1, 1, 1, 2.5, 1, 1),
  lty = 1,
  cex = 0.65,
  bty = "n",
  xpd = TRUE
)

dev.off()
cat("Saved figures/fig_lasso_path.png\n\n")

# =============================================================================
# 15. WLS sensitivity check (Ding 19.3.2)
#     CoCs range from 53 to 57,794 homeless — OLS weights all CoC-year
#     observations equally. WLS with population weights gives more weight
#     to larger CoCs where we have more precise estimates.
# =============================================================================

cat("--- WLS sensitivity check (Ding 19.3.2) ---\n")

m_wls <- lm(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    hpsa_score_max +
    year_factor,
  data = df_a,
  weights = dem_pop_pop_census
)

cat("OLS vs. WLS coefficient comparison for key predictors:\n")
ols_coefs <- coef(m4)[c(
  "hpsa_score_max", "hou_pol_bed_es_hic_hud",
  "hou_mkt_evict_rate"
)]
wls_coefs <- coef(m_wls)[c(
  "hpsa_score_max", "hou_pol_bed_es_hic_hud",
  "hou_mkt_evict_rate"
)]
comp <- data.frame(
  predictor = names(ols_coefs),
  OLS = round(ols_coefs, 5),
  WLS = round(wls_coefs, 5),
  diff = round(wls_coefs - ols_coefs, 5)
)
print(comp, row.names = FALSE)
cat("If OLS and WLS coefficients are similar, results are robust to\n")
cat("population-size weighting.\n\n")

# =============================================================================
# 16. Save m_final
# =============================================================================

saveRDS(m_final, "data/m_final.rds")
cat("m_final saved to data/m_final.rds\n")
cat("load with m_final <- readRDS('data/m_final.rds')\n\n")

cat("=============================================================\n")
cat("analysis.R complete.\n")
cat("Figures saved: fig_coef_plot.png, fig_diagnostics.png,\n")
cat("\tfig_leverage.png, fig_lasso_path.png,\n")
cat("\tfig_model_comparison.png\n")
cat("=============================================================\n")