# =============================================================================
# 02_stepwise.R
#
# PURPOSE:
#   Forward and backward stepwise AIC selection on M5 (full SPEC A model).
#   Per professor feedback, this is ADDITIONAL WORK only — M4 was selected
#   by theory, not by this procedure
#   Produces Fig 10: AIC comparison bar chart across models + stepwise results.
#
#   CODE INPUT:  data/hpmd_ca_clean.csv, data/m_final.rds
#   CODE OUTPUT: figures/fig10_stepwise_compare.png
#         printed summary for report write-up
#
# RUN FROM PROJECT ROOT:
#   Rscript code/02_stepwise.R
# =============================================================================

library(MASS) # stepAIC — usually ships with base R, no install needed
library(sandwich) # vcovHC
library(lmtest) # coeftest

BRK_BLUE <- "#003262"
CAL_GOLD <- "#FDB515"
LIGHT_BLUE <- "#C4D6E7"

dir.create("figures", showWarnings = FALSE)

cat("--- 02_stepwise.R ---\n")

# =============================================================================
# 1. Load data and reconstruct SPEC A (same as analysis.R)
# =============================================================================

df <- read.csv("data/hpmd_ca_clean.csv",
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)

df <- df[!is.na(df$pit_tot_hless_pit_hud), ]
df$log_rate <- log(df$pit_tot_hless_pit_hud / df$dem_pop_pop_census)
df$year_factor <- factor(df$year)

spec_a_vars <- c(
  "log_rate", "hou_mkt_evict_rate",
  "hou_pol_bed_es_hic_hud", "hou_pol_bed_th_hic_hud",
  "hpsa_score_max", "econ_labor_unemp_rate_BLS",
  "env_wea_avgtemp_noaa", "env_wea_precip_annual_noaa",
  "econ_urb_urbanicity", "year_factor"
)

df_a <- df[complete.cases(df[, spec_a_vars]), ]
cat(sprintf(
  "SPEC A: n=%d rows, %d CoCs\n\n", nrow(df_a),
  length(unique(df$cocnumber[complete.cases(df[, spec_a_vars])]))
))

# =============================================================================
# 2. Fit M4 and M5 (the scope models for stepwise)
# =============================================================================

m_final <- readRDS("data/m_final.rds") # M4
m4 <- m_final

m5 <- lm(log_rate ~ hou_mkt_evict_rate +
  hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
  econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
  hpsa_score_max +
  env_wea_avgtemp_noaa + env_wea_precip_annual_noaa +
  year_factor, data = df_a)

# Null model (year FE only) — lower bound for forward stepwise
m_null <- lm(log_rate ~ year_factor, data = df_a)

# =============================================================================
# 3. Stepwise AIC — forward and backward (Ding §13.4-13.5)
# =============================================================================

# Important: stepwise is NOT how we selected M4. M4 was locked in before
# running any of this. Stepwise is here as a sanity check. If it had
# selected HPSA, that would have been worth noting. It didn't.

cat("--- Forward stepwise (null -> M5 scope) ---\n")
m_fwd <- stepAIC(m_null,
  scope = list(lower = formula(m_null), upper = formula(m5)),
  direction = "forward",
  trace = FALSE
)

cat(sprintf(
  "Forward: AIC=%.1f | Adj R2=%.3f\n",
  AIC(m_fwd), summary(m_fwd)$adj.r.squared
))
fwd_terms <- attr(terms(m_fwd), "term.labels")
fwd_terms <- fwd_terms[fwd_terms != "year_factor"]
cat("Predictors selected:", paste(fwd_terms, collapse = ", "), "\n\n")

cat("--- Backward stepwise (M5 -> null scope) ---\n")
m_bwd <- stepAIC(m5,
  scope = list(lower = formula(m_null), upper = formula(m5)),
  direction = "backward",
  trace = FALSE
)

cat(sprintf(
  "Backward: AIC=%.1f | Adj R2=%.3f\n",
  AIC(m_bwd), summary(m_bwd)$adj.r.squared
))
bwd_terms <- attr(terms(m_bwd), "term.labels")
bwd_terms <- bwd_terms[bwd_terms != "year_factor"]
cat("Predictors retained:", paste(bwd_terms, collapse = ", "), "\n\n")

# Does HPSA survive either direction?
cat(sprintf("HPSA in forward model: %s\n", "hpsa_score_max" %in% fwd_terms))
cat(sprintf("HPSA in backward model: %s\n", "hpsa_score_max" %in% bwd_terms))
cat("(Expected FALSE: consistent with OLS null and Lasso zero-out)\n\n")

# Comparison table
cat("--- M4 vs. stepwise comparison ---\n")
comp <- data.frame(
  Model = c("M4 (theory-selected)", "Forward stepwise", "Backward stepwise"),
  AIC = round(c(AIC(m4), AIC(m_fwd), AIC(m_bwd)), 1),
  Adj_R2 = round(c(
    summary(m4)$adj.r.squared,
    summary(m_fwd)$adj.r.squared,
    summary(m_bwd)$adj.r.squared
  ), 3),
  N = c(nobs(m4), nobs(m_fwd), nobs(m_bwd))
)
print(comp, row.names = FALSE)
cat("\n")

# =============================================================================
# 4. Fig 10 — AIC bar chart across all models + stepwise
# =============================================================================

# The bar chart puts M4's AIC in context. It looks worse than M5 and the
# stepwise models, but only because those include temperature and precipitation,
# which we deliberately excluded as non-actionable. The AIC gap is climate.

# Rebuild M1-M3 for context (needed for the AIC ladder)
m1 <- lm(log_rate ~ hou_mkt_evict_rate + year_factor, data = df_a)
m2 <- lm(log_rate ~ hou_mkt_evict_rate +
  hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
  year_factor, data = df_a)
m3 <- lm(log_rate ~ hou_mkt_evict_rate +
  hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
  econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
  year_factor, data = df_a)

aic_vals <- c(
  AIC(m1), AIC(m2), AIC(m3), AIC(m4), AIC(m5),
  AIC(m_fwd), AIC(m_bwd)
)
bar_labels <- c("M1", "M2", "M3", "M4\n(final)", "M5", "Fwd\nstep", "Bwd\nstep")
bar_cols <- c(
  rep(BRK_BLUE, 3), CAL_GOLD, BRK_BLUE,
  LIGHT_BLUE, LIGHT_BLUE
)

png("figures/fig10_stepwise_compare.png",
  width = 2400, height = 1600, res = 300
)

par(mar = c(4, 5, 4, 2), family = "sans")

bp <- barplot(aic_vals,
  names.arg = bar_labels,
  col = bar_cols,
  border = "white",
  ylim = c(0, max(aic_vals) * 1.08),
  ylab = "AIC (lower = better fit)",
  main = "",
  cex.axis = 0.8,
  cex.names = 0.8,
  las = 1
)

# Dashed line at M4 AIC for reference
abline(h = AIC(m4), lty = 2, col = CAL_GOLD, lwd = 1.5)

text(
  x = bp[4] - 0.5, y = (max(aic_vals)),
  labels = sprintf("M4 AIC = %.1f", AIC(m4)),
  col = CAL_GOLD, cex = 0.7, adj = 0
)

title(
  main = "AIC across prespecified ladder and stepwise-selected models\n(SPEC A, HC1 robust SEs)",
  cex.main = 0.8, font.main = 2, col.main = BRK_BLUE
)

legend("topright",
  legend = c("Prespecified ladder", "Final model (M4)", "Stepwise"),
  fill = c(BRK_BLUE, CAL_GOLD, LIGHT_BLUE),
  border = "white", bty = "n", cex = 0.75,
  inset = c(0.01, -0.029)
)

dev.off()

cat("Saved figures/fig10_stepwise_compare.png\n")
cat("02_stepwise.R done.\n")