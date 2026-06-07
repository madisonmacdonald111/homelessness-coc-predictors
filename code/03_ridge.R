# =============================================================================
# 03_ridge.R
#
# PURPOSE:
#   Ridge regression on SPEC A as a robustness check (Ding Ch. 14).
#   VIFs in SPEC A are all < 10 (max 4.63, per analysis.R), so Ridge is
#   not strictly necessary — but it's worth running to see whether HPSA
#   is more stable under shrinkage than under OLS.
#   Produces Fig 11: Ridge vs. Lasso coefficient paths side by side.
#
#  CODE INPUT: data/hpmd_ca_clean.csv, data/m_final.rds
#  CODE OUTPUT: figures/fig11_ridge_vs_lasso.png
#         printed coefficient comparison for report write-up
#
# RUN FROM PROJECT ROOT:
#   Rscript code/03_ridge.R
# =============================================================================

library(glmnet) # Ridge and Lasso

BRK_BLUE <- "#003262"
CAL_GOLD <- "#FDB515"
LIGHT_BLUE <- "#C4D6E7"

dir.create("figures", showWarnings = FALSE)

cat("--- 03_ridge.R ---\n")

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
cat(sprintf("SPEC A: n=%d\n\n", nrow(df_a)))

# =============================================================================
# 2. Build model matrix (same predictor set as M5)
# =============================================================================

x_a <- model.matrix(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    hpsa_score_max + env_wea_avgtemp_noaa +
    env_wea_precip_annual_noaa + year_factor,
  data = df_a
)[, -1] # drop intercept column

y_a <- df_a$log_rate

# =============================================================================
# 3. Ridge (alpha=0) and Lasso (alpha=1) — 10-fold CV, same seed as analysis.R
# =============================================================================

cat("--- Running Ridge (alpha=0), 10-fold CV ---\n")
set.seed(230)
cv_ridge <- cv.glmnet(x_a, y_a, alpha = 0, nfolds = 10)
cat(sprintf(
  "Ridge: lambda.min=%.4f | lambda.1se=%.4f\n\n",
  cv_ridge$lambda.min, cv_ridge$lambda.1se
))

cat("--- Running Lasso (alpha=1), 10-fold CV ---\n")
set.seed(230)
cv_lasso <- cv.glmnet(x_a, y_a, alpha = 1, nfolds = 10)
cat(sprintf(
  "Lasso: lambda.min=%.4f | lambda.1se=%.4f\n\n",
  cv_lasso$lambda.min, cv_lasso$lambda.1se
))

# Ridge never zeroes anything out, it just shrinks. So if HPSA is near-zero
# under Ridge, that's stronger evidence of a weak signal than Lasso alone,
# because Lasso's zero could be a thresholding artifact.

# =============================================================================
# 4. Coefficient comparison: OLS vs. Ridge vs. Lasso
# =============================================================================

m4 <- readRDS("data/m_final.rds")

# Pull the three key predictors for the report comparison
key_vars <- c("hpsa_score_max", "hou_mkt_evict_rate", "hou_pol_bed_es_hic_hud")
key_labels <- c("HPSA score", "Eviction rate", "ES beds")

ols_coefs <- coef(m4)[key_vars]
ridge_coefs <- as.numeric(coef(cv_ridge, s = "lambda.min")[key_vars, ])
lasso_coefs <- as.numeric(coef(cv_lasso, s = "lambda.1se")[key_vars, ])

cat("--- Coefficient comparison: OLS vs Ridge vs Lasso ---\n")
comp <- data.frame(
  Predictor = key_labels,
  OLS_M4 = round(ols_coefs, 5),
  Ridge_lmin = round(ridge_coefs, 5),
  Lasso_l1se = round(lasso_coefs, 5),
  row.names = NULL
)
print(comp)
cat("\n")

cat("Key takeaway for report:\n")
cat(sprintf(
  "\tHPSA — OLS: %.5f | Ridge: %.5f | Lasso: %.5f\n",
  ols_coefs["hpsa_score_max"],
  ridge_coefs[1], lasso_coefs[1]
))
cat(
  " Ridge shrinks HPSA toward zero but does not zero it out",
  "(unlike Lasso).\n"
)
cat(" Consistent with a weak, noisy signal rather than a true zero effect.\n\n")
cat(sprintf(
  "\tEviction — OLS: %.5f | Ridge: %.5f | Lasso: %.5f\n",
  ols_coefs["hou_mkt_evict_rate"],
  ridge_coefs[2], lasso_coefs[2]
))
cat("Eviction rate is stable across all three — most robust predictor.\n\n")

# =============================================================================
# 5. Fig 11 — Ridge vs. Lasso coefficient paths (side by side)
# =============================================================================

# Plotting both paths side by side so you can see HPSA (thick black line)
# hit zero early in the Lasso path but stay near-zero-but-nonzero in Ridge.
# That's the main visual argument for the null result being real.

pred_labels <- c(
  "hou_mkt_evict_rate" = "Eviction rate",
  "hou_pol_bed_es_hic_hud" = "ES beds",
  "hou_pol_bed_th_hic_hud" = "TH beds",
  "econ_labor_unemp_rate_BLS" = "Unemployment",
  "econ_urb_urbanicity" = "Urbanicity",
  "hpsa_score_max" = "HPSA score",
  "env_wea_avgtemp_noaa" = "Avg temp",
  "env_wea_precip_annual_noaa" = "Precipitation"
)

pred_cols <- c(
  BRK_BLUE, CAL_GOLD, "#5B8DB8", "#D4A017",
  "#C00000", "black", "#7B9E3E", "#8B5E8B"
)

pred_lwd <- c(1.5, 1.5, 1.5, 1.5, 1.5, 3.0, 1.5, 1.5)

nearest_lambda <- function(fit, lambda_val) {
  log(fit$lambda[which.min(abs(fit$lambda - lambda_val))])
}

ridge_lmin_x <- nearest_lambda(cv_ridge$glmnet.fit, cv_ridge$lambda.min)
ridge_l1se_x <- nearest_lambda(cv_ridge$glmnet.fit, cv_ridge$lambda.1se)
lasso_lmin_x <- nearest_lambda(cv_lasso$glmnet.fit, cv_lasso$lambda.min)
lasso_l1se_x <- nearest_lambda(cv_lasso$glmnet.fit, cv_lasso$lambda.1se)

lasso_path <- as.matrix(cv_lasso$glmnet.fit$beta)[names(pred_labels), ]
lasso_x <- log(cv_lasso$glmnet.fit$lambda)
hpsa_ols <- coef(m4)["hpsa_score_max"]

png("figures/fig11_ridge_vs_lasso.png",
  width = 3200, height = 1800, res = 300
)

par(
  mfrow = c(1, 2),
  mar = c(5, 4, 6, 1),
  oma = c(2, 0, 1, 11),
  family = "sans"
)

# ---- Left: Ridge paths ----
plot(cv_ridge$glmnet.fit,
  xvar = "lambda",
  label = FALSE,
  col = pred_cols,
  lwd = pred_lwd,
  ylim = c(-0.45, 0.05),
  main = "",
  xlab = "log(lambda) — increasing penalty (right)",
  ylab = "Coefficient"
)

par(xpd = NA)
rect(grconvertX(0, "npc", "user"),
  grconvertY(1, "npc", "user"),
  grconvertX(1, "npc", "user"),
  grconvertY(1, "npc", "user") + diff(grconvertY(c(0, 1), "npc", "user")) * 0.25,
  col = "white", border = NA
)
par(xpd = FALSE)

abline(v = ridge_lmin_x, lty = 2, col = "gray40", lwd = 2)
abline(v = ridge_l1se_x, lty = 3, col = "gray40", lwd = 2)
abline(h = 0, col = "gray70", lwd = 0.8)
abline(h = hpsa_ols, lty = 2, col = "black", lwd = 1)

text(
  x = ridge_lmin_x + 0.2, y = hpsa_ols + 0.01,
  labels = "OLS HPSA",
  col = "black", cex = 0.5, font = 3, adj = c(0, 0)
)

mtext("Ridge (a = 0): all coefficients shrink continuously,\nnone reach exactly zero",
  side = 3, line = 0.8, cex = 0.75, font = 2, col = BRK_BLUE
)

# ---- Right: Lasso paths (manual, reversed x) ----
plot(NULL,
  xlim = rev(range(lasso_x)),
  ylim = c(-0.45, 0.05),
  main = "",
  xlab = "log(lambda) — increasing penalty (right)",
  ylab = "Coefficient"
)

for (i in seq_len(8)) {
  lines(lasso_x, lasso_path[i, ], col = pred_cols[i], lwd = pred_lwd[i])
}

par(xpd = NA)
rect(grconvertX(0, "npc", "user"),
  grconvertY(1, "npc", "user"),
  grconvertX(1, "npc", "user"),
  grconvertY(1, "npc", "user") + diff(grconvertY(c(0, 1), "npc", "user")) * 0.25,
  col = "white", border = NA
)
par(xpd = FALSE)

abline(v = lasso_lmin_x, lty = 2, col = "gray40", lwd = 2)
abline(v = lasso_l1se_x, lty = 3, col = "gray40", lwd = 2)
abline(h = 0, col = "gray70", lwd = 0.8)

mtext("Lasso (a = 1): coefficients shrink to exactly zero —\nHPSA is first dropped at lambda.1se",
  side = 3, line = 0.8, cex = 0.75, font = 2, col = BRK_BLUE
)

mtext("Figure 11: Ridge vs. Lasso coefficient paths (SPEC A, 10-fold CV, seed=230)",
  outer = TRUE, side = 3, cex = 0.95, font = 2, col = BRK_BLUE, line = -1.5
)

mtext("HPSA score (black, thick) is near-zero under Ridge and zeroed out under Lasso.",
  outer = TRUE, side = 1, cex = 0.6, col = "gray40", line = 0.5
)

# Combined legend in right margin — predictors + lambda lines together
par(xpd = NA)
legend(
  x = par("usr")[2] * 1.02,
  y = par("usr")[4],
  legend = c(unname(pred_labels), "", "lambda.min", "lambda.1se"),
  col = c(pred_cols, NA, "gray40", "gray40"),
  lwd = c(pred_lwd, NA, 2, 2),
  lty = c(rep(1, 8), NA, 2, 3),
  bty = "n",
  cex = 0.62,
  xjust = 0,
  yjust = 1,
  title = "Predictor",
  title.col = BRK_BLUE
)

dev.off()

cat("Saved figures/fig11_ridge_vs_lasso.png\n")
cat("03_ridge.R done.\n")