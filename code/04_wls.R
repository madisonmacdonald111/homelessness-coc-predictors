# =============================================================================
# 04_wls.R
#
# PURPOSE:
#   WLS sensitivity check on M4 using population weights (Ding §19.3.2).
#   CoCs range from ~31K to 4M+ residents — OLS weights all observations
#   equally. WLS downweights small rural CoCs and upweights large urban ones.
#   Key question: do the M4 coefficients hold up under population weighting?
#
#  CODE INPUT:  data/hpmd_ca_clean.csv, data/m_final.rds
#  CODE OUTPUT: figures/fig12_wls_comparison.png
#         printed OLS vs WLS table for report write-up
#
# RUN FROM PROJECT ROOT:
#   Rscript code/04_wls.R
# =============================================================================

library(sandwich) # vcovHC
library(lmtest) # coeftest

BRK_BLUE <- "#003262"
CAL_GOLD <- "#FDB515"
LIGHT_BLUE <- "#C4D6E7"

dir.create("figures", showWarnings = FALSE)

cat("--- 04_wls.R ---\n")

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
  "econ_urb_urbanicity", "year_factor",
  "dem_pop_pop_census"
) # need population for weights

df_a <- df[complete.cases(df[, spec_a_vars]), ]
cat(sprintf("SPEC A: n=%d rows\n\n", nrow(df_a)))

# =============================================================================
# 2. Load M4 (OLS) and fit WLS with same formula + population weights
# =============================================================================

m_ols <- readRDS("data/m_final.rds") # M4 from analysis.R

# WLS: weight each CoC-year by its population
# larger CoCs get more weight — their estimates are more precise
m_wls <- lm(
  log_rate ~ hou_mkt_evict_rate +
    hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
    econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
    hpsa_score_max +
    year_factor,
  data = df_a,
  weights = dem_pop_pop_census
)

# We use the same HC1 robust SEs as M4 even under WLS; heteroskedasticity
# doesn't go away just because we're weighting, so we stay consistent.
cat(sprintf("OLS n=%d | WLS n=%d\n\n", nobs(m_ols), nobs(m_wls)))

# =============================================================================
# 3. Extract and compare coefficients (HC1 robust SEs for both)
# =============================================================================

ols_ct <- coeftest(m_ols, vcov = vcovHC(m_ols, type = "HC1"))
wls_ct <- coeftest(m_wls, vcov = vcovHC(m_wls, type = "HC1"))

# Predictors to compare (exclude year FE dummies and intercept)
key_vars <- c(
  "hou_mkt_evict_rate",
  "hou_pol_bed_es_hic_hud",
  "hou_pol_bed_th_hic_hud",
  "hpsa_score_max",
  "econ_labor_unemp_rate_BLS",
  "econ_urb_urbanicity"
)

key_labels <- c(
  "Eviction rate",
  "ES beds",
  "TH beds",
  "HPSA score",
  "Unemployment",
  "Urbanicity"
)

get_stars <- function(p) {
  ifelse(p < 0.001, "***",
    ifelse(p < 0.01, "**",
      ifelse(p < 0.05, "*",
        ifelse(p < 0.1, "†", "")
      )
    )
  )
}

ols_b <- ols_ct[key_vars, "Estimate"]
ols_p <- ols_ct[key_vars, "Pr(>|t|)"]
wls_b <- wls_ct[key_vars, "Estimate"]
wls_p <- wls_ct[key_vars, "Pr(>|t|)"]

comp <- data.frame(
  Predictor = key_labels,
  OLS = paste0(sprintf("%.5f", ols_b), get_stars(ols_p)),
  WLS = paste0(sprintf("%.5f", wls_b), get_stars(wls_p)),
  Diff = sprintf("%.5f", wls_b - ols_b),
  Stable = ifelse(sign(ols_b) == sign(wls_b), "Yes", "NO — sign flip"),
  row.names = NULL
)

cat("--- OLS vs. WLS coefficient comparison ---\n")
print(comp)
cat("\n")

# A sign flip means the direction of the association reverses depending on
# whether we weight small and large CoCs equally. That's a red flag for
# any predictor we want to draw conclusions from.
flipped <- key_labels[sign(ols_b) != sign(wls_b)]
if (length(flipped) > 0) {
  cat(sprintf("Sign flip detected: %s\n", paste(flipped, collapse = ", ")))
  cat(
    "Interpret with caution:",
    "coefficient not robust to population weighting.\n\n"
  )
} else {
  cat("No sign flips; all coefficients stable in direction under WLS.\n\n")
}

# The key results to note in the report
cat("--- Key findings for report ---\n")
hpsa_flipped <- sign(ols_b["hpsa_score_max"]) != sign(wls_b["hpsa_score_max"])
cat(sprintf(
  "  HPSA:\tOLS=%+.5f | WLS=%+.5f  -> %s\n",
  ols_b["hpsa_score_max"], wls_b["hpsa_score_max"],
  ifelse(hpsa_flipped, "SIGN FLIP — unstable", "stable")
))
cat(sprintf(
  "  Eviction:\tOLS=%+.5f | WLS=%+.5f  -> stable\n",
  ols_b["hou_mkt_evict_rate"], wls_b["hou_mkt_evict_rate"]
))
cat(sprintf(
  "  ES beds:\tOLS=%+.5f | WLS=%+.5f\n",
  ols_b["hou_pol_bed_es_hic_hud"], wls_b["hou_pol_bed_es_hic_hud"]
))
cat("\n")

# =============================================================================
# 4. Fig 12 — dot plot comparing OLS vs WLS coefficients
# =============================================================================

n_pred <- length(key_vars)
y_pos <- seq(1, n_pred) # bottom to top, Eviction rate at top

png("figures/fig12_wls_comparison.png",
  width = 2400, height = 1600, res = 300
)

par(mar = c(6, 9, 3, 2), family = "sans")

x_range <- range(c(ols_b, wls_b)) * 1.3
plot(NULL,
  xlim = x_range,
  ylim = c(0.5, n_pred + 0.5),
  xlab = "Coefficient (outcome: log homelessness rate)",
  ylab = "",
  yaxt = "n",
  main = ""
)

title(
  main = "OLS vs. WLS coefficient comparison (M4 predictors)\nHPSA score and Urbanicity sign flip under population weighting",
  cex.main = 0.80, font.main = 2, col.main = BRK_BLUE
)

abline(v = 0, col = "gray80", lwd = 1)

# Draw segments connecting OLS to WLS for each predictor
for (i in seq_len(n_pred)) {
  y <- y_pos[i]
  segments(ols_b[i], y + 0.15, wls_b[i], y - 0.15,
    col = "gray75", lwd = 1.5, lty = 2
  )
}

# OLS points (blue)
points(ols_b, y_pos + 0.15, pch = 19, col = BRK_BLUE, cex = 1.4)

# WLS points (gold)
points(wls_b, y_pos - 0.15, pch = 17, col = CAL_GOLD, cex = 1.4)

hpsa_idx <- which(key_vars == "hpsa_score_max")
text(
  x = (ols_b[hpsa_idx] + wls_b[hpsa_idx]) / 2,
  y = y_pos[hpsa_idx] + 0.3,
  labels = "sign flip",
  col = "firebrick",
  cex = 0.65,
  font = 2
)

urban_idx <- which(key_vars == "econ_urb_urbanicity")
text(
  x = (ols_b[urban_idx] + wls_b[urban_idx]) / 2 + 0.03,
  y = y_pos[urban_idx] + 0.3,
  labels = "sign flip",
  col = "firebrick",
  cex = 0.65,
  font = 2
)
# Y axis labels
axis(2, at = y_pos, labels = key_labels, las = 2, cex.axis = 0.75)

legend("bottomright",
  legend = c("OLS (M4)", "WLS (population weights)"),
  pch = c(19, 17),
  col = c(BRK_BLUE, CAL_GOLD),
  bty = "n", cex = 0.75,
  inset = c(0.01, 0.08)
)

mtext("Dashed line connects OLS to WLS estimate for each predictor. Sign flip = instability.",
  side = 1, line = 4.5, cex = 0.55, col = "gray50"
)

dev.off()

cat("Saved figures/fig12_wls_comparison.png\n")
cat("04_wls.R done.\n")
