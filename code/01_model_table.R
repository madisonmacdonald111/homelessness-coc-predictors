# =============================================================================
# 01_model_table.R
#
# PURPOSE:
#   Produces Fig 9: a saved PNG of the M1-M5/M5b coefficient comparison table.
#   The modelsummary call in analysis.R prints to console only; this saves it
#   as a figure for the report.
#
#  CODE INPUT:  data/hpmd_ca_clean.csv, data/m_final.rds
#  CODE OUTPUT: figures/fig9_model_comparison.png
#
# RUN FROM PROJECT ROOT:
#   Rscript code/01_model_table.R
# =============================================================================

library(sandwich) # vcovHC
library(lmtest) # coeftest

BRK_BLUE <- "#003262"
CAL_GOLD <- "#FDB515"

dir.create("figures", showWarnings = FALSE)

cat("--- 01_model_table.R ---\n")

# =============================================================================
# 1. Load data and reconstruct SPEC A/B (mirrors analysis.R setup)
# =============================================================================

df <- read.csv("data/hpmd_ca_clean.csv",
  stringsAsFactors = FALSE,
  na.strings = c("", "NA", "NaN")
)

df <- df[!is.na(df$pit_tot_hless_pit_hud), ]

df$log_rate <- log(df$pit_tot_hless_pit_hud / df$dem_pop_pop_census)
df$log_rent <- log(df$hou_mkt_medrent_acs5yr)
df$year_factor <- factor(df$year)

spec_a_vars <- c(
  "log_rate", "hou_mkt_evict_rate",
  "hou_pol_bed_es_hic_hud", "hou_pol_bed_th_hic_hud",
  "hpsa_score_max", "econ_labor_unemp_rate_BLS",
  "env_wea_avgtemp_noaa", "env_wea_precip_annual_noaa",
  "econ_urb_urbanicity", "year_factor"
)

df_a <- df[complete.cases(df[, spec_a_vars]), ]

spec_b_vars <- c(
  spec_a_vars, "log_rent",
  "hou_mkt_rentvacancy_acs5yr",
  "hou_mkt_burden_sev_rent_acs5yr",
  "econ_labor_pov_acs5yr"
)
df_b <- df[complete.cases(df[, spec_b_vars]), ]

cat(sprintf("SPEC A: n=%d | SPEC B: n=%d\n", nrow(df_a), nrow(df_b)))

# =============================================================================
# 2. Rebuild model ladder
# =============================================================================

m_final <- readRDS("data/m_final.rds")

m1 <- lm(log_rate ~ hou_mkt_evict_rate + year_factor, data = df_a)

m2 <- lm(log_rate ~ hou_mkt_evict_rate +
  hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
  year_factor, data = df_a)

m3 <- lm(log_rate ~ hou_mkt_evict_rate +
  hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
  econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
  year_factor, data = df_a)

m4 <- m_final

m5 <- lm(log_rate ~ hou_mkt_evict_rate +
  hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
  econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
  hpsa_score_max +
  env_wea_avgtemp_noaa + env_wea_precip_annual_noaa +
  year_factor, data = df_a)

# M5b is estimated on SPEC B (n=75, urban CoCs only)
m5b <- lm(log_rate ~ log_rent +
  hou_mkt_rentvacancy_acs5yr + hou_mkt_burden_sev_rent_acs5yr +
  hou_mkt_evict_rate +
  hou_pol_bed_es_hic_hud + hou_pol_bed_th_hic_hud +
  econ_labor_pov_acs5yr +
  econ_labor_unemp_rate_BLS + econ_urb_urbanicity +
  hpsa_score_max +
  env_wea_avgtemp_noaa + env_wea_precip_annual_noaa +
  year_factor, data = df_b)

models <- list(m1, m2, m3, m4, m5, m5b)
model_names <- c("M1", "M2", "M3", "M4 (final)", "M5", "M5b")

cat("Models built.\n")

# =============================================================================
# 3. Extract coefficients with significance stars (HC1 robust SEs)
# =============================================================================

# Using HC1 robust SEs consistently across all models so the stars are
# comparable, same approach as the main analysis.R results.
get_coef <- function(model, varname) {
  ct <- tryCatch(
    coeftest(model, vcov = vcovHC(model, type = "HC1")),
    error = function(e) NULL
  )
  if (is.null(ct) || !(varname %in% rownames(ct))) {
    return("\\cdot")
  }
  b <- ct[varname, "Estimate"]
  p <- ct[varname, "Pr(>|t|)"]
  stars <- ""
  if (p < 0.1) stars <- "†"
  if (p < 0.05) stars <- "*"
  if (p < 0.01) stars <- "**"
  if (p < 0.001) stars <- "***"
  sprintf("%.4f%s", b, stars)
}

# Predictors to display (label = variable name)
preds <- c(
  "Eviction rate" = "hou_mkt_evict_rate",
  "ES beds" = "hou_pol_bed_es_hic_hud",
  "TH beds" = "hou_pol_bed_th_hic_hud",
  "HPSA score" = "hpsa_score_max",
  "Unemployment" = "econ_labor_unemp_rate_BLS",
  "Urbanicity" = "econ_urb_urbanicity",
  "Avg temp" = "env_wea_avgtemp_noaa",
  "Precipitation" = "env_wea_precip_annual_noaa",
  "log(Rent) [SPEC B]" = "log_rent",
  "Vacancy [SPEC B]" = "hou_mkt_rentvacancy_acs5yr",
  "Rent burden [SPEC B]" = "hou_mkt_burden_sev_rent_acs5yr",
  "Poverty [SPEC B]" = "econ_labor_pov_acs5yr"
)

# Build the cell matrix
coef_mat <- sapply(models, function(m) {
  sapply(preds, function(v) get_coef(m, v))
})

# Bottom summary rows
adj_r2 <- sapply(models, function(m) sprintf("%.3f", summary(m)$adj.r.squared))
aic_v <- sapply(models, function(m) sprintf("%.1f", AIC(m)))
n_v <- sapply(models, function(m) as.character(nobs(m)))

# =============================================================================
# 4. Draw table using base R graphics (no extra packages)
# =============================================================================

# Everything below is just layout math for drawing the table in base R.
# col_x controls where each column lands on the plot canvas (0 to 1 scale).

row_labels <- c(names(preds), "", "Adj R²", "AIC", "N")
sep_row <- rep("", 6)
all_rows <- rbind(coef_mat, sep_row, adj_r2, aic_v, n_v)

n_rows <- nrow(all_rows)
n_cols <- ncol(all_rows)

# Pull model columns closer to the predictor labels to reduce dead space.
label_x <- 0.05
model_left <- 0.25
model_right <- 0.94
col_x <- c(label_x, seq(model_left, model_right, length.out = n_cols))

png("figures/fig9_model_comparison.png",
  width = 3600, height = 1900, res = 300
)

par(mar = c(3, 1, 3, 1), family = "sans")
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))

# Header bar
rect(0.03, 0.90, 0.97, 0.98, col = BRK_BLUE, border = NA)
text(col_x[1], 0.945, "Predictor",
  col = "white",
  font = 2, cex = 0.76, adj = c(0, 0.5)
)
for (j in seq_len(n_cols)) {
  text(col_x[j + 1], 0.945, model_names[j],
    col = "white",
    font = 2, cex = 0.74, adj = c(0.5, 0.5)
  )
}

# Row heights
row_y <- seq(0.855, 0.17, length.out = n_rows)

stats_rows <- row_labels %in% c("Adj R²", "AIC", "N")
stats_top <- row_y[which(row_labels == "Adj R²")] + 0.022
stats_bottom <- row_y[which(row_labels == "N")] - 0.022

# White body with a subtle shaded footer for fit statistics.
rect(0.03, 0.13, 0.97, 0.89, col = "white", border = "#D7DEE5", lwd = 0.9)
rect(0.03, stats_bottom, 0.97, stats_top, col = "#EEF3F7", border = NA)

# Minimal horizontal rules instead of zebra striping.
for (y in row_y) {
  lines(c(0.03, 0.97), c(y - 0.022, y - 0.022), col = "#E5E9EE", lwd = 0.8)
}

# Thin divider above the summary statistics block.
lines(c(0.03, 0.97), c(stats_top, stats_top), col = "#AAB7C4", lwd = 1.2)

for (i in seq_len(n_rows)) {
  if (row_labels[i] == "HPSA score") {
    rect(0.03, row_y[i] - 0.022, 0.97, row_y[i] + 0.022,
      col = "#FFF6D8", border = NA
    )
    lines(c(0.03, 0.97), c(row_y[i] - 0.022, row_y[i] - 0.022),
      col = "#E5E9EE", lwd = 0.8
    )
  }
  text(col_x[1], row_y[i], row_labels[i],
    cex = 0.66, adj = c(0, 0.5),
    col = ifelse(row_labels[i] == "HPSA score", BRK_BLUE, "gray18"),
    font = ifelse(row_labels[i] == "HPSA score" || stats_rows[i], 2L, 1L)
  )

  for (j in seq_len(n_cols)) {
    val <- all_rows[i, j]
    is_hpsa <- row_labels[i] == "HPSA score"
    is_sep <- row_labels[i] == ""
    cell_col <- ifelse(is_sep, NA,
      ifelse(grepl("\\*", val), BRK_BLUE,
        ifelse(is_hpsa, "gray30", "gray38")
      )
    )
    text(col_x[j + 1], row_y[i], val,
      cex = 0.61, adj = c(0.5, 0.5), col = cell_col,
      font = ifelse(stats_rows[i], 2L, 1L)
    )
  }
}

mtext("Pre-specified Model Ladder — M1 through M5b",
  side = 3, line = 0.8, cex = 0.85, font = 2, col = BRK_BLUE
)
mtext("HC1 robust SEs. *** p<0.001  ** p<0.01  * p<0.05  † p<0.1   |   Year FE omitted   |   M5b (SPEC B): urban CoCs only, n=75",
  side = 1, line = 0.1, cex = 0.62, col = "gray40"
)

dev.off()

cat("Saved figures/fig9_model_comparison.png\n")
cat("01_model_table.R done.\n")