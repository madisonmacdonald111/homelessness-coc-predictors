# =============================================================================
# eda.R — Exploratory Data Analysis
# STAT 230A Final Project, Spring 2026
#
# Produces 6 figures saved to figures/:
#   fig1_outcome_distribution.png   — raw vs. log PIT count (justifies log transform)
#   fig2_outcome_over_time.png      — mean log homeless count by year (justifies year FE)
#   fig3_outcome_by_coc.png         — average log homeless count by CoC
#   fig4_corr_matrix.png            — predictor correlation heatmap
#   fig5_bivariate_scatters.png     — log homeless vs. 4 key predictors
#   fig6_hpsa_distribution.png      — HPSA score by CoC
#
# INPUT: data/hpmd_ca_clean.csv  (304 rows — from clean.R)
# OUTPUT: figures/fig1_ through fig6_
# RUN FROM PROJECT ROOT:
#   Rscript code/eda.R
# =============================================================================

required_packages <- c("tidyverse", "ggcorrplot", "patchwork")
missing_packages <- required_packages[!required_packages %in% installed.packages()[, "Package"]]
if (length(missing_packages) > 0) {
  install.packages(missing_packages, repos = "https://cran.r-project.org")
}

library(tidyverse)
library(ggcorrplot)
library(patchwork)

# Berkeley color palette
BRK_BLUE <- "#003262"
CAL_GOLD <- "#FDB515"
LIGHT_BLUE <- "#C4D6E7"

# Make sure figures/ directory exists
dir.create("figures", showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------

df <- read.csv("data/hpmd_ca_clean.csv", stringsAsFactors = FALSE)

# Log-transform outcome and population (mirrors what analysis.R will do)
df <- df %>%
  filter(!is.na(pit_tot_hless_pit_hud)) %>% # drop 5 rows with missing outcome
  mutate(
    log_homeless = log(pit_tot_hless_pit_hud),
    log_pop = log(dem_pop_pop_census),
    urbanicity_label = factor(
      urbanicity_label,
      levels = c("Major City", "Suburban", "Small Metro", "Rural")
    )
  )

cat("Rows after dropping missing outcome:", nrow(df), "\n")
cat("Unique CoCs:", n_distinct(df$cocnumber), "\n")
cat("Years:", paste(sort(unique(df$year)), collapse = ", "), "\n\n")

# =============================================================================
# FIG 1 — Raw vs. log-transformed PIT count
# Justifies the log transformation: raw is extremely right-skewed (LA = 57,794)
# =============================================================================

p_raw <- ggplot(df, aes(x = pit_tot_hless_pit_hud)) +
  geom_histogram(bins = 30, fill = BRK_BLUE, color = "white", linewidth = 0.2) +
  scale_x_continuous(labels = scales::comma) +
  labs(
    title = "Raw PIT count",
    x = "Total homeless (persons)",
    y = "Frequency"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )

p_log <- ggplot(df, aes(x = log_homeless)) +
  geom_histogram(bins = 30, fill = CAL_GOLD, color = "white", linewidth = 0.2) +
  labs(
    title = "Log-transformed PIT count",
    x = "log(Total homeless)",
    y = "Frequency"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )

fig1 <- p_raw + p_log +
  plot_annotation(
    title = "Distribution of homelessness outcome before and after log transformation",
    caption = "n = 299 CoC-year observations (5 dropped due to missing PIT count)",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.caption = element_text(color = "gray50", size = 9)
    )
  )

ggsave("figures/fig1_outcome_distribution.png", fig1,
  width = 9, height = 4, dpi = 300
)
cat("Saved fig1_outcome_distribution.png\n")

# =============================================================================
# FIG 2 — Mean log homeless count per year
# If there is a visible trend, this justifies including year fixed effects
# =============================================================================

year_summary <- df %>%
  group_by(year) %>%
  summarise(
    mean_log = mean(log_homeless, na.rm = TRUE),
    se = sd(log_homeless, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

fig2 <- ggplot(year_summary, aes(x = year, y = mean_log)) +
  geom_ribbon(aes(ymin = mean_log - se, ymax = mean_log + se),
    fill = LIGHT_BLUE, alpha = 0.6
  ) +
  geom_line(color = BRK_BLUE, linewidth = 1) +
  geom_point(color = BRK_BLUE, size = 2.5) +
  scale_x_continuous(breaks = 2010:2017) +
  labs(
    title = "Mean log homeless count per year across all 38 California CoCs",
    x = "Year",
    y = "Mean log(Total homeless)",
    caption = "Shaded band = +/- 1 SE. A trend across years supports including year fixed effects."
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.caption = element_text(color = "gray50", size = 9),
    panel.grid.minor = element_blank()
  )

ggsave("figures/fig2_outcome_over_time.png", fig2,
  width = 8, height = 4.5, dpi = 300
)
cat("Saved fig2_outcome_over_time.png\n")

# =============================================================================
# FIG 3 — Average log homeless count by CoC (sorted bar chart)
# Shows massive between-CoC variation that motivates the study
# =============================================================================

coc_summary <- df %>%
  group_by(cocnumber) %>%
  summarise(
    mean_log = mean(log_homeless, na.rm = TRUE),
    urb = first(urbanicity_label),
    .groups = "drop"
  ) %>%
  arrange(mean_log) %>%
  mutate(cocnumber = factor(cocnumber, levels = cocnumber))

fig3 <- ggplot(coc_summary, aes(x = cocnumber, y = mean_log, fill = urb)) +
  geom_col() +
  scale_fill_manual(
    values = c(
      "Major City" = BRK_BLUE,
      "Suburban" = CAL_GOLD,
      "Small Metro" = "#5B8DB8",
      "Rural" = "#D4A017"
    ),
    name = "Urbanicity"
  ) +
  coord_flip() +
  labs(
    title = "Average log homeless count by CoC (2010-2017)",
    x = "CoC",
    y = "Mean log(Total homeless)",
    caption = "Sorted ascending. CoCs colored by urbanicity category."
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.caption = element_text(color = "gray50", size = 9),
    axis.text.y = element_text(size = 7),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave("figures/fig3_outcome_by_coc.png", fig3,
  width = 8, height = 9, dpi = 300
)
cat("Saved fig3_outcome_by_coc.png\n")

# =============================================================================
# FIG 4 — Predictor correlation matrix
# Flags multicollinearity — housing variables expected to be highly correlated
# NOTE: uses pairwise complete observations; ACS variables only have 76 rows
# =============================================================================

corr_vars <- df %>%
  mutate(log_rent = log(hou_mkt_medrent_acs5yr)) %>%
  select(
    log_rent,
    rentvacancy = hou_mkt_rentvacancy_acs5yr,
    sev_rent_burden = hou_mkt_burden_sev_rent_acs5yr,
    evict_rate = hou_mkt_evict_rate,
    shelter_beds_es = hou_pol_bed_es_hic_hud,
    shelter_beds_th = hou_pol_bed_th_hic_hud,
    hpsa_score = hpsa_score_max,
    unemp_rate = econ_labor_unemp_rate_BLS,
    poverty_rate = econ_labor_pov_acs5yr,
    log_pop,
    avg_jan_temp = env_wea_avgtemp_noaa,
    precip_annual = env_wea_precip_annual_noaa
  )

n_complete <- sum(complete.cases(corr_vars))
corr_matrix <- cor(corr_vars, use = "pairwise.complete.obs")

fig4 <- ggcorrplot(
  corr_matrix,
  method = "square",
  type = "lower",
  lab = TRUE,
  lab_size = 2.8,
  colors = c(CAL_GOLD, "white", BRK_BLUE),
  outline.color = "white",
  tl.cex = 9,
  tl.col = "gray20"
) +
  labs(
    title = "Pairwise correlations among model predictors",
    caption = paste0(
      "Computed pairwise (n varies; ACS variables have n = ", n_complete, " complete cases).\n",
      "High correlations among housing variables (log_rent, rentvacancy, sev_rent_burden) ",
      "suggest potential multicollinearity — check VIFs in analysis.R."
    )
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.caption = element_text(color = "gray50", size = 8.5)
  )

ggsave("figures/fig4_corr_matrix.png", fig4,
  width = 9, height = 8, dpi = 300
)
cat("Saved fig4_corr_matrix.png\n")

# =============================================================================
# FIG 5 — Bivariate scatter plots: log homeless vs. 4 key predictors
# Focus on policy-actionable variables
# =============================================================================

scatter_theme <- theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 10),
    plot.caption = element_text(color = "gray50", size = 8),
    panel.grid.minor = element_blank()
  )

# Panel A: HPSA score (n = 299, no missing)
pA <- ggplot(df, aes(x = hpsa_score_max, y = log_homeless)) +
  geom_point(color = BRK_BLUE, alpha = 0.4, size = 1.5) +
  geom_smooth(
    method = "loess", color = CAL_GOLD, fill = LIGHT_BLUE,
    linewidth = 1, se = TRUE
  ) +
  labs(
    title = "HPSA mental health shortage score",
    x = "HPSA score (0-25, higher = worse shortage)",
    y = "log(Total homeless)",
    caption = "n = 299"
  ) +
  scatter_theme

# Panel B: Emergency shelter beds (n = 297, 7 missing)
pB <- df %>%
  filter(!is.na(hou_pol_bed_es_hic_hud)) %>%
  ggplot(aes(x = hou_pol_bed_es_hic_hud, y = log_homeless)) +
  geom_point(color = BRK_BLUE, alpha = 0.4, size = 1.5) +
  geom_smooth(
    method = "loess", color = CAL_GOLD, fill = LIGHT_BLUE,
    linewidth = 1, se = TRUE
  ) +
  scale_x_continuous(labels = scales::comma) +
  labs(
    title = "Emergency shelter bed capacity",
    x = "Emergency shelter beds (count)",
    y = "log(Total homeless)",
    caption = "n = 297"
  ) +
  scatter_theme

# Panel C: Eviction rate (n = 299)
pC <- ggplot(df, aes(x = hou_mkt_evict_rate, y = log_homeless)) +
  geom_point(color = BRK_BLUE, alpha = 0.4, size = 1.5) +
  geom_smooth(
    method = "loess", color = CAL_GOLD, fill = LIGHT_BLUE,
    linewidth = 1, se = TRUE
  ) +
  labs(
    title = "Eviction rate",
    x = "Eviction rate (evictions per renter household)",
    y = "log(Total homeless)",
    caption = "n = 299"
  ) +
  scatter_theme

# Panel D: Median rent — ACS variable, only 76 obs, note prominently
pD <- df %>%
  filter(!is.na(hou_mkt_medrent_acs5yr)) %>%
  ggplot(aes(x = hou_mkt_medrent_acs5yr, y = log_homeless)) +
  geom_point(color = BRK_BLUE, alpha = 0.5, size = 1.5) +
  geom_smooth(
    method = "loess", color = CAL_GOLD, fill = LIGHT_BLUE,
    linewidth = 1, se = TRUE
  ) +
  scale_x_continuous(labels = scales::dollar) +
  labs(
    title = "Median gross rent (ACS)",
    x = "Median rent (dollars/month)",
    y = "log(Total homeless)",
    caption = "n = 76 only — ACS variable missing for smaller CoCs (larger urban CoCs only)"
  ) +
  scatter_theme +
  theme(plot.caption = element_text(color = "#B05C00", size = 8))

fig5 <- (pA | pB) / (pC | pD) +
  plot_annotation(
    title = "Log homeless count vs. key policy-actionable predictors",
    caption = "Loess smoother with 95% confidence band.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.caption = element_text(color = "gray50", size = 9)
    )
  )

ggsave("figures/fig5_bivariate_scatters.png", fig5,
  width = 10, height = 8, dpi = 300
)
cat("Saved fig5_bivariate_scatters.png\n")

# =============================================================================
# FIG 6 — HPSA score distribution by CoC
# All CA CoCs score 12-24 out of 25; limited variance worth noting in report
# =============================================================================

hpsa_by_coc <- df %>%
  group_by(cocnumber) %>%
  summarise(hpsa = first(hpsa_score_max), .groups = "drop") %>%
  arrange(hpsa) %>%
  mutate(cocnumber = factor(cocnumber, levels = cocnumber))

fig6 <- ggplot(hpsa_by_coc, aes(x = cocnumber, y = hpsa)) +
  geom_col(fill = BRK_BLUE, width = 0.7) +
  geom_hline(
    yintercept = mean(hpsa_by_coc$hpsa),
    color = CAL_GOLD, linewidth = 0.8, linetype = "dashed"
  ) +
  annotate("text",
    x = nrow(hpsa_by_coc) - 1,
    y = mean(hpsa_by_coc$hpsa) + 0.6,
    label = paste0("Mean = ", round(mean(hpsa_by_coc$hpsa), 1)),
    color = CAL_GOLD, size = 3.2, hjust = 1
  ) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 25), breaks = seq(0, 25, 5)) +
  labs(
    title = "HPSA mental health shortage score by California CoC",
    x = "CoC",
    y = "Max HPSA score (0-25)",
    caption = paste0(
      "All 38 CoCs score between 12 and 24 (all above 10 = formally designated high shortage).\n",
      "Limited variance on this variable is noted as a limitation in the report."
    )
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.caption = element_text(color = "gray50", size = 9),
    axis.text.y = element_text(size = 7),
    panel.grid.minor = element_blank()
  )

ggsave("figures/fig6_hpsa_distribution.png", fig6,
  width = 7, height = 9, dpi = 300
)
cat("Saved fig6_hpsa_distribution.png\n")

# =============================================================================
# Missingness summary — printed to console for reference
# =============================================================================

cat("\n--- Missingness summary for analysis variables ---\n")

analysis_vars <- c(
  "pit_tot_hless_pit_hud", "hpsa_score_max",
  "hou_mkt_medrent_acs5yr", "hou_mkt_rentvacancy_acs5yr",
  "hou_mkt_burden_sev_rent_acs5yr", "hou_mkt_evict_rate",
  "hou_pol_bed_es_hic_hud", "hou_pol_bed_th_hic_hud",
  "econ_labor_unemp_rate_BLS", "econ_labor_pov_acs5yr",
  "econ_labor_medinc_acs5yr", "dem_pop_pop_census",
  "econ_urb_urbanicity", "env_wea_avgtemp_noaa", "env_wea_precip_annual_noaa"
)

df %>%
  select(all_of(analysis_vars)) %>%
  summarise(across(everything(), ~ sum(is.na(.)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "n_missing") %>%
  mutate(n_obs = nrow(df) - n_missing) %>%
  print(n = Inf)

cat(
  "\nNote: ACS variables (medrent, rentvacancy, burden, pov, medinc)",
  "have n = 76 non-missing.\n",
  "Models using these variables are estimated on larger urban CoCs only.\n"
)

cat("\nAll 6 figures saved to figures/\n")
cat("\neda.R complete.\n")
