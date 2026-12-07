# Curlew wintering index for Alderney from the monthly WeBS counts. Builds a
# phenology-corrected collated index, fits the trend from 2021 and writes the
# favourable status row that seabird_pva.R adds to Figure 5.
# Run from seabirds/.

library(dplyr)
library(tidyr)
library(ggplot2)
library(mgcv)

# Paths - edit before running ----
root      <- "."   # folder containing data/
webs_file <- file.path(root, "data", "WeBs_raw_data.csv")
out_dir   <- file.path(root, "out")

dir.create(file.path(out_dir, "plots"), showWarnings = FALSE, recursive = TRUE)


# Data ----

webs <- read.csv(webs_file)

# WeBS winter runs July to March. Jan-Mar belong to the previous winter, so
# Oct 2007 and Jan 2008 are both winter 2007.
season_months <- c(7L, 8L, 9L, 10L, 11L, 12L, 1L, 2L, 3L)

webs <- webs %>%
  mutate(SURVEY_YEAR = ifelse(MONTH >= 7L, CALENDAR_YEAR, CALENDAR_YEAR - 1L)) %>%
  filter(MONTH %in% season_months)

# Any species recorded at a site in a month means the site was visited
all_visits <- webs %>%
  dplyr::select(SITE_ID, SITE_NAME, MONTH, SURVEY_YEAR) %>%
  distinct()

curlew_pos <- webs %>%
  filter(SPECIES == "Curlew") %>%
  dplyr::select(SITE_ID, MONTH, SURVEY_YEAR, COUNT)

# Zero-fill visits where no curlew were recorded
curlew <- all_visits %>%
  left_join(curlew_pos, by = c("SITE_ID", "MONTH", "SURVEY_YEAR")) %>%
  mutate(
    COUNT     = replace_na(COUNT, 0L),
    MONTH_POS = match(MONTH, season_months)   # 1 (Jul) to 9 (Mar)
  )


# Phenology ----
# Expected share of the winter total in each month (NM), from a GAM on the
# monthly totals pooled over all sites and years. Monthly data are too thin
# for a separate curve each year.

monthly_totals <- curlew %>%
  group_by(SURVEY_YEAR, MONTH, MONTH_POS) %>%
  summarize(TOTAL = sum(COUNT), .groups = "drop")

pheno_gam <- mgcv::gam(
  TOTAL ~ s(MONTH_POS, k = 6, bs = "cr"),
  data   = monthly_totals,
  family = mgcv::nb()
)

pheno_pred <- data.frame(MONTH_POS = seq_along(season_months)) %>%
  mutate(
    MONTH  = season_months[MONTH_POS],
    FITTED = predict(pheno_gam, newdata = ., type = "response"),
    NM     = FITTED / sum(FITTED)
  )


# Site index ----
# Total count over the share of the season that was surveyed, so a site only
# visited in peak months gets scaled up. Needs at least 3 months and 20% of
# the season.

sindex <- curlew %>%
  left_join(dplyr::select(pheno_pred, MONTH, NM), by = "MONTH") %>%
  group_by(SITE_ID, SITE_NAME, SURVEY_YEAR) %>%
  summarize(
    N_MONTHS     = n(),
    TOTAL_COUNT  = sum(COUNT),
    PROP_SAMPLED = sum(NM),
    SINDEX       = TOTAL_COUNT / PROP_SAMPLED,
    .groups      = "drop"
  ) %>%
  filter(N_MONTHS >= 3, PROP_SAMPLED >= 0.20, is.finite(SINDEX))


# Collated index ----
# Poisson GLM of the site indices on year and site. The mean prediction per
# year across sites is the collated index.

glm_data <- sindex %>%
  mutate(
    SINDEX_INT = round(SINDEX),
    SITE_F     = factor(SITE_ID),
    YEAR_F     = factor(SURVEY_YEAR)
  )

fit_collated_glm <- function(dat) {
  if (length(unique(dat$SITE_F)) > 1) {
    mod <- glm(SINDEX_INT ~ YEAR_F + SITE_F, data = dat, family = poisson())
  } else {
    mod <- glm(SINDEX_INT ~ YEAR_F, data = dat, family = poisson())
  }
  pred_grid <- dat %>% dplyr::select(YEAR_F, SITE_F) %>% distinct()
  pred_grid$PRED <- predict(mod, newdata = pred_grid, type = "response")
  pred_grid %>%
    group_by(YEAR_F) %>%
    summarize(COL_INDEX = mean(PRED), .groups = "drop") %>%
    mutate(SURVEY_YEAR = as.integer(as.character(YEAR_F))) %>%
    dplyr::select(SURVEY_YEAR, COL_INDEX)
}

col_index_obs <- fit_collated_glm(glm_data)

# 95% CI for each year from resampling sites
set.seed(20260420)
n_boot    <- 999
all_sites <- unique(glm_data$SITE_ID)

boot_results <- lapply(seq_len(n_boot), function(b) {
  boot_sites <- sample(all_sites, length(all_sites), replace = TRUE)
  boot_dat <- do.call(rbind, lapply(seq_along(boot_sites), function(i) {
    glm_data %>%
      filter(SITE_ID == boot_sites[i]) %>%
      mutate(SITE_F = factor(paste0("S", i)))
  })) %>%
    mutate(SITE_F = factor(SITE_F), YEAR_F = factor(SURVEY_YEAR))
  tryCatch(fit_collated_glm(boot_dat) %>% mutate(BOOT = b), error = function(e) NULL)
})

boot_df <- do.call(rbind, Filter(Negate(is.null), boot_results))

# Scale each run to its own geometric mean = 100
normalise_index <- function(x) {
  x / exp(mean(log(x[x > 0]), na.rm = TRUE)) * 100
}

boot_ci <- boot_df %>%
  group_by(BOOT) %>%
  mutate(COL_NORM = normalise_index(COL_INDEX)) %>%
  ungroup() %>%
  group_by(SURVEY_YEAR) %>%
  summarize(
    LOWER_95 = quantile(COL_NORM, 0.025, na.rm = TRUE),
    UPPER_95 = quantile(COL_NORM, 0.975, na.rm = TRUE),
    .groups  = "drop"
  )

col_index <- col_index_obs %>%
  mutate(COL_INDEX_NORM = normalise_index(COL_INDEX)) %>%
  left_join(boot_ci, by = "SURVEY_YEAR")


# Trend and favourable status ----
# Site coverage changed a lot before 2021 (3 sites to 2007-2014, none in
# 2015, then 2-4 changing sites). From 2021 there's a consistent network of
# 7-10 sites, so the trend starts there.

trend_start_year <- 2021L

col_index_trend <- col_index %>% filter(SURVEY_YEAR >= trend_start_year)

trend_lm    <- lm(log(COL_INDEX_NORM) ~ SURVEY_YEAR, data = col_index_trend)
annual_rate <- exp(coef(trend_lm)[["SURVEY_YEAR"]])
ci_lm       <- confint(trend_lm, "SURVEY_YEAR", level = 0.95)
rate_low    <- exp(ci_lm[1])
rate_high   <- exp(ci_lm[2])
p_val       <- summary(trend_lm)$coefficients["SURVEY_YEAR", "Pr(>|t|)"]

nyears    <- max(col_index_trend$SURVEY_YEAR) - min(col_index_trend$SURVEY_YEAR)
total_chg <- (annual_rate^nyears - 1) * 100
chg_low   <- (rate_low^nyears  - 1) * 100
chg_high  <- (rate_high^nyears - 1) * 100

ann_pct_chg  <- (annual_rate - 1) * 100
CI_lower_pct <- (rate_low    - 1) * 100
CI_upper_pct <- (rate_high   - 1) * 100

# Same rules as classify_status() in seabird_pva.R
classify_status <- function(ann_pct, ci_lo, ci_hi) {
  trend_up   <- ann_pct >= 0
  ci_spans_0 <- ci_lo < 0 & ci_hi > 0
  dplyr::case_when(
    trend_up  & !ci_spans_0              ~ "Favourable (very confident)",
    trend_up  & ci_spans_0 & ci_lo >= -5 ~ "Favourable (somewhat confident)",
    trend_up  & ci_spans_0 & ci_lo <  -5 ~ "Favourable (uncertain)",
    !trend_up & ci_spans_0 & ci_hi >   5 ~ "Unfavourable (uncertain)",
    !trend_up & ci_spans_0 & ci_hi <=  5 ~ "Unfavourable (somewhat confident)",
    !trend_up & !ci_spans_0              ~ "Unfavourable (very confident)",
    TRUE                                 ~ "Uncertain"
  )
}

status <- classify_status(ann_pct_chg, CI_lower_pct, CI_upper_pct)

trend_label <- dplyr::case_when(
  p_val >= 0.05 ~ "No significant trend",
  total_chg > 0 ~ "Significant increase",
  TRUE          ~ "Significant decline"
)

cat(sprintf("Curlew %d-%d: %.1f%%/yr (95%% CI %.1f to %.1f), %s, %s\n",
            trend_start_year, max(col_index_trend$SURVEY_YEAR),
            ann_pct_chg, CI_lower_pct, CI_upper_pct, trend_label, status))

# Row for the seabird status chart
write.csv(
  data.frame(
    Species      = "Curlew",
    Series       = "WeBs Wintering Index (Alderney)",
    ann_pct_chg  = round(ann_pct_chg,  1),
    CI_lower_pct = round(CI_lower_pct, 1),
    CI_upper_pct = round(CI_upper_pct, 1),
    Fav_status   = status
  ),
  file.path(out_dir, "curlew_status.csv"), row.names = FALSE
)

write.csv(col_index, file.path(out_dir, "curlew_webs_index.csv"), row.names = FALSE)


# Index plot ----

trend_plot <- ggplot(col_index, aes(SURVEY_YEAR, log10(COL_INDEX_NORM))) +
  geom_hline(yintercept = log10(100), linetype = "dashed", colour = "grey50", linewidth = 1.2) +
  geom_ribbon(aes(ymin = log10(pmax(LOWER_95, 0.1)), ymax = log10(pmax(UPPER_95, 0.1))),
              fill = "steelblue", alpha = 0.25) +
  geom_line(colour = "steelblue", linewidth = 1.2) +
  geom_point(colour = "steelblue", size = 3) +
  geom_smooth(data = col_index_trend, method = "lm", formula = y ~ x, se = TRUE,
              colour = "red", fill = "red", alpha = 0.15, linewidth = 1) +
  geom_vline(xintercept = trend_start_year - 0.5, linetype = "dotted", colour = "grey40") +
  annotate("text", x = max(col_index$SURVEY_YEAR), hjust = 1, y = Inf, vjust = 1.5,
           label = sprintf("%s\n%+.1f%% (%+.1f%% to %+.1f%%) over %d years\n%s",
                           trend_label, total_chg, chg_low, chg_high, nyears, status),
           size = 3.5) +
  scale_x_continuous(breaks = seq(min(col_index$SURVEY_YEAR), max(col_index$SURVEY_YEAR), 2)) +
  labs(
    x       = NULL,
    y       = expression(log[10]*" Collated Index  (100 = geometric mean)"),
    title   = "Curlew WeBS wintering index (Alderney)",
    caption = sprintf("Trend fitted from %d (dotted line); analytical 95%% CIs on rate", trend_start_year)
  ) +
  theme_bw() +
  theme(
    panel.grid   = element_blank(),
    axis.text    = element_text(size = 12),
    axis.title   = element_text(size = 13),
    plot.title   = element_text(size = 15, face = "bold"),
    plot.caption = element_text(size = 9, colour = "grey40")
  )

ggsave(file.path(out_dir, "plots", "curlew_webs_index.png"), trend_plot,
       width = 10, height = 6, dpi = 300)
