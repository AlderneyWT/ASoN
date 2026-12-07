# Grey seal spring haul-out trend for ASoN 2026
# Fits a negative binomial GLM to the annual maximum haul-out count (late
# April/May boat surveys), classifies it with the favourable status framework,
# reruns it with 2018 included as a sensitivity check, and draws Figure 8.
# Same model as the seabird count trends in seabirds/.
# Reads grey_seal_may_counts.csv (not included). The chart is saved to results/plots/.

library(dplyr)
library(ggplot2)
library(MASS)  # glm.nb
library(sysfonts)
library(showtext)

# Paths - edit before running ----
root     <- "."                     # folder containing grey_seal_may_counts.csv
out_dir  <- file.path(root, "results", "plots")
font_dir <- "path/to/fonts/Adelle"  # Adelle is a licensed font, not included

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

font_add("Adelle",
         regular    = file.path(font_dir, "Adelle_Reg.otf"),
         bold       = file.path(font_dir, "Adelle_Bold.otf"),
         italic     = file.path(font_dir, "Adelle_Italic.otf"),
         bolditalic = file.path(font_dir, "Adelle_BoldItalic.otf"))
showtext_auto()
showtext_opts(dpi = 150)

# Data ----
# Annual max count from dedicated haul-out surveys. 2018 only has a single
# incidental record, so it's flagged primary = FALSE and only used in the
# sensitivity check. There was no survey in 2020 (Covid).
counts <- read.csv(file.path(root, "grey_seal_may_counts.csv"))

grey_seal <- counts[counts$primary, ]
grey_seal$year_c <- grey_seal$year - mean(grey_seal$year)

# Trend model ----
# Falls back to Poisson if the NegBin doesn't converge or theta collapses
nb_mod <- tryCatch({
  m <- glm.nb(count ~ year_c, data = grey_seal, control = glm.control(maxit = 200))
  if (m$theta < 0.01 || !m$converged) stop("Poor NegBin fit")
  m
}, error = function(e) {
  message("NegBin failed, falling back to Poisson: ", e$message)
  glm(count ~ year_c, data = grey_seal, family = poisson())
})

b  <- coef(nb_mod)["year_c"]
ci <- tryCatch(confint(nb_mod, "year_c", level = 0.95), error = function(e) c(NA, NA))
ann_pct   <- (exp(b) - 1) * 100
ci_lo_pct <- (exp(ci[1]) - 1) * 100
ci_hi_pct <- (exp(ci[2]) - 1) * 100
p_val     <- summary(nb_mod)$coefficients["year_c", 4]
fam       <- if (inherits(nb_mod, "negbin")) "NegBin" else "Poisson (fallback)"

# Favourable status ----
classify_status <- function(ann_pct, ci_lo, ci_hi) {
  trend_up <- ann_pct >= 0
  spans_0  <- ci_lo < 0 & ci_hi > 0
  case_when(
    trend_up  & !spans_0               ~ "Favourable (very confident)",
    trend_up  & spans_0 & ci_lo >= -5  ~ "Favourable (somewhat confident)",
    trend_up  & spans_0 & ci_lo <  -5  ~ "Favourable (uncertain)",
    !trend_up & spans_0 & ci_hi >   5  ~ "Unfavourable (uncertain)",
    !trend_up & spans_0 & ci_hi <=  5  ~ "Unfavourable (somewhat confident)",
    !trend_up & !spans_0               ~ "Unfavourable (very confident)",
    TRUE                               ~ "Unknown"
  )
}

status <- classify_status(ann_pct, ci_lo_pct, ci_hi_pct)

cat("\nGrey seal May haul-out trend\n")
cat(sprintf("Family:        %s\n", fam))
cat(sprintf("Annual change: %+.1f%%/yr\n", ann_pct))
cat(sprintf("95%% CI:        [%+.1f%%, %+.1f%%]\n", ci_lo_pct, ci_hi_pct))
cat(sprintf("P-value:       %.4f\n", p_val))
cat(sprintf("Status:        %s\n", status))
cat(sprintf("Current N:     %d (%d)\n", tail(grey_seal$count, 1), tail(grey_seal$year, 1)))

# Sensitivity check with 2018 ----
grey_seal_sens <- counts
grey_seal_sens$year_c <- grey_seal_sens$year - mean(grey_seal_sens$year)

nb_sens <- tryCatch(
  glm.nb(count ~ year_c, data = grey_seal_sens, control = glm.control(maxit = 200)),
  error = function(e) glm(count ~ year_c, data = grey_seal_sens, family = poisson())
)
b_s      <- coef(nb_sens)["year_c"]
ci_s     <- tryCatch(confint(nb_sens, "year_c", level = 0.95), error = function(e) c(NA, NA))
sens_pct <- (exp(c(b_s, ci_s)) - 1) * 100

cat(sprintf("\nSensitivity (incl. 2018): %+.1f%%/yr  [%+.1f%%, %+.1f%%]  p=%.4f  %s\n",
            sens_pct[1], sens_pct[2], sens_pct[3],
            summary(nb_sens)$coefficients["year_c", 4],
            classify_status(sens_pct[1], sens_pct[2], sens_pct[3])))

# Figure 8 ----
pred_grid <- data.frame(year_c = seq(min(grey_seal$year_c) - 0.5,
                                     max(grey_seal$year_c) + 0.5, length.out = 100))
pred_grid$year <- pred_grid$year_c + mean(grey_seal$year)
preds <- predict(nb_mod, newdata = pred_grid, type = "response", se.fit = TRUE)
pred_grid$fit <- preds$fit
pred_grid$lwr <- preds$fit - 1.96 * preds$se.fit
pred_grid$upr <- preds$fit + 1.96 * preds$se.fit

p <- ggplot() +
  geom_ribbon(data = pred_grid, aes(x = year, ymin = lwr, ymax = upr,
                                    fill = "Confidence Interval"), alpha = 0.5) +
  geom_line(data = pred_grid, aes(x = year, y = fit,
                                  colour = "Smoothed Indicator"), linewidth = 1.6) +
  geom_point(data = grey_seal, aes(x = year, y = count,
                                   colour = "Smoothed Indicator"), size = 3) +
  scale_colour_manual(name = NULL, values = c("Smoothed Indicator" = "#4472C4")) +
  scale_fill_manual(name = NULL, values = c("Confidence Interval" = "#BDD7EE")) +
  # keep the legend keys clean: line only for the trend, filled square for the CI
  guides(
    colour = guide_legend(order = 1,
                          override.aes = list(fill = NA, linetype = 1, linewidth = 1.2, size = 0)),
    fill   = guide_legend(order = 2,
                          override.aes = list(colour = NA, linetype = 0, size = 5,
                                              alpha = 0.5, shape = 15))
  ) +
  labs(x = NULL, y = "Seal Count") +
  scale_x_continuous(breaks = 2019:2025) +
  theme_minimal(base_size = 14) +
  theme(
    panel.background       = element_blank(),
    panel.grid             = element_blank(),
    axis.line              = element_line(colour = "black", linewidth = 1.0),
    axis.ticks             = element_line(colour = "black", linewidth = 0.8),
    axis.ticks.length      = unit(0.2, "cm"),
    axis.text              = element_text(size = 14, colour = "black",
                                          family = "Adelle", face = "bold"),
    axis.title             = element_text(size = 15, colour = "black",
                                          family = "Adelle", face = "bold"),
    legend.position        = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification   = c(0, 1),
    legend.box             = "vertical",
    legend.box.just        = "left",
    legend.spacing.y       = unit(0, "cm"),
    legend.background      = element_blank(),
    legend.text            = element_text(size = 14, colour = "black",
                                          family = "Adelle", face = "bold"),
    legend.key.size        = unit(0.7, "cm")
  )

ggsave(file.path(out_dir, "grey_seal_may_trend.png"), p, width = 7, height = 6, dpi = 150)
