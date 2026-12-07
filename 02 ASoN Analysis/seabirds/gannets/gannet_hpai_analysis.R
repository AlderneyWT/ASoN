# Impact of the 2022 bird flu (HPAI) outbreak on Alderney's two gannet
# colonies, Les Etacs and Ortac, and how long each could take to get back to
# its 2021 size. Uses the same methods as seabird_pva.R. Also draws the
# breeding pairs chart (Figure 6). Run from seabirds/.

library(ggplot2)
library(MASS)   # glm.nb
library(sysfonts)
library(showtext)

# Paths - edit before running ----
root        <- "."                     # folder containing data/
counts_file <- file.path(root, "data", "pva_input_counts_corrected.csv")
prod_file   <- file.path(root, "data", "pva_input_productivity_corrected.csv")
out_dir     <- file.path(root, "out")
font_dir    <- "path/to/fonts/Adelle"  # Adelle is a licensed font, not included

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

CURRENT_YEAR <- 2025   # latest count, where the projection starts
OUTBREAK     <- 2022


# Data ----

counts_corr <- read.csv(counts_file, stringsAsFactors = FALSE)

get_series <- function(loc) {
  d <- counts_corr[counts_corr$Species %in% "Northern Gannet" &
                   counts_corr$Series %in% loc, c("Year", "Count")]
  names(d)[2] <- "N"
  d[order(d$Year), ]
}
les_all <- get_series("Les Etacs")
ort_all <- get_series("Ortac")
les_pre <- les_all[les_all$Year <= 2021, ]
ort_pre <- ort_all[ort_all$Year <= 2021, ]

N_at <- function(d, y) d$N[d$Year == y]

prod_corr <- read.csv(prod_file, stringsAsFactors = FALSE)
prod_df <- prod_corr[prod_corr$Prod_key %in% "Gannet*" & prod_corr$Used %in% TRUE &
                     !is.na(prod_corr$BS), c("Year", "BS")]

# Breeding success before the outbreak sets the baseline growth rate.
# seabird_pva.R uses all years.
bs_pre      <- prod_df$BS[prod_df$Year <= 2021]
bs_mean_pre <- mean(bs_pre)
bs_sd_pre   <- sd(bs_pre)


# Demographic model ----
# Same gannet parameters and functions as seabird_pva.R

phi_ad_mean <- 0.919
phi_ad_sd   <- 0.042
imm_surv    <- c(0.424, 0.829, 0.891, 0.895, 0.919)   # ages 0-4, age 4-5 uses adult
imm_surv_sd <- c(0.045, 0.026, 0.019, 0.019, 0.042)
afb         <- 5
gen_length  <- 15.04                                  # Bird et al. 2020
win_yrs     <- max(10L, as.integer(round(3 * gen_length)))   # 45 years
proj_end    <- CURRENT_YEAR + win_yrs
VALIDATION_MAX_CI_WIDTH <- 10

# Growth rate of the age-structured life cycle:
# 1 = s_a/lambda + 0.5*BS*S_j / lambda^AFB (Leslie 1945, Caswell 2001)
lambda_from_rates <- function(adult_surv, bs_mean, imm = imm_surv) {
  recruit_rate <- 0.5 * bs_mean * prod(imm[1:afb])
  uniroot(function(l) adult_surv / l + recruit_rate / l^afb - 1,
          interval = c(1e-6, 10), tol = 1e-12)$root
}

# Vital-rate variance of the annual log growth rate
compute_sigma2_vr <- function(bs_mean, bs_sd) {
  h    <- 1e-5
  lam0 <- lambda_from_rates(phi_ad_mean, bs_mean)
  s_a  <- (lambda_from_rates(phi_ad_mean + h, bs_mean) -
           lambda_from_rates(phi_ad_mean - h, bs_mean)) / (2 * h)
  s_bs <- (lambda_from_rates(phi_ad_mean, bs_mean + h) -
           lambda_from_rates(phi_ad_mean, bs_mean - h)) / (2 * h)
  v <- s_a^2 * phi_ad_sd^2 + s_bs^2 * bs_sd^2
  for (i in seq_len(afb)) {
    if (is.na(imm_surv_sd[i])) next
    up <- dn <- imm_surv; up[i] <- up[i] + h; dn[i] <- dn[i] - h
    s_i <- (lambda_from_rates(phi_ad_mean, bs_mean, up) -
            lambda_from_rates(phi_ad_mean, bs_mean, dn)) / (2 * h)
    v <- v + s_i^2 * imm_surv_sd[i]^2
  }
  v / lam0^2
}

# Process variance by the slope method (Holmes 2001, 2004)
slope_sigma2 <- function(d) {
  d <- d[d$N > 0, ]; d <- d[order(d$Year), ]
  if (nrow(d) < 3) return(NA_real_)
  pr      <- t(combn(nrow(d), 2))
  tau     <- d$Year[pr[, 2]] - d$Year[pr[, 1]]
  lr      <- log(d$N[pr[, 2]] / d$N[pr[, 1]])
  tau_max <- max(ceiling(diff(range(d$Year)) / 2), min(tau))
  keep    <- tau <= tau_max
  if (sum(keep) < 3 || length(unique(tau[keep])) < 2) return(NA_real_)
  mu      <- (log(tail(d$N, 1)) - log(d$N[1])) / diff(range(d$Year))
  unname(coef(lm(I((lr - mu * tau)^2) ~ tau, subset = keep))[2])
}

# NegBin GLM trend (Poisson fallback) with profile 95% CI
fit_negbin_glm <- function(d) {
  d$year_c <- d$Year - mean(d$Year)
  mod <- tryCatch({
    m <- glm.nb(N ~ year_c, data = d, control = glm.control(maxit = 200))
    if (m$theta < 0.01 || !m$converged) stop("Poor NegBin fit")
    if (m$theta > 1e6) stop("NegBin theta unbounded")
    m
  }, error = function(e) glm(N ~ year_c, data = d, family = poisson()))
  b  <- unname(coef(mod)["year_c"])
  ci <- tryCatch(suppressMessages(confint(mod, "year_c", level = 0.95)),
                 error = function(e) c(NA, NA))
  list(r = b, se = summary(mod)$coefficients["year_c", 2],
       ann_pct = (exp(b) - 1) * 100,
       ci_lo_pct = (exp(ci[1]) - 1) * 100, ci_hi_pct = (exp(ci[2]) - 1) * 100,
       family = if (inherits(mod, "negbin")) "NegBin" else "Poisson (fallback)",
       n = nrow(d))
}

validate_demographic <- function(lambda_s, trend, max_ci_width = VALIDATION_MAX_CI_WIDTH) {
  if (is.na(trend$ci_lo_pct) || is.na(trend$ci_hi_pct)) return("Not testable")
  inside <- lambda_s >= 1 + trend$ci_lo_pct / 100 && lambda_s <= 1 + trend$ci_hi_pct / 100
  if (!inside) return("Not validated")
  if (trend$ci_hi_pct - trend$ci_lo_pct > max_ci_width) return("Not testable")
  "Validated"
}

# P(N_t >= target), with the uncertainty in r included (as p_decline() in
# seabird_pva.R)
p_recovered <- function(N0, target, r, sigma2, se_r, t) {
  1 - pnorm((log(target / N0) - r * t) / sqrt(sigma2 * t + se_r^2 * t^2))
}


# Growth rates ----
# A: demographic, from pre-outbreak breeding success
# B: pre-outbreak count trend, 1999-2021
# C: post-outbreak rate, 2023-2025 (used in the report)

sigma2_vr  <- compute_sigma2_vr(bs_mean_pre, bs_sd_pre)
lambda_det <- lambda_from_rates(phi_ad_mean, bs_mean_pre)
r_A        <- log(lambda_det) - sigma2_vr / 2

# Fastest a closed colony could grow, if every pair fledged a chick every
# year. Ortac's 2023-25 growth is well above this.
lambda_max <- lambda_from_rates(phi_ad_mean, 1)
cat(sprintf("Fastest closed-colony growth: %+.1f%%/yr\n", (lambda_max - 1) * 100))

colony_routes <- function(name, all, pre) {
  N2021  <- N_at(all, 2021); N2023 <- N_at(all, 2023); N2025 <- N_at(all, 2025)
  trend  <- fit_negbin_glm(pre)
  sigma2 <- max(slope_sigma2(pre), sigma2_vr, na.rm = TRUE)
  se_r   <- max(trend$se, sqrt(sigma2 / diff(range(pre$Year))))
  r_C    <- log(N2025 / N2023) / (2025 - 2023)
  se_C   <- sqrt(sigma2 / (2025 - 2023))   # random-walk SE over one 2-year gap
  list(name = name, N2021 = N2021, N2023 = N2023, N2025 = N2025,
       trend = trend, sigma2 = sigma2,
       validation = validate_demographic(exp(r_A), trend),
       routes = list(
         A = list(label = "A: demographic (pre-outbreak)",  r = r_A,     se = se_r),
         B = list(label = "B: pre-outbreak count trend",     r = trend$r, se = se_r),
         C = list(label = "C: post-outbreak rate (2023-25)", r = r_C,     se = se_C)))
}

colonies <- list(colony_routes("Les Etacs", les_all, les_pre),
                 colony_routes("Ortac",     ort_all, ort_pre))


# Impact ----
# The observed 2021 to 2023 change is the headline. As a check, 2023 is also
# compared with the 2021 count grown for two years at the pre-outbreak rate
# (route A if the counts validate it, otherwise B).

impact <- do.call(rbind, lapply(colonies, function(cl) {
  cf_route <- if (cl$validation == "Validated") "A" else "B"
  r_cf     <- cl$routes[[cf_route]]$r
  data.frame(
    Colony                       = cl$name,
    N2021 = cl$N2021, N2023 = cl$N2023, N2025 = cl$N2025,
    Observed_change_pct          = round(100 * (cl$N2023 / cl$N2021 - 1), 1),
    Counterfactual_route         = cf_route,
    Demog_validation             = cl$validation,
    Counterfactual_N2023         = round(cl$N2021 * exp(2 * r_cf)),
    Impact_vs_counterfactual_pct = round(100 * (1 - cl$N2023 / (cl$N2021 * exp(2 * r_cf))), 1),
    Change_2023_25_pct_yr        = round((exp(cl$routes$C$r) - 1) * 100, 1),
    stringsAsFactors = FALSE)
}))

impact <- rbind(impact, data.frame(
  Colony = "Combined", N2021 = sum(impact$N2021), N2023 = sum(impact$N2023),
  N2025 = sum(impact$N2025),
  Observed_change_pct = round(100 * (sum(impact$N2023) / sum(impact$N2021) - 1), 1),
  Counterfactual_route = NA, Demog_validation = NA,
  Counterfactual_N2023 = sum(impact$Counterfactual_N2023),
  Impact_vs_counterfactual_pct = round(100 * (1 - sum(impact$N2023) / sum(impact$Counterfactual_N2023)), 1),
  Change_2023_25_pct_yr = round((sqrt(sum(impact$N2025) / sum(impact$N2023)) - 1) * 100, 1)))

print(impact, row.names = FALSE)
write.csv(impact, file.path(out_dir, "gannet_hpai_impact.csv"), row.names = FALSE)


# Recovery to the 2021 count ----
# Projected from the 2025 count over 3 generations. The recovery year is the
# first year the chance of being back at the 2021 count reaches 0.5.

t_seq    <- 1:win_yrs
yrs      <- CURRENT_YEAR + t_seq
curves   <- list()
rec_rows <- list()

for (cl in colonies) {
  for (rk in names(cl$routes)) {
    ro <- cl$routes[[rk]]
    p  <- p_recovered(cl$N2025, cl$N2021, ro$r, cl$sigma2, ro$se, t_seq)
    curves[[length(curves) + 1]] <- data.frame(Colony = cl$name, Route = ro$label,
                                               Year = yrs, P_recovered = round(p, 4))
    first_yr <- function(th) if (any(p >= th)) yrs[which(p >= th)[1]] else NA_integer_
    med <- first_yr(0.5)
    rec_rows[[length(rec_rows) + 1]] <- data.frame(
      Colony               = cl$name,
      Route                = ro$label,
      Headline_baseline    = (rk == "A" && cl$validation == "Validated") ||
                             (rk == "B" && cl$validation != "Validated"),
      r                    = round(ro$r, 5),
      ann_pct              = round((exp(ro$r) - 1) * 100, 2),
      se_r                 = round(ro$se, 4),
      sigma2               = round(cl$sigma2, 5),
      Median_recovery_year = med,
      Years_after_outbreak = if (is.na(med)) NA_integer_ else med - OUTBREAK,
      P_by_2035            = round(p[yrs == 2035], 3),
      P_by_2045            = round(p[yrs == 2045], 3),
      P_by_2070            = round(p[yrs == proj_end], 3),
      Year_P90             = first_yr(0.9),
      stringsAsFactors     = FALSE)
  }
}
recovery <- do.call(rbind, rec_rows)

print(recovery, row.names = FALSE)
write.csv(recovery, file.path(out_dir, "gannet_hpai_recovery.csv"), row.names = FALSE)
write.csv(do.call(rbind, curves), file.path(out_dir, "gannet_hpai_recovery_curves.csv"), row.names = FALSE)


# Breeding pairs chart (Figure 6) ----

font_add("Adelle",
         regular    = file.path(font_dir, "Adelle_Reg.otf"),
         bold       = file.path(font_dir, "Adelle_Bold.otf"),
         italic     = file.path(font_dir, "Adelle_Italic.otf"),
         bolditalic = file.path(font_dir, "Adelle_BoldItalic.otf"))
showtext_auto()
showtext_opts(dpi = 320)

count_df <- rbind(data.frame(les_all, Colony = "Les Etacs"),
                  data.frame(ort_all, Colony = "Ortac"))

adelle_bold <- element_text(size = 16, colour = "black", family = "Adelle", face = "bold")

p_counts <- ggplot(count_df, aes(x = Year, y = N, colour = Colony)) +
  geom_line(linewidth = 1.6) +
  geom_vline(xintercept = OUTBREAK, linetype = "dashed", colour = "firebrick", alpha = 0.7) +
  scale_colour_manual(name = NULL, values = c("Les Etacs" = "#2166AC", "Ortac" = "#D6604D")) +
  labs(x = NULL, y = "Breeding pairs") +
  theme_minimal(base_size = 14) +
  theme(
    panel.background  = element_blank(),
    panel.grid        = element_blank(),
    axis.line         = element_line(colour = "black", linewidth = 1.0),
    axis.ticks        = element_line(colour = "black", linewidth = 0.8),
    axis.ticks.length = unit(0.2, "cm"),
    axis.text         = adelle_bold,
    axis.title        = adelle_bold,
    legend.text       = adelle_bold,
    legend.key.size   = unit(0.55, "cm"),
    legend.position   = "bottom"
  )

ggsave(file.path(out_dir, "gannet_population_counts.png"), p_counts,
       width = 9, height = 5.5, units = "in", dpi = 320, bg = "white")

showtext_auto(FALSE)
