# Favourable status, population viability analysis (PVA) and Limit of
# Acceptable Change for Alderney's breeding seabird populations. Reads the
# checked count and breeding success series, writes one summary row per
# population and scenario, and draws the status chart (Figure 5).

library(dplyr)
library(readr)
library(ggplot2)
library(MASS)   # glm.nb
library(mgcv)   # gam
library(sysfonts)
library(showtext)

# Paths - edit before running ----
root        <- "."                     # folder containing data/
counts_file <- file.path(root, "data", "pva_input_counts_corrected.csv")
prod_file   <- file.path(root, "data", "pva_input_productivity_corrected.csv")
out_dir     <- file.path(root, "out")
plot_dir    <- file.path(out_dir, "plots")
curlew_file <- file.path(out_dir, "curlew_status.csv")   # from curlew/curlew_webs_index.R
font_dir    <- "path/to/fonts/Adelle"  # Adelle is a licensed font, not included

dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

# Settings ----

# Last year of counts, used as the start of the projection and to set the
# LOAC reference year. Tied to the data rather than the run date.
CURRENT_YEAR <- 2025

# The count trend's 95% CI has to be this narrow (percentage points) before
# it can confirm the demographic model, i.e. the +-5%/yr favourable status band
VALIDATION_MAX_CI_WIDTH <- 10


# Species parameters ----
# Survival is the "National" SV.mean (an annual rate) and SV.SD from the
# Natural England Seabird PVA Tool lookup (lookup-surv.csv). Where the lookup
# gives one multi-year immature class, the annual rate is repeated once per
# year of the class. Ages between the last immature class and AFB use adult
# survival, as in the lookup. A blank SD means the rate is held fixed (NA).
# AFB (age at first breeding) is from lookup-spmeta.csv. Breeding success
# (BS) is local where there's usable data, otherwise national (lookup-BS.csv,
# Western UK). Generation lengths are from Bird et al. (2020) and set the
# assessment window.

SPECIES_PARAMS <- list(

  "Northern Gannet" = list(
    adult_surv    = 0.919,
    adult_surv_sd = 0.042,
    imm_surv      = c(0.424, 0.829, 0.891, 0.895, 0.919),   # ages 0-4, age 4-5 uses adult
    imm_surv_sd   = c(0.045, 0.026, 0.019, 0.019, 0.042),
    afb           = 5,
    gen_length    = 15.04,
    bs_prod_keys  = "Gannet*",
    bs_source     = "Local (unadjusted method)"
  ),

  "Atlantic Puffin" = list(
    adult_surv    = 0.907,
    adult_surv_sd = 0.083,
    # lookup has 0-3 as one class (0.892 per year, no SD), then 3-4 and 4-5
    imm_surv      = c(0.892, 0.892, 0.892, 0.760, 0.805),
    imm_surv_sd   = c(NA, NA, NA, 0.093, 0.083),
    afb           = 5,
    gen_length    = 14.23,
    bs_prod_keys  = "Puffin",
    bs_source     = "Local; range values midpointed"
  ),

  "Northern Fulmar" = list(
    adult_surv    = 0.936,
    adult_surv_sd = 0.055,
    # lookup has 0-8 as one class (0.845 per year, no SD). That figure is
    # from Southern Fulmar in Antarctica (Jenouvrier et al. 2003), as there's
    # no estimate for Northern Fulmar immatures.
    imm_surv      = c(rep(0.845, 8), 0.936),
    imm_surv_sd   = c(rep(NA, 8), 0.055),
    surv_note     = "Immature survival (0-8) from Southern Fulmar (Jenouvrier et al. 2003, Antarctica) via lookup-surv.csv; no Northern Fulmar estimate available.",
    afb           = 9,
    gen_length    = 25.34,
    bs_prod_keys  = "Fulmar",
    bs_source     = "Local; 2016 excluded (unflagged partial survey)"
  ),

  "Ringed Plover" = list(
    # Not in the NE lookup. Adult survival from Bird et al. (2020), first-year
    # survival and SDs from Pienkowski (1984). Local BS is chicks fledged per
    # pair per season, without the lower-intensity monitoring years.
    adult_surv    = 0.739315,
    adult_surv_sd = 0.050,
    imm_surv      = c(0.590),
    imm_surv_sd   = c(0.050),
    afb           = 1,
    gen_length    = 3.91,
    bs_prod_keys  = "Ringed Plover",
    bs_source     = "Local; lower-intensity monitoring years excluded",
    caveat        = "Status depends on start year. Demographic model not validated: local survival and BS give a declining lambda against observed growth, suggesting immigration. Recent BS is below the replacement level. Very small colony: demographic stochasticity not modelled, decline risk understated."
  ),

  "European Shag" = list(
    adult_surv       = 0.858,
    adult_surv_sd    = 0.194,
    imm_surv         = c(0.513, 0.737),
    imm_surv_sd      = c(0.246, 0.181),
    afb              = 2,
    gen_length       = 9.26,
    # Local BS only covers 2013-2018, none of the 2019-2025 counts
    bs_prod_keys     = NULL,
    bs_national_mean = 1.421,
    bs_national_sd   = 0.482,
    bs_source        = "National (lookup-BS.csv, CRB Western UK)",
    caveat           = "National BS used: local BS (Alderney + Coque Lihou) covers 2013-2018 only, none from 2019-2025, and is well below the Western UK mean."
  ),

  "Lesser Black-backed Gull" = list(
    adult_surv       = 0.885,
    adult_surv_sd    = 0.056,
    imm_surv         = c(0.820, rep(0.885, 4)),   # 0-1, then adult survival
    imm_surv_sd      = c(NA, rep(0.056, 4)),
    afb              = 5,
    gen_length       = 12.62,
    bs_prod_keys     = NULL,
    bs_national_mean = 0.373,
    bs_national_sd   = 0.257,
    bs_source        = "National (lookup-BS.csv, CRB Western UK)"
  ),

  "Herring Gull" = list(
    adult_surv       = 0.834,
    adult_surv_sd    = 0.079,
    imm_surv         = c(0.794, rep(0.834, 4)),   # 0-1, then adult survival
    imm_surv_sd      = c(NA, rep(0.079, 4)),
    afb              = 5,
    gen_length       = 14.08,
    bs_prod_keys     = NULL,
    bs_national_mean = 0.580,
    bs_national_sd   = 0.313,
    bs_source        = "National (lookup-BS.csv, CRB Western UK), no local productivity data"
  ),

  "Common Tern" = list(
    adult_surv    = 0.883,
    adult_surv_sd = 0.011,
    imm_surv      = rep(0.761, 3),   # 0-3 class lines up with AFB = 3
    imm_surv_sd   = rep(NA, 3),
    afb           = 3,
    gen_length    = 10.40,
    bs_prod_keys  = "Common Tern",
    bs_source     = "Local; sparse (most years missing)"
  )
)

# Populations to assess. Great Black-backed Gull is trend only, as the
# lookup has no age-specific survival for it.
SERIES_DEFS <- list(
  list(species = "Northern Gannet",          series = "Les Etacs"),
  list(species = "Northern Gannet",          series = "Ortac"),
  list(species = "Atlantic Puffin",          series = "Combined (AOB + Raft, Burhou)"),
  list(species = "Northern Fulmar",          series = "Alderney"),
  list(species = "Ringed Plover",            series = "Alderney"),
  list(species = "European Shag",            series = "Alderney"),
  list(species = "Lesser Black-backed Gull", series = "Burhou"),
  list(species = "Lesser Black-backed Gull", series = "Alderney"),
  list(species = "Great Black-backed Gull",  series = "Alderney & islets (excl. Burhou)",
       pva_eligible = FALSE, gen_length = 12.51),
  list(species = "Herring Gull",             series = "Alderney & islets (excl. Burhou)"),
  list(species = "Common Tern",              series = "Alderney (all sites)")
)


# Data ----

counts_corr <- read_csv(counts_file, show_col_types = FALSE)
prod_corr   <- read_csv(prod_file,   show_col_types = FALSE)

# Local BS by key. National fallback rows have no key, their values are in
# SPECIES_PARAMS.
prod_list <- prod_corr %>%
  filter(!is.na(Prod_key), Used, !is.na(BS)) %>%
  { split(data.frame(Year = .$Year, BS = .$BS), .$Prod_key) }


# Demographic model ----

get_bs_params <- function(sp_params, prod_list) {
  keys <- sp_params$bs_prod_keys
  if (!is.null(keys) && length(keys) > 0) {
    all_vals <- unlist(lapply(keys, function(k) prod_list[[k]]$BS), use.names = FALSE)
    all_vals <- all_vals[!is.na(all_vals)]
    if (length(all_vals) > 0) {
      return(list(bs_mean = mean(all_vals), bs_sd = sd(all_vals),
                  source = sp_params$bs_source))
    }
  }
  list(bs_mean = sp_params$bs_national_mean, bs_sd = sp_params$bs_national_sd,
       source = sp_params$bs_source)
}

# Growth rate of the age-structured life cycle with delayed breeding (the
# dominant eigenvalue of the Leslie matrix; Leslie 1945, Caswell 2001):
#   N[t+1] = s_a * N[t] + 0.5 * BS * S_j * N[t+1-AFB]
# so lambda solves 1 = s_a/lambda + 0.5*BS*S_j / lambda^AFB
lambda_from_rates <- function(adult_surv, bs_mean, imm_surv, afb) {
  recruit_rate <- 0.5 * bs_mean * prod(imm_surv[1:afb])
  uniroot(function(l) adult_surv / l + recruit_rate / l^afb - 1,
          interval = c(1e-6, 10), tol = 1e-12)$root
}

compute_lambda <- function(sp_params, bs_mean) {
  surv_to_breed <- prod(sp_params$imm_surv[1:sp_params$afb])
  lambda <- lambda_from_rates(sp_params$adult_surv, bs_mean,
                              sp_params$imm_surv, sp_params$afb)
  list(lambda = lambda, r = log(lambda), surv_to_breed = surv_to_breed)
}

# Vital-rate variance of the annual log growth rate: the year-to-year
# variance in each rate, weighted by how sensitive lambda is to it (Tuljapurkar
# 1982, Caswell 2001, Lande et al. 2003). Sensitivities by finite difference.
compute_sigma2 <- function(sp_params, bs_mean, bs_sd) {
  afb  <- sp_params$afb
  lam  <- function(s_a, bs, imm) lambda_from_rates(s_a, bs, imm, afb)
  lam0 <- lam(sp_params$adult_surv, bs_mean, sp_params$imm_surv)
  h    <- 1e-5

  sens_adult <- (lam(sp_params$adult_surv + h, bs_mean, sp_params$imm_surv) -
                 lam(sp_params$adult_surv - h, bs_mean, sp_params$imm_surv)) / (2 * h)
  sens_bs    <- (lam(sp_params$adult_surv, bs_mean + h, sp_params$imm_surv) -
                 lam(sp_params$adult_surv, bs_mean - h, sp_params$imm_surv)) / (2 * h)

  var_lambda <- sens_adult^2 * sp_params$adult_surv_sd^2 + sens_bs^2 * bs_sd^2

  imm_sd <- sp_params$imm_surv_sd
  for (i in seq_len(afb)) {
    if (is.na(imm_sd[i])) next
    up <- dn <- sp_params$imm_surv
    up[i] <- up[i] + h; dn[i] <- dn[i] - h
    sens_i <- (lam(sp_params$adult_surv, bs_mean, up) -
               lam(sp_params$adult_surv, bs_mean, dn)) / (2 * h)
    var_lambda <- var_lambda + sens_i^2 * imm_sd[i]^2
  }
  var_lambda / lam0^2
}


# Process variance from the counts ----

# Dennis et al. (1991) diffusion fit: regress log(N[i+1]/N[i]) / sqrt(tau) on
# sqrt(tau), where tau is the gap in years. The residual variance treats every
# change as lasting, so it's the precautionary sigma2. The slope is the
# random-walk growth rate used for the RW_* trend check. Zero counts dropped.
dennis_fit <- function(cnt) {
  d <- cnt[cnt$Count > 0, ]
  d <- d[order(d$Year), ]
  if (nrow(d) < 3) return(NULL)
  tau <- diff(d$Year)
  y   <- diff(log(d$Count)) / sqrt(tau)
  x   <- sqrt(tau)
  m   <- lm(y ~ 0 + x)
  list(mu     = unname(coef(m)[1]),
       se     = unname(sqrt(vcov(m)[1, 1])),
       df     = df.residual(m),
       sigma2 = sum(resid(m)^2) / df.residual(m))
}

count_sigma2 <- function(cnt) {
  fit <- dennis_fit(cnt)
  if (is.null(fit)) NA_real_ else fit$sigma2
}

# Random-walk trend as annual % change and 95% CI. Not estimated if there are
# zero counts, since dropping them would remove the very counts showing a
# decline (e.g. Common Tern).
rw_trend <- function(cnt) {
  if (any(cnt$Count == 0)) return(NULL)
  fit <- dennis_fit(cnt)
  if (is.null(fit) || fit$df < 1) return(NULL)
  q <- qt(0.975, fit$df)
  list(ann_pct   = (exp(fit$mu) - 1) * 100,
       ci_lo_pct = (exp(fit$mu - q * fit$se) - 1) * 100,
       ci_hi_pct = (exp(fit$mu + q * fit$se) - 1) * 100)
}

# Slope method (Holmes 2001, 2004), used for the headline sigma2. A lasting
# change builds up with the gap between two counts, a one-year dip that
# recovers doesn't:
#   E[(log(N_j/N_i) - mu*tau)^2] = sigma2_p * tau + 2 * sigma2_o
# so sigma2_p is the slope of squared log ratios on tau over all pairs of
# counts, using gaps up to half the series length. Can come out negative for
# short series, which is why it's floored at the vital-rate sigma2.
slope_sigma2 <- function(cnt) {
  d <- cnt[cnt$Count > 0, ]
  d <- d[order(d$Year), ]
  if (nrow(d) < 3) return(NA_real_)
  pr      <- t(combn(nrow(d), 2))
  tau     <- d$Year[pr[, 2]] - d$Year[pr[, 1]]
  lr      <- log(d$Count[pr[, 2]] / d$Count[pr[, 1]])
  tau_max <- max(ceiling(diff(range(d$Year)) / 2), min(tau))
  keep    <- tau <= tau_max
  if (sum(keep) < 3 || length(unique(tau[keep])) < 2) return(NA_real_)
  mu      <- (log(tail(d$Count, 1)) - log(d$Count[1])) / diff(range(d$Year))
  unname(coef(lm(I((lr - mu * tau)^2) ~ tau, subset = keep))[2])
}


# Status, projection and LOAC ----

# 10 years or 3 generations, whichever is longer
assessment_window <- function(gen_length) {
  max(10L, as.integer(round(3 * gen_length)))
}

# Favourable status from the annual % change and its 95% CI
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

# Probability of a 30% or greater decline after t years. Growth is
# density-independent, log(N_t/N_0) ~ Normal(r*t, sigma2*t), and folding in
# the uncertainty in r gives Normal(r*t, sigma2*t + se_r^2*t^2) (population
# prediction interval; Dennis et al. 1991, Saether et al. 2000). Exact, so no
# simulation needed. Doesn't depend on current N.
p_decline <- function(r, sigma2, se_r, t) {
  pnorm((log(0.70) - r * t) / sqrt(sigma2 * t + se_r^2 * t^2))
}

# Check the demographic growth rate against the count trend. Outside the
# trend's 95% CI it's rejected. Inside, it only counts as validated if the
# CI is narrow enough to rule out materially different rates.
validate_demographic <- function(lambda_s, trend, max_ci_width = VALIDATION_MAX_CI_WIDTH) {
  if (is.null(trend) || is.na(trend$ci_lo_pct) || is.na(trend$ci_hi_pct)) {
    return("Not testable")
  }
  inside <- lambda_s >= 1 + trend$ci_lo_pct / 100 &&
            lambda_s <= 1 + trend$ci_hi_pct / 100
  if (!inside) return("Not validated")
  if (trend$ci_hi_pct - trend$ci_lo_pct > max_ci_width) return("Not testable")
  "Validated"
}

# Observed part of the LOAC: current N against the first count in the
# assessment window, or the first count overall if the series is shorter
loac_observed <- function(cnt, win_yrs, current_N) {
  target_yr <- CURRENT_YEAR - win_yrs
  in_win    <- cnt[cnt$Year >= target_yr, , drop = FALSE]
  truncated <- min(cnt$Year) > target_yr
  ref_N     <- in_win$Count[which.min(in_win$Year)]
  ref_year  <- in_win$Year[which.min(in_win$Year)]
  list(
    breached = current_N <= 0.70 * ref_N,
    note = paste0(
      "LOAC window = ", win_yrs, " yr (ref yr target: ", target_yr, "); ",
      if (truncated) paste0("window truncated, series starts ", ref_year, "; ") else "",
      "reference N=", ref_N, " (", ref_year, "); current N=", current_N)
  )
}

# LOAC (IUCN VU A4, a 30% decline over 10 years or 3 generations) from the
# monitoring data, using (1 + trend)^T - 1 over the window:
#   Breached        - observed decline of 30%+, or projected even at the
#                     upper end of the trend CI
#   Possible breach - projected by the central trend only
#   Not breached    - otherwise
loac_tiered <- function(trend, loac_past, T) {
  if (is.null(trend) || is.na(trend$ann_pct)) {
    return(list(status = if (isTRUE(loac_past)) "Breached" else NA_character_))
  }
  central    <- (1 + trend$ann_pct   / 100)^T - 1
  optimistic <- (1 + trend$ci_hi_pct / 100)^T - 1
  status <- if (isTRUE(loac_past) || optimistic <= -0.30) "Breached"
            else if (central <= -0.30) "Possible breach"
            else "Not breached"
  list(status = status)
}

# Favourable status of the projection: the median annual change over the
# window and its 95% prediction interval, classified like the count trend
projection_status <- function(r, sigma2, se_r, T) {
  sd  <- sqrt(sigma2 / T + se_r^2)
  pct <- function(x) (exp(x) - 1) * 100
  out <- list(ann_pct = pct(r), lo_pct = pct(r - 1.96 * sd), hi_pct = pct(r + 1.96 * sd))
  out$status <- classify_status(out$ann_pct, out$lo_pct, out$hi_pct)
  out
}


# Count trends ----
# The NegBin GLM on the full series sets the status. Falls back to Poisson
# if the NegBin doesn't converge or theta is degenerate (unbounded theta
# means no extra-Poisson variation, and the profile CI can't be computed).

fit_count_glm <- function(df) {
  df$year_c <- df$Year - mean(df$Year)
  mod <- tryCatch({
    m <- MASS::glm.nb(Count ~ year_c, data = df, control = glm.control(maxit = 200))
    if (m$theta < 0.01 || !m$converged) stop("Poor NegBin fit")
    if (m$theta > 1e6) stop("NegBin theta unbounded")
    m
  }, error = function(e) glm(Count ~ year_c, data = df, family = poisson()))

  b  <- unname(coef(mod)["year_c"])
  ci <- unname(tryCatch(confint(mod, "year_c", level = 0.95), error = function(e) c(NA, NA)))
  list(
    ann_pct   = (exp(b)     - 1) * 100,
    ci_lo_pct = (exp(ci[1]) - 1) * 100,
    ci_hi_pct = (exp(ci[2]) - 1) * 100,
    se_b      = summary(mod)$coefficients["year_c", 2],   # SE of the log-scale slope
    n_years   = nrow(df),
    family    = if (inherits(mod, "negbin")) "NegBin" else "Poisson (fallback)"
  )
}

fit_negbin_glm <- function(count_df, min_years = 5) {
  df <- count_df %>% filter(!is.na(Count))
  if (nrow(df) < min_years) return(NULL)
  fit_count_glm(df)
}

# Same model over the last min(10, generation length) years
fit_recent_trend <- function(count_df, gen_length, min_years = 5) {
  window <- min(10L, as.integer(round(gen_length)))
  df <- count_df %>% filter(!is.na(Count), Year >= (CURRENT_YEAR - window))
  if (nrow(df) < min_years) return(NULL)
  c(fit_count_glm(df), window_years = window)
}

# GAM smoother, only used for the direction of the last 5 years
fit_gam_trend <- function(count_df, min_years = 7) {
  df <- count_df %>% filter(!is.na(Count))
  if (nrow(df) < min_years) return(NULL)
  k_val <- max(3, min(round(nrow(df) / 2), nrow(df) - 1))
  mod <- tryCatch(
    mgcv::gam(Count ~ s(Year, k = k_val, bs = "tp"), data = df, family = nb(), method = "REML"),
    error = function(e) NULL
  )
  if (is.null(mod)) return(NULL)
  pred_df <- data.frame(Year = seq(max(df$Year) - 4, max(df$Year)))
  preds   <- predict(mod, newdata = pred_df, type = "link")
  list(recent_slope_link = mean(diff(preds) / diff(pred_df$Year)))
}

round_or_na <- function(x, digits) if (is.null(x)) NA_real_ else round(x, digits)


# Run each population ----

all_summary <- list()
all_curves  <- list()
all_params  <- list()

for (sdef in SERIES_DEFS) {

  sp_name      <- sdef$species
  ser_name     <- sdef$series
  pva_eligible <- !isFALSE(sdef$pva_eligible)
  sp_params    <- SPECIES_PARAMS[[sp_name]]

  cat(sprintf("\n%s | %s\n", sp_name, ser_name))

  cnt <- counts_corr %>%
    filter(Species == sp_name, Series == ser_name) %>%
    dplyr::select(Year, Count) %>%
    arrange(Year) %>%
    as.data.frame()
  if (nrow(cnt) < 3) {
    cat("  fewer than 3 count years, skipped\n")
    next
  }

  gen_len <- if (pva_eligible) sp_params$gen_length else sdef$gen_length

  # Trends and status
  trend        <- fit_negbin_glm(cnt)
  trend_recent <- fit_recent_trend(cnt, gen_length = gen_len)
  trend_gam    <- fit_gam_trend(cnt)
  trend_rw     <- rw_trend(cnt)

  fav_status <- if (!is.null(trend)) {
    classify_status(trend$ann_pct, trend$ci_lo_pct, trend$ci_hi_pct)
  } else "Insufficient data"

  rw_status <- if (!is.null(trend_rw)) {
    classify_status(trend_rw$ann_pct, trend_rw$ci_lo_pct, trend_rw$ci_hi_pct)
  } else if (any(cnt$Count == 0)) "Not estimable (zero counts)" else "Insufficient data"

  # Does the random walk at least agree on favourable vs unfavourable?
  rw_same_dir <- if (!is.null(trend_rw) && !is.null(trend)) {
    sub(" .*", "", rw_status) == sub(" .*", "", fav_status)
  } else NA

  recent_trend_status <- if (!is.null(trend_recent)) {
    classify_status(trend_recent$ann_pct, trend_recent$ci_lo_pct, trend_recent$ci_hi_pct)
  } else "Insufficient data"

  gam_recent_direction <- if (!is.null(trend_gam)) {
    ifelse(trend_gam$recent_slope_link > 0, "Increasing (GAM)", "Decreasing (GAM)")
  } else "Insufficient data"

  # All from the same counts, so not independent evidence
  trend_diagnostic <- paste(
    paste0("Full-series: ", fav_status,
           if (!is.null(trend)) paste0(" (", round(trend$ann_pct, 1), "%/yr)") else ""),
    paste0("Recent (", if (!is.null(trend_recent)) trend_recent$window_years else "NA",
           "yr): ", recent_trend_status,
           if (!is.null(trend_recent)) paste0(" (", round(trend_recent$ann_pct, 1), "%/yr)") else ""),
    gam_recent_direction,
    sep = " | "
  )

  win_yrs   <- assessment_window(gen_len)
  proj_end  <- CURRENT_YEAR + win_yrs
  current_N <- tail(cnt$Count, 1)

  loac_obs <- loac_observed(cnt, win_yrs, current_N)
  loac    <- loac_tiered(trend, loac_obs$breached, win_yrs)

  # Columns shared by trend-only and PVA rows
  trend_cols <- data.frame(
    ann_pct_chg             = round_or_na(trend$ann_pct, 1),
    CI_lower_pct            = round_or_na(trend$ci_lo_pct, 1),
    CI_upper_pct            = round_or_na(trend$ci_hi_pct, 1),
    trend_family            = if (!is.null(trend)) trend$family else NA_character_,
    ann_pct_chg_recent      = round_or_na(trend_recent$ann_pct, 1),
    CI_lower_pct_recent     = round_or_na(trend_recent$ci_lo_pct, 1),
    CI_upper_pct_recent     = round_or_na(trend_recent$ci_hi_pct, 1),
    recent_trend_window_yrs = if (!is.null(trend_recent)) trend_recent$window_years else NA_integer_,
    recent_trend_status     = recent_trend_status,
    gam_recent_direction    = gam_recent_direction,
    Fav_status              = fav_status,
    RW_ann_pct_chg          = round_or_na(trend_rw$ann_pct, 1),
    RW_CI_lower_pct         = round_or_na(trend_rw$ci_lo_pct, 1),
    RW_CI_upper_pct         = round_or_na(trend_rw$ci_hi_pct, 1),
    RW_trend_status         = rw_status,
    RW_agrees_status        = rw_status == fav_status,
    RW_same_direction       = rw_same_dir,
    Trend_diagnostic        = trend_diagnostic,
    LOAC_past_breached      = loac_obs$breached,
    LOAC_past_note          = loac_obs$note,
    LOAC_status             = loac$status,
    LOAC_breached           = loac$status == "Breached",
    stringsAsFactors        = FALSE
  )

  if (!pva_eligible) {
    all_summary[[length(all_summary) + 1]] <- data.frame(
      Species          = sp_name,
      Series           = ser_name,
      Scenario         = "Trend only",
      Headline         = TRUE,
      Demog_validated  = NA,
      n_count_years    = nrow(cnt),
      Count_years      = paste(cnt$Year, collapse = ","),
      Current_N        = current_N,
      PVA_status_note  = "PVA not run, no age-specific survival data (trend only); status from Fav_status",
      Assessment_yrs   = win_yrs,
      Projection_end   = proj_end,
      trend_cols,
      LOAC_span_yrs    = NA_integer_,
      stringsAsFactors = FALSE
    )
    next
  }

  # Demographic rates and variance
  bs_p    <- get_bs_params(sp_params, prod_list)
  bs_mean <- bs_p$bs_mean
  bs_sd   <- bs_p$bs_sd
  dem     <- compute_lambda(sp_params, bs_mean)

  sigma2_vr     <- compute_sigma2(sp_params, bs_mean, bs_sd)   # floor, and optimistic sensitivity
  sigma2_dennis <- count_sigma2(cnt)                           # precautionary sensitivity
  sigma2_slope  <- slope_sigma2(cnt)
  sigma2        <- max(sigma2_slope, sigma2_vr, na.rm = TRUE)  # headline

  # Stochastic growth rate, log(lambda) - sigma2_vr/2 (Lewontin & Cohen 1969,
  # Tuljapurkar 1982). Mean vital rates give the mean population, the
  # projection follows the median.
  r_demog      <- dem$r - sigma2_vr / 2
  lambda_demog <- exp(r_demog)

  # SE of r: the larger of the GLM SE and the random-walk SE sqrt(sigma2/span),
  # which allows for lasting annual deviations. The demographic scenario uses
  # the same SE, as the vital rates are national values and their SEs say
  # nothing about this colony.
  span   <- diff(range(cnt$Year[cnt$Count > 0]))
  se_rw  <- sqrt(sigma2 / span)
  se_glm <- if (!is.null(trend)) trend$se_b else NA_real_
  se_r   <- max(se_glm, se_rw, na.rm = TRUE)

  scenarios <- list(list(label = "Demographic", r = r_demog, lambda = lambda_demog,
                         source = "demographic"))
  if (!is.null(trend) && !is.na(trend$ann_pct)) {
    r_trend <- log(1 + trend$ann_pct / 100)
    scenarios <- c(scenarios, list(list(label = "Count trend", r = r_trend,
                                        lambda = exp(r_trend), source = "count_trend")))
  }

  # The demographic projection is the headline only if the counts validate it
  lam_ci_lo       <- if (!is.null(trend)) 1 + trend$ci_lo_pct / 100 else NA_real_
  lam_ci_hi       <- if (!is.null(trend)) 1 + trend$ci_hi_pct / 100 else NA_real_
  validation      <- validate_demographic(lambda_demog, trend)
  demog_validated <- validation == "Validated"
  headline_scen   <- if (demog_validated || length(scenarios) == 1) "Demographic" else "Count trend"

  for (scen in scenarios) {

    cat(sprintf("  %s scenario (r=%.3f, sigma2=%.4f)\n", scen$label, scen$r, sigma2))

    pd <- function(s2, t = win_yrs) if (current_N > 0) p_decline(scen$r, s2, se_r, t) else NA_real_
    p_decline30      <- pd(sigma2)
    p_decline30_10yr <- pd(sigma2, 10)
    p_decline30_vr   <- pd(sigma2_vr)
    p_decline30_dn   <- pd(sigma2_dennis)

    proj <- projection_status(scen$r, sigma2, se_r, win_yrs)
    pva_status_note <- sprintf("Projected change over %d yr (3*gen=%.1f yr; window = max(10, 3-gen)): %.1f%%/yr, 95%% PI %.1f to %.1f%%/yr; uncertainty in r included (SE %.4f)",
                               win_yrs, 3 * gen_len, proj$ann_pct, proj$lo_pct, proj$hi_pct, se_r)
    if (validation == "Not testable" && scen$label == "Count trend") {
      pva_status_note <- paste0(pva_status_note, sprintf(
        "; demographic model not testable (count-trend 95%% CI width %.1f > %g points), count-trend projection used",
        trend$ci_hi_pct - trend$ci_lo_pct, VALIDATION_MAX_CI_WIDTH))
    }
    # Common Tern had no breeding pairs in 2025, so a decline from current N
    # means nothing. Its status rests on the trend and LOAC.
    if (current_N == 0) {
      pva_status_note <- "Current N = 0 (extirpated/recolonising), projection from current N not applicable; status from Fav_status"
    }

    all_summary[[length(all_summary) + 1]] <- data.frame(
      Species              = sp_name,
      Series               = ser_name,
      Scenario             = scen$label,
      Headline             = scen$label == headline_scen,
      Validation           = validation,
      Demog_validated      = demog_validated,
      Trend_lambda_CI      = sprintf("%.4f to %.4f", lam_ci_lo, lam_ci_hi),
      n_count_years        = nrow(cnt),
      Count_years          = paste(cnt$Year, collapse = ","),
      Current_N            = current_N,
      lambda               = round(scen$lambda, 4),
      lambda_deterministic = if (scen$label == "Demographic") round(dem$lambda, 4) else NA_real_,
      r                    = round(scen$r, 4),
      r_SE                 = round(se_r, 4),
      lambda_source        = scen$source,
      sigma2               = round(sigma2, 5),
      BS_mean              = round(bs_mean, 3),
      BS_sd                = round(bs_sd, 3),
      BS_source            = bs_p$source,
      P_decline30          = round(p_decline30, 4),
      P_decline30_10yr     = round(p_decline30_10yr, 4),
      PVA_status           = if (current_N == 0) "Not applicable (N=0)" else proj$status,
      PVA_ann_pct_chg      = if (current_N > 0) round(proj$ann_pct, 1) else NA_real_,
      PVA_PI_lower_pct     = if (current_N > 0) round(proj$lo_pct, 1) else NA_real_,
      PVA_PI_upper_pct     = if (current_N > 0) round(proj$hi_pct, 1) else NA_real_,
      PVA_status_note      = pva_status_note,
      Assessment_yrs       = win_yrs,
      Projection_end       = proj_end,
      trend_cols,
      LOAC_span_yrs        = win_yrs,
      sigma2_source        = if (!is.na(sigma2_slope) && sigma2_slope >= sigma2_vr)
                               "Count series, slope method (Holmes 2004)"
                             else "Vital-rate floor (slope method estimate lower)",
      sigma2_slope         = round(sigma2_slope, 5),
      sigma2_vitalrate     = round(sigma2_vr, 5),
      P_decline30_vitalrate_sigma2 = round(p_decline30_vr, 4),
      sigma2_dennis        = round(sigma2_dennis, 5),
      P_decline30_dennis_sigma2    = round(p_decline30_dn, 4),
      Caveats              = if (!is.null(sp_params$caveat)) sp_params$caveat else NA_character_,
      stringsAsFactors     = FALSE
    )

    if (current_N > 0) {
      all_curves[[length(all_curves) + 1]] <- data.frame(
        Years_ahead    = seq_len(win_yrs),
        Prob_decline30 = p_decline(scen$r, sigma2, se_r, seq_len(win_yrs)),
        Species = sp_name, Series = ser_name, Scenario = scen$label)
    }

    all_params[[length(all_params) + 1]] <- data.frame(
      Species                 = sp_name,
      Series                  = ser_name,
      Scenario                = scen$label,
      adult_surv              = sp_params$adult_surv,
      surv_to_breed           = round(dem$surv_to_breed, 5),
      afb                     = sp_params$afb,
      bs_mean                 = round(bs_mean, 3),
      bs_sd                   = round(bs_sd, 3),
      lambda_demog            = round(dem$lambda, 4),
      lambda_demog_stochastic = round(lambda_demog, 4),
      validation              = validation,
      demog_validated         = demog_validated,
      r_pva                   = round(scen$r, 4),
      r_SE                    = round(se_r, 4),
      lambda_source           = scen$source,
      sigma2                  = round(sigma2, 5),
      sigma2_slope            = round(sigma2_slope, 5),
      sigma2_vitalrate        = round(sigma2_vr, 5),
      sigma2_dennis           = round(sigma2_dennis, 5),
      tmax                    = win_yrs,
      surv_note               = ifelse(is.null(sp_params$surv_note), "", sp_params$surv_note),
      bs_source               = bs_p$source,
      trend_method            = if (!is.null(trend)) trend$family else "insufficient data",
      trend_n_years           = if (!is.null(trend)) trend$n_years else NA,
      recent_window           = if (!is.null(trend_recent)) trend_recent$window_years else NA,
      stringsAsFactors        = FALSE
    )
  }

  # Decline probability plot
  if (current_N > 0) {
    plot_data <- bind_rows(all_curves) %>% filter(Species == sp_name, Series == ser_name)
    p <- ggplot(plot_data, aes(x = Years_ahead, y = Prob_decline30,
                               colour = Scenario, linetype = Scenario)) +
      geom_line(linewidth = 1) +
      scale_colour_manual(values = c("Demographic" = "steelblue", "Count trend" = "darkorange")) +
      geom_hline(yintercept = c(0.10, 0.50), linetype = "dashed", colour = "grey50") +
      scale_y_continuous(limits = c(0, 1)) +
      labs(
        title    = paste(sp_name, "|", ser_name),
        subtitle = sprintf("current N=%g  sigma2=%.3f  SE(r)=%.3f  validation: %s  headline scenario: %s",
                           current_N, sigma2, se_r, validation, headline_scen),
        x        = "Years ahead",
        y        = "Probability of a 30% or greater decline",
        colour   = "r source", linetype = "r source"
      ) +
      theme_minimal(base_size = 11) +
      theme(legend.position = "bottom")

    fname <- file.path(plot_dir, paste0(gsub("[^A-Za-z0-9]", "_", sp_name), "_",
                                        gsub("[^A-Za-z0-9]", "_", ser_name), ".png"))
    ggsave(fname, plot = p, width = 8, height = 5, dpi = 150)
  }
}


# Save ----

summary_df <- bind_rows(all_summary)

# write_excel_csv adds a byte-order mark so Excel reads the text properly
write_excel_csv(summary_df,             file.path(out_dir, "pva_summary.csv"))
write_excel_csv(bind_rows(all_curves),  file.path(out_dir, "pva_all_curves.csv"))
write_excel_csv(bind_rows(all_params),  file.path(out_dir, "pva_params_used.csv"))

summary_df %>%
  dplyr::select(Species, Series, Scenario, Headline, Validation, r, r_SE, sigma2,
                Current_N, P_decline30, P_decline30_10yr, Fav_status, PVA_status,
                RW_trend_status, LOAC_status) %>%
  as.data.frame() %>%
  print(width = 220)


# Status chart (Figure 5) ----
# Annual % change and 95% CI for the headline row of each population, plus
# the curlew wintering index if the curlew script has been run

font_add("Adelle",
         regular    = file.path(font_dir, "Adelle_Reg.otf"),
         bold       = file.path(font_dir, "Adelle_Bold.otf"),
         italic     = file.path(font_dir, "Adelle_Italic.otf"),
         bolditalic = file.path(font_dir, "Adelle_BoldItalic.otf"))
showtext_auto()
showtext_opts(dpi = 300)

STATUS_COLS <- c(
  "Favourable (very confident)"       = "#4D9D34",
  "Favourable (somewhat confident)"   = "#BCCF1C",
  "Favourable (uncertain)"            = "#DAE59F",
  "Unfavourable (uncertain)"          = "#FED995",
  "Unfavourable (somewhat confident)" = "#F8AB16",
  "Unfavourable (very confident)"     = "#E9511D",
  "Not assessed"                      = "#9E9E9E"
)
STATUS_ORDER <- names(STATUS_COLS)

chart_cols <- c("Species", "Series", "ann_pct_chg", "CI_lower_pct", "CI_upper_pct", "Fav_status")
chart_data <- summary_df %>% filter(Headline) %>% dplyr::select(all_of(chart_cols))
if (file.exists(curlew_file)) {
  chart_data <- bind_rows(chart_data,
                          read_csv(curlew_file, show_col_types = FALSE) %>% dplyr::select(all_of(chart_cols)))
}

chart_data <- chart_data %>%
  mutate(
    label = case_when(
      Species == "Northern Gannet" ~ paste0("Gannet\n(", Series, ")"),
      Species == "Lesser Black-backed Gull" & Series == "Alderney" ~ "LBB Gull\n(mainland)",
      Species == "Lesser Black-backed Gull" & Series == "Burhou"   ~ "LBB Gull\n(Burhou)",
      Species == "Great Black-backed Gull" ~ "GBB Gull",
      Species == "European Shag"           ~ "Shag",
      Species == "Northern Fulmar"         ~ "Fulmar",
      Species == "Atlantic Puffin"         ~ "Puffin",
      TRUE                                 ~ Species
    ),
    Status_f  = factor(Fav_status, levels = STATUS_ORDER),
    # CIs clipped to +-20% so the wide LBB Gull (mainland) CI doesn't squash the rest
    ci_lo_clip = pmax(CI_lower_pct, -20),
    ci_hi_clip = pmin(CI_upper_pct,  20),
    has_trend  = !is.na(ann_pct_chg)
  ) %>%
  # favourable to unfavourable, then by trend within each status
  arrange(Status_f, desc(ann_pct_chg)) %>%
  mutate(label = factor(label, levels = rev(unique(label))))

chart_font <- function(size) element_text(size = size, colour = "black", family = "Adelle", face = "bold")

p_status <- ggplot(chart_data, aes(x = ann_pct_chg, y = label, fill = Status_f)) +
  geom_col(data = filter(chart_data, has_trend), width = 0.65, colour = NA) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 1.0) +
  geom_errorbar(data = filter(chart_data, has_trend),
                aes(xmin = ci_lo_clip, xmax = ci_hi_clip), orientation = "y",
                width = 0.35, linewidth = 1.0, colour = "black") +
  geom_text(data = filter(chart_data, !has_trend),
            aes(x = 0, label = "insufficient data"),
            colour = STATUS_COLS[["Not assessed"]], size = 3, hjust = 0.5, fontface = "italic") +
  geom_text(data = filter(chart_data, !is.na(CI_upper_pct) & CI_upper_pct > 20),
            aes(x = 20, label = paste0("+", round(CI_upper_pct), "%→")),
            colour = "black", size = 5.0, hjust = 0, nudge_x = 0.3) +
  scale_fill_manual(
    values = STATUS_COLS,
    breaks = STATUS_ORDER[STATUS_ORDER != "Not assessed"],
    name   = NULL,
    guide  = guide_legend(ncol = 1, byrow = TRUE,
                          keywidth = unit(1, "cm"), keyheight = unit(1, "cm"))
  ) +
  scale_x_continuous(
    breaks = seq(-20, 20, by = 5),
    labels = function(x) paste0(ifelse(x > 0, "+", ""), x, "%"),
    limits = c(-22, 22),
    expand = c(0, 0),
    name   = "Percentage change"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid            = element_blank(),
    axis.line             = element_line(colour = "black", linewidth = 1.0),
    axis.ticks            = element_line(colour = "black", linewidth = 0.8),
    axis.ticks.length     = unit(0.2, "cm"),
    axis.text.y           = element_text(size = 30, lineheight = 1.1, colour = "black",
                                         family = "Adelle", face = "bold"),
    axis.text.x           = chart_font(30),
    axis.title.x          = element_text(size = 30, colour = "black", family = "Adelle",
                                         face = "bold", margin = margin(t = 10)),
    axis.title.y          = element_blank(),
    legend.position       = c(0.65, 0.04),
    legend.justification  = c(0, 0),
    legend.background     = element_rect(fill = "white", colour = "white", linewidth = 0.4),
    legend.box.background = element_rect(fill = "white", colour = NA),
    legend.text           = chart_font(30),
    legend.margin         = margin(6, 8, 6, 8),
    plot.margin           = margin(t = 5, r = 25, b = 5, l = 5)
  )

ggsave(file.path(plot_dir, "seabird_status_chart.png"), p_status,
       width = 25, height = 19.2, units = "in", dpi = 300, bg = "white")

showtext_auto(FALSE)
