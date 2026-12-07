# How often could a wreck like the 2014 one hit the Burhou puffin colony
# before a 30% decline becomes likely? Stage-structured projection with
# simulated wrecks, set up to match seabird_pva.R. Also draws the burrow and
# raft counts chart (Figure 7). Run from seabirds/ after seabird_pva.R.

library(dplyr)
library(readr)
library(ggplot2)
library(scales)
library(sysfonts)
library(showtext)

# Paths - edit before running ----
root          <- "."                     # folder containing data/
counts_file   <- file.path(root, "data", "pva_input_counts_corrected.csv")
prod_file     <- file.path(root, "data", "pva_input_productivity_corrected.csv")
aob_raft_file <- file.path(root, "data", "puffin_burhou_aob_raft.csv")
out_dir       <- file.path(root, "out")
pva_file      <- file.path(out_dir, "pva_summary.csv")   # from seabird_pva.R
font_dir      <- "path/to/fonts/Adelle"  # Adelle is a licensed font, not included

# Settings ----
N_REPS          <- 5000
N_BOOT          <- 20000
WRECK_PROB_GRID <- seq(0, 0.25, by = 0.01)
# "headline" tops the process variance up to seabird_pva.R's headline sigma2,
# "vitalrate" uses vital-rate variation only (the optimistic sensitivity)
SIGMA2_MODE     <- "headline"
INCLUDE_R_SE    <- TRUE   # carry the uncertainty in r into the decline probability

set.seed(42)


# Vital rates ----
# Same puffin values as seabird_pva.R (NE Seabird PVA Tool lookup). Rates with
# an SD are drawn from a Beta distribution every year, since the lookup SDs
# are year-to-year variation. The 0-3 class has no SD so stays fixed.

beta_from_mean_sd <- function(mean, sd) {
  common <- mean * (1 - mean) / sd^2 - 1
  c(alpha = mean * common, beta = (1 - mean) * common)
}

adult_prior <- beta_from_mean_sd(0.907, 0.083)

juv_specs <- list(                 # ages 0-1 to 4-5, AFB = 5
  list(mean = 0.892, sd = NA),
  list(mean = 0.892, sd = NA),
  list(mean = 0.892, sd = NA),
  list(mean = 0.760, sd = 0.093),
  list(mean = 0.805, sd = 0.083)
)
n_juv      <- length(juv_specs)
juv_mean   <- sapply(juv_specs, `[[`, "mean")
juv_fixed  <- sapply(juv_specs, function(s) is.na(s$sd))
juv_priors <- lapply(juv_specs, function(s)
  if (is.na(s$sd)) c(alpha = NA, beta = NA) else beta_from_mean_sd(s$mean, s$sd))
alpha_juv  <- sapply(juv_priors, `[`, "alpha")
beta_juv   <- sapply(juv_priors, `[`, "beta")

# Breeding success is resampled each year from the observed values
prod_pool <- read_csv(prod_file, show_col_types = FALSE) %>%
  filter(Prod_key == "Puffin", Used, !is.na(BS)) %>%
  pull(BS)


# Values from seabird_pva.R ----

pva_summary <- read_csv(pva_file, show_col_types = FALSE) %>% filter(Species == "Atlantic Puffin")
row_demog   <- pva_summary %>% filter(Scenario == "Demographic")
row_count   <- pva_summary %>% filter(Scenario == "Count trend")
row_head    <- pva_summary %>% filter(Headline)

current_N       <- row_demog$Current_N[1]
tmax            <- row_demog$Assessment_yrs[1]
target_lambda   <- exp(row_count$r[1])
headline_scen   <- row_head$Scenario[1]
sigma2_headline <- row_head$sigma2[1]
sigma2_vr       <- row_head$sigma2_vitalrate[1]
r_SE            <- row_head$r_SE[1]
p_decline_pva   <- row_head$P_decline30[1]

# The stage model's own variation matches the vital-rate sigma2, so the
# difference is added as extra environmental variance. The count-based sigma2
# already includes the 2013-15 wreck, so with simulated wrecks on top it's
# partly counted twice (precautionary).
sigma2_extra <- if (SIGMA2_MODE == "headline") max(0, sigma2_headline - sigma2_vr) else 0
r_SE_use     <- if (INCLUDE_R_SE) r_SE else 0


# Wreck severity ----
# 2013-2015 change compared with bootstrapped two-year changes from years
# without a wreck, then a Beta distribution fitted for the simulation

combined_N <- read_csv(counts_file, show_col_types = FALSE) %>%
  filter(Species == "Atlantic Puffin", Series == "Combined (AOB + Raft, Burhou)") %>%
  transmute(Year = as.integer(Year), N = Count) %>%
  arrange(Year)
years_present <- combined_N$Year
N_lookup      <- setNames(combined_N$N, combined_N$Year)

wreck_years <- c(2013, 2014, 2015)
windows <- data.frame(y0 = years_present - 2, y1 = years_present) %>%
  filter(y0 %in% years_present) %>%
  mutate(ratio = N_lookup[as.character(y1)] / N_lookup[as.character(y0)],
         touches_wreck = (y0 %in% wreck_years) | (y1 %in% wreck_years) | ((y0 + 1) %in% wreck_years))
normal_windows <- windows %>% filter(!touches_wreck) %>% pull(ratio)
actual_ratio   <- N_lookup["2015"] / N_lookup["2013"]

mortality_draws <- 1 - actual_ratio / sample(normal_windows, N_BOOT, replace = TRUE)
mort_trunc <- pmax(mortality_draws, 0)
mu_mort    <- max(0.001, mean(mort_trunc))
var_mort   <- var(mort_trunc)
if (mu_mort * (1 - mu_mort) <= var_mort) var_mort <- 0.9 * mu_mort * (1 - mu_mort)
common           <- mu_mort * (1 - mu_mort) / var_mort - 1
wreck_beta_alpha <- mu_mort * common
wreck_beta_beta  <- (1 - mu_mort) * common


# Stage matrix ----
# J1-J4 are pre-breeders aged 1-4 and A the breeders:
#   J1[t+1] = A[t] * prod[t] * 0.5 * phi_juv[1]
#   J2-J4 move up a stage each year
#   A[t+1]  = A[t] * phi_ad + J4[t] * phi_juv[5]
# Same life cycle as lambda_from_rates() in seabird_pva.R. A wreck that hits
# pre-breeders shows up as a recruitment gap about 4 years later, which a
# single-rate model can't capture.

mean_phi_ad <- unname(adult_prior["alpha"] / (adult_prior["alpha"] + adult_prior["beta"]))
mean_prod   <- mean(prod_pool)

stage_matrix <- function(imm) {
  L <- matrix(0, nrow = 5, ncol = 5)
  L[1, 5] <- mean_prod * 0.5 * juv_mean[1]
  L[2, 1] <- juv_mean[2]
  L[3, 2] <- juv_mean[3]
  L[4, 3] <- juv_mean[4]
  L[5, 4] <- juv_mean[5]
  L[5, 5] <- mean_phi_ad + imm
  L
}
dom_lambda   <- function(L) max(Re(eigen(L)$values))
stoch_lambda <- function(L) exp(log(dom_lambda(L)) - sigma2_vr / 2)

# Immigration is only added where seabird_pva.R falls back on the count trend
# (demographic model not validated), sized so the stochastic growth rate
# matches it (Abadi et al. 2010, Schaub & Abadi 2011). Puffin is validated, so
# it's zero.
immigration_rate <- if (headline_scen != "Count trend" || stoch_lambda(stage_matrix(0)) >= target_lambda) 0 else
  uniroot(function(i) stoch_lambda(stage_matrix(i)) - target_lambda, c(0, 1))$root

# Start from the stable stage distribution, scaled to the current breeders
eig         <- eigen(stage_matrix(immigration_rate))
stable_dist <- Re(eig$vectors[, which.max(Re(eig$values))])
stable_dist <- stable_dist / stable_dist[5]
init_stage  <- function(A0) A0 * stable_dist


# Projection ----
# Chance that breeders end up 30% or more below the current count after
# tmax years (and after 10). Wrecks kill the same share of every stage.
# "random" timing draws a wreck independently each year, so wrecks can
# bunch up. "regular" spaces them evenly at the same average rate. Laurenson
# et al. (2025) found the gap between storms mattered for Skomer puffins.

simulate_decline_stage <- function(A0, wreck_prob, NReps, tmax,
                                   timing = c("random", "regular")) {
  timing <- match.arg(timing)
  N <- matrix(rep(init_stage(A0), NReps), nrow = 5, ncol = NReps)

  # One growth-rate offset per replicate for the uncertainty in r
  delta  <- rnorm(NReps, 0, r_SE_use)
  p_10yr <- NA_real_
  period <- if (wreck_prob > 0) round(1 / wreck_prob) else Inf

  for (t in seq_len(tmax)) {
    if (wreck_prob <= 0) {
      is_wreck <- rep(FALSE, NReps)
    } else if (timing == "random") {
      is_wreck <- runif(NReps) < wreck_prob
    } else {
      is_wreck <- rep((t %% period) == 0, NReps)
    }
    sev <- rbeta(NReps, wreck_beta_alpha, wreck_beta_beta)
    N   <- sweep(N, 2, ifelse(is_wreck, 1 - sev, 1), `*`)

    prod_t  <- sample(prod_pool, NReps, replace = TRUE)
    phi_ad  <- rbeta(NReps, adult_prior["alpha"], adult_prior["beta"])
    phi_juv <- sapply(seq_len(n_juv), function(i)
      if (juv_fixed[i]) rep(juv_mean[i], NReps) else rbeta(NReps, alpha_juv[i], beta_juv[i]))

    J1 <- N[5, ] * prod_t * 0.5 * phi_juv[, 1]
    J2 <- N[1, ] * phi_juv[, 2]
    J3 <- N[2, ] * phi_juv[, 3]
    J4 <- N[3, ] * phi_juv[, 4]
    A  <- N[5, ] * phi_ad + N[4, ] * phi_juv[, 5] + N[5, ] * immigration_rate

    # r uncertainty and extra variance, mean zero on the log scale
    env <- exp(delta + rnorm(NReps, 0, sqrt(sigma2_extra)))
    N   <- sweep(rbind(J1, J2, J3, J4, A), 2, env, `*`)

    if (t == 10) p_10yr <- mean(N[5, ] <= 0.70 * A0)
  }
  c(P_decline30 = mean(N[5, ] <= 0.70 * A0), P_decline30_10yr = p_10yr)
}

threshold_df <- bind_rows(lapply(WRECK_PROB_GRID, function(wp) {
  bind_rows(lapply(c("random", "regular"), function(tm) {
    p <- simulate_decline_stage(current_N, wp, N_REPS, tmax, timing = tm)
    data.frame(
      timing            = tm,
      wreck_probability = wp,
      mean_gap_years    = if (wp > 0) 1 / wp else NA_real_,
      P_decline30       = p[["P_decline30"]],
      P_decline30_10yr  = p[["P_decline30_10yr"]],
      current_N         = current_N
    )
  }))
}))
write_csv(threshold_df, file.path(out_dir, "puffin_wreck_frequency_threshold.csv"))


# Report numbers ----
# Lowest wreck rate where a 30% decline becomes possible (10%) or more likely
# than not (50%), given as the average gap in years

crit_at <- function(tm, p) {
  hit <- threshold_df %>% filter(timing == tm, P_decline30 >= p)
  if (nrow(hit) > 0) min(hit$wreck_probability) else NA
}
gap    <- function(x) if (!is.na(x)) round(1 / x) else NA
row_at <- function(tm, wp) threshold_df %>% filter(timing == tm, abs(wreck_probability - wp) < 1e-9)

historic_rate <- 1 / 20   # one wreck in the 20 years 2006-2025

headline <- data.frame(
  quantity = c(
    "current_population_pairs",
    "wreck_severity_median_pct", "wreck_severity_90CI_low_pct", "wreck_severity_90CI_high_pct",
    "p_decline30_no_wrecks_pct",
    "p_decline30_no_wrecks_seabird_pva_pct",
    "p_decline30_10yr_no_wrecks_pct",
    "p_decline30_at_historic_rate_pct",
    "p_decline30_at_historic_rate_regular_pct",
    "gap_years_decline_possible_random",  "gap_years_decline_possible_regular",
    "gap_years_decline_likely_random",    "gap_years_decline_likely_regular",
    "immigration_calibration_pct_per_year"
  ),
  value = c(
    current_N,
    round(median(mortality_draws) * 100, 1),
    round(quantile(mortality_draws, 0.05) * 100, 1),
    round(quantile(mortality_draws, 0.95) * 100, 1),
    round(row_at("random", 0)$P_decline30 * 100, 1),
    round(p_decline_pva * 100, 1),
    round(row_at("random", 0)$P_decline30_10yr * 100, 1),
    round(row_at("random",  round(historic_rate, 2))$P_decline30 * 100, 1),
    round(row_at("regular", round(historic_rate, 2))$P_decline30 * 100, 1),
    gap(crit_at("random", 0.10)), gap(crit_at("regular", 0.10)),
    gap(crit_at("random", 0.50)), gap(crit_at("regular", 0.50)),
    round(immigration_rate * 100, 1)
  )
)
write_csv(headline, file.path(out_dir, "puffin_headline_summary.csv"))
print(headline)


# Burrow and raft counts chart (Figure 7) ----

font_add("Adelle",
         regular    = file.path(font_dir, "Adelle_Reg.otf"),
         bold       = file.path(font_dir, "Adelle_Bold.otf"),
         italic     = file.path(font_dir, "Adelle_Italic.otf"),
         bolditalic = file.path(font_dir, "Adelle_BoldItalic.otf"))
showtext_auto()
showtext_opts(dpi = 300)

aob_raft <- read_csv(aob_raft_file, show_col_types = FALSE)

p_counts <- ggplot(aob_raft, aes(x = year, y = count, colour = method)) +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(values = c(AOB = "#1674BA", Raft = "#4C9A8E"),
                      labels = c(AOB = "AOB (apparently occupied burrows)", Raft = "Raft count")) +
  geom_vline(xintercept = 2014, linetype = "dashed", colour = "firebrick", alpha = 0.7) +
  scale_x_continuous(breaks = seq(2005, 2025, by = 5), limits = c(2005, 2026)) +
  scale_y_continuous(name = "Breeding pairs", labels = comma,
                     limits = c(0, 350), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, colour = NULL) +
  theme_classic(base_size = 18, base_family = "Adelle") +
  theme(
    plot.background        = element_rect(fill = "white", colour = NA),
    panel.background       = element_rect(fill = "white", colour = NA),
    axis.line              = element_line(colour = "black", linewidth = 0.9),
    axis.ticks             = element_line(colour = "black", linewidth = 0.7),
    axis.ticks.length      = unit(6, "pt"),
    axis.text.x            = element_text(colour = "black", size = 18, face = "bold", margin = margin(t = 6)),
    axis.text.y            = element_text(colour = "black", size = 18, face = "bold", margin = margin(r = 6)),
    axis.title.y           = element_text(face = "bold", colour = "black", margin = margin(r = 10)),
    legend.position        = "inside",
    legend.position.inside = c(0.98, 0.02),   # bottom right, clear of the wreck line
    legend.justification   = c(1, 0),
    legend.direction       = "vertical",
    legend.text            = element_text(face = "bold"),
    legend.background      = element_rect(fill = NA, colour = NA),
    legend.key             = element_rect(fill = NA, colour = NA),
    legend.key.size        = unit(1, "lines")
  )

ggsave(file.path(out_dir, "puffin_population_counts.png"), p_counts,
       width = 10, height = 6, dpi = 300, bg = "white")

showtext_auto(FALSE)
