# Moth species trends, favourable status and community indicator for Alderney,
# 2022 onwards, using TRIM (rtrim). Reads the light trap records, the species
# inclusion list and the residency traits, and writes species and community
# trend tables plus the community indicator chart (Figure 2).

library(dplyr)
library(lubridate)
library(data.table)
library(ggplot2)
library(rtrim)
library(sysfonts)
library(showtext)

# Paths - edit before running ----
root        <- "."                     # folder containing raw/ and favourable status/
traps_file  <- file.path(root, "raw", "consistent_traps_corrected.csv")
incl_file   <- file.path(root, "raw", "species_inclusion_decisions.csv")
traits_file <- file.path(root, "favourable status", "species_ecological_traits_updated.csv")
out_dir     <- file.path(root, "out")
font_dir    <- "path/to/fonts/Adelle"  # Adelle is a licensed font, not included

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

source("workshop_functions.R")


# Favourable status ----
# Rates are annual multipliers (1 = stable), with the +-5%/yr confidence band
# from the favourable status framework.

assess_fav_status <- function(rate_lt, rate_lt_low, rate_lt_upp) {
  dplyr::case_when(
    rate_lt_low > 1.0                  ~ "Favourable (very confident)",
    rate_lt >= 1 & rate_lt_low > 0.95  ~ "Favourable (somewhat confident)",
    rate_lt >= 1                       ~ "Favourable (uncertain)",
    rate_lt_upp < 1.0                  ~ "Unfavourable (very confident)",
    rate_lt_upp <= 1.05                ~ "Unfavourable (somewhat confident)",
    TRUE                               ~ "Unfavourable (uncertain)"
  )
}

iucn_threshold <- 0.70^(1 / 10)   # 30% decline over 10 years (IUCN VU A4)


# Settings ----
# 2021 only had one trap site and a fraction of the trapping effort, so the
# series starts in 2022 when both sites were running.

PRIMARY_START_YEAR <- 2022L

# A species needs records in at least 2 years and at least 2 individuals in
# total. TRIM copes with zeros fine, but a trend off one year means nothing.
MIN_YEARS_WITH_DATA <- 2
MIN_TOTAL_COUNT     <- 2


# Data ----

df_raw <- read.csv(traps_file)

# The two trap sites used from 2022. Records are snapped to the nearest one.
CANONICAL_SITES <- list(
  Au_Soleil  = c(lat = 49.714, lon = -2.200),
  Essex_Farm = c(lat = 49.719, lon = -2.177)
)

parse_coord <- function(s) {
  rx <- "([0-9]+\\.?[0-9]*)([NS])\\s+([0-9]+\\.?[0-9]*)([EW])"
  m  <- regmatches(s, regexec(rx, s))[[1]]
  if (!length(m)) return(c(NA_real_, NA_real_))
  lat <- as.numeric(m[2]) * ifelse(m[3] == "S", -1, 1)
  lon <- as.numeric(m[4]) * ifelse(m[5] == "W", -1, 1)
  c(lat, lon)
}

haversine_m <- function(lat1, lon1, lat2, lon2) {
  R    <- 6371000
  phi1 <- lat1 * pi / 180; phi2 <- lat2 * pi / 180
  dphi <- (lat2 - lat1) * pi / 180
  dlam <- (lon2 - lon1) * pi / 180
  a    <- sin(dphi / 2)^2 + cos(phi1) * cos(phi2) * sin(dlam / 2)^2
  2 * R * asin(sqrt(a))
}

moth_coords   <- df_raw$Coords.[df_raw$Species.group == "insect - moth"]
unique_coords <- sort(unique(moth_coords[!is.na(moth_coords) & moth_coords != ""]))
cp            <- t(sapply(unique_coords, parse_coord))

assign_site <- function(lat, lon) {
  dists <- sapply(CANONICAL_SITES, function(s) haversine_m(lat, lon, s[["lat"]], s[["lon"]]))
  names(dists)[which.min(dists)]
}

coord_site_id <- setNames(mapply(assign_site, cp[, 1], cp[, 2]), unique_coords)

df_all <-
  df_raw %>%
  dplyr::rename(SPECIES = Species, DATE = Date) %>%
  dplyr::filter(
    Species.group == "insect - moth",
    !is.na(Count),
    Count != ""
  ) %>%
  dplyr::mutate(
    SPECIES = sub("^(\\w)", "\\U\\1", tolower(SPECIES), perl = TRUE),
    SITE_ID = coord_site_id[Coords.],
    DATE    = as.Date(DATE, format = "%d/%m/%Y"),
    COUNT   = as.numeric(Count),
    YEAR    = lubridate::year(DATE),
    MONTH   = lubridate::month(DATE)
  ) %>%
  dplyr::filter(!is.na(COUNT), COUNT > 0)

# MV light and Robinson traps only (the Skinner trap catches differently)
df_mv <- dplyr::filter(df_all, Method %in% c("MV light", "Robinson"))

# Last year with real records. Using today's year instead adds an empty
# final year that breaks every TRIM fit.
MAX_YEAR <- min(lubridate::year(Sys.Date()),
                max(df_mv$YEAR[df_mv$YEAR >= PRIMARY_START_YEAR], na.rm = TRUE))

synonym_map <- c(
  "Patania ruralis"                  = "Pleuroptya ruralis",
  "Bryopsis muralis"                 = "Nyctobrya muralis",
  "Ectropis crepuscularia"           = "Ectropis sp.",
  "Ectropis bistortata"              = "Ectropis sp.",
  "Protodeltote pygarga"             = "Deltote pygarga",
  "Anchoscelis lunosa"               = "Omphaloscelis lunosa",
  "Acronicta tridens/psi"            = "Acronicta psi/tridens",
  "Xanthorhoe spadicearia/ferrugata" = "Xanthorhoe spadicearia",
  "Hoplodrina blanda"                = "Hoplodrina octogenaria/blanda",
  "Hoplodrina octogenaria"           = "Hoplodrina octogenaria/blanda",
  "Noctua janthina"                  = "Noctua janthe",
  "Hadena perplexa capsophila"       = "Hadena perplexa"
)
df_mv <- df_mv %>% dplyr::mutate(SPECIES = dplyr::recode(SPECIES, !!!synonym_map))

# Trapping season is March to November
df <-
  df_mv %>%
  dplyr::filter(
    YEAR  >= PRIMARY_START_YEAR, YEAR <= MAX_YEAR,
    MONTH >= 3, MONTH <= 11
  )

message(sprintf("%d-%d: %d records, sites: %s",
                PRIMARY_START_YEAR, MAX_YEAR, nrow(df),
                paste(sort(unique(df$SITE_ID)), collapse = ", ")))

inclusion    <- read.csv(incl_file, stringsAsFactors = FALSE)
candidate_sp <- inclusion$SPECIES[inclusion$decision %in% c("KEEP", "USER_CHECK")]


# Annual counts per species ----

ann_counts <-
  df %>%
  dplyr::filter(SPECIES %in% candidate_sp) %>%
  dplyr::group_by(SPECIES, SITE_ID, YEAR) %>%
  dplyr::summarize(COUNT = sum(COUNT, na.rm = TRUE), .groups = "drop")

site_year_grid <- expand.grid(
  SITE_ID = names(CANONICAL_SITES),
  YEAR    = PRIMARY_START_YEAR:MAX_YEAR,
  stringsAsFactors = FALSE
)

sp_data_check <-
  ann_counts %>%
  dplyr::group_by(SPECIES) %>%
  dplyr::summarize(
    n_years_present = dplyr::n_distinct(YEAR[COUNT > 0]),
    total_count     = sum(COUNT),
    .groups = "drop"
  ) %>%
  dplyr::filter(n_years_present >= MIN_YEARS_WITH_DATA, total_count >= MIN_TOTAL_COUNT)

modellable_sp <- sp_data_check$SPECIES
message(sprintf("%d of %d candidate species have enough data to fit",
                length(modellable_sp), length(candidate_sp)))


# TRIM models per species ----
# Model A (one slope for the whole period) gives the trend and its CI.
# Model B (a free effect for every year) gives the annual index for the
# community indicator. Overdispersion and serial correlation are fixed rather
# than estimated, as 2 sites x 4 years leaves too few df.

species_trend_list <- list()
species_index_list <- list()

B <- 200   # simulated draws per species for the indicator CI

# Seed once, not per species, so each species gets its own draws
set.seed(896698)

for (sp in modellable_sp) {

  sp_grid <-
    site_year_grid %>%
    dplyr::left_join(ann_counts %>% dplyr::filter(SPECIES == sp),
                     by = c("SITE_ID", "YEAR")) %>%
    dplyr::mutate(COUNT = ifelse(is.na(COUNT), 0, COUNT))

  # Drop empty years at either end. TRIM can't estimate a year effect for a
  # boundary year with zero across both sites.
  yearly_totals   <- sp_grid %>% dplyr::group_by(YEAR) %>% dplyr::summarize(tot = sum(COUNT), .groups = "drop")
  years_with_data <- yearly_totals$YEAR[yearly_totals$tot > 0]
  if (length(years_with_data) < 2) next
  yr_lo <- min(years_with_data); yr_hi <- max(years_with_data)
  sp_grid <- sp_grid %>% dplyr::filter(YEAR >= yr_lo, YEAR <= yr_hi)

  trim_data <- data.frame(
    site  = factor(sp_grid$SITE_ID),
    time  = as.integer(sp_grid$YEAR - yr_lo + 1L),   # TRIM wants 1..n
    count = as.integer(round(sp_grid$COUNT))
  )

  # Model A: linear trend (changepoints = 1 is just the baseline)
  mod_trend <- tryCatch(
    rtrim::trim(count ~ site + time, data = trim_data,
                model = 2, changepoints = 1,
                serialcor = FALSE, overdisp = FALSE),
    error = function(e) e
  )
  if (inherits(mod_trend, "error")) {
    message(sprintf("  %s: trend model failed (%s), skipped", sp, mod_trend$message))
    next
  }

  slope <- tryCatch(rtrim::overall(mod_trend)$slope, error = function(e) NULL)
  if (is.null(slope) || is.na(slope$add[1])) next

  species_trend_list[[sp]] <- data.frame(
    SPECIES     = sp,
    data_from   = yr_lo,
    data_to     = yr_hi,
    data_nyears = sp_data_check$n_years_present[sp_data_check$SPECIES == sp],
    rate_lt     = exp(slope$add[1]),
    rate_lt_low = exp(slope$add[1] - 1.96 * slope$se_add[1]),
    rate_lt_upp = exp(slope$add[1] + 1.96 * slope$se_add[1])
  )

  # Model B: year effects
  mod_index <- tryCatch(
    rtrim::trim(count ~ site + time, data = trim_data,
                model = 2, changepoints = "all",
                serialcor = FALSE, overdisp = FALSE),
    error = function(e) e
  )
  if (inherits(mod_index, "error")) {
    message(sprintf("  %s: index model failed (%s), left out of the indicator", sp, mod_index$message))
    next
  }

  idx     <- rtrim::index(mod_index, "both")
  idx_raw <- data.frame(YEAR = yr_lo + idx$time - 1L, INDEX = idx$fitted, SE = idx$se_fit)

  # Simulate B lognormal draws per year from TRIM's SE, in the same shape as
  # bootstrap replicates so the indicator functions can use them as they are.
  # The exact lognormal sigma is used rather than SE/INDEX, which blows up
  # for years with an index near zero, and it's capped at 1.5 as a backstop.
  log_idx <- log(pmax(idx_raw$INDEX, 1e-6))
  cv      <- idx_raw$SE / pmax(idx_raw$INDEX, 1e-6)
  se_log  <- pmin(sqrt(log(1 + cv^2)), 1.5)

  draws <- sapply(seq_len(nrow(idx_raw)), function(i) {
    rnorm(B, mean = log_idx[i], sd = se_log[i])
  })

  # log10 index centred on 2, as in rbms
  mk_trmobs <- function(log_vals) {
    l10 <- log_vals / log(10)
    l10 - mean(l10, na.rm = TRUE) + 2
  }

  point_row <- data.frame(SPECIES = sp, M_YEAR = idx_raw$YEAR, BOOTi = 0,
                          TRMOBS = mk_trmobs(log_idx))
  boot_rows <- do.call(rbind, lapply(seq_len(B), function(b) {
    data.frame(SPECIES = sp, M_YEAR = idx_raw$YEAR, BOOTi = b,
               TRMOBS = mk_trmobs(draws[b, ]))
  }))

  species_index_list[[sp]] <- rbind(point_row, boot_rows)
}

message(sprintf("Trend fitted for %d species, index for %d",
                length(species_trend_list), length(species_index_list)))


# Species trends and status ----

sp_trends_all <- do.call(rbind, species_trend_list)
sp_trends_all <- trend_class_func(sp_trends_all, tcol = "TrendClass_lt")
sp_trends_all$Fav_status  <- assess_fav_status(sp_trends_all$rate_lt, sp_trends_all$rate_lt_low, sp_trends_all$rate_lt_upp)
sp_trends_all$IUCN_breach <- sp_trends_all$rate_lt_low <= iucn_threshold

eco_traits       <- read.csv(traits_file, stringsAsFactors = FALSE)
sp_trends_traits <- merge(sp_trends_all, eco_traits, by.x = "SPECIES", by.y = "Species", all.x = TRUE)

write.csv(sp_trends_traits, file.path(out_dir, "moth_species_trends.csv"), row.names = FALSE)

print(table(sp_trends_traits$TrendClass_lt, sp_trends_traits$Residency, useNA = "ifany"))


# Key species ----
# Most of the 8 key species don't have enough records yet. They're listed
# as "Cannot assess" for now and get a trend and plot as soon as they clear
# the minimum-data bar above.

focal_species <- c(
  "Arctia caja",
  "Ceramica pisi",
  "Amphipyra tragopoginis",
  "Euxoa nigricans",
  "Diloba caeruleocephala",
  "Tholera cespitis",
  "Dasypolia templi",
  "Melanchra persicariae"
)

focal_modelled     <- focal_species[focal_species %in% sp_trends_traits$SPECIES]
focal_not_modelled <- focal_species[!focal_species %in% sp_trends_traits$SPECIES]

focal_status <-
  sp_trends_traits[sp_trends_traits$SPECIES %in% focal_modelled,
                   c("SPECIES", "data_from", "data_to", "data_nyears",
                     "rate_lt", "rate_lt_low", "rate_lt_upp",
                     "TrendClass_lt", "Fav_status", "IUCN_breach")]

if (length(focal_not_modelled) > 0) {
  focal_status <- rbind(
    focal_status,
    data.frame(
      SPECIES = focal_not_modelled, data_from = NA, data_to = NA, data_nyears = NA,
      rate_lt = NA, rate_lt_low = NA, rate_lt_upp = NA,
      TrendClass_lt = "Insufficient data", Fav_status = "Cannot assess", IUCN_breach = NA
    )
  )
}
focal_status <- focal_status[match(focal_species, focal_status$SPECIES), ]

print(focal_status, row.names = FALSE)
write.csv(focal_status, file.path(out_dir, "moth_key_species_status.csv"), row.names = FALSE)

# Index plot for each key species that could be modelled, with the 95%
# interval from the simulated draws
species_trend_plot <- function(sp) {
  draws <- species_index_list[[sp]]
  if (is.null(draws)) return(NULL)

  ci <-
    draws[draws$BOOTi > 0, ] %>%
    dplyr::group_by(M_YEAR) %>%
    dplyr::summarize(
      LOWER = quantile(TRMOBS, 0.025, na.rm = TRUE),
      UPPER = quantile(TRMOBS, 0.975, na.rm = TRUE),
      .groups = "drop"
    )
  plot_df <- merge(draws[draws$BOOTi == 0, c("M_YEAR", "TRMOBS")], ci, by = "M_YEAR")

  row   <- sp_trends_traits[sp_trends_traits$SPECIES == sp, ]
  label <- paste0("Trend: ", row$TrendClass_lt[1], "\n", row$Fav_status[1])

  ggplot(plot_df, aes(M_YEAR, TRMOBS)) +
    geom_hline(yintercept = 2, linetype = "dashed", colour = "grey50", linewidth = 1.5) +
    geom_ribbon(aes(ymin = LOWER, ymax = UPPER), alpha = 0.25, fill = "steelblue") +
    geom_line(linewidth = 1.5) +
    geom_point(size = 3) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "red", linewidth = 1.5) +
    annotate("text", x = max(plot_df$M_YEAR), y = max(plot_df$UPPER, na.rm = TRUE),
             label = label, hjust = 1, vjust = 1, size = 3.5) +
    scale_x_continuous("", breaks = min(plot_df$M_YEAR):max(plot_df$M_YEAR)) +
    ylab(expression("log"["(10)"] * " TRIM index (centred)")) +
    ggtitle(bquote(italic(.(sp)))) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      axis.text  = element_text(size = 16),
      plot.title = element_text(size = 20, face = "italic"),
      axis.title = element_text(size = 18)
    )
}

key_plot_dir <- file.path(out_dir, "key_species")
dir.create(key_plot_dir, showWarnings = FALSE)

for (sp in focal_modelled) {
  p <- species_trend_plot(sp)
  if (is.null(p)) next
  ggsave(file.path(key_plot_dir, paste0(gsub("[^A-Za-z0-9]+", "_", sp), ".png")),
         p, width = 8, height = 6, dpi = 150)
}


# Community indicator ----
# Geometric mean of the species indices. interval = "increasing" stops the
# workshop functions pinning the last year to 100 with no variance, and the
# indicator is then rescaled so the first year is 100.

co_index_all <- data.table::rbindlist(species_index_list, fill = TRUE)

msi      <- produce_indicator0(co_index_all[co_index_all$BOOTi == 0, ], interval = "increasing")
msi_boot <- produce_indicators_boot(data.table::as.data.table(co_index_all[co_index_all$BOOTi > 0, ]), interval = "increasing")
msi      <- add_indicator_CI(msi, msi_boot)

msi_first_year <- msi$SMOOTH[which.min(msi$year)]
msi <- within(msi, {
  indicator  <- indicator  / msi_first_year * 100
  SMOOTH     <- SMOOTH     / msi_first_year * 100
  LOWsmooth1 <- LOWsmooth1 / msi_first_year * 100
  UPPsmooth1 <- UPPsmooth1 / msi_first_year * 100
})

msi_trend            <- estimate_ind_trends(msi, msi_boot)
community_fav_status <- assess_fav_status(msi_trend$rate_lt, msi_trend$rate_lt_low, msi_trend$rate_lt_upp)

community_status <- data.frame(
  Trend       = msi_trend$TrendClass_lt,
  Rate_annual = round(msi_trend$rate_lt,     4),
  Rate_CI_low = round(msi_trend$rate_lt_low, 4),
  Rate_CI_upp = round(msi_trend$rate_lt_upp, 4),
  IUCN_breach = msi_trend$rate_lt_low <= iucn_threshold,
  Fav_status  = community_fav_status
)
print(community_status, row.names = FALSE)

write.csv(community_status, file.path(out_dir, "moth_community_status.csv"), row.names = FALSE)
write.csv(msi, file.path(out_dir, "moth_community_indicator.csv"), row.names = FALSE)


# Community indicator chart (Figure 2) ----

font_add("Adelle",
         regular    = file.path(font_dir, "Adelle_Reg.otf"),
         bold       = file.path(font_dir, "Adelle_Bold.otf"),
         italic     = file.path(font_dir, "Adelle_Italic.otf"),
         bolditalic = file.path(font_dir, "Adelle_BoldItalic.otf"))
showtext_auto()
showtext_opts(dpi = 150)

MSI_BLUE <- "#2E75B6"

# Only 4 years, so draw a curve through the smoothed values for display.
# monoH.FC won't overshoot between points the way a natural spline can.
smooth_curve <- function(x, y, n = 200) {
  f  <- stats::splinefun(x, y, method = "monoH.FC")
  xs <- seq(min(x), max(x), length.out = n)
  data.frame(year = xs, value = f(xs))
}

msi_smooth_df <- data.frame(
  year   = smooth_curve(msi$year, msi$SMOOTH)$year,
  SMOOTH = smooth_curve(msi$year, msi$SMOOTH)$value,
  LOWER  = smooth_curve(msi$year, msi$LOWsmooth1)$value,
  UPPER  = smooth_curve(msi$year, msi$UPPsmooth1)$value
)

theme_msi <- theme_minimal(base_size = 20) +
  theme(
    panel.background     = element_blank(),
    panel.grid           = element_blank(),
    axis.line            = element_line(colour = "black", linewidth = 1.0),
    axis.ticks           = element_line(colour = "black", linewidth = 0.8),
    axis.ticks.length    = unit(0.2, "cm"),
    axis.text            = element_text(size = 18, colour = "black",
                                        family = "Adelle", face = "bold"),
    axis.title           = element_text(size = 18, colour = "black",
                                        family = "Adelle", face = "bold"),
    axis.title.y         = element_text(size = 18, colour = "black",
                                        family = "Adelle", face = "bold",
                                        margin = margin(r = 12)),
    legend.position      = c(0.03, 0.94),
    legend.justification = c("left", "top"),
    legend.margin        = margin(0, 0, 0, 0),
    legend.background    = element_blank(),
    legend.key           = element_blank(),
    legend.text          = element_text(size = 14, colour = "black",
                                        family = "Adelle", face = "bold"),
    legend.key.size      = unit(1.3, "cm"),
    legend.spacing.y     = unit(0, "pt"),
    plot.margin          = unit(c(0.5, 0.5, 0.5, 0.5), "cm")
  )

# Log axis so a halving and a doubling look the same size, which also
# matches how the CIs were made (symmetric on the log scale)
p_msi <- ggplot() +
  geom_ribbon(data = msi_smooth_df,
              aes(x = year, ymin = LOWER, ymax = UPPER, fill = "Confidence interval"),
              alpha = 0.15, colour = NA) +
  geom_line(data = msi_smooth_df,
            aes(x = year, y = SMOOTH, colour = "Smoothed indicator"),
            linewidth = 2) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey60",
             linewidth = 0.8) +
  scale_colour_manual(name = NULL, values = c("Smoothed indicator" = MSI_BLUE)) +
  scale_fill_manual(name = NULL, values = c("Confidence interval" = MSI_BLUE)) +
  guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
  scale_x_continuous("", breaks = min(msi$year):max(msi$year),
                     expand = expansion(add = 0.3)) +
  scale_y_log10("Relative population change",
                breaks = seq(75, 200, by = 25),
                limits = c(75, 200)) +
  theme_msi

ggsave(file.path(out_dir, "moth_community_indicator.png"),
       p_msi, width = 7.5, height = 6.5, dpi = 150)

showtext_auto(FALSE)
