# Butterfly species trends and multi-species indicator for ASoN 2026
# Works out phenology-based abundance indices (UKBMS method, via rbms) for each
# butterfly species from the Alderney transect counts, 2013-2025, then the
# trend and favourable status for each species and for the multi-species
# indicator (MSI). The MSI chart is Figure 1.
# Reads data/butterflies_data_all.csv (not included). Outputs go to 300_outputs/.
# Run from this folder, as it sources the helper files next to it.
#
# Based on trends_abundance_indices.R by Matt Lewis, which generalises the rbms
# code for UKBMS transect data. Adapted by Leah Smith for ASoN 2026

library(magrittr)
library(dplyr)
library(lubridate)
library(mgcv)        # needed by fit_gam_mod
library(rbms)        # remotes::install_github("RetoSchmucki/rbms")
library(ggplot2)
library(data.table)
library(tidyr)
library(patchwork)
library(sysfonts)
library(showtext)

# Paths - edit before running ----
root      <- "."                     # folder containing data/
data_file <- file.path(root, "data", "butterflies_data_all.csv")
out_dir   <- file.path(root, "300_outputs")
font_dir  <- "path/to/fonts/Adelle"  # Adelle is a licensed font, not included

dir.create(out_dir, showWarnings = FALSE)
dir.create(file.path(out_dir, "species_plots"), showWarnings = FALSE)

# Helper functions ----
# Modified versions of the rbms flight curve functions, plus trend and
# indicator helpers
source('flight_curve_mod.R')
source('get_nm_mod.R')
source('fit_gam_mod.R')
source('workshop_functions.R')

# Species ----
# Butterflies recorded on the transects. Any other taxa in the data (moths,
# dragonflies, etc.) are dropped
common_names <- c(
  "Aglais io"               = "Peacock",
  "Aglais urticae"          = "Small Tortoiseshell",
  "Anthocharis cardamines"  = "Orange Tip",
  "Aricia agestis"          = "Brown Argus",
  "Callophrys rubi"         = "Green Hairstreak",
  "Celastrina argiolus"     = "Holly Blue",
  "Coenonympha pamphilus"   = "Small Heath",
  "Colias croceus"          = "Clouded Yellow",
  "Gonepteryx rhamni"       = "Brimstone",
  "Hipparchia semele"       = "Grayling",
  "Lasiommata megera"       = "Wall",
  "Lycaena phlaeas"         = "Small Copper",
  "Maniola jurtina"         = "Meadow Brown",
  "Melitaea cinxia"         = "Glanville Fritillary",
  "Nymphalis polychloros"   = "Large Tortoiseshell",
  "Pararge aegeria"         = "Speckled Wood",
  "Pieris brassicae"        = "Large White",
  "Pieris napi"             = "Green-veined White",
  "Pieris rapae"            = "Small White",
  "Polygonia c-album"       = "Comma",
  "Polyommatus icarus"      = "Common Blue",
  "Pyronia tithonus"        = "Gatekeeper",
  "Vanessa atalanta"        = "Red Admiral",
  "Vanessa cardui"          = "Painted Lady"
)
butterfly_species <- names(common_names)

# Settings ----
filts <-
  data.frame(
    minYear    = 2013,   # first year of consistent full-site coverage
    maxYear    = 2025,   # last complete season
    startMonth = 4,      # April to
    endMonth   = 9,      # September
    timeUnit   = 'w'     # weekly time step
  )

outname <- 'Alderney_Butterflies_2013_2025'

MIN_TREND_YEARS    <- 5  # modelled years needed before a species gets a trend/status
MIN_SITES_PER_YEAR <- 3  # real sites needed in a year before that year's index is used

# Data ----
# Raw columns: dataset | location | Taxon | Date interpreted | Count of sex or stage
df <- read.csv(data_file)
names(df) <- c('datasetID', 'locationID', 'scientificName', 'eventDate', 'organismQuantity')

df$eventDate <- as.Date(df$eventDate, format = '%d/%m/%Y')

df <- df %>%
  dplyr::filter(scientificName %in% butterfly_species)

message(paste(
  nrow(df), 'records retained across',
  length(unique(df$scientificName)), 'butterfly species'
))

# rbms column names
df <- df %>%
  dplyr::rename(
    DATE    = eventDate,
    SITE_ID = locationID,
    SPECIES = scientificName,
    COUNT   = organismQuantity
  )

df <-
  df %>%
  dplyr::mutate(
    YEAR  = lubridate::year(DATE),
    MONTH = lubridate::month(DATE),
    DAY   = lubridate::day(DATE)
  ) %>%
  dplyr::filter(
    YEAR >= filts$minYear,
    YEAR <= filts$maxYear
  )

# Visits ----
survey_event <-
  df %>%
  dplyr::select(datasetID, DATE, SITE_ID) %>%
  dplyr::distinct()

# Modellable species/site/year combinations ----
# Adapted from Clarke & Dennis (2020):
#   - species seen on >= 6 visits in a year (across all sites)
#   - >= 3 individuals at a site in a year
#   - species needs >= 5 modellable years
# Clarke & Dennis use 10 individuals. It's lowered to 3 so migrants like
# Painted Lady, which are spread thinly across sections, aren't dropped

sp_year_sub <-
  df %>%
  dplyr::filter(COUNT != 0) %>%
  dplyr::group_by(SPECIES, YEAR) %>%
  dplyr::summarize(n_visits = dplyr::n(), .groups = 'drop') %>%
  dplyr::filter(n_visits >= 6)

sp_location_sub <-
  df %>%
  dplyr::group_by(SPECIES, SITE_ID, YEAR) %>%
  dplyr::summarize(n_ind = sum(COUNT), .groups = 'drop') %>%
  dplyr::filter(n_ind >= 3)

modellable_combos <-
  sp_year_sub %>%
  dplyr::full_join(
    sp_location_sub %>% dplyr::select(-n_ind),
    by = c('SPECIES', 'YEAR')
  ) %>%
  suppressWarnings() %>%
  dplyr::filter(!is.na(SITE_ID), !is.na(n_visits)) %>%
  dplyr::select(-n_visits)

species_yr_filt <-
  modellable_combos %>%
  dplyr::group_by(SPECIES) %>%
  dplyr::summarize(num_years = length(unique(YEAR)), .groups = 'drop')

modellable_combos <-
  modellable_combos %>%
  dplyr::filter(
    SPECIES %in% species_yr_filt$SPECIES[species_yr_filt$num_years >= 5]
  )

message(paste(
  length(unique(modellable_combos$SPECIES)),
  'species pass modellable filters:'
))
message(paste(sort(unique(modellable_combos$SPECIES)), collapse = ', '))

# Time series ----
ts_date <-
  rbms::ts_dwmy_table(
    InitYear  = filts$minYear,
    LastYear  = filts$maxYear,
    WeekDay1  = 'Monday'
  )

ts_season <-
  rbms::ts_monit_season(
    d_series   = ts_date,
    StartMonth = filts$startMonth,
    EndMonth   = filts$endMonth,
    TimeUnit   = filts$timeUnit
  ) %>%
  dplyr::mutate(
    start_date = as.Date(paste0(YEAR, '-', filts$startMonth, '-01')),
    WEEK       = floor(as.numeric(difftime(DATE, start_date, units = 'weeks'))) + 1
  )

ts_season_visit <- rbms::ts_monit_site(ts_season, survey_event)

# Dummy sites ----
# Two dummy sites per year help the flight curve fit in years with low counts:
# DUMMY.1 is a distance-weighted mean count across years, DUMMY.2 the
# distance-weighted max. They're only used for the curve, not the index

ts_season_dummy <-
  ts_season %>%
  dplyr::mutate(DATE = as.Date(DATE))

dummy <-
  df %>%
  dplyr::left_join(ts_season_dummy[, c('DATE', 'WEEK')], by = 'DATE') %>%
  dplyr::select(datasetID, SITE_ID, YEAR, WEEK, SPECIES, COUNT) %>%
  tidyr::complete(datasetID, SITE_ID, YEAR, WEEK, SPECIES, fill = list(COUNT = 0))

for (i in filts$minYear:filts$maxYear) {
  dummy_tmp <-
    dummy %>%
    dplyr::mutate(
      WEIGHT  = 1 / (1 + 0.1 * abs(YEAR - i)),
      SITE_ID = list(paste0('DUMMY.', c(1:2)))
    ) %>%
    dplyr::group_by(datasetID, SITE_ID, WEEK, SPECIES) %>%
    dplyr::summarize(
      WT_MEAN_COUNT = ceiling(weighted.mean(COUNT, w = WEIGHT, na.rm = TRUE)),
      MAX_COUNT     = ceiling(max(COUNT * WEIGHT, na.rm = TRUE)),
      .groups       = 'drop'
    ) %>%
    dplyr::mutate(YEAR = i)

  dummy2 <- if (i == filts$minYear) dummy_tmp else dplyr::bind_rows(dummy2, dummy_tmp)
}

ts_int_dates <-
  ts_season %>%
  dplyr::group_by(YEAR, WEEK) %>%
  dplyr::summarize(MW_DATE = median(DATE), .groups = 'drop')

dummy2 <-
  dummy2 %>%
  dplyr::left_join(ts_int_dates, by = c('YEAR', 'WEEK')) %>%
  dplyr::mutate(
    YEAR  = as.numeric(YEAR),
    MONTH = as.numeric(lubridate::month(MW_DATE)),
    DAY   = as.numeric(lubridate::day(MW_DATE)),
    DATE  = as.Date(MW_DATE)
  ) %>%
  dplyr::select(-MW_DATE, -WEEK) %>%
  tidyr::unnest_longer(SITE_ID) %>%
  dplyr::mutate(
    COUNT = ifelse(SITE_ID == 'DUMMY.1', WT_MEAN_COUNT, MAX_COUNT)
  ) %>%
  dplyr::select(-WT_MEAN_COUNT, -MAX_COUNT)

dummy_survey_visit <-
  dummy2 %>%
  dplyr::select(-SPECIES, COUNT) %>%
  dplyr::bind_rows(survey_event, .)

ts_season_visit_d <- rbms::ts_monit_site(ts_season, dummy_survey_visit)

df_inc_dummy <-
  df %>%
  dplyr::bind_rows(dummy2) %>%
  dplyr::filter(COUNT > 0)

# Data for each species ----
df_list <- vector('list', length(unique(modellable_combos$SPECIES)))
names(df_list) <- unique(modellable_combos$SPECIES)

for (i in seq_along(df_list)) {
  sp <- names(df_list)[i]
  modellable_sp <- modellable_combos %>% dplyr::filter(SPECIES == sp)
  df_list[[i]] <- list(
    sp = sp,
    df = df_inc_dummy %>%
      dplyr::filter(SPECIES == sp) %>%
      dplyr::filter(
        # dummy rows for every modellable year, real sites only for modellable
        # year/site combos (paste() avoids integer vs numeric YEAR mismatches)
        (grepl('^DUMMY\\.', SITE_ID) & YEAR %in% modellable_sp$YEAR) |
          paste(YEAR, SITE_ID) %in% paste(modellable_sp$YEAR, modellable_sp$SITE_ID)
      )
  )
}

# Indices and trends for each species ----
for (h in seq_along(df_list)) {

  message(paste0('\n[', h, '/', length(df_list), '] ', df_list[[h]]$sp))

  ts_season_count <-
    rbms::ts_monit_count_site(
      ts_season_visit_d,
      df_list[[h]]$df,
      sp = df_list[[h]]$sp
    )

  # Flight curve: GAM, COUNT ~ s(trimWEEKNO, by = M_YEAR) + SITE_ID
  ts_pheno_curve <-
    flight_curve_mod(
      ts_season_count,
      NbrSample    = 500,
      MinVisit     = 3,
      MinOccur     = 2,
      MinNbrSite   = 1,
      MaxTrial     = 4,
      GamFamily    = "nb",      # negative binomial for overdispersed counts
      SpeedGam     = FALSE,
      CompltSeason = TRUE,
      SelectYear   = NULL,
      TimeUnit     = "w"
    )

  df_list[[h]]$pheno <- ts_pheno_curve$pheno

  # Drop the dummy sites now the curve is fitted, so the index is from real
  # sites only
  ts_season_count_real <- ts_season_count[!grepl('^DUMMY\\.', SITE_ID)]

  # Fill in missing weekly counts from the flight curve
  impt_counts <-
    rbms::impute_count(
      ts_season_count = ts_season_count_real,
      ts_flight_curve = df_list[[h]]$pheno,
      YearLimit       = NULL,
      TimeUnit        = filts$timeUnit
    )

  # Site index = total count / proportion of the flight period sampled
  sindex <- rbms::site_index(butterfly_count = impt_counts, MinFC = NULL)

  # Collated index, with sites bootstrapped 1000 times
  set.seed(896698)
  bootsample <- rbms::boot_sample(sindex, boot_n = 1000)
  co_index   <- vector('list', dim(bootsample$boot_ind)[1] + 1)

  pb <- txtProgressBar(
    min = 0, max = dim(bootsample$boot_ind)[1],
    initial = 0, char = '*', style = 3
  )

  for (i in c(0, seq_len(dim(bootsample$boot_ind)[1]))) {
    co_index[[i + 1]] <- rbms::collated_index(
      data         = sindex,
      s_sp         = df_list[[h]]$sp,
      sindex_value = "SINDEX",
      bootID       = i,
      boot_ind     = bootsample,
      glm_weights  = TRUE,
      rm_zero      = TRUE
    )
    setTxtProgressBar(pb, i)
  }

  co_index <- rbindlist(lapply(co_index, `[[`, "col_index"))
  # collated_index() doesn't always fill in SPECIES, and the MSI needs it
  co_index[, SPECIES := df_list[[h]]$sp]
  df_list[[h]]$co_index <- co_index

  # Drop years with too few real sites. NSITE_OBS is per bootstrap replicate,
  # so a replicate that resamples into a thin year loses that year too
  co_index[NSITE_OBS < MIN_SITES_PER_YEAR, COL_INDEX := NA]

  # log10 scale, centred on 2 (rbms convention)
  co_index[COL_INDEX > 0,
           LOGDENSITY := log(COL_INDEX) / log(10)][
             , TRMOBS := LOGDENSITY - mean(LOGDENSITY, na.rm = TRUE) + 2,
             by = .(BOOTi)
           ]
  co_index <- co_index[!is.na(TRMOBS)]

  # Trend with bootstrapped CIs. Can fail when there are very few sites, in
  # which case the species is skipped
  sp_trend <- tryCatch(
    estimate_boot_trends(co_index),
    error = function(e) {
      message(paste0('  [!] Trend estimation failed for ', df_list[[h]]$sp,
                     ' - skipping (', conditionMessage(e), ')'))
      NULL
    }
  )
  df_list[[h]]$sp_trend <- sp_trend
  df_list[[h]]$sufficient_data <-
    !is.null(sp_trend) && !is.na(sp_trend$data_nyears) && sp_trend$data_nyears >= MIN_TREND_YEARS

  # CIs for the index plot
  co_index0_mean <- mean(co_index[BOOTi == 0]$LOGDENSITY, na.rm = TRUE)
  co_index_ci    <- merge(
    co_index[BOOTi == 0, .(M_YEAR, TRMOBS)],
    co_index[BOOTi != 0, .(
      LOWER = quantile(LOGDENSITY - co_index0_mean + 2, 0.025, na.rm = TRUE),
      UPPER = quantile(LOGDENSITY - co_index0_mean + 2, 0.975, na.rm = TRUE)
    ), by = .(M_YEAR)],
    by = 'M_YEAR'
  )
  df_list[[h]]$co_index_ci <- co_index_ci

  df_list[[h]]$trend_plot <-
    ggplot(co_index_ci, aes(M_YEAR, TRMOBS)) +
    geom_hline(yintercept = 2, linetype = 'dashed', colour = 'grey60', linewidth = 1) +
    geom_ribbon(aes(ymin = LOWER, ymax = UPPER), alpha = 0.25, fill = '#2c7bb6') +
    geom_line(linewidth = 1.2, colour = '#2c7bb6') +
    geom_point(size = 2.5, colour = '#2c7bb6') +
    geom_smooth(method = 'lm', se = FALSE, colour = '#d7191c', linewidth = 1.5) +
    annotate(
      'text',
      x = filts$maxYear - 0.2, y = max(co_index_ci$UPPER, na.rm = TRUE),
      label = if (df_list[[h]]$sufficient_data) as.character(sp_trend$TrendClass_lt) else 'Insufficient data',
      hjust = 1, vjust = 1, size = 4.5
    ) +
    scale_x_continuous(
      breaks = seq(filts$minYear, filts$maxYear, 2),
      limits = c(filts$minYear, filts$maxYear)
    ) +
    labs(
      x     = NULL,
      y     = expression(log[10] * ' Collated Index'),
      title = bquote(italic(.(gsub('_', ' ', df_list[[h]]$sp))))
    ) +
    theme_bw() +
    theme(
      panel.grid   = element_blank(),
      axis.text    = element_text(size = 12),
      plot.title   = element_text(size = 15, face = 'italic'),
      axis.title   = element_text(size = 13)
    )

  invisible(gc())
}

saveRDS(df_list, file = file.path(out_dir, paste0(outname, '_index_values.rds')))

# Favourable status ----
# From the ASoN framework: trend direction and whether the CI
# spans no change or a 5%/yr change (rate < 0.95 or > 1.05).
# Limit of acceptable change (IUCN VU A4): a decline of 30% or more over
# 10 years (pcn_10y <= -30)

apply_favourable_status <- function(rate, low, upp) {
  increasing    <- rate >= 1
  spans_zero    <- low < 1 & upp > 1   # CI includes no change
  exceeds_5_neg <- low < 0.95          # lower CI below a 5%/yr decline
  exceeds_5_pos <- upp > 1.05          # upper CI above a 5%/yr increase

  dplyr::case_when(
    !spans_zero &  increasing                  ~ "Favourable (very confident)",
    !spans_zero & !increasing                  ~ "Unfavourable (very confident)",
    spans_zero &  increasing & !exceeds_5_neg  ~ "Favourable (somewhat confident)",
    spans_zero &  increasing &  exceeds_5_neg  ~ "Favourable (uncertain)",
    spans_zero & !increasing &  exceeds_5_pos  ~ "Unfavourable (uncertain)",
    spans_zero & !increasing & !exceeds_5_pos  ~ "Unfavourable (somewhat confident)",
    TRUE ~ NA_character_
  )
}

summary_table <-
  lapply(df_list, function(x) {

    tr <- x$sp_trend
    sufficient_data <- x$sufficient_data

    if (is.null(tr)) {
      return(data.frame(
        species      = x$sp,
        common_name  = unname(common_names[x$sp]),
        years_from   = NA_integer_,
        years_to     = NA_integer_,
        n_years      = NA_integer_,
        rate_lt      = NA_real_,
        rate_lt_low  = NA_real_,
        rate_lt_upp  = NA_real_,
        pcn_lt       = NA_real_,
        pcn_lt_low   = NA_real_,
        pcn_lt_upp   = NA_real_,
        pcn_10y      = NA_real_,
        pcn_10y_low  = NA_real_,
        pcn_10y_upp  = NA_real_,
        trend_class     = 'Insufficient data',
        fav_status      = NA_character_,
        sufficient_data = FALSE,
        exceeds_loc  = FALSE,
        data_stale   = TRUE,
        stringsAsFactors = FALSE
      ))
    }

    # 10-year % change: use pcn_10y if it was calculated, otherwise extrapolate
    # from the long-term rate
    has_10y <- 'pcn_10y' %in% names(tr) && !is.na(tr$pcn_10y)

    pcn_10y     <- if (has_10y) tr$pcn_10y     else round((tr$rate_lt^10 - 1) * 100, 1)
    pcn_10y_low <- if (has_10y) tr$pcn_10y_low else round((tr$rate_lt_low^10 - 1) * 100, 1)
    pcn_10y_upp <- if (has_10y) tr$pcn_10y_upp else round((tr$rate_lt_upp^10 - 1) * 100, 1)

    data.frame(
      species      = x$sp,
      common_name  = unname(common_names[x$sp]),
      years_from   = tr$data_from,
      years_to     = tr$data_to,
      n_years      = tr$data_nyears,
      rate_lt      = round(tr$rate_lt, 3),
      rate_lt_low  = round(tr$rate_lt_low, 3),
      rate_lt_upp  = round(tr$rate_lt_upp, 3),
      pcn_lt       = round(tr$pcn_lt, 1),
      pcn_lt_low   = round(tr$pcn_lt_low, 1),
      pcn_lt_upp   = round(tr$pcn_lt_upp, 1),
      pcn_10y      = round(pcn_10y, 1),
      pcn_10y_low  = round(pcn_10y_low, 1),
      pcn_10y_upp  = round(pcn_10y_upp, 1),
      trend_class     = if (sufficient_data) as.character(tr$TrendClass_lt) else 'Insufficient data',
      fav_status      = if (sufficient_data) apply_favourable_status(tr$rate_lt, tr$rate_lt_low, tr$rate_lt_upp) else NA_character_,
      sufficient_data = sufficient_data,
      # TRUE if the central estimate is a 30% or greater decline over 10 years
      exceeds_loc  = sufficient_data && !is.na(pcn_10y) && pcn_10y <= -30,
      # last modelled year is 3 or more years before the end of the study
      data_stale   = tr$data_to < (filts$maxYear - 2),
      stringsAsFactors = FALSE
    )

  }) %>%
  dplyr::bind_rows() %>%
  dplyr::arrange(trend_class, pcn_lt)

write.csv(
  summary_table,
  file = file.path(out_dir, paste0(outname, '_favourable_status.csv')),
  row.names = FALSE
)

message('\nFavourable status summary')
print(table(summary_table$fav_status))
message('\nTrend class by favourable status')
status_crosstab <- table(
  summary_table$trend_class, summary_table$fav_status,
  useNA = 'ifany', dnn = c('trend_class', 'fav_status')
)
print(status_crosstab)
write.csv(
  as.data.frame.matrix(status_crosstab),
  file = file.path(out_dir, paste0(outname, '_trend_by_status_crosstab.csv'))
)
message('\nSpecies past the limit of acceptable change (>=30% decline over 10 years):')
loc_species <- summary_table$species[summary_table$exceeds_loc]
if (length(loc_species) > 0) print(loc_species) else message('None')

# Species trend plots ----
for (h in seq_along(df_list)) {
  ggsave(
    filename = file.path(out_dir, 'species_plots',
                         paste0(gsub(' ', '_', df_list[[h]]$sp), '_trend.png')),
    plot   = df_list[[h]]$trend_plot,
    width  = 8, height = 5, dpi = 200
  )
}

# Multi-species indicator ----
# Geometric mean of the species' collated indices, rescaled to 100 in the
# first year (BRCindicators method)

co_index_all <-
  df_list %>%
  lapply(function(x) x$co_index) %>%
  do.call(what = 'rbind')

# same thin-year rule as for the species
co_index_all[NSITE_OBS < MIN_SITES_PER_YEAR, COL_INDEX := NA]

# Species with no year passing MIN_SITES_PER_YEAR can't go into the indicator
# (indicator_func() errors on a column that's all NA), so drop them
msi_species_drop <-
  co_index_all[BOOTi == 0, .(all_na = all(is.na(COL_INDEX))), by = SPECIES][
    all_na == TRUE, SPECIES
  ]

if (length(msi_species_drop) > 0) {
  message(paste0(
    '\n[!] Excluding from MSI (no year meets MIN_SITES_PER_YEAR = ',
    MIN_SITES_PER_YEAR, ' real sites): ',
    paste(msi_species_drop, collapse = ', ')
  ))
  co_index_all <- co_index_all[!SPECIES %in% msi_species_drop]
}

co_index_all[
  COL_INDEX > 0, LOGDENSITY := log(COL_INDEX) / log(10)
][
  , TRMOBS := LOGDENSITY - mean(LOGDENSITY, na.rm = TRUE) + 2,
  by = .(SPECIES, BOOTi)
]

msi      <- produce_indicator0(co_index_all[BOOTi == 0])
msi_boot <- produce_indicators_boot(co_index_all[BOOTi > 0])
msi      <- add_indicator_CI(msi, msi_boot)
msi_trend <- estimate_ind_trends(msi, msi_boot)

message('\nMulti-species indicator trend')
print(msi_trend[, c('minyear', 'maxyear', 'rate_lt', 'pcn_lt', 'TrendClass_lt')])

msi_trend$fav_status <- apply_favourable_status(
  msi_trend$rate_lt, msi_trend$rate_lt_low, msi_trend$rate_lt_upp
)
message('MSI favourable status: ', msi_trend$fav_status)
write.csv(
  msi_trend,
  file = file.path(out_dir, paste0(outname, '_MSI_status.csv')),
  row.names = FALSE
)

# MSI chart (Figure 1) ----
# showtext is only switched on here so the species plots above keep the
# default fonts
font_add("Adelle",
         regular    = file.path(font_dir, "Adelle_Reg.otf"),
         bold       = file.path(font_dir, "Adelle_Bold.otf"),
         italic     = file.path(font_dir, "Adelle_Italic.otf"),
         bolditalic = file.path(font_dir, "Adelle_BoldItalic.otf"))
showtext_auto()
showtext_opts(dpi = 300)

theme_msi <- theme_minimal(base_size = 14) +
  theme(
    panel.background  = element_blank(),
    panel.grid        = element_blank(),
    axis.line         = element_line(colour = "black", linewidth = 1.0),
    axis.ticks        = element_line(colour = "black", linewidth = 0.8),
    axis.ticks.length = unit(0.2, "cm"),
    axis.text         = element_text(size = 16, colour = "black",
                                     family = "Adelle", face = "bold"),
    axis.title        = element_text(size = 16, colour = "black",
                                     family = "Adelle", face = "bold"),
    legend.position       = c(0.03, 0.94),
    legend.justification  = c("left", "top"),
    legend.margin         = margin(0, 0, 0, 0),
    legend.background     = element_blank(),
    legend.key            = element_blank(),
    legend.text           = element_text(size = 16, colour = "black",
                                         family = "Adelle", face = "bold"),
    legend.key.size       = unit(1.3, "cm"),
    legend.spacing.y      = unit(0, "pt"),
    plot.margin           = unit(c(0.5, 0.5, 0.5, 0.5), "cm")
  )

msi_plot <-
  ggplot(msi, aes(x = year, y = SMOOTH)) +
  geom_hline(yintercept = 100, colour = "grey60", linetype = "dashed", linewidth = 0.8) +
  geom_ribbon(aes(ymin = LOWsmooth1, ymax = UPPsmooth1, fill = "Confidence interval"),
              alpha = 0.2, colour = NA) +
  geom_line(aes(colour = "Smoothed indicator"), linewidth = 1.8) +
  scale_colour_manual(name = NULL, values = c("Smoothed indicator" = "#2c7bb6")) +
  scale_fill_manual(name = NULL, values = c("Confidence interval" = "#2c7bb6")) +
  scale_x_continuous("", breaks = seq(filts$minYear, filts$maxYear, 1),
                     expand = expansion(add = 0.3)) +
  scale_y_continuous("Relative population change",
                     breaks = c(0, 50, 100, 150, 200),
                     limits = c(0, 200),
                     expand = expansion(mult = c(0, 0))) +
  guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
  theme_msi

ggsave(file.path(out_dir, paste0(outname, "_MSI.png")),
       plot = msi_plot, width = 10, height = 6.5, dpi = 300)

showtext_auto(FALSE)

# Highlight plots ----
# Grid of the species with strong or moderate trends, declines first
highlight_spp <-
  summary_table %>%
  dplyr::filter(
    trend_class %in% c('Strong decline', 'Moderate decline',
                       'Strong increase', 'Moderate increase')
  ) %>%
  dplyr::arrange(pcn_lt) %>%
  dplyr::pull(species)

if (length(highlight_spp) > 0) {

  message(paste0('\n', length(highlight_spp), ' highlight species (significant trends):'))
  print(highlight_spp)

  highlight_plots <-
    lapply(highlight_spp, function(sp) {
      df_list[[sp]]$trend_plot +
        labs(title = bquote(atop(.(unname(common_names[sp])), italic(.(sp))))) +
        theme(
          plot.title = element_text(size = 11, face = 'plain'),
          axis.text  = element_text(size = 9),
          axis.title = element_text(size = 10)
        )
    })

  n_col <- min(3, length(highlight_spp))
  n_row <- ceiling(length(highlight_spp) / n_col)

  highlight_grid <- patchwork::wrap_plots(highlight_plots, ncol = n_col)

  ggsave(
    file.path(out_dir, paste0(outname, '_highlight_species.png')),
    plot   = highlight_grid,
    width  = n_col * 5.5,
    height = n_row * 4.5,
    dpi    = 200
  )

} else {
  message('\nNo species with strong or moderate trends.')
}
