# flight_curve_mod(): Matt Lewis's modified version of rbms::flight_curve().
# Instead of fitting each year separately, it passes all years to get_nm_mod()
# to fit in one model.
flight_curve_mod <-
function (ts_season_count, NbrSample = 100, MinVisit = 3, MinOccur = 2,
          MinNbrSite = 1, MaxTrial = 3, GamFamily = "poisson", CompltSeason = TRUE,
          SelectYear = NULL, SpeedGam = TRUE, OptiGam = TRUE, KeepModel = TRUE,
          KeepModelData = TRUE, TimeUnit = "d", MultiVisit = "mean",
          weekday = 3, mod_form = NULL, tp_col = NULL, verbose = TRUE,
          ...)
{
  check_package("data.table")
  names(ts_season_count) <- toupper(names(ts_season_count))
  if (!is.null(tp_col)) {
    tp_col <- toupper(tp_col)
  }
  col_name <- c("COMPLT_SEASON", "M_YEAR", "SITE_ID", "SPECIES",
                "DATE", "WEEK", "WEEK_DAY", "DAY_SINCE", "WEEK_SINCE",
                "M_SEASON", "COUNT", "ANCHOR")
  check_names(ts_season_count, ifelse(is.null(tp_col), col_name,
                                      c(col_name, tp_col)))
  if (isTRUE(CompltSeason)) {
    ts_season_count <- ts_season_count[COMPLT_SEASON == 1,
    ]
  }
  if (is.null(SelectYear)) {
    year_series <- ts_season_count[!is.na(COUNT) & ANCHOR !=
                                     1, unique(as.integer(M_YEAR))]
  }
  else {
    year_series <- ts_season_count[!is.na(COUNT) & ANCHOR !=
                                     1, ][M_YEAR %in% SelectYear, unique(as.integer(M_YEAR))]
  }
  if (length(year_series) == 0)
    stop(paste0(" No count data found for year ", SelectYear))
  if (!is.null(tp_col)) {
    if (!all(tp_col %in% col_name)) {
      if (TimeUnit == "d") {
        ts_season_count_tp_col <- unique(ts_season_count[,
                                                         c(c("SPECIES", "SITE_ID", "DAY_SINCE"), tp_col),
                                                         with = FALSE])
        setkey(ts_season_count_tp_col, SPECIES, SITE_ID,
               DAY_SINCE)
      }
      else {
        ts_season_count_m <- ts_season_count[, lapply(.SD,
                                                      mean, na.rm = TRUE), by = .(SPECIES, SITE_ID,
                                                                                  WEEK_SINCE), .SDcols = tp_col]
        ts_season_count_tp_col <- unique(ts_season_count_m[,
                                                           c(c("SPECIES", "SITE_ID", "WEEK_SINCE"), tp_col),
                                                           with = FALSE])
        setkey(ts_season_count_tp_col, SPECIES, SITE_ID,
               WEEK_SINCE)
      }
    }
  }
  ts_season_count <- day_week_summary(ts_season_count, MultiVisit = MultiVisit,
                                      TimeUnit = TimeUnit, weekday = weekday)
  if (!is.null(tp_col)) {
    if (!all(tp_col %in% col_name)) {
      ifelse(TimeUnit == "d", setkey(ts_season_count, SPECIES,
                                     SITE_ID, DAY_SINCE), setkey(ts_season_count,
                                                                 SPECIES, SITE_ID, WEEK_SINCE))
      ts_season_count <- merge(ts_season_count, ts_season_count_tp_col,
                               all.x = TRUE)
    }
  }
  # changed from rbms: one call to get_nm_mod() for all years
  result_fc <-
    get_nm_mod(
      ts_season_count = ts_season_count,
      MinVisit = MinVisit, MinOccur = MinOccur, MinNbrSite = MinNbrSite,
      NbrSample = NbrSample, GamFamily = GamFamily, MaxTrial = MaxTrial,
      SpeedGam = SpeedGam, OptiGam = OptiGam, TimeUnit = TimeUnit,
      MultiVisit = MultiVisit, weekday = weekday, mod_form = mod_form,
      tp_col = tp_col, verbose = verbose, ...
    )
    # lapply(year_series, get_nm, ts_season_count = ts_season_count,
    #       MinVisit = MinVisit, MinOccur = MinOccur, MinNbrSite = MinNbrSite,
    #       NbrSample = NbrSample, GamFamily = GamFamily, MaxTrial = MaxTrial,
    #       SpeedGam = SpeedGam, OptiGam = OptiGam, TimeUnit = TimeUnit,
    #       MultiVisit = MultiVisit, weekday = weekday, mod_form = mod_form,
    #       tp_col = tp_col, verbose = verbose, ...)
  result_fcurve <-
    result_fc$f_curve
  # data.table::rbindlist(lapply(result_fc,
  #                                               function(x) x$f_curve), fill = TRUE)
  result_fdata <-
    result_fc$f_data
    # data.table::rbindlist(lapply(result_fc, function(x) x$f_data),
    #                                     fill = TRUE)
  result_fmodel <-
    #lapply(result_fc, function(x) x$f_model)
    result_fc$f_model
  if (!isTRUE(KeepModelData) & !isTRUE(KeepModel)) {
    result_fc <- list(pheno = result_fcurve)
  }
  if (!isTRUE(KeepModelData) & isTRUE(KeepModel)) {
    result_fc <- list(pheno = result_fcurve, model = result_fmodel)
  }
  if (isTRUE(KeepModelData) & isTRUE(KeepModel)) {
    result_fc <- list(pheno = result_fcurve, model = result_fmodel,
                      data = result_fdata)
  }
  class(result_fc) <- "pheno_curve"
  return(result_fc)
}
