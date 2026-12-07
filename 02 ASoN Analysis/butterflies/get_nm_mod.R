# get_nm_mod(): Matt Lewis's modified version of rbms::get_nm(). Works on all
# years at once rather than one year, and calls fit_gam_mod() for the GAM.
get_nm_mod <-
  function (#y,
    ts_season_count, MinVisit, MinOccur, MinNbrSite,
          NbrSample, GamFamily, MaxTrial, SpeedGam, OptiGam, TimeUnit,
          MultiVisit, weekday, mod_form, tp_col, verbose = TRUE, ...)
{
  dataset_y <- ts_season_count#[as.integer(M_YEAR) == y, ]
  visit_occ_site <- unique(dataset_y[!is.na(COUNT) & ANCHOR ==
                                       0L, `:=`(visitN, .N), by = SITE_ID][!is.na(COUNT) & ANCHOR ==
                                                                             0L & COUNT > 0, `:=`(occurN, .N), by = SITE_ID][!is.na(COUNT) &
                                                                                                                               ANCHOR == 0L, ][order(SITE_ID), .(SITE_ID, occurN, visitN)])
  dataset_y <- data.table::copy(dataset_y[SITE_ID %in% visit_occ_site[visitN >=
                                                                        MinVisit & occurN >= MinOccur, SITE_ID], ][, `:=`(visitN,
                                                                                                                          NULL)][, `:=`(occurN, NULL)])
  if (is.null(tp_col)) {
    if (TimeUnit == "d") {
      tp_col <- "trimDAYNO"
    }
    else {
      tp_col <- "trimWEEKNO"
    }
  }
  else {
    tp_col <- tp_col
  }
  if (dataset_y[, uniqueN(SITE_ID)] < MinNbrSite) {
    f_curve <- unique(ts_season_count#[as.integer(M_YEAR) ==y, ]
                      [, `:=`(SITE_ID, NULL)][, `:=`(COUNT, NULL)])[,
                                                                                          `:=`(NM, NA)]
    f_curve_mod <- list(f_curve = f_curve[order(tp_col),
    ], f_model = list(NA), f_data = data.table(NA))
    if (verbose) {
      message(paste("You have not enough sites with observations for estimating the flight curve for species",
                    as.character(ts_season_count$SPECIES[1]),
                    '.'
                    # "in",
                    # unique(ts_season_count[as.integer(M_YEAR) ==
                    #                          y, M_YEAR])
                    ))
    }
  }
  else {
    # changed from rbms: uses fit_gam_mod()
    f_curve_mod <- fit_gam_mod(dataset_y, NbrSample = NbrSample,
                           GamFamily = GamFamily, MaxTrial = MaxTrial, SpeedGam = SpeedGam,
                           OptiGam = OptiGam, TimeUnit = TimeUnit, MultiVisit = MultiVisit,
                           weekday = weekday, mod_form = mod_form, tp_col = tp_col,
                           verbose = verbose,  ...)
  }
  return(f_curve_mod)
}
