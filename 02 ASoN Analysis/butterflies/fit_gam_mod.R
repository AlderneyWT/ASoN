# fit_gam_mod(): Matt Lewis's modified version of rbms::fit_gam(), fitting the flight
# curve GAM across all years. Called by get_nm_mod().
fit_gam_mod <-
  function (dataset_y, NbrSample = NULL, GamFamily = "poisson",
          MaxTrial = 4, SpeedGam = TRUE, OptiGam = TRUE, TimeUnit = "d",
          MultiVisit = "mean", weekday = 3, mod_form = NULL, tp_col = NULL,
          verbose = TRUE, ...)
{
  check_package("data.table")
  tr <- 1
  gam_obj_site <- c()
  while ((tr == 1 | inherits(gam_obj_site, "try-error")) &
         tr <= MaxTrial) {
    if (!is.null(NbrSample)) {
      if (dataset_y[, uniqueN(SITE_ID)] > NbrSample) {
        sp_data_all <- data.table::copy(dataset_y[SITE_ID %in%
                                                    sample(unique(dataset_y[, SITE_ID]), NbrSample,
                                                           replace = FALSE), ])
      }
      else {
        sp_data_all <- data.table::copy(dataset_y)
      }
    }
    else {
      sp_data_all <- data.table::copy(dataset_y)
    }
    if (isTRUE(OptiGam)) {
      if (sp_data_all[, uniqueN(SITE_ID)] < 100) {
        SpeedGam <- FALSE
      }
    }
    gamMethod <- "gam()"
    if (isTRUE(SpeedGam)) {
      gamMethod <- "SpeedGAM [bam()]"
    }
    if (verbose) {
      message(paste("Fitting the flight curve spline for species",
                    as.character(sp_data_all$SPECIES[1]),
                    # "and year",
                    # sp_data_all$M_YEAR[1],
                    "with", sp_data_all[,
                                                               uniqueN(SITE_ID)], "sites, using", gamMethod,
                    ":", Sys.time(), "-> trial", tr))
    }
    if (is.null(mod_form)) {
      mod_form <-
        as.formula(
          paste0(
            "COUNT ~ s(",
            tp_col,
            ", bs ='cr', by = M_YEAR)",
            ifelse(sp_data_all[, uniqueN(SITE_ID)] > 1,
                   "+factor(SITE_ID)", "")
            )
          )
    }
    else {
      mod_form <- as.formula(mod_form)
    }
    if (isTRUE(SpeedGam)) {
      gam_obj_site <- try(mgcv::bam(mod_form, data = sp_data_all,
                                    family = GamFamily, ...), silent = TRUE)
    }
    else {
      gam_obj_site <- try(mgcv::gam(mod_form, data = sp_data_all,
                                    family = GamFamily, ...), silent = TRUE)
    }
    tr <- tr + 1
  }
  if (inherits(gam_obj_site, "try-error")) {
    if (verbose) {
      message(paste("Error in fitting the GAM for species",
                    as.character(sp_data_all$SPECIES[1]), "and year",
                    sp_data_all$M_YEAR[1], "; Model did not converge after",
                    tr, "trials"))
    }
    sp_data_all[, `:=`(c("FITTED", "NM"), .(NA, NA))]
  }
  else {
    colnames <- names(sp_data_all)
    pred_data <- sp_data_all[, ..colnames]#[,`:=` (M_YEAR, as.numeric(as.character(M_YEAR)))]
    sp_data_all[, `:=`('FITTED', mgcv::predict.gam(gam_obj_site,
                                                 newdata = pred_data, type = "response"))]

    sp_data_all[M_SEASON == 0L, `:=`(FITTED, 0)]
    if (sum(is.infinite(sp_data_all[, FITTED])) > 0) {
      sp_data_all[, `:=`(c("FITTED", "NM"), .(NA, NA))]
    }
    else {
      sp_data_all[, `:=`(SITE_SUM, sum(FITTED)), by = list(SITE_ID, M_YEAR)]
      sp_data_all[, `:=`(NM, round(FITTED/SITE_SUM, 5)), by = M_YEAR]
    }
  }
  f_curve <- data.table::copy(sp_data_all)
  ## ml change - keep site_sum column
  # sid_1 <- sp_data_all[, SITE_ID][1]
  # ifelse(is.null(tp_col), f_curve <- f_curve[SITE_ID == sid_1,
  #                                            , `:=`(c("COUNT", "SITE_ID", "FITTED", "SITE_SUM"), NULL)],
  #        f_curve <- f_curve[, `:=`(c("SITE_SUM"), NULL)])
  data.table::setkey(f_curve)
  sp_data_all[, `:=`(c("FITTED", "SITE_SUM", "NM"), NULL)]

  f_curve_mod <- list(f_curve = f_curve, f_model = gam_obj_site,
                      f_data = sp_data_all)
  return(f_curve_mod)
  }
