# =============================================================================
# 99_summary.R  -- console summary of the whole analysis.
#
# Deliberately does NOT rebuild a cross-method overlay or an annual-mean trend
# table. Annual means are biased by sampling day-of-year drifting toward summer,
# and a year-GAM over the bottle record interpolates across the 2014-2020 gap and
# manufactures absurd p-values. Interannual claims come from the SEASONAL GAMs
# (module 08/09), which predict at a fixed mid-season day; window contrasts come
# from module 11.
#
# What this prints:
#   1. the calibration verdict (is fluorescence sensitivity instrument-specific?)
#   2. the per-instrument correction factors actually applied
#   3. the seasonal trend of each series, start -> end of its fitted line
#   4. the early vs recent window contrast
# =============================================================================

cat("\n########################  SUMMARY  ########################\n")

## ---- 1. calibration verdict -------------------------------------------------
# drop1() = each term tested with the OTHER already in the model. anova() would
# give sequential (Type I) SS, where `year` entered first absorbs the
# instrument-confounded variance and looks far more significant than it is.
if (exists("drift_m")) {
  d1 <- drop1(drift_m, test = "F")
  p_inst <- d1["instrument", "Pr(>F)"]
  p_year <- d1["year", "Pr(>F)"]
  cat("\n---- A2 calibration: instrument vs time ----\n")
  cat(sprintf("instrument (adj. for year): p = %.3g   |   year (adj. for instrument): p = %.3g   (model R2 = %.2f)\n",
              p_inst, p_year, summary(drift_m)$r.squared))
  if (!is.na(p_inst) && p_inst < 0.05) {
    cat("=> Fluorescence sensitivity differs SIGNIFICANTLY BETWEEN INSTRUMENTS.\n",
        "   The RAW fluorescence trend is confounded by the instrument changeover;\n",
        "   only the corrected series supports a trend claim.\n", sep = "")
  } else {
    cat("=> No significant between-instrument difference in fluorescence sensitivity.\n")
  }
}

## ---- 2. corrections applied -------------------------------------------------
if (exists("inst_corr")) {
  cat("\n---- correction factors applied (x fluorescence) ----\n")
  print(as.data.frame(inst_corr), row.names = FALSE)
}
if (exists("corr_paired")) {
  cat("\n---- validation vs bottle-fire data (same samples) ----\n")
  print(as.data.frame(corr_paired[, c("instrument", "n_paired", "corr_down_paired",
                                      "corr_fire_paired", "pct_diff")]), row.names = FALSE)
}

## ---- 3. seasonal trends: start -> end of each fitted line -------------------
# Read straight off the seasonal GAM predictions, which already control for
# within-season sampling date. Reported as % change across the fitted span.
season_summary <- NULL
.sp <- list()
if (exists("season_pred_all") && !is.null(season_pred_all))      .sp[[1]] <- season_pred_all
if (exists("season_corr_pred") && !is.null(season_corr_pred))    .sp[[2]] <- season_corr_pred
if (length(.sp)) {
  season_summary <- bind_rows(.sp) %>%
    group_by(series, season, scale) %>%
    arrange(year, .by_group = TRUE) %>%
    summarise(yr_from = first(year), yr_to = last(year),
              fit_from = first(fit), fit_to = last(fit), .groups = "drop") %>%
    mutate(
      # absolute change in the series' own units (ug/L), valid for both scales
      abs_change = ifelse(scale == "log10", 10^fit_to - 10^fit_from, fit_to - fit_from),
      # % change is only meaningful when the series is strictly positive. Phaeo is
      # modelled on a LINEAR scale and its fitted line can cross zero, which makes
      # a ratio nonsense (it produced "-103%"), so it is left NA there.
      pct_change = ifelse(scale == "log10", 100 * (10^(fit_to - fit_from) - 1),
                          ifelse(fit_from > 0 & fit_to > 0,
                                 100 * (fit_to / fit_from - 1), NA_real_)),
      direction = ifelse(abs_change < 0, "decline", "increase"))
  cat("\n---- seasonal trend: change across the fitted span ----\n")
  cat("(pct_change is NA for linear-scale series whose fit crosses zero; use abs_change)\n")
  print(as.data.frame(season_summary %>%
          transmute(series, season, yr_from, yr_to,
                    abs_change = round(abs_change, 3),
                    pct_change = round(pct_change, 1), direction)), row.names = FALSE)
  safe_write_csv(season_summary, file.path(PATHS$out, "SUMMARY_seasonal_trends.csv"))
}

## ---- 4. early vs recent window ---------------------------------------------
if (exists("inst_contrast")) {
  cat("\n---- early vs recent bottle window (deseasonalised) ----\n")
  print(as.data.frame(inst_contrast[, c("series", "delta_log10", "pct_change")]),
        row.names = FALSE)
}

cat("\nAll outputs written to:", PATHS$out, "\n")
cat("###########################################################\n")
