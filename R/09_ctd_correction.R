# =============================================================================
# 09_ctd_correction.R
# Multiplicative correction for CTD fluorescence, anchored to extracted bottle
# chl, so that   fluorescence * correction   is on the bottle (ug/L chl) scale.
#
# ---------------------------------------------------------------------------
# THE CALCULATION, EXPLICITLY
#   1. For every matched pair i (one GF/F bottle sample matched to the nearest
#      CTD fluorescence bin, same cast, within the depth/date tolerance):
#
#           ratio_i = chl_bottle_i / fluor_ctd_i          [ug/L per fluor unit]
#
#   2. The correction for a group G (a cast, an instrument, an instrument-year)
#      is the GEOMETRIC mean of those ratios:
#
#           corr_G = exp( mean( log(ratio_i) ) ),  i in G
#
#      Geometric (not arithmetic) because the correction is multiplicative and
#      the ratios are roughly log-normal; it is the unbiased centre in log space
#      and is not dragged around by one large ratio.
#
#   3. Apply:   fluor_corrected = fluor_raw * corr_G
#      By construction the corrected fluorescence has the same geometric mean as
#      the bottle chl for the samples in that group.
# ---------------------------------------------------------------------------
# Grouping levels (all from the same ratio_i, only the grouping changes):
#   corr_cast             per CTD cast   - only casts that have bottle matchups
#   corr_instrument_year  per instrument x year, but only where the year has at
#                         least PARAMS$corr_min_n matchups; thin years are set NA
#                         (so they fall through to corr_instrument) AND excluded
#                         from the corr_instrument geomean. corr_instrument_year_raw
#                         keeps the unfiltered value for inspection.
#   corr_instrument       per instrument, from well-sampled instrument-years only
#   corr_trend            model-based, defined for EVERY cast (fills all gaps):
#                         lm( log10(ratio) ~ year + instrument )
#                         i.e. a common drift-over-time slope plus a per-instrument
#                         offset. Predicted at that cast's year+instrument, then
#                         back-transformed (10^). Falls back to a year-only model
#                         if a cast's instrument never had a bottle matchup.
#
#   corr_best  = first non-missing of  cast > instrument_year > instrument > trend
#   corr_source = which of those it came from.
# Uses GF/F bottles only (a2_match is built from bottle_gff).
# =============================================================================


a2_match$year  <- as.integer(a2_match$year)
a2_match$ratio <- a2_match$chl / a2_match$ctd_fluor   # step 1

## ---- step 2: group corrections ---------------------------------------------
cast_corr <- a2_match %>% group_by(Date) %>%
  summarise(n_match_cast = n(), corr_cast = geomean(ratio), .groups = "drop")

# Flag thin instrument-years (< PARAMS$corr_min_n matchups). They are neither
# used directly nor allowed to distort the instrument-level geomean.
a2_flagged <- a2_match %>%
  left_join(a2_match %>% count(instrument, year, name = "n_iy"),
            by = c("instrument", "year")) %>%
  mutate(thin_iy = n_iy < PARAMS$corr_min_n)

inst_corr <- a2_flagged %>%
  group_by(instrument) %>%
  summarise(n_match_inst = sum(!thin_iy),
            n_all_inst   = n(),
            # fall back to all matchups if an instrument has no well-sampled year
            corr_instrument = ifelse(sum(!thin_iy) > 0,
                                     geomean(ratio[!thin_iy]), geomean(ratio)),
            .groups = "drop")

instyr_corr <- a2_flagged %>%
  group_by(instrument, year) %>%
  summarise(n_match_instyr = n(), corr_instrument_year_raw = geomean(ratio),
            .groups = "drop") %>%
  mutate(corr_instrument_year = ifelse(n_match_instyr >= PARAMS$corr_min_n,
                                       corr_instrument_year_raw, NA_real_))

.thin <- instyr_corr %>% filter(n_match_instyr < PARAMS$corr_min_n)
if (nrow(.thin)) {
  cat(sprintf("\nExcluded %d instrument-year(s) with n < %d (unreliable):\n",
              nrow(.thin), PARAMS$corr_min_n))
  print(as.data.frame(.thin[, c("instrument", "year", "n_match_instyr",
                                "corr_instrument_year_raw")]), row.names = FALSE)
}

cat("\n--- corr_instrument ---\n");      print(inst_corr)
cat("\n--- corr_instrument_year ---\n"); print(as.data.frame(instyr_corr), row.names = FALSE)

# drift model: common slope in time + per-instrument offset
drift_m      <- lm(log10(ratio) ~ year + instrument, data = a2_match)
drift_m_year <- lm(log10(ratio) ~ year, data = a2_match)   # fallback
cat("\n--- drift model: log10(ratio) ~ year + instrument ---\n"); print(summary(drift_m))

## ---- assemble per-cast correction table ------------------------------------
known_inst <- unique(a2_match$instrument)

ctd_corr <- ctd_cast %>%
  transmute(Date, year, doy, instrument, fluor_int50) %>%
  left_join(cast_corr,   by = "Date") %>%
  left_join(inst_corr,   by = "instrument") %>%
  left_join(instyr_corr, by = c("instrument", "year"))

# corr_trend: predict per cast (instrument model where possible, else year-only)
ctd_corr$corr_trend <- NA_real_
ok <- ctd_corr$instrument %in% known_inst
if (any(ok))
  ctd_corr$corr_trend[ok] <- 10^predict(
    drift_m, newdata = data.frame(year = ctd_corr$year[ok],
                                  instrument = ctd_corr$instrument[ok]))
if (any(!ok))
  ctd_corr$corr_trend[!ok] <- 10^predict(
    drift_m_year, newdata = data.frame(year = ctd_corr$year[!ok]))

ctd_corr <- ctd_corr %>%
  mutate(n_match_cast   = ifelse(is.na(n_match_cast), 0L, n_match_cast),
         n_match_instyr = ifelse(is.na(n_match_instyr), 0L, n_match_instyr))

# corr_best: take the first available level in PARAMS$corr_priority order.
# Default prefers instrument-level over the per-cast factor: instrument separates
# cleanly and the within-instrument ratio spread is tight, whereas per-cast
# factors inherit the scatter of the A2 relationship (R^2 ~ 0.3).
.level_col <- c(cast = "corr_cast", instrument_year = "corr_instrument_year",
                instrument = "corr_instrument", trend = "corr_trend")
ctd_corr$corr_best   <- NA_real_
ctd_corr$corr_source <- NA_character_
for (lv in PARAMS$corr_priority) {
  cn <- .level_col[[lv]]
  fill <- is.na(ctd_corr$corr_best) & !is.na(ctd_corr[[cn]])
  ctd_corr$corr_best[fill]   <- ctd_corr[[cn]][fill]
  ctd_corr$corr_source[fill] <- lv
}

ctd_corr <- ctd_corr %>%
  mutate(  # step 3: corrected integrated fluorescence under each scheme
    fluor_int50_corr_inst     = fluor_int50 * corr_instrument,
    fluor_int50_corr_instyear = fluor_int50 * corr_instrument_year,
    fluor_int50_corr_best     = fluor_int50 * corr_best) %>%
  arrange(Date)

safe_write_csv(ctd_corr, file.path(PATHS$out, "CTD_fluor_correction_by_cast.csv"))

## ---- per-row corrected fluorescence (join back onto every CTD observation) --
ctd_long_corr <- ctd_long %>%
  left_join(ctd_corr %>% select(Date, corr_instrument, corr_instrument_year,
                                corr_best, corr_source), by = "Date") %>%
  mutate(fluor_corr_inst     = fluor * corr_instrument,
         fluor_corr_instyear = fluor * corr_instrument_year,
         fluor_corr_best     = fluor * corr_best)

safe_write_csv(ctd_long_corr, file.path(PATHS$out, "CTD_corrected_fluorescence.csv"))

cat("\n==================== CTD FLUORESCENCE CORRECTION ====================\n")
cat(sprintf("CTD casts: %d. corr_best priority: %s\n", nrow(ctd_corr),
            paste(PARAMS$corr_priority, collapse = " > ")))
cat("corr_source used:\n"); print(table(ctd_corr$corr_source, useNA = "ifany"))
cat(sprintf("corr_best range: %.2f - %.2f;  drift %.3f log10/yr\n",
            min(ctd_corr$corr_best, na.rm = TRUE), max(ctd_corr$corr_best, na.rm = TRUE),
            coef(drift_m)[["year"]]))

## ---- boxplots of the ratios behind each correction group -------------------
p_corr_box_inst <- ggplot(a2_match, aes(instrument, ratio, fill = instrument)) +
  geom_boxplot(outlier.size = 0.7) +
  stat_summary(fun = geomean, geom = "point", shape = 23, size = 3, fill = "white") +
  scale_y_log10() + scale_fill_brewer(palette = "Dark2", guide = "none") +
  labs(x = NULL, y = "bottle chl / CTD fluor  (ratio)",
       title = "Correction ratios by instrument (corr_instrument)",
       subtitle = "white diamond = geometric mean = the correction factor") +
  theme_bw()

p_corr_box_instyr <- ggplot(a2_match, aes(factor(year), ratio, fill = instrument)) +
  geom_boxplot(outlier.size = 0.6) +
  stat_summary(fun = geomean, geom = "point", shape = 23, size = 2.2, fill = "white",
               position = position_dodge(width = 0.75)) +
  scale_y_log10() + scale_fill_brewer(palette = "Dark2", name = "Instrument") +
  labs(x = NULL, y = "bottle chl / CTD fluor  (ratio)",
       title = "Correction ratios by instrument x year (corr_instrument_year)") +
  theme_bw() + theme(legend.position = "bottom")

## ---- correction factor through time ----------------------------------------
p_corr_ts <- ggplot(ctd_corr, aes(Date, corr_best)) +
  geom_line(colour = "grey70") +
  geom_point(aes(colour = corr_source, shape = instrument), size = 2) +
  scale_y_log10() +
  labs(x = NULL, y = "Correction factor (x fluorescence)", colour = "Source",
       shape = "Instrument", title = "CTD fluorescence correction factor over time") +
  theme_bw()

## ---- seasonal interannual figures on the CORRECTED CTD series --------------
# Same v3-style presentation as 08 (which defines these helpers, so 09 must run
# after 08). Points coloured by instrument.
season_corr_plots <- list()
if (exists("fit_season_series") && exists("plot_season_series")) {
  corr_series <- list(
    list(col = "fluor_int50_corr_instyear",
         label = "CTD chl 0-50 m corrected by instrument-year (ug/L)",
         file  = "SEASON_CTD_chl_0_50_m_corr_instrument_year.png"),
    list(col = "fluor_int50_corr_inst",
         label = "CTD chl 0-50 m corrected by instrument (ug/L)",
         file  = "SEASON_CTD_chl_0_50_m_corr_instrument.png"),
    # corr_best = instrument-year where well sampled (n >= PARAMS$corr_min_n),
    # else instrument, else trend. Full coverage AND uses the finer correction
    # wherever it is trustworthy - the recommended production series.
    list(col = "fluor_int50_corr_best",
         label = "CTD chl 0-50 m corrected by corr_best (ug/L)",
         file  = "SEASON_CTD_chl_0_50_m_corr_best.png"))
  season_corr_pred <- list()
  for (cs in corr_series) {
    res <- fit_season_series(ctd_corr, cs$col, logt = TRUE, colour_col = "instrument")
    p   <- plot_season_series(res, cs$label)
    if (!is.null(p)) {
      ggsave(file.path(PATHS$out, cs$file), p, width = 10, height = 4, dpi = 300, bg = "white")
      season_corr_plots[[cs$label]] <- p
    } else message("09: not enough seasonal data for '", cs$label, "'")
    if (!is.null(res$preds) && nrow(res$preds)) {
      pp <- res$preds; pp$series <- cs$label; pp$scale <- "log10"
      season_corr_pred[[cs$label]] <- pp
    }
  }
  season_corr_pred <- if (length(season_corr_pred)) do.call(rbind, season_corr_pred) else NULL
  if (!is.null(season_corr_pred))
    safe_write_csv(season_corr_pred, file.path(PATHS$out, "SEASON_predictions_corrected.csv"))
  cat(sprintf("09: %d corrected seasonal figures written\n", length(season_corr_plots)))
} else {
  message("09: run 08_seasonal_trends.R first for the corrected seasonal figures.")
}

ggsave(file.path(PATHS$out, "CORR_box_by_instrument.png"), p_corr_box_inst,
       width = 7, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(PATHS$out, "CORR_box_by_instrument_year.png"), p_corr_box_instyr,
       width = 9, height = 5, dpi = 300, bg = "white")
ggsave(file.path(PATHS$out, "CORR_factor_timeseries.png"), p_corr_ts,
       width = 8, height = 4.5, dpi = 300, bg = "white")
