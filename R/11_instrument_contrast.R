# =============================================================================
# 11_instrument_contrast.R   (replaces the old 07_period_contrast.R)
#
# Compare methods over the two windows in which bottle chl actually exists
# (PARAMS$bottle_windows: 2009-2013 and 2020-2025), framed by INSTRUMENT rather
# than by an arbitrary "era" break. Restricting to those windows means every
# method is summarised over the same calendar span - between them there are no
# bottles at all, so any contrast spanning the gap compares different things.
#
# Sampling day-of-year has drifted toward summer in recent years, which would
# bias a raw mean. Values are therefore DESEASONALISED first: each series is
# expressed as a log10 anomaly from its own day-of-year climatology (a cyclic
# GAM where there is enough data, else a monthly mean), and window summaries are
# taken on the anomaly.
#
# Series compared: raw CTD 0-50 m, CORRECTED CTD 0-50 m (corr_best), bottle chl
# 0-50 m, bottle surface, bottle chl-max, satellite surface.
# Runs AFTER 09 because it needs the corrected CTD.
# Produces: inst_contrast (table), p_inst_contrast (figure).
# =============================================================================

# deseasonalise: log10 value minus its own day-of-year climatology
deseason <- function(df, value_col) {
  d <- df %>%
    transmute(year = as.integer(year), doy = as.integer(doy),
              instrument = if ("instrument" %in% names(df)) as.character(instrument) else NA_character_,
              val = suppressWarnings(as.numeric(.data[[value_col]]))) %>%
    filter(is.finite(val), val > 0) %>%
    mutate(logv = log10(val))
  if (!nrow(d)) return(NULL)
  if (nrow(d) >= 30 && length(unique(d$doy)) >= 10) {
    m <- mgcv::gam(logv ~ s(doy, bs = "cc"), data = d, method = "REML")
    d$anom <- d$logv - as.numeric(predict(m, d))
  } else {
    d <- d %>% mutate(mon = ((doy - 1) %/% 30) + 1) %>%
      group_by(mon) %>% mutate(anom = logv - mean(logv, na.rm = TRUE)) %>% ungroup()
  }
  d %>% mutate(window = bottle_window(year)) %>% filter(!is.na(window))
}

.series <- list(
  list(df = ctd_corr,    col = "fluor_int50",           lab = "CTD 0-50 m (raw)"),
  list(df = ctd_corr,    col = "fluor_int50_corr_best", lab = "CTD 0-50 m (corrected)"),
  list(df = bottle_cast, col = "chl_int50",             lab = "Bottle chl 0-50 m"),
  list(df = bottle_cast, col = "chl_surf",              lab = "Bottle chl surface"),
  list(df = bottle_cast, col = "chl_max",               lab = "Bottle chl max"),
  list(df = sat_daily,   col = "chlor_a",               lab = "Satellite chl surface")
)

inst_obs <- bind_rows(lapply(.series, function(s) {
  d <- deseason(s$df, s$col)
  if (is.null(d) || !nrow(d)) return(NULL)
  d$series <- s$lab
  d
}))

if (is.null(inst_obs) || !nrow(inst_obs)) {
  message("11: no data in the bottle windows; skipping.")
} else {

win_lv <- c(sprintf("%d-%d", PARAMS$bottle_windows$early[1], PARAMS$bottle_windows$early[2]),
            sprintf("%d-%d", PARAMS$bottle_windows$recent[1], PARAMS$bottle_windows$recent[2]))
inst_obs$window <- factor(inst_obs$window, levels = win_lv)

## ---- window contrast per series --------------------------------------------
inst_contrast <- inst_obs %>%
  group_by(series, window) %>%
  summarise(n = n(), mean_anom = mean(anom, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = window, values_from = c(n, mean_anom)) %>%
  mutate(delta_log10 = .data[[paste0("mean_anom_", win_lv[2])]] -
                       .data[[paste0("mean_anom_", win_lv[1])]],
         pct_change  = 100 * (10^delta_log10 - 1))

cat("\n============ EARLY vs RECENT BOTTLE WINDOW (deseasonalised) ============\n")
cat(sprintf("windows: %s  vs  %s\n", win_lv[1], win_lv[2]))
print(as.data.frame(inst_contrast), row.names = FALSE)
safe_write_csv(inst_contrast, file.path(PATHS$out, "WINDOW_contrast_by_series.csv"))

## ---- figure: distribution per window, coloured by instrument ---------------
p_inst_contrast <- ggplot(inst_obs, aes(window, anom)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_boxplot(outlier.shape = NA, fill = "grey92", colour = "grey40") +
  geom_jitter(aes(colour = instrument), width = 0.18, alpha = 0.65, size = 1.3) +
  facet_wrap(~ series, nrow = 2) +
  scale_colour_brewer(palette = "Dark2", name = "Instrument", na.value = "grey60") +
  labs(x = NULL, y = "Deseasonalised log10 anomaly",
       title = "Early vs recent bottle window, by method",
       subtitle = "restricted to years with bottle data; day-of-year climatology removed") +
  theme_bw() + theme(legend.position = "bottom")

ggsave(file.path(PATHS$out, "WINDOW_contrast_by_series.png"), p_inst_contrast,
       width = 10, height = 6, dpi = 300, bg = "white")

## ---- per-instrument summary of the corrected CTD ---------------------------
inst_summary <- inst_obs %>%
  filter(series == "CTD 0-50 m (corrected)", !is.na(instrument)) %>%
  group_by(instrument, window) %>%
  summarise(n = n(), mean_anom = round(mean(anom, na.rm = TRUE), 3), .groups = "drop")
if (nrow(inst_summary)) {
  cat("\n--- corrected CTD anomaly by instrument x window ---\n")
  print(as.data.frame(inst_summary), row.names = FALSE)
}

}
