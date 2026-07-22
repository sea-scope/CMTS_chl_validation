# =============================================================================
# 02_A2_bottle_ctd_matchup.R
# Calibrate the CTD fluorometer against extracted bottle chl.
# Match each GF/F bottle sample to the nearest CTD fluorescence bin (same cast),
# then ask: is the fluorescence-per-unit-chl relationship STABLE over time?
#   - stable slope  -> CTD fluorescence is a faithful chl proxy; a fluor trend
#                      is a real chl trend.
#   - drifting slope -> the CTD trend is (partly) a calibration artifact.
# Produces: a2_match (matched pairs), a2_fit (overall model), a2_by_year.
# =============================================================================

## ---- build matchups --------------------------------------------------------
# For one bottle sample, return BOTH the depth-window mean and the single
# nearest CTD bin, so the window choice can be tested. Consistent field list.
.match_one <- function(bd, bdepth) {
  na <- list(fluor_win = NA_real_, n_bins = 0, depth_win = NA_real_,
             fluor_near = NA_real_, depth_near = NA_real_, instr = NA_character_)
  cand <- ctd_long[abs(ctd_long$Date - bd) <= PARAMS$match_date_tol, ]
  if (!nrow(cand)) return(na)
  dd <- abs(cand$depth - bdepth)
  i <- which.min(dd)
  if (dd[i] > PARAMS$match_depth_tol) return(na)
  inwin <- which(dd <= PARAMS$match_depth_window)
  list(fluor_win  = if (length(inwin)) mean(cand$fluor[inwin], na.rm = TRUE) else NA_real_,
       n_bins     = length(inwin),
       depth_win  = if (length(inwin)) mean(cand$depth[inwin], na.rm = TRUE) else NA_real_,
       fluor_near = cand$fluor[i],
       depth_near = cand$depth[i],
       instr      = cand$instrument[i])
}

# bottle_gff is GF/F-only by construction (filtered in 01_load_data.R); the size
# fractions (5/20 um) never enter A2. Guard in case that ever changes.
stopifnot(!"filter" %in% names(bottle_gff))   # bottle_gff has already collapsed filter to GF/F
a2_match <- bottle_gff %>%
  mutate(.m = purrr::map2(Date, depth, .match_one),
         ctd_fluor_win     = purrr::map_dbl(.m, "fluor_win"),
         ctd_n_bins        = purrr::map_dbl(.m, "n_bins"),
         ctd_depth_win     = purrr::map_dbl(.m, "depth_win"),
         ctd_fluor_nearest = purrr::map_dbl(.m, "fluor_near"),
         ctd_depth         = purrr::map_dbl(.m, "depth_near"),
         instrument        = purrr::map_chr(.m, "instr")) %>%
  select(-.m) %>%
  # primary value = window mean; fall back to nearest bin if the window is empty
  mutate(ctd_fluor    = ifelse(is.finite(ctd_fluor_win), ctd_fluor_win, ctd_fluor_nearest),
         match_method = ifelse(is.finite(ctd_fluor_win), "window", "nearest")) %>%
  filter(is.finite(ctd_fluor), ctd_fluor > 0, chl > 0)

cat(sprintf("A2 matchup: +/-%g m window (mean of %.1f CTD bins on average)\n",
            PARAMS$match_depth_window, mean(a2_match$ctd_n_bins[a2_match$match_method == "window"])))
print(table(a2_match$match_method))

if (nrow(a2_match) < 5)
  stop("A2: too few bottle<->CTD matchups (", nrow(a2_match),
       "). Check date/depth tolerances in PARAMS or the CTD date alignment.")

cat(sprintf("\nA2: %d bottle GF/F samples matched to CTD fluorescence (%d-%d)\n",
            nrow(a2_match), min(a2_match$year), max(a2_match$year)))
cat("Matchups per instrument:\n"); print(table(a2_match$instrument))

## ---- overall calibration (log-log) -----------------------------------------
a2_match <- a2_match %>% mutate(log_chl = log10(chl), log_fluor = log10(ctd_fluor))
a2_fit <- lm(log_chl ~ log_fluor, data = a2_match)
a2_match$resid <- residuals(a2_fit)   # + = bottle chl ABOVE what fluorescence predicts
cat("\n--- Overall log10(bottle chl) ~ log10(CTD fluor) ---\n")
print(summary(a2_fit))

## ---- calibration by INSTRUMENT ---------------------------------------------
# The CTD `instrument` column identifies which CTD took the measurement, so it
# is the natural grouping for a sensor-calibration comparison (4 instruments).
a2_by_instrument <- a2_match %>%
  group_by(instrument) %>%
  group_modify(~{
    co <- if (nrow(.x) >= 3) coef(lm(log_chl ~ log_fluor, .x)) else c(NA, NA)
    tibble(n = nrow(.x),
           yr_min = min(.x$year), yr_max = max(.x$year),
           intercept = co[1], slope = co[2],
           mean_ratio = mean(.x$chl / .x$ctd_fluor, na.rm = TRUE))
  }) %>% ungroup()
cat("\n--- Calibration slope/intercept by instrument ---\n"); print(a2_by_instrument)

## ---- sensitivity: depth window vs single nearest bin -----------------------
# Does averaging over +/-1 m change the answer? Compare the correction factor
# (geometric mean of chl/fluor) computed both ways, per instrument.
.gm <- function(x) { x <- x[is.finite(x) & x > 0]; if (!length(x)) NA_real_ else exp(mean(log(x))) }
a2_window_sens <- a2_match %>%
  filter(is.finite(ctd_fluor_nearest), ctd_fluor_nearest > 0) %>%
  group_by(instrument) %>%
  summarise(n = n(),
            corr_window  = .gm(chl / ctd_fluor),
            corr_nearest = .gm(chl / ctd_fluor_nearest),
            pct_diff = 100 * (corr_window / corr_nearest - 1),
            cor_log_fluor = cor(log10(ctd_fluor), log10(ctd_fluor_nearest)),
            .groups = "drop")
cat("\n--- Sensitivity: +/-", PARAMS$match_depth_window,
    "m window vs nearest bin ---\n", sep = "")
print(a2_window_sens)
safe_write_csv(a2_window_sens, file.path(PATHS$out, "A2_window_sensitivity.csv"))

## ---- per-year calibration (drift test) -------------------------------------
fit_slope <- function(d) if (nrow(d) >= 4) coef(lm(log_chl ~ log_fluor, d)) else c(NA, NA)
a2_by_year <- a2_match %>%
  group_by(year) %>%
  group_modify(~{
    co <- fit_slope(.x)
    tibble(n = nrow(.x), intercept = co[1], slope = co[2],
           mean_ratio = mean(.x$chl / .x$ctd_fluor, na.rm = TRUE))
  }) %>%
  ungroup()
cat("\n--- Calibration by year ---\n"); print(a2_by_year)

# NOTE: a year-only drift test, lm(log10(mean_ratio) ~ year), used to live here.
# It was removed in the audit: with only ~10 yearly points it is underpowered AND
# confounded, because `year` proxies for the instrument changeover. Once
# instrument is in the model (09_ctd_correction.R) the year coefficient flips
# sign. The instrument-aware model is the only defensible test.

## ---- plots -----------------------------------------------------------------
# scatter: points + one regression line PER INSTRUMENT, plus the 1:1 (chl == fluor).
# Draw the 1:1 explicitly across the data range so it is correct under log axes.
rng11 <- range(c(a2_match$ctd_fluor, a2_match$chl), na.rm = TRUE)
line11 <- data.frame(x = rng11, y = rng11)
p_a2_scatter <- ggplot(a2_match, aes(ctd_fluor, chl, colour = instrument)) +
  geom_line(data = line11, aes(x, y), inherit.aes = FALSE,
            linetype = "dashed", colour = "grey40") +
  geom_point(alpha = 0.75, size = 2) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.9) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_brewer(palette = "Dark2", name = "Instrument") +
  annotate("text", x = rng11[1], y = rng11[2], label = "dashed = 1:1",
           hjust = 0, size = 3, colour = "grey40") +
  labs(x = "CTD fluorescence (mg m-3)", y = "Bottle chl a (ug/L, GF/F)",
       title = "A2: bottle chl vs CTD fluorescence, by instrument") +
  theme_bw() + theme(legend.position = "bottom")

p_a2_resid <- ggplot(a2_match, aes(factor(year), resid, fill = instrument)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_boxplot(outlier.size = 0.6) +
  scale_fill_brewer(palette = "Dark2", name = "Instrument") +
  labs(x = "Year", y = "Calibration residual (log10)",
       title = "A2: residuals by year and instrument",
       subtitle = "+ = bottle chl above fluorescence prediction; a trend across years = sensor drift") +
  theme_bw() + theme(legend.position = "bottom")

# scatter shaded by BOTTLE depth (is the bottle:fluor relationship depth-dependent?)
p_a2_depth <- ggplot(a2_match, aes(ctd_fluor, chl, colour = depth)) +
  geom_line(data = line11, aes(x, y), inherit.aes = FALSE,
            linetype = "dashed", colour = "grey40") +
  geom_point(size = 2, alpha = 0.85) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_viridis_c(name = "Bottle\ndepth (m)", direction = -1) +
  labs(x = "CTD fluorescence (mg m-3)", y = "Bottle chl a (ug/L, GF/F)",
       title = "A2: bottle chl vs CTD fluorescence, by bottle depth") +
  theme_bw()

ggsave(file.path(PATHS$out, "A2_bottle_ctd_scatter.png"), p_a2_scatter,
       width = 7, height = 5, dpi = 300, bg = "white")
ggsave(file.path(PATHS$out, "A2_bottle_ctd_by_depth.png"), p_a2_depth,
       width = 7, height = 5, dpi = 300, bg = "white")
ggsave(file.path(PATHS$out, "A2_bottle_ctd_residuals.png"), p_a2_resid,
       width = 7, height = 4, dpi = 300, bg = "white")
safe_write_csv(a2_by_year, file.path(PATHS$out, "A2_calibration_by_year.csv"))
safe_write_csv(a2_by_instrument, file.path(PATHS$out, "A2_calibration_by_instrument.csv"))
