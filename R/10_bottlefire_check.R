# =============================================================================
# 10_bottlefire_check.R
# Independent cross-check of the CTD correction using Sea-Bird BOTTLE-FIRE data.
#
# Why: CTD_DMC_2_combined is the DOWNCAST, but the Niskins fire on the UPCAST, so
# every downcast matchup compares measurements taken minutes apart (up to ~15 if
# there was a second cast). The .bl bottle-fire files record the CTD data in the
# few seconds bracketing each firing - i.e. the water the bottle actually sampled.
# Those exist for the rosettes only (IraC, Bowditch) = 2018-2025, so this cannot
# replace the downcast correction (the Runge era has none); it CHECKS it.
#
# Handling per CT's notes:
#   - several bottles may be fired at one nominal depth and differ by ~1 m from
#     ship motion  -> cluster fires within PARAMS$fire_cluster_tol and AVERAGE
#     their fluorescence into one observation per depth.
#   - the logged chl sample depth may differ from the CTD fire depth -> match to
#     the NEAREST fire depth, within PARAMS$fire_match_tol.
#   - not every chl sample has a fire record -> unmatched samples are simply
#     dropped here (this module is a check, not the production correction).
# Produces: fire_match, fire_inst_corr, fire_instyr_corr, corr_compare.
# =============================================================================


if (is.null(PATHS$bottle_fires) || !file.exists(PATHS$bottle_fires)) {
  message("10: bottle-fire file not found - run extract_bottle_fires.R first. Skipping.")
} else {

fires_raw <- read.csv(PATHS$bottle_fires, stringsAsFactors = FALSE) %>%
  transmute(Date = as.Date(date),
            station = as.character(station),
            depth_fire = suppressWarnings(as.numeric(depth_m)),
            fluor_fire = suppressWarnings(as.numeric(fluor_mg_m3))) %>%
  filter(!is.na(Date), station != "DMC-1",          # keep DMC-2 / unknown
         is.finite(depth_fire), is.finite(fluor_fire), fluor_fire > 0)

n_shallow <- sum(fires_raw$depth_fire < PARAMS$fire_min_depth, na.rm = TRUE)
fires_raw <- fires_raw %>% filter(depth_fire >= PARAMS$fire_min_depth)
cat(sprintf("10: dropped %d sub-%g m fires (air-water interface artefacts)\n",
            n_shallow, PARAMS$fire_min_depth))

## ---- cluster fires at the same nominal depth, then average -----------------
cluster_id <- function(d, tol) {
  o <- order(d); id <- integer(length(d)); k <- 1L; id[o[1]] <- k
  if (length(o) > 1) for (i in 2:length(o)) {
    if (d[o[i]] - d[o[i - 1]] > tol) k <- k + 1L
    id[o[i]] <- k
  }
  id
}

fire_depths <- fires_raw %>%
  group_by(Date) %>%
  mutate(cl = cluster_id(depth_fire, PARAMS$fire_cluster_tol)) %>%
  group_by(Date, cl) %>%
  summarise(depth_fire = mean(depth_fire), fluor_fire = mean(fluor_fire),
            n_fires = n(), .groups = "drop")

cat(sprintf("\n10: %d fire records -> %d averaged depth groups on %d dates\n",
            nrow(fires_raw), nrow(fire_depths), length(unique(fire_depths$Date))))

## ---- match chl samples to the nearest fire depth ---------------------------
fire_match <- bottle_gff %>%
  mutate(.bid = dplyr::row_number()) %>%
  inner_join(fire_depths, by = "Date", relationship = "many-to-many") %>%
  mutate(ddiff = abs(depth_fire - depth)) %>%
  filter(ddiff <= PARAMS$fire_match_tol) %>%
  group_by(.bid) %>% slice_min(ddiff, n = 1, with_ties = FALSE) %>% ungroup() %>%
  filter(chl > 0) %>%
  # bottle_gff already carries `instrument` (added in 01_load_data.R); joining it
  # again here would produce instrument.x / instrument.y and lose the column.
  mutate(year = as.integer(year), ratio_fire = chl / fluor_fire)

if (nrow(fire_match) < 5) {
  message("10: too few bottle-fire matchups (", nrow(fire_match), "). Skipping comparison.")
} else {

cat(sprintf("10: %d chl samples matched to a bottle-fire depth (%d-%d)\n",
            nrow(fire_match), min(fire_match$year), max(fire_match$year)))
print(table(fire_match$instrument, useNA = "ifany"))

## ---- corrections derived from the fire data --------------------------------
fire_inst_corr <- fire_match %>% group_by(instrument) %>%
  summarise(n_fire = n(), corr_fire = geomean(ratio_fire), .groups = "drop")
fire_instyr_corr <- fire_match %>% group_by(instrument, year) %>%
  summarise(n_fire = n(), corr_fire = geomean(ratio_fire), .groups = "drop")

cat("\n--- correction from BOTTLE-FIRE data, by instrument ---\n"); print(fire_inst_corr)

## ---- compare with the downcast-derived corrections (module 09) -------------
corr_compare <- inst_corr %>%
  select(instrument, n_down = n_match_inst, corr_downcast = corr_instrument) %>%
  full_join(fire_inst_corr, by = "instrument") %>%
  mutate(ratio_fire_over_down = corr_fire / corr_downcast,
         pct_diff = 100 * (corr_fire / corr_downcast - 1))
cat("\n==================== DOWNCAST vs BOTTLE-FIRE CORRECTION ====================\n")
print(as.data.frame(corr_compare), row.names = FALSE)

# use the RAW instrument-year value here: this is a diagnostic comparison, so we
# want to see thin years (which 09 excludes from production) rather than NA.
corr_compare_yr <- instyr_corr %>%
  select(instrument, year, n_down = n_match_instyr,
         corr_downcast = corr_instrument_year_raw) %>%
  full_join(fire_instyr_corr, by = c("instrument", "year")) %>%
  arrange(instrument, year)
cat("\n--- by instrument x year ---\n"); print(as.data.frame(corr_compare_yr), row.names = FALSE)

safe_write_csv(corr_compare,    file.path(PATHS$out, "FIRE_vs_downcast_correction.csv"))
safe_write_csv(corr_compare_yr, file.path(PATHS$out, "FIRE_vs_downcast_correction_by_year.csv"))

## ---- PAIRED comparison: both corrections on the SAME samples ---------------
# The group-level table above is confounded: the downcast and fire corrections
# are computed over different sample sets (e.g. downcast IraC includes 2013,
# which has no fire data). Restricting to samples that have BOTH a downcast and
# a fire match is the apples-to-apples test.
# carry the match quality fields so an outlier can be attributed to a poor
# depth match (large ddiff) vs a genuine down/upcast difference
fluor_pair <- fire_match %>%
  select(Date, depth, depth_fire, ddiff, n_fires, instrument, year, chl, fluor_fire) %>%
  inner_join(a2_match %>% select(Date, depth, ctd_fluor, ctd_n_bins), by = c("Date", "depth")) %>%
  mutate(fire_over_down = fluor_fire / ctd_fluor,
         lr = log10(fire_over_down),
         outlier = abs(lr) > log10(2))    # flag > 2-fold disagreement

cat(sprintf("\n10: %d paired samples; %d disagree by more than 2-fold\n",
            nrow(fluor_pair), sum(fluor_pair$outlier, na.rm = TRUE)))
cat("\n---- most discrepant downcast vs bottle-fire pairs ----\n")
print(fluor_pair %>%
        arrange(desc(abs(lr))) %>%
        transmute(Date, chl_depth = depth, fire_depth = round(depth_fire, 1),
                  ddiff = round(ddiff, 2), n_fires, instrument,
                  chl = round(chl, 2),
                  downcast = round(ctd_fluor, 3), fire = round(fluor_fire, 3),
                  fire_over_down = round(fire_over_down, 2)) %>%
        head(6) %>% as.data.frame(), row.names = FALSE)

safe_write_csv(fluor_pair, file.path(PATHS$out, "FIRE_vs_downcast_paired_samples.csv"))

if (nrow(fluor_pair) >= 5) {
  corr_paired <- fluor_pair %>%
    group_by(instrument) %>%
    summarise(n_paired         = n(),
              corr_down_paired = geomean(chl / ctd_fluor),
              corr_fire_paired = geomean(chl / fluor_fire),
              pct_diff         = 100 * (geomean(chl / fluor_fire) / geomean(chl / ctd_fluor) - 1),
              gm_fluor_ratio   = geomean(fluor_fire / ctd_fluor),
              .groups = "drop")
  cat("\n---- PAIRED (same samples): downcast vs bottle-fire correction ----\n")
  print(as.data.frame(corr_paired), row.names = FALSE)
  safe_write_csv(corr_paired, file.path(PATHS$out, "FIRE_vs_downcast_paired.csv"))
}

p_fire_fluor <- NULL
if (nrow(fluor_pair) >= 5) {
  rngf <- range(c(fluor_pair$fluor_fire, fluor_pair$ctd_fluor), na.rm = TRUE)
  p_fire_fluor <- ggplot(fluor_pair, aes(ctd_fluor, fluor_fire, colour = instrument)) +
    geom_line(data = data.frame(x = rngf, y = rngf), aes(x, y), inherit.aes = FALSE,
              linetype = "dashed", colour = "grey40") +
    geom_point(size = 2, alpha = 0.85) +
    # label the >2-fold disagreements with date + depth so they can be chased down
    geom_text(data = subset(fluor_pair, outlier),
              aes(label = paste0(format(Date, "%Y-%m-%d"), "  ", depth, "m")),
              hjust = -0.08, vjust = 0.4, size = 2.7, show.legend = FALSE) +
    scale_x_log10(expand = expansion(mult = c(0.05, 0.25))) + scale_y_log10() +
    scale_colour_brewer(palette = "Dark2", name = "Instrument") +
    labs(x = "Downcast fluorescence at matched depth",
         y = "Bottle-fire fluorescence (upcast)",
         title = "Same chl sample: downcast vs bottle-fire fluorescence",
         subtitle = "dashed = 1:1; labelled points disagree by >2-fold") +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path(PATHS$out, "FIRE_vs_downcast_fluorescence.png"), p_fire_fluor,
         width = 7, height = 5, dpi = 300, bg = "white")
  cat(sprintf("\n10: %d samples have BOTH a downcast and a bottle-fire match; median fire/downcast fluor ratio = %.2f\n",
              nrow(fluor_pair), median(fluor_pair$fluor_fire / fluor_pair$ctd_fluor, na.rm = TRUE)))
}

## ---- correction comparison figure ------------------------------------------
cc_long <- corr_compare %>%
  select(instrument, downcast = corr_downcast, bottle_fire = corr_fire) %>%
  tidyr::pivot_longer(-instrument, names_to = "source", values_to = "corr") %>%
  filter(is.finite(corr))

p_fire_corr <- ggplot(cc_long, aes(instrument, corr, fill = source)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c(downcast = "#999999", bottle_fire = "#1f78b4"), name = NULL) +
  labs(x = NULL, y = "Correction factor (x fluorescence)",
       title = "Correction factor: downcast vs bottle-fire derived",
       subtitle = "Agreement here means the downcast matchup is not biased by the up/downcast offset") +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(PATHS$out, "FIRE_vs_downcast_correction.png"), p_fire_corr,
       width = 7, height = 4.5, dpi = 300, bg = "white")

}  # end enough-matchups
}  # end file-exists
