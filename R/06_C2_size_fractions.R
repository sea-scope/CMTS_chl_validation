# =============================================================================
# 06_C2_size_fractions.R
# Size-fractionated chl -> phytoplankton community size structure. A chl decline
# driven by loss of LARGE cells (>20 um, diatoms) is a food-web signal, not just
# "less chl". Fractions of total (GF/F) are more robust than absolutes across an
# intermittent record:
#     frac_gt20 = chl(>20 um) / chl(GF/F)      frac_gt5 = chl(>5 um) / chl(GF/F)
# GF/F retains everything (>0.7 um) so it is the total; the 5/20 um filters are
# separate filtrations of the same water, so these ARE the correct normalisations.
#
# QC: the fractions must nest, chl(>20) <= chl(>5) <= chl(GF/F). In this dataset
# they often do not (a size fraction exceeding the total is physically
# impossible), so violating date+depth pairs are DROPPED, not squashed with
# pmin(). Ratio noise also blows up when chl is near zero, hence a minimum.
# Produces: c2_wide (QC'd fractions), c2_qc (violation counts), c2_year.
# =============================================================================

## ---- wide table of filter sizes at each Date+depth -------------------------
c2_all <- bottle_long %>%
  filter(filter %in% c("GFF", "5um", "20um"), is.finite(chl), chl > 0) %>%
  group_by(Date, year, doy, depth, instrument, filter) %>%
  summarise(chl = mean(chl, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = filter, values_from = chl) %>%
  rename(chl_gff = GFF, chl_gt5 = `5um`, chl_gt20 = `20um`) %>%
  filter(is.finite(chl_gff), chl_gff >= PARAMS$c2_min_chl)

## ---- nesting QC -------------------------------------------------------------
tol <- PARAMS$c2_nest_tol            # fractional tolerance on measurement noise
c2_all <- c2_all %>%
  mutate(
    bad_20_gff = is.finite(chl_gt20) & chl_gt20 > chl_gff * (1 + tol),
    bad_5_gff  = is.finite(chl_gt5)  & chl_gt5  > chl_gff * (1 + tol),
    bad_20_5   = is.finite(chl_gt20) & is.finite(chl_gt5) & chl_gt20 > chl_gt5 * (1 + tol),
    bad_any    = bad_20_gff | bad_5_gff | bad_20_5)

c2_qc <- c2_all %>%
  summarise(n_samples   = n(),
            n_with_20   = sum(is.finite(chl_gt20)),
            n_with_5    = sum(is.finite(chl_gt5)),
            viol_20_gff = sum(bad_20_gff),
            viol_5_gff  = sum(bad_5_gff),
            viol_20_5   = sum(bad_20_5),
            dropped     = sum(bad_any))
cat("\n--- C2 nesting QC (size fraction must not exceed total) ---\n")
print(as.data.frame(c2_qc), row.names = FALSE)
cat(sprintf("Dropping %d of %d samples (%.0f%%) that violate nesting.\n",
            c2_qc$dropped, c2_qc$n_samples, 100 * c2_qc$dropped / max(c2_qc$n_samples, 1)))

c2_wide <- c2_all %>%
  filter(!bad_any) %>%
  mutate(frac_gt20 = chl_gt20 / chl_gff,
         frac_gt5  = chl_gt5  / chl_gff,
         frac_5_20 = frac_gt5 - frac_gt20,     # 5-20 um band
         frac_lt5  = 1 - frac_gt5)             # <5 um (small cells)

n_size <- sum(is.finite(c2_wide$frac_gt20) | is.finite(c2_wide$frac_gt5))
cat(sprintf("C2: %d QC-passed samples, %d with a size fraction (%d-%d)\n",
            nrow(c2_wide), n_size, min(c2_wide$year), max(c2_wide$year)))

safe_write_csv(c2_wide, file.path(PATHS$out, "C2_size_fractions_qc.csv"))

if (n_size < 5) {
  message("C2: too few size-fraction samples after QC; skipping figures.")
} else {

  ## ---- per-sample through time (NOT bulked into year boxes) -----------------
  # Years hold as few as 1-2 size-fraction samples, so year boxplots are
  # misleading. Plot every sample against date, split by which fraction.
  c2_pts <- c2_wide %>%
    select(Date, year, doy, depth, instrument, frac_gt20, frac_gt5) %>%
    pivot_longer(c(frac_gt20, frac_gt5), names_to = "band", values_to = "frac") %>%
    filter(is.finite(frac)) %>%
    mutate(band = factor(band, levels = c("frac_gt5", "frac_gt20"),
                         labels = c(">5 um", ">20 um")))

  p_c2_time <- ggplot(c2_pts, aes(Date, frac, colour = instrument, shape = band)) +
    geom_point(size = 2.2, alpha = 0.85) +
    scale_colour_brewer(palette = "Dark2", name = "Instrument") +
    scale_shape_manual(values = c(16, 17), name = "Size class") +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    labs(x = NULL, y = "Fraction of total (GF/F) chl",
         title = "C2: size-fractionated chl through time",
         subtitle = "one point per sample; note the 5 um filter was not run after 2012") +
    theme_bw() + theme(legend.position = "bottom")

  ## ---- seasonal: does the large-cell fraction change through the year? ------
  p_c2_season <- ggplot(subset(c2_wide, is.finite(frac_gt20)),
                        aes(doy, frac_gt20)) +
    geom_point(aes(colour = factor(year)), size = 2.2, alpha = 0.85) +
    geom_smooth(method = "loess", se = TRUE, span = 0.9, colour = "black") +
    scale_colour_viridis_d(name = "Year") +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    labs(x = "Day of year", y = ">20 um fraction of total chl",
         title = "C2: seasonal large-cell (>20 um) fraction",
         subtitle = "rising fraction = community shifting toward larger cells") +
    theme_bw() + theme(legend.position = "bottom")

  ggsave(file.path(PATHS$out, "C2_sizefrac_timeseries.png"), p_c2_time,
         width = 8, height = 4.5, dpi = 300, bg = "white")
  ggsave(file.path(PATHS$out, "C2_sizefrac_seasonal.png"), p_c2_season,
         width = 8, height = 4.5, dpi = 300, bg = "white")

  c2_year <- c2_wide %>%
    group_by(year) %>%
    summarise(n_20 = sum(is.finite(frac_gt20)), n_5 = sum(is.finite(frac_gt5)),
              frac_gt20 = mean(frac_gt20, na.rm = TRUE),
              frac_gt5  = mean(frac_gt5,  na.rm = TRUE), .groups = "drop")
  cat("\n--- annual size fractions (n shown; treat thin years with caution) ---\n")
  print(as.data.frame(c2_year), row.names = FALSE)
  safe_write_csv(c2_year, file.path(PATHS$out, "C2_sizefractions_by_year.csv"))
}
