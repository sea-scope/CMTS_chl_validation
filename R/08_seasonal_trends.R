# =============================================================================
# 08_seasonal_trends.R
# Interannual change BY SEASON, in the style of context/CMTS_chl_v3.R:
# for each series, split into spring / summer / fall-winter and show the
# year trend (fitted line + 95% band + observations) in a 3-panel figure.
#
# Series: CTD chl 0-50 m (integrated fluor), bottle surface & chl-max (chl AND
# phaeo), satellite chl.
#
# Fitting is adaptive because bottle seasons are sparse (2009-13 + 2021-25):
#   dense season  -> gam(value ~ s(doy) + s(year))   (as in v3)
#   moderate      -> gam(value ~ s(year))
#   sparse        -> lm(value ~ year)
# chl/fluor/satellite are modelled on log10; phaeo on a linear scale (it can be
# <= 0). Seasons use the v3 day-of-year cuts (spring 74-147, summer 148-247,
# else fall/winter); year is the calendar year.
# Produces: season_pred_all (table), season_plots (list of ggplots).
# =============================================================================

seasons_order  <- c("spring", "summer", "winter")
seasons_labels <- c("Spring", "Summer", "Fall & Winter")

# colour_col: optional column used to colour the observation points (e.g.
# "instrument" for the CTD series). If NULL, points are coloured by era.
fit_season_series <- function(df, value_col, logt, colour_col = NULL) {
  d <- df %>%
    transmute(year = as.integer(year), doy = as.integer(doy),
              val0 = suppressWarnings(as.numeric(.data[[value_col]])),
              grp  = if (!is.null(colour_col)) as.character(.data[[colour_col]])
                     else NA_character_) %>%
    filter(is.finite(val0)) %>%
    mutate(season = season_of(doy))
  if (logt) d <- d %>% filter(val0 > 0) %>% mutate(val = log10(val0))
  else      d$val <- d$val0

  preds <- list(); points <- list()
  for (se in seasons_order) {
    s <- d[d$season == se, ]
    ny <- length(unique(s$year)); n <- nrow(s)
    if (n < 4 || ny < 3) next
    mid <- PARAMS$season_mid[[se]]
    m <- tryCatch({
      if (n >= 25 && ny >= 8) {
        kd <- max(3, min(6, length(unique(s$doy)) - 1))
        mgcv::gam(val ~ s(doy, bs = "cr", k = kd) + s(year, k = min(6, ny - 1)),
                  data = s, method = "REML")
      } else if (ny >= 5) {
        mgcv::gam(val ~ s(year, k = min(4, ny - 1)), data = s, method = "REML")
      } else lm(val ~ year, data = s)
    }, error = function(e) lm(val ~ year, data = s))

    yr <- seq(min(s$year), max(s$year), by = 0.25)
    pr <- predict(m, newdata = data.frame(year = yr, doy = mid), se.fit = TRUE)
    preds[[se]]  <- data.frame(season = se, year = yr, fit = as.numeric(pr$fit),
                               lo = pr$fit - 1.96 * pr$se.fit,
                               hi = pr$fit + 1.96 * pr$se.fit)
    points[[se]] <- data.frame(season = se, year = s$year, val = s$val, grp = s$grp)
  }
  list(preds = if (length(preds)) do.call(rbind, preds) else NULL,
       points = if (length(points)) do.call(rbind, points) else NULL,
       logt = logt, colour_lab = colour_col)
}

plot_season_series <- function(res, label) {
  if (is.null(res$preds) || !nrow(res$preds)) return(NULL)
  bt <- function(x) if (res$logt) 10^x else x
  pr <- res$preds; po <- res$points
  pr$fit <- bt(pr$fit); pr$lo <- bt(pr$lo); pr$hi <- bt(pr$hi); po$val <- bt(po$val)
  fac <- function(x) factor(x, levels = seasons_order, labels = seasons_labels)
  pr$season <- fac(pr$season); po$season <- fac(po$season)

  p <- ggplot(pr, aes(year, fit)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey70", alpha = 0.4) +
    geom_line(linewidth = 0.9)

  if (!all(is.na(po$grp))) {          # colour points by the supplied group
    p <- p + geom_point(data = po, aes(year, val, colour = grp), alpha = 0.85, size = 1.7) +
      scale_colour_brewer(palette = "Dark2", name = res$colour_lab)
  } else {                             # no grouping supplied: single colour
    p <- p + geom_point(data = po, aes(year, val), colour = "#4575b4",
                        alpha = 0.7, size = 1.5)
  }

  p <- p + facet_wrap(~ season, nrow = 1) +
    labs(x = NULL, y = label, title = label) +
    theme_bw() + theme(legend.position = "bottom")
  if (res$logt) p <- p + scale_y_log10()
  p
}

series_defs <- list(
  list(df = ctd_cast,    col = "fluor_int50", label = "CTD chl 0-50 m (fluor, ug/L)", log = TRUE,
       colour = "instrument"),
  # bottle series are coloured by the CTD/rosette operating alongside them, to
  # match the CTD panels (bottles carry no instrument of their own; see 01_load)
  list(df = bottle_cast, col = "chl_surf",    label = "Bottle surface chl (ug/L)",    log = TRUE,
       colour = "instrument"),
  list(df = bottle_cast, col = "chl_max",     label = "Bottle chl-max chl (ug/L)",    log = TRUE,
       colour = "instrument"),
  list(df = bottle_cast, col = "phaeo_surf",  label = "Bottle surface phaeo (ug/L)",  log = FALSE,
       colour = "instrument"),
  list(df = bottle_cast, col = "phaeo_max",   label = "Bottle chl-max phaeo (ug/L)",  log = FALSE,
       colour = "instrument"),
  list(df = sat_daily,   col = "chlor_a",     label = "Satellite chl (ug/L)",         log = TRUE)
)

season_plots <- list(); season_pred_all <- list()
for (sd_ in series_defs) {
  res <- fit_season_series(sd_$df, sd_$col, sd_$log, colour_col = sd_$colour)
  p <- plot_season_series(res, sd_$label)
  if (!is.null(p)) {
    fn <- gsub("[^A-Za-z0-9]+", "_", sd_$label)
    ggsave(file.path(PATHS$out, paste0("SEASON_", fn, ".png")), p,
           width = 10, height = 4, dpi = 300, bg = "white")
    season_plots[[sd_$label]] <- p
  } else {
    message("08: not enough seasonal data for '", sd_$label, "'")
  }
  if (!is.null(res$preds) && nrow(res$preds)) {
    pp <- res$preds
    pp$series <- sd_$label; pp$scale <- ifelse(sd_$log, "log10", "linear")
    season_pred_all[[sd_$label]] <- pp
  }
}
season_pred_all <- if (length(season_pred_all)) do.call(rbind, season_pred_all) else NULL
if (!is.null(season_pred_all))
  safe_write_csv(season_pred_all, file.path(PATHS$out, "SEASON_predictions.csv"))

cat(sprintf("\n08: seasonal interannual figures written for %d/%d series\n",
            length(season_plots), length(series_defs)))
