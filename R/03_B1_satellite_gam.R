# =============================================================================
# 03_B1_satellite_gam.R
# Independent long-term check: seasonal + interannual GAM on satellite surface
# chlorophyll (1998-2025). Same model structure as the CTD chl scripts.
# Fitted on log10 but plotted in ug/L (log axis) for readability.
# Produces: sat_gam, p_sat_clim, p_sat_year.
# =============================================================================

sat_daily <- sat_daily %>% mutate(logchl = log10(chlor_a))

sat_gam <- mgcv::gam(logchl ~ s(doy, bs = "cc") + s(year),
                     data = sat_daily, method = "REML")
cat("\n--- B1 satellite chl GAM ---\n"); print(summary(sat_gam))


## ---- plots -----------------------------------------------------------------
# Fitted on log10, but plotted back-transformed to ug/L on a log axis so the
# values are readable in natural units.
month_breaks <- c(1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335)

clim_grid <- data.frame(doy = 1:365, year = median(sat_daily$year))
cp <- predict(sat_gam, clim_grid, se.fit = TRUE)
clim_grid$fit <- 10^cp$fit
clim_grid$lo  <- 10^(cp$fit - 1.96 * cp$se.fit)
clim_grid$hi  <- 10^(cp$fit + 1.96 * cp$se.fit)

p_sat_clim <- ggplot() +
  geom_point(data = sat_daily, aes(doy, chlor_a), alpha = 0.15, size = 0.5) +
  geom_ribbon(data = clim_grid, aes(doy, ymin = lo, ymax = hi), fill = "seagreen", alpha = 0.3) +
  geom_line(data = clim_grid, aes(doy, fit), colour = "seagreen", linewidth = 1) +
  scale_y_log10() +
  scale_x_continuous(breaks = month_breaks, labels = month.abb) +
  labs(x = NULL, y = expression(Chlorophyll~a~(mu*g~L^{-1})),
       title = "B1: satellite chl seasonal climatology") +
  theme_bw()

# interannual term, evaluated at the peak of the climatology
ref <- clim_grid$doy[which.max(clim_grid$fit)]
yr_grid <- data.frame(year = sort(unique(sat_daily$year)), doy = ref)
yp <- predict(sat_gam, yr_grid, se.fit = TRUE)
yr_grid$fit <- 10^yp$fit
yr_grid$lo  <- 10^(yp$fit - 1.96 * yp$se.fit)
yr_grid$hi  <- 10^(yp$fit + 1.96 * yp$se.fit)
p_sat_year <- ggplot(yr_grid, aes(year, fit)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey", alpha = 0.4) +
  geom_line(linewidth = 1) +
  scale_y_log10() +
  labs(x = NULL, y = expression(Chlorophyll~a~(mu*g~L^{-1})),
       title = "B1: satellite chl interannual trend",
       subtitle = sprintf("evaluated at day %d (climatological peak)", ref)) +
  theme_bw()

ggsave(file.path(PATHS$out, "B1_satellite_climatology.png"), p_sat_clim,
       width = 7, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(PATHS$out, "B1_satellite_interannual.png"), p_sat_year,
       width = 7, height = 4.5, dpi = 300, bg = "white")
