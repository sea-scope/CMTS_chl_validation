# =============================================================================
# 05_C1_phaeopigment.R
# Phaeopigment adds information the CTD/satellite cannot:
#   (a) phaeo fraction = phaeo/(chl+phaeo) indexes grazing/senescence/degradation
#       -> tells us WHY chl might change (loss of production vs more turnover).
#   (b) CTD fluorometers respond to phaeo too, so test whether (chl+phaeo)
#       predicts CTD fluorescence better than chl alone -> sharpens A2.
# Produces: c1_pig (obs-level), c1_year (annual), c1_fluor_test.
# =============================================================================

## ---- phaeo fraction (GF/F) -------------------------------------------------
c1_pig <- bottle_gff %>%
  filter(is.finite(chl), is.finite(phaeo), chl > 0, phaeo > 0) %>%
  mutate(phaeo_frac = phaeo / (chl + phaeo),
         chl_phaeo  = chl / phaeo,
         season = season_of(doy))

cat(sprintf("\nC1: %d GF/F obs with usable phaeo (%d-%d)\n",
            nrow(c1_pig), min(c1_pig$year), max(c1_pig$year)))

## ---- seasonal climatology of phaeo fraction --------------------------------
p_c1_season <- ggplot(c1_pig, aes(doy, phaeo_frac)) +
  geom_point(aes(colour = factor(year)), alpha = 0.7) +
  geom_smooth(method = "loess", se = TRUE, span = 0.8, colour = "black") +
  labs(x = "Day of year", y = "Phaeo fraction  phaeo/(chl+phaeo)",
       colour = "Year", title = "C1: seasonal phaeopigment fraction") +
  theme_bw()

## ---- interannual phaeo fraction --------------------------------------------
c1_year <- c1_pig %>%
  group_by(year) %>%
  summarise(n = n(),
            phaeo_frac = mean(phaeo_frac, na.rm = TRUE),
            chl_phaeo  = median(chl_phaeo, na.rm = TRUE), .groups = "drop")
cat("\n--- annual phaeo fraction ---\n"); print(c1_year)

p_c1_year <- ggplot(c1_pig, aes(factor(year), phaeo_frac)) +
  geom_boxplot(outlier.size = 0.6) +
  labs(x = "Year", y = "Phaeo fraction", title = "C1: interannual phaeopigment fraction") +
  theme_bw()

## ---- does (chl+phaeo) predict CTD fluorescence better than chl? -------------
c1_fluor_test <- NULL
if (exists("a2_match") && "phaeo" %in% names(a2_match)) {
  dd <- a2_match %>% filter(is.finite(phaeo), phaeo > 0, chl > 0, ctd_fluor > 0)
  if (nrow(dd) >= 10) {
    m_chl  <- lm(log10(ctd_fluor) ~ log10(chl), dd)
    m_both <- lm(log10(ctd_fluor) ~ log10(chl + phaeo), dd)
    c1_fluor_test <- data.frame(
      predictor = c("chl", "chl+phaeo"),
      adj_r2 = c(summary(m_chl)$adj.r.squared, summary(m_both)$adj.r.squared),
      AIC = c(AIC(m_chl), AIC(m_both)))
    cat("\n--- CTD fluor predicted by chl vs chl+phaeo ---\n"); print(c1_fluor_test)
  }
}

ggsave(file.path(PATHS$out, "C1_phaeo_seasonal.png"), p_c1_season,
       width = 7, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(PATHS$out, "C1_phaeo_interannual.png"), p_c1_year,
       width = 7, height = 4.5, dpi = 300, bg = "white")
safe_write_csv(c1_year, file.path(PATHS$out, "C1_phaeo_by_year.csv"))
