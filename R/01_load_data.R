# =============================================================================
# 01_load_data.R  -- load & clean the three data streams, build per-cast metrics
# Produces (in the global env): ctd_long, ctd_cast, bottle_long, bottle_cast,
#                               sat_daily
# Assumes 00_config.R has been sourced.
# =============================================================================

## ---- CTD (profiles) --------------------------------------------------------
ctd_long <- read.csv(PATHS$ctd, stringsAsFactors = FALSE) %>%
  transmute(
    # build Date from the y/m/d columns - robust to the Date string being
    # re-saved in US format (M/D/YYYY) vs ISO by Excel.
    Date        = make_date(as.integer(year), as.integer(month), as.integer(day)),
    year        = as.integer(year),
    doy         = yday(Date),
    depth       = suppressWarnings(as.numeric(Depth_m)),
    temp        = suppressWarnings(as.numeric(Temp_degC)),
    sal         = suppressWarnings(as.numeric(Salinity_PSU)),
    fluor       = suppressWarnings(as.numeric(Fluorescence_mg_m3)),
    instrument  = Instrument
  ) %>%
  filter(!is.na(Date), !is.na(depth), !is.na(fluor))

# per-cast CTD metrics
ctd_cast <- ctd_long %>%
  group_by(Date, year, doy) %>%
  summarise(
    instrument = names(sort(table(instrument), decreasing = TRUE))[1],
    fluor_int50 = depth_integrate(depth, fluor, PARAMS$depth_top[1], PARAMS$depth_top[2], min_n = 3),
    fluor_surf  = mean(fluor[depth >= PARAMS$surface_depth[1] & depth <= PARAMS$surface_depth[2]], na.rm = TRUE),
    fluor_max   = max(fluor, na.rm = TRUE),
    fluormax_depth = depth[which.max(fluor)][1],
    n_depth = n(),
    .groups = "drop"
  ) %>%
  mutate(across(c(fluor_int50, fluor_surf, fluor_max), ~ ifelse(is.finite(.), ., NA_real_)))

## ---- Bottle (Uber file, station DMC-2) -------------------------------------
# Working sheet: row 1 = section labels, row 2 = headers, data from row 3.
# Read positionally (headers contain duplicate names). Column map verified from
# "Uber Chl A 2026 working.xlsx" (a Dilution Factor col was inserted at I, so
# everything past H shifted right by one vs the old file):
#   2=Sample Date 3=Station 4=Depth 5=Filter 6=Replicate
#   20=Chl (final, col T) 21=Phaeo (final, col U) 25=Quality flag (col Y)
.load_uber <- function(path) {
  raw <- suppressMessages(readxl::read_excel(
    path, sheet = 1, skip = 2, col_names = FALSE, col_types = "text",
    .name_repair = "minimal"))
  raw <- as.data.frame(raw, stringsAsFactors = FALSE)
  gv <- function(i) if (i <= ncol(raw)) raw[[i]] else rep(NA, nrow(raw))
  data.frame(
    Date      = excel_to_date(gv(2)),
    station   = trimws(as.character(gv(3))),
    depth     = suppressWarnings(as.numeric(gsub("[^0-9.]", "", gv(4)))),
    filter    = norm_filter(gv(5)),
    replicate = trimws(as.character(gv(6))),
    chl       = suppressWarnings(as.numeric(gv(20))),
    phaeo     = suppressWarnings(as.numeric(gv(21))),
    qflag     = suppressWarnings(as.numeric(gv(25))),
    stringsAsFactors = FALSE
  )
}

# Quality flag: 1 = good, 2 = use with caution, 3 = do not use, blank = assume ok.
# Keep 1 + blank + 2 (2 marked via `caution`); drop 3. Pool CMTS + DMC-2.
bottle_long <- .load_uber(PATHS$bottle) %>%
  filter(station %in% PARAMS$station_bottle,
         !is.na(Date), !is.na(depth), !is.na(chl),
         depth <= PARAMS$depth_max,
         is.na(qflag) | qflag %in% c(1, 2)) %>%    # drop flag 3
  mutate(year = year(Date), doy = yday(Date),
         caution = !is.na(qflag) & qflag == 2,
         station = "CMTS/DMC-2",                    # single pooled station
         source = "working")

# Which CTD/rosette was in use when each bottle set was collected. Bottles carry
# no instrument of their own, so it is taken from the CTD cast on the same date.
# (For the Runge era the CTD was not the rosette that tripped the bottles, but it
# is the instrument operating alongside them, and it is what the correction is
# keyed on.) Casts with no same-day CTD get "unknown".
bottle_long <- bottle_long %>%
  left_join(ctd_cast %>% select(Date, instrument), by = "Date") %>%
  mutate(instrument = ifelse(is.na(instrument), "unknown", instrument),
         window = bottle_window(year))

# GF/F = total chl; the vertical profile metrics use GF/F only (matches the CTD
# bulk fluorometer). Average replicate filters at the same date+depth.
bottle_gff <- bottle_long %>%
  filter(filter == "GFF") %>%
  group_by(Date, year, doy, depth, instrument, window) %>%
  summarise(chl = mean(chl, na.rm = TRUE), phaeo = mean(phaeo, na.rm = TRUE),
            .groups = "drop")

# surf = mean over the surface window; max = value at the depth of the chl
# maximum (phaeo_max is the phaeo measured at that same chl-max depth).
bottle_cast <- bottle_gff %>%
  group_by(Date, year, doy, instrument, window) %>%
  summarise(
    chl_int50   = depth_integrate(depth, chl, PARAMS$depth_top[1], PARAMS$depth_top[2], min_n = 3),
    chl_surf    = mean(chl[depth >= PARAMS$surface_depth[1] & depth <= PARAMS$surface_depth[2]], na.rm = TRUE),
    phaeo_surf  = mean(phaeo[depth >= PARAMS$surface_depth[1] & depth <= PARAMS$surface_depth[2]], na.rm = TRUE),
    chl_max     = max(chl, na.rm = TRUE),
    chlmax_depth = depth[which.max(chl)][1],
    phaeo_max   = phaeo[which.max(chl)][1],
    phaeo_int50 = depth_integrate(depth, phaeo, PARAMS$depth_top[1], PARAMS$depth_top[2], min_n = 3),
    n_depth = n(),
    .groups = "drop"
  ) %>%
  mutate(across(c(chl_int50, chl_surf, phaeo_surf, chl_max, phaeo_max, phaeo_int50),
                ~ ifelse(is.finite(.), ., NA_real_)))

## ---- Satellite ocean colour ------------------------------------------------
sat_daily <- read.csv(PATHS$satellite, stringsAsFactors = FALSE) %>%
  transmute(Date = as.Date(date),
            chlor_a = suppressWarnings(as.numeric(chlor_a))) %>%
  filter(!is.na(Date), !is.na(chlor_a), chlor_a > 0) %>%
  mutate(year = year(Date), doy = yday(Date))

## ---- load report -----------------------------------------------------------
cat("\n==================== DATA LOADED ====================\n")
cat(sprintf("CTD:       %d rows, %d casts, %d-%d\n",
            nrow(ctd_long), nrow(ctd_cast), min(ctd_cast$year), max(ctd_cast$year)))
cat(sprintf("Bottle:    %d GF/F obs, %d casts, %d-%d  (CMTS/DMC-2 pooled)\n",
            nrow(bottle_gff), nrow(bottle_cast), min(bottle_cast$year),
            max(bottle_cast$year)))
cat("Bottle windows: ", paste(sort(unique(na.omit(bottle_cast$window))), collapse = "  |  "), "\n")
cat("Bottle casts by instrument:\n"); print(table(bottle_cast$instrument))
cat(sprintf("Flag 2 (caution) obs: %d;  flag 3 (dropped) excluded upstream\n",
            sum(bottle_long$caution, na.rm = TRUE)))
cat(sprintf("Satellite: %d valid days, %d-%d\n",
            nrow(sat_daily), min(sat_daily$year), max(sat_daily$year)))
