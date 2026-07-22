# =============================================================================
# 00_config.R  -- paths, packages, parameters, shared helpers
#
# Question this project answers:
#   The CTD-fluorescence record at CMTS (DMC-2) shows an interannual decline in
#   top-50 m chlorophyll. Is that decline real, or an artifact of sensors /
#   sampling gaps? We cross-check it against two INDEPENDENT measurement systems
#   (extracted water-bottle chl, and satellite ocean colour) and use the bottles
#   to calibrate the CTD fluorometer.
#
#   Interannual claims are made from SEASONAL GAMs (module 08), which fit
#   s(doy) within a season and predict at a fixed mid-season day. That controls
#   for the fact that sampling day-of-year has drifted toward summer in recent
#   years - raw annual means do not, and are not used.
# =============================================================================

## ---- packages --------------------------------------------------------------
.pkgs <- c("dplyr", "tidyr", "tibble", "lubridate", "ggplot2", "mgcv",
           "readxl", "purrr")
.missing <- .pkgs[!vapply(.pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(.missing))
  stop("Install missing packages first:\n  install.packages(c(",
       paste(sprintf('"%s"', .missing), collapse = ", "), "))")
suppressPackageStartupMessages(lapply(.pkgs, library, character.only = TRUE))

## ---- paths -----------------------------------------------------------------
# Root of this project (the folder holding the .Rproj). When run via run_all.R
# in RStudio the working directory is the project root, so "." works; override
# PROJ if you source modules from elsewhere.
PROJ <- normalizePath(".", winslash = "/", mustWork = FALSE)

PATHS <- list(
  ctd     = "C:/Users/camer/OneDrive - Woods Hole Oceanographic Institution/Data/Zoo Lab Data/CMTS CTD/CTD_DMC_2_combined.csv",
  # Combined sheet holds BOTH eras (DMC-2 2009-13 + CMTS 2020-25); fixed calcs
  # and updated quality flags. Same layout as the working sheet (Chl=T, Phaeo=U,
  # Quality flag=Y).
  bottle  = "C:/Users/camer/OneDrive - Woods Hole Oceanographic Institution/Data/Zoo Lab Data/Water Sample Chlorophyll/Uber Chl A 2026 combined.xlsx",
  satellite = "C:/Users/camer/NERACOOS Dropbox/Cameron Thompson/MBON/satellite Chlorophyll/cmts_raw_1999_2025.csv",
  # Sea-Bird bottle-fire extraction (from extract_bottle_fires.R). CTD values
  # averaged over the few seconds around each bottle firing, on the UPCAST -
  # rosettes only (IraC/Bowditch), so 2018-2025. Used in 10_ to cross-check the
  # downcast-derived corrections. Module 10 skips cleanly if this is missing.
  bottle_fires = "C:/Users/camer/OneDrive - Woods Hole Oceanographic Institution/Data/Zoo Lab Data/CMTS CTD/bottle_fires_detailed.csv",
  out       = file.path(PROJ, "output")
)
dir.create(PATHS$out, showWarnings = FALSE, recursive = TRUE)

## ---- analysis parameters ---------------------------------------------------
PARAMS <- list(
  # CMTS and DMC-2 are the same station; the working sheet uses both labels.
  station_bottle   = c("DMC-2", "CMTS"),
  depth_top        = c(0, 50),    # "top 50 m" integration/averaging window
  surface_depth    = c(0, 3),     # surface bottle: coded 0 (DMC-2) or 1 (CMTS)
  depth_max        = 55,          # drop deeper rows as errors (station is ~50 m)
  # A2 matchup tolerances (bottle sample -> nearest CTD bin). tol=3 lets a surface
  # bottle (depth 0-1) match the CTD's shallowest bin (often 2-3 m).
  match_depth_tol  = 3,           # metres (max separation for a nearest-bin match)
  # A2 downcast matchup uses the MEAN of CTD bins within +/- this many metres of
  # the bottle depth (CTD is ~1 m binned, so +/-1 m averages ~3 bins). A window
  # is more comparable to a Niskin (which integrates ~1 m) and to the bottle-fire
  # value (a few seconds of water), and damps single-bin noise. Falls back to the
  # nearest bin within match_depth_tol when no bin lies inside the window.
  match_depth_window = 1,         # metres, half-width
  match_date_tol   = 1,           # days between bottle date and CTD cast date
  # bottle-fire matchup (module 10): several bottles may be fired at the same
  # nominal depth and differ by ~1 m from ship motion -> cluster and average
  # their fluorescence; then match the chl sample to the nearest fire depth.
  fire_cluster_tol = 1.5,         # m: fires closer than this are one depth
  fire_match_tol   = 3,           # m: max chl-depth to fire-depth separation
  # Drop fires shallower than this. Sub-metre fires sit in the bubble/foam layer
  # at the air-water interface (or the sensor is briefly out of water during
  # recovery) and give spurious spikes: e.g. 2023-07-12 position 3 fired at
  # 0.22 m reading 8.96 and at 0.78 m reading 1.00 - same bottle, seconds apart.
  # Only 13 of 461 fires are <1 m, and CMTS surface chl is logged at 1 m anyway.
  fire_min_depth   = 1,           # m
  # Priority for corr_best in 09_ctd_correction.R, most-preferred first.
  # Instrument separates cleanly and the within-instrument ratio boxes are tight,
  # so instrument-level beats the noisy per-cast factor. Options, in any order:
  #   "instrument_year", "instrument", "trend", "cast"
  # Use c("instrument","trend") for a pure instrument-level correction.
  corr_priority    = c("instrument_year", "instrument", "trend"),
  # Minimum matchups for an instrument-year correction to be trusted. Thin
  # instrument-years are unreliable (e.g. IraC 2013: n=6 gives 3.14 against
  # 1.13-1.83 for every other IraC year). Below this they are (a) not used as
  # corr_instrument_year and (b) excluded from the corr_instrument geomean.
  corr_min_n       = 10,
  # C2 size-fraction QC. A size fraction cannot exceed the GF/F total; pairs that
  # break the nesting by more than c2_nest_tol are dropped rather than clamped.
  # Ratios also become meaningless when the total is near zero, hence c2_min_chl.
  c2_nest_tol      = 0.10,        # 10% tolerance for measurement noise
  c2_min_chl       = 0.05,        # ug/L minimum GF/F total to form a ratio
  # mid-season day-of-year for seasonal interannual predictions (matches v3)
  season_mid       = c(spring = 115, summer = 197, winter = 333),
  # Seasons (day-of-year), matching the existing CMTS CTD scripts
  season_breaks    = list(spring = c(74, 147), summer = c(148, 247)),  # else winter
  # The two windows in which bottle chl actually exists. All cross-method
  # contrasts are restricted to these, so every method is compared over the same
  # calendar span (there are no bottles at all between them).
  bottle_windows   = list(early = c(2009, 2013), recent = c(2020, 2025))
)

## ---- shared helpers --------------------------------------------------------
# Excel serial (or already-a-date text) -> Date
excel_to_date <- function(x) {
  x <- trimws(as.character(x))
  out <- as.Date(rep(NA_real_, length(x)), origin = "1970-01-01")
  n <- suppressWarnings(as.numeric(x))
  ok <- !is.na(n)
  out[ok] <- as.Date(n[ok], origin = "1899-12-30")
  rem <- !ok & !is.na(x) & x != ""
  if (any(rem)) out[rem] <- suppressWarnings(as.Date(x[rem]))
  out
}

# Normalise the many filter spellings -> GFF / 5um / 20um / NA.
# Handles mojibake ("20Âµm", "5Âµm"), "20um", "5", "20m", etc. Order matters:
# GFF first, then 20 (any string containing "20"), then a standalone 5.
norm_filter <- function(x) {
  n <- tolower(trimws(ifelse(is.na(x), "", x)))
  out <- rep(NA_character_, length(n))
  out[grepl("gf", n)] <- "GFF"
  out[grepl("20", n)] <- "20um"
  out[grepl("(^|[^0-9])5($|[^0-9])", n)] <- "5um"
  out
}

# Label a year by which bottle-data window it falls in; NA outside both.
bottle_window <- function(year) {
  e <- PARAMS$bottle_windows$early; r <- PARAMS$bottle_windows$recent
  ifelse(year >= e[1] & year <= e[2], sprintf("%d-%d", e[1], e[2]),
  ifelse(year >= r[1] & year <= r[2], sprintf("%d-%d", r[1], r[2]), NA_character_))
}

season_of <- function(doy) {
  sp <- PARAMS$season_breaks$spring; su <- PARAMS$season_breaks$summer
  dplyr::case_when(
    doy >= sp[1] & doy <= sp[2] ~ "spring",
    doy >= su[1] & doy <= su[2] ~ "summer",
    TRUE ~ "winter"
  )
}

# Trapezoidal integral of value over depth, restricted to [zmin, zmax].
# Returns depth-averaged value (integral / span) so it is comparable to a mean.
# Needs >= min_n depths; else NA.
depth_integrate <- function(depth, value, zmin, zmax, min_n = 3) {
  ok <- is.finite(depth) & is.finite(value) & depth >= zmin & depth <= zmax
  d <- depth[ok]; v <- value[ok]
  o <- order(d); d <- d[o]; v <- v[o]
  keep <- !duplicated(d)          # one value per depth (first of any ties)
  d <- d[keep]; v <- v[keep]
  if (length(d) < min_n) return(NA_real_)
  span <- max(d) - min(d)
  if (span <= 0) return(NA_real_)
  sum(diff(d) * (head(v, -1) + tail(v, -1)) / 2) / span
}

# write.csv that does not abort the module when the file is open in Excel
# (a locked file otherwise kills everything downstream in that script).
safe_write_csv <- function(x, path, ...) {
  ok <- tryCatch({ suppressWarnings(write.csv(x, path, row.names = FALSE, ...)); TRUE },
                 error = function(e) FALSE)
  if (!ok) message("NOTE: could not write ", basename(path),
                   " (open in Excel / locked?) - continuing.")
  invisible(ok)
}

# Geometric mean (multiplicative centre; used for all correction factors and
# for any averaging of log-normal chlorophyll values).
geomean <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (!length(x)) NA_real_ else exp(mean(log(x)))
}

message("00_config.R loaded. Output -> ", PATHS$out)
