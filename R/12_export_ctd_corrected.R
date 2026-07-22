# =============================================================================
# 12_export_ctd_corrected.R
# Full-fidelity export: EVERY column of CTD_DMC_2_combined.csv, plus the
# bottle-anchored correction factors and corrected fluorescence, written to
# an .xlsx with units in the column headers and a metadata sheet.
#
# (CTD_corrected_fluorescence.csv from module 09 keeps only the analysis columns;
# this is the archival version.)
#
# Column descriptions / units are the Sea-Bird variables the combined file was
# built from - see context/CMTS_ctd_cnv_compile.R and context/CMTS_ctd_data.R.
# Produces: output/CTD_corrected_full.xlsx  (sheets: data, metadata)
# =============================================================================

if (!requireNamespace("writexl", quietly = TRUE)) {
  message("12: writexl not installed - writing CSVs instead. install.packages(\"writexl\")")
}

## ---- column dictionary: name -> header with units, description, Sea-Bird var
CTD_DICT <- tibble::tribble(
  ~column,                 ~header,                             ~units,        ~description,                                                  ~seabird,
  "Date",                  "Date",                              "YYYY-MM-DD",  "Sampling date (cast date)",                                    "",
  "year",                  "Year",                              "yyyy",        "Calendar year",                                                "",
  "month",                 "Month",                             "1-12",        "Calendar month",                                               "",
  "day",                   "Day",                               "1-31",        "Day of month",                                                 "",
  "Time",                  "Time",                              "HH:MM:SS",    "Cast time as recorded",                                        "",
  "Station",               "Station",                           "-",           "Station identifier (DMC-2 and CMTS are the same station)",     "",
  "Scan",                  "Scan",                              "count",       "Sea-Bird scan number within the cast",                         "scan",
  "Bin_number",            "Bin_number",                        "count",       "Index of the averaged pressure bin",                           "",
  "Pressure_db",           "Pressure [db]",                     "decibar",     "Pressure",                                                     "prDM",
  "Depth_m",               "Depth [m]",                         "m",           "Depth, salt water",                                            "depSM",
  "Temp_degC",             "Temperature [deg C]",               "deg C",       "Temperature, ITS-90",                                          "t090C",
  "Conductivity_S_m",      "Conductivity [S/m]",                "S/m",         "Conductivity",                                                 "c0S/m",
  "Salinity_PSU",          "Salinity [PSU]",                    "PSU",         "Practical salinity",                                           "sal00",
  "Density_kg_m3",         "Density [kg/m^3]",                  "kg/m^3",      "Density as sigma-theta",                                       "sigma-theta",
  "Fluorescence_mg_m3",    "Fluorescence [mg/m^3]",             "mg/m^3",      "RAW in-situ fluorescence, uncorrected (instrument-dependent)",  "flECO-AFL",
  "PAR",                   "PAR [umol photons/m^2/s]",          "umol/m^2/s",  "Photosynthetically active radiation",                          "par",
  "Oxygen_raw",            "Oxygen raw [V]",                    "V",           "Raw oxygen sensor voltage",                                    "sbeox0V",
  "Oxygen_ml_l",           "Oxygen [ml/l]",                     "ml/l",        "Dissolved oxygen",                                             "sbeox0ML/L",
  "Oxygen_sat_pct",        "Oxygen saturation [%]",             "%",           "Oxygen percent saturation",                                    "sbeox0PS",
  "Beam_attenuation_1_m",  "Beam attenuation [1/m]",            "1/m",         "Beam attenuation coefficient",                                 "CStarAt0",
  "BeamTrans_pct",         "Beam transmission [%]",             "%",           "Beam transmission",                                            "CStarTr0",
  "Turbidity_NTU",         "Turbidity [NTU]",                   "NTU",         "Turbidity",                                                    "turbWETntu0",
  "SoundVelocity_m_s",     "Sound velocity [m/s]",              "m/s",         "Sound velocity (Delgrosso)",                                   "svDM",
  "Cruise",                "Cruise",                            "-",           "Cruise identifier",                                            "",
  "Instrument",            "Instrument",                        "-",           "CTD/rosette used; assigned manually from contextual cues",     "",
  "source_file",           "source_file",                       "-",           "Originating raw file",                                         "",
  "Bottle_fired",          "Bottle_fired",                      "-",           "Bottle firing flag/number where recorded",                     "nbf",
  "System_latitude",       "Latitude [deg N]",                  "deg N",       "Position, decimal degrees",                                    "",
  "System_longitude",      "Longitude [deg E]",                 "deg E",       "Position, decimal degrees (negative = west)",                  "",
  "System_UTC_time",       "System UTC time",                   "UTC",         "Instrument system time",                                       ""
)

CORR_DICT <- tibble::tribble(
  ~column,                    ~header,                                    ~units,   ~description,                                                                    ~seabird,
  "corr_instrument",          "corr_instrument",                          "-",      "Correction factor for this cast's instrument (geometric mean of bottle chl / fluorescence)", "",
  "corr_instrument_year",     "corr_instrument_year",                     "-",      "Correction for this instrument x year; NA where that year had too few bottle matchups",       "",
  "corr_best",                "corr_best",                                "-",      "Correction actually recommended: instrument-year where reliable, else instrument, else trend",  "",
  "corr_source",              "corr_source",                              "-",      "Which level corr_best came from",                                               "",
  "Fluorescence_corr_inst",   "Fluorescence corrected, instrument [ug/L]", "ug/L",   "Fluorescence x corr_instrument, on the extracted-chl scale",                     "",
  "Fluorescence_corr_instyr", "Fluorescence corrected, inst-year [ug/L]",  "ug/L",   "Fluorescence x corr_instrument_year, on the extracted-chl scale",                "",
  "Fluorescence_corr_best",   "Fluorescence corrected, best [ug/L]",       "ug/L",   "Fluorescence x corr_best - the recommended corrected chlorophyll",               ""
)

## ---- build the full table ---------------------------------------------------
ctd_raw_full <- read.csv(PATHS$ctd, stringsAsFactors = FALSE, check.names = FALSE)

# The CSV carries trailing UNNAMED columns (an Excel save artefact: the header
# has 33 fields but only 30 are real). They are empty apart from one stray
# keystroke. Duplicate/empty names also break dplyr, so drop them - but report
# anything non-empty first so real data can never be silently discarded.
.unnamed <- which(trimws(names(ctd_raw_full)) == "" | is.na(names(ctd_raw_full)))
if (length(.unnamed)) {
  .content <- vapply(.unnamed, function(i)
    sum(!is.na(ctd_raw_full[[i]]) & trimws(as.character(ctd_raw_full[[i]])) != ""),
    integer(1))
  cat(sprintf("12: dropping %d unnamed column(s); non-empty cells in each: %s\n",
              length(.unnamed), paste(.content, collapse = ", ")))
  for (k in seq_along(.unnamed)) if (.content[k] > 0) {
    j <- .unnamed[k]
    vals <- ctd_raw_full[[j]]
    keepi <- which(!is.na(vals) & trimws(as.character(vals)) != "")
    cat(sprintf("   discarded value(s) in unnamed col %d: %s (row %s)\n", j,
                paste(utils::head(vals[keepi], 3), collapse = "; "),
                paste(utils::head(keepi, 3), collapse = "; ")))
  }
  ctd_raw_full <- ctd_raw_full[, -.unnamed, drop = FALSE]
}
# key on the same date construction used in 01_load_data.R (robust to Excel
# re-saving the Date string in US format)
ctd_raw_full$.join_date <- make_date(as.integer(ctd_raw_full$year),
                                     as.integer(ctd_raw_full$month),
                                     as.integer(ctd_raw_full$day))

ctd_full <- ctd_raw_full %>%
  left_join(ctd_corr %>% select(Date, corr_instrument, corr_instrument_year,
                                corr_best, corr_source),
            by = c(".join_date" = "Date")) %>%
  mutate(
    fl_tmp = suppressWarnings(as.numeric(Fluorescence_mg_m3)),
    Fluorescence_corr_inst   = fl_tmp * corr_instrument,
    Fluorescence_corr_instyr = fl_tmp * corr_instrument_year,
    Fluorescence_corr_best   = fl_tmp * corr_best) %>%
  select(-`.join_date`, -fl_tmp)

## ---- order columns, then apply headers with units --------------------------
dict      <- bind_rows(CTD_DICT, CORR_DICT)
keep      <- dict$column[dict$column %in% names(ctd_full)]
extra     <- setdiff(names(ctd_full), dict$column)   # anything not in the dictionary
ctd_out   <- ctd_full[, c(keep, extra), drop = FALSE]

hdr <- dict$header[match(keep, dict$column)]
names(ctd_out) <- c(hdr, extra)

meta_out <- dict %>%
  filter(column %in% keep) %>%
  select(`Column (in file)` = header, Units = units,
         Description = description, `Sea-Bird variable` = seabird)
if (length(extra))
  meta_out <- bind_rows(meta_out,
    tibble::tibble(`Column (in file)` = extra, Units = "-",
                   Description = "Present in the source file; not in the dictionary",
                   `Sea-Bird variable` = ""))

## ---- provenance notes -------------------------------------------------------
notes <- tibble::tibble(Item = c(
  "Title", "Station", "Source CTD file", "Bottle reference", "Correction method",
  "Correction levels", "Why corrected", "Raw fluorescence caveat",
  "Generated by", "Generated on"),
  Value = c(
  "CMTS (DMC-2) CTD profiles with bottle-anchored fluorescence correction",
  "DMC-2 / CMTS, Gulf of Maine",
  PATHS$ctd,
  PATHS$bottle,
  "correction = geometric mean of (extracted GF/F bottle chl / CTD fluorescence) over matched samples; apply as fluorescence * correction",
  "instrument-year (where n >= corr_min_n), else instrument, else a log-linear year+instrument model",
  "Fluorescence sensitivity differs significantly between the CTDs used over the record, so raw fluorescence is not comparable across instruments",
  "Fluorescence [mg/m^3] is the RAW sensor value and should NOT be compared across instruments without the correction",
  "CMTS_chl_validation / R/12_export_ctd_corrected.R",
  as.character(Sys.Date())))

## ---- write ------------------------------------------------------------------
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(
    list(data = ctd_out, metadata = meta_out, notes = notes),
    file.path(PATHS$out, "CTD_corrected_full.xlsx"))
  cat(sprintf("\n12: wrote CTD_corrected_full.xlsx - %d rows x %d columns (data | metadata | notes)\n",
              nrow(ctd_out), ncol(ctd_out)))
} else {
  safe_write_csv(ctd_out,  file.path(PATHS$out, "CTD_corrected_full.csv"))
  safe_write_csv(meta_out, file.path(PATHS$out, "CTD_corrected_full_metadata.csv"))
  cat(sprintf("\n12: wrote CTD_corrected_full.csv - %d rows x %d columns\n",
              nrow(ctd_out), ncol(ctd_out)))
}
