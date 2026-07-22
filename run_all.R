# =============================================================================
# run_all.R  -- master script for the CMTS chlorophyll validation project.
#
# Goal: test whether the interannual decline seen in CMTS (DMC-2) CTD-fluorescence
# top-50 m chl is a real signal, by cross-checking against extracted water-bottle
# chl and satellite ocean colour, and by calibrating the CTD sensor to bottles.
#
# HOW TO RUN: open CMTS_chl_validation.Rproj in RStudio (sets the working dir to
# the project root), then source this file. Each module leaves its objects in the
# global environment and writes figures/tables to ./output.
#
# Modules (numbering has gaps: 04 and 07 were retired in the audit):
#   00_config   paths, packages, parameters, shared helpers
#   01_load     clean CTD / bottle / satellite; per-cast metrics; instrument label
#   02_A2       bottle <-> CTD fluorescence calibration, by instrument
#   03_B1       satellite chl seasonal + interannual GAM (independent long record)
#   05_C1       phaeopigment fraction (grazing signal) + fluor-prediction test
#   06_C2       size-fractionated chl, with nesting QC -> community size structure
#   08_season   interannual change by season per series (CMTS_chl_v3 style)
#   09_correct  bottle-anchored multiplicative correction for CTD fluorescence
#   10_fire     cross-check that correction against Sea-Bird bottle-fire data
#   11_window   early vs recent bottle-window contrast, framed by instrument
#   12_export   full-column CTD + correction workbook (units + metadata sheets)
#   99_summary  calibration verdict, corrections applied, seasonal trend summary
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE)

modules <- c(
  "R/00_config.R",
  "R/01_load_data.R",
  "R/02_A2_bottle_ctd_matchup.R",
  "R/03_B1_satellite_gam.R",
  "R/05_C1_phaeopigment.R",
  "R/06_C2_size_fractions.R",
  "R/08_seasonal_trends.R",
  "R/09_ctd_correction.R",
  "R/10_bottlefire_check.R",
  "R/11_instrument_contrast.R",
  "R/12_export_ctd_corrected.R",
  "R/99_summary.R"
)

for (m in modules) {
  cat("\n>>>>>>>>>>>>>>>>>>>> ", m, " <<<<<<<<<<<<<<<<<<<<\n")
  ok <- tryCatch({ source(m, echo = FALSE); TRUE },
                 error = function(e) { message("ERROR in ", m, ": ", conditionMessage(e)); FALSE })
  if (!ok && m %in% c("R/00_config.R", "R/01_load_data.R")) {
    stop("Cannot continue: a core module failed. Fix ", m, " first.")
  }
}

cat("\n==================== DONE ====================\n")
cat("Figures and CSVs are in:", PATHS$out, "\n")
