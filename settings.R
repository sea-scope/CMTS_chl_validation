## settings.R -- where the input data live (outside the repo)
##
## Source data is not in this repository. It sits in CT's NERACOOS Dropbox:
## the CTD, bottle and bottle-fire files in sea-scope-data/zoo_lab_data (the
## WHOI Zoo Lab files, same folder the sentinel pipeline reads), and the
## satellite series in the MBON folder. R/00_config.R sources this file.
##
## Set SEASCOPE_DATA in ~/.Renviron to the sea-scope-data folder, e.g.
##   SEASCOPE_DATA="C:/Users/camer/NERACOOS Dropbox/Cameron Thompson/sea-scope-data"
## On Windows the line below falls back to that folder; on any other system
## SEASCOPE_DATA must be set.

if (.Platform$OS.type == "windows") {
  DATA_DIR <- Sys.getenv("SEASCOPE_DATA",
                         unset = "C:/Users/camer/NERACOOS Dropbox/Cameron Thompson/sea-scope-data")
} else {
  DATA_DIR <- Sys.getenv("SEASCOPE_DATA")
  if (DATA_DIR == "") stop("Set SEASCOPE_DATA in ~/.Renviron to the sea-scope-data folder (see settings.R).")
}

## WHOI Zoo Lab files (CTD, extracted chlorophyll, bottle fires)
ZOO_LAB_DIR <- file.path(DATA_DIR, "zoo_lab_data")

## "Cameron Thompson" Dropbox folder, one level up from DATA_DIR. The satellite
## series is read from the old MBON analysis folder (Projects/awards/2026_MBON/2024_timeseries_analysis).
CT_DROPBOX_DIR <- dirname(DATA_DIR)

DATA_FILES <- list(
  ctd          = file.path(ZOO_LAB_DIR, "CMTS CTD", "CTD_DMC_2_combined.csv"),
  bottle       = file.path(ZOO_LAB_DIR, "Water Sample Chlorophyll", "Uber Chl A 2026 combined.xlsx"),
  satellite    = file.path(CT_DROPBOX_DIR, "Projects", "awards", "2026_MBON", "2024_timeseries_analysis",
                          "satellite Chlorophyll", "cmts_raw_1999_2025.csv"),
  bottle_fires = file.path(ZOO_LAB_DIR, "CMTS CTD", "bottle_fires_detailed.csv")
)
