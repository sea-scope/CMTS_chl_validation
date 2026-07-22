# Render the HTML report. Requires: install.packages("rmarkdown")
# (pandoc ships with RStudio). Run from the project root, or just click "Knit"
# on report.Rmd in RStudio.
if (!requireNamespace("rmarkdown", quietly = TRUE))
  stop('Install rmarkdown first: install.packages("rmarkdown")')
dir.create("output", showWarnings = FALSE)
rmarkdown::render("report.Rmd",
                  output_file = "output/CMTS_chl_validation_report.html")
cat("Report written to output/CMTS_chl_validation_report.html\n")
