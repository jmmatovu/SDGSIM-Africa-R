# Makes country folders self-contained SDGSIM-R packages (model code, data and the Shiny app).
#   Rscript package_countries.R all | Country[,Country...]
# countries/<Country>/
#   R/, app/                    model code and Shiny app (copies of the master folders)
#   builder/examples.json       the 12 example scenarios (Scenario manager button)
#   datasets/                   input workbooks; microsim/ survey microbase (where available)
#   scenarios.json, settings.json, results/
#   start_app.R, start_app.bat, run_base.R, install_packages.R, README.md, API.md
# A folder with datasets/ at its root runs in single-country mode (R/data.R: single_country_dir), so the package
# works from any location:  cd countries/<Country>;  Rscript start_app.R
args <- commandArgs(trailingOnly = TRUE)
root <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd() })
all <- list.dirs(file.path(root, "countries"), full.names = FALSE, recursive = FALSE)
todo <- if (!length(args) || args[1] == "all") all else strsplit(args[1], ",")[[1]]
copydir <- function(src, dst) {
  unlink(dst, recursive = TRUE); dir.create(dst, recursive = TRUE)
  fs <- list.files(src, recursive = TRUE, all.files = FALSE)
  for (d in unique(dirname(fs))) dir.create(file.path(dst, d), recursive = TRUE, showWarnings = FALSE)
  ok <- file.copy(file.path(src, fs), file.path(dst, fs), overwrite = TRUE, copy.date = TRUE)
  if (!all(ok)) stop("copy failed: ", paste(fs[!ok], collapse = ", "))
  length(fs)
}
readme <- function(c) c(
  sprintf("# SDGSIM-R: %s", c), "",
  sprintf("Self-contained R version of the SDGSIM / MAMS model of %s: recursive-dynamic CGE model with SDG and education", c),
  "modules, poverty indicators, microsimulation and the SDGSIM Studio app (Shiny).", "",
  "## Start", "", "On Windows, double-click `start_app.bat` (finds R, installs missing packages, opens the app). Or:", "", "```",
  "Rscript install_packages.R     # once (R >= 4.4): jsonlite readxl cellranger Matrix writexl openxlsx shiny DT plotly",
  "Rscript start_app.R            # SDGSIM Studio on http://127.0.0.1:8070",
  "Rscript run_base.R             # calibration + base run without the app", "```", "",
  "In R, from this folder:", "", "```r", "source(\"R/sdgsim.R\")", sprintf("calibrate(\"%s\")", c),
  sprintf("id <- run(\"%s\", c(\"health+\"))", c), sprintf("results(\"%s\", id, \"macro\")", c), "```", "",
  "| Folder / file | Content |", "|---|---|",
  "| `datasets/` | Input workbooks (`<iso>-general-data.xlsx`, `<iso>-sdg-data.xlsx`); values in red are assumptions |",
  "| `microsim/` | Survey microbase of the microsimulation (if available; otherwise a synthetic population is used) |",
  "| `scenarios.json`, `settings.json` | Scenarios (shocks) and settings |",
  "| `results/<run_id>/` | Results of each run (CSV tables, `run.json`, `microsim/`) |",
  "| `R/`, `app/` | Model code and app |", "",
  "See API.md for the functions. The model and its validation against the GAMS version are described in the README of SDGSIM-Africa-R.")
res <- list()
for (c in todo) {
  cdir <- file.path(root, "countries", c)
  if (!dir.exists(file.path(cdir, "datasets"))) { cat(c, ": no datasets folder - skipped\n"); next }
  n <- copydir(file.path(root, "R"), file.path(cdir, "R")) + copydir(file.path(root, "app"), file.path(cdir, "app"))
  dir.create(file.path(cdir, "builder"), showWarnings = FALSE); file.copy(file.path(root, "builder", "examples.json"), file.path(cdir, "builder"), overwrite = TRUE)
  for (f in c("start_app.R", "start_app.bat", "run_base.R", "install_packages.R", "API.md")) file.copy(file.path(root, f), cdir, overwrite = TRUE)
  writeLines(readme(c), file.path(cdir, "README.md"))
  dir.create(file.path(cdir, "results"), showWarnings = FALSE)
  res[[c]] <- data.frame(country = c, files = n, microsim = dir.exists(file.path(cdir, "microsim")))
  cat(sprintf("%-18s packaged (%d code files%s)\n", c, n, if (dir.exists(file.path(cdir, "microsim"))) ", survey microbase" else ""))
}
invisible(do.call(rbind, res))
