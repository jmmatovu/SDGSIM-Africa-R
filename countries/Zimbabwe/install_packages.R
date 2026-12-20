# Installs the R packages used by SDGSIM-Africa-R into the user library (CRAN binary packages).
#   Rscript install_packages.R          model, app and builder
#   Rscript install_packages.R haven    + haven (optional: only for builder/surveys.R, reading Stata survey files)
pkgs <- c("jsonlite", "readxl", "cellranger", "Matrix", "writexl", "openxlsx", "shiny", "DT", "plotly")
pkgs <- unique(c(pkgs, intersect(commandArgs(trailingOnly = TRUE), "haven")))
lib <- Sys.getenv("R_LIBS_USER")
if (!dir.exists(lib)) dir.create(lib, recursive = TRUE)
need <- pkgs[!vapply(pkgs, requireNamespace, TRUE, quietly = TRUE)]
if (length(need)) install.packages(need, lib = lib, repos = "https://cloud.r-project.org")
cat("packages:", paste(pkgs, vapply(pkgs, function(p) as.character(utils::packageVersion(p)), ""), collapse = ", "), "\n")
