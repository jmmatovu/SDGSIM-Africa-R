# Starts SDGSIM Studio (Shiny) on http://127.0.0.1:8070 . Usage: Rscript start_app.R [port] [--no-browser]
args <- commandArgs(trailingOnly = TRUE)
port <- if (length(args) && grepl("^[0-9]+$", args[1])) as.integer(args[1]) else 8070L
here <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd() })
Sys.setenv(SDGSIM_ROOT = here)
if (!requireNamespace("shiny", quietly = TRUE)) source(file.path(here, "install_packages.R"))
shiny::runApp(file.path(here, "app"), port = port, host = "127.0.0.1", launch.browser = !("--no-browser" %in% args))
