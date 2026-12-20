# Loader: sources all files of SDGSIM-Africa-R. Usage: source("R/sdgsim.R") from the project folder, or
# sdgsim_load("<project folder>").
sdgsim_load <- function(root = ".") {
  files <- c("gams.R", "expr.R", "mcp.R", "data.R", "calib.R", "calib2a.R", "calib2b.R", "calib_sdg.R", "closure.R", "closure2.R",
             "model.R", "model2.R", "model3.R", "model4.R", "model5.R", "dynamics.R", "compare.R", "scenarios.R", "reports.R",
             "poverty.R", "dasp_report.R", "microsim.R", "microsim2.R", "microsim3.R", "api.R")
  for (f in files) sys.source(file.path(root, "R", f), envir = globalenv())
  set_root(root)
  invisible(root)
}
sdgsim_load(if (file.exists("R/sdgsim.R")) "." else dirname(dirname(normalizePath(sys.frame(1)$ofile))))
