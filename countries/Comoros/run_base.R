# Calibrates the model of a country and runs the base scenario (no app). Usage: Rscript run_base.R [Country] [final_year]
args <- commandArgs(trailingOnly = TRUE)
here <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd() })
setwd(here)
source(file.path(here, "R", "sdgsim.R"))
cs <- countries()
cn <- if (length(args) >= 1) args[1] else cs[1]
fy <- if (length(args) >= 2) as.integer(args[2]) else NULL
pr <- function(m, f) cat(sprintf("[%3.0f%%] %s\n", 100 * f, m))
d <- calibrate(cn, progress = pr)
cat("calibration:", d$status, "-", d$message, "\n")
rid <- run(cn, character(0), final_year = fy, progress = pr)
m <- results(cn, rid, "macro")
print(m[m$indicator %in% c("gdp_real", "gdp_growth", "cpi", "unemployment") & m$year %% 5 == 0, ], row.names = FALSE)
cat("results in", file.path(country_dir(cn), "results", rid), "\n")
