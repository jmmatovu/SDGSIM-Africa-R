# Runs the 12 example scenarios of the Excel apps (builder/examples.json) through the public API.
# Usage: Rscript test/run_examples.R [Country] [final_year]
args <- commandArgs(trailingOnly = TRUE)
here <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(dirname(normalizePath(sub("^--file=", "", a[1])))) else getwd() })
setwd(here); source(file.path(here, "R", "sdgsim.R"))
cn <- if (length(args) >= 1) args[1] else "Uganda"
fy <- if (length(args) >= 2) as.integer(args[2]) else NULL
ex <- jsonlite::fromJSON(file.path(here, "builder", "examples.json"), simplifyVector = FALSE)
v <- c(list(list(name = "base", description = "business as usual", active = TRUE, shocks = list())),
       lapply(ex, function(s) list(name = s$name, description = s$description, active = TRUE,
                                   shocks = lapply(s$shocks, function(sh) { sh$excel_items <- NULL; sh }))))
save_scenarios(cn, v)
pr <- function(m, f) cat(sprintf("%s [%3.0f%%] %s\n", format(Sys.time(), "%H:%M:%S"), 100 * f, m))
t0 <- Sys.time(); d <- calibrate(cn, progress = pr); tc <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat("calibration:", d$status, "-", d$message, sprintf("(%.0f s)\n", tc))
t0 <- Sys.time(); rid <- run(cn, vapply(ex, `[[`, "", "name"), final_year = fy, progress = pr)
tr <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
r <- runs(cn)[[1]]
cat(sprintf("run %s: %s - %s; solves %d/%d optimal; microsim %s (%.0f s)\n", rid, r$status, r$message, r$solves$optimal, r$solves$total, r$microsim %||% "-", tr))
m <- results(cn, rid, "macro"); fyr <- max(m$year)
print(m[m$indicator %in% c("gdp_real", "unemployment") & m$year == fyr, c("scenario", "indicator", "value")], row.names = FALSE)
