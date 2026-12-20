# Validation against the GAMS results of the Excel apps (test/reference/<country>/<VAR>X.csv, extracted from
# rep1-disp-gdx.gdx with gdxdump). Usage (from the project folder):
#   Rscript test/validate.R <Country> [scenarios|noscen] [final_year]
# Compares, for every model variable and every index of the model domain, the R level with the GAMS report value
# (reploop.inc conventions); relative difference |R - GAMS| / max(|GAMS|, 1). Writes test/validation_<Country>.csv
# (one row per simulation and variable) and prints a summary.
# Simulations: ref0 (reference path after the end-of-mod.gms redefinitions), base, and - with 'scenarios' - the
# example scenarios of builder/examples.json (whose GAMS sim parameters are also compared with isi-sim.inc).

args <- commandArgs(trailingOnly = TRUE)
cn <- if (length(args) >= 1) args[1] else "Uganda"
doscen <- length(args) >= 2 && args[2] == "scenarios"
fyarg <- if (length(args) >= 3) as.integer(args[3]) else NA
source("R/sdgsim.R")
options(width = 200)
TOL <- 1e-5
refdir <- file.path("test", "reference", cn)
ref <- read_reference(refdir)
t0 <- proc.time()[["elapsed"]]
b <- get_base(cn, progress = function(m, f) NULL)
tcal <- proc.time()[["elapsed"]] - t0
C <- b$C
yref <- sort(unique(ref$t))
fy <- if (is.na(fyarg)) max(as.integer(yref)) else fyarg
yrs <- C$t[as.integer(C$t) <= fy]
out <- list(); summ <- list()
check <- function(R, simn, secs) {
  rr <- ref[ref$sim == simn & ref$t %in% yrs, ]
  if (!nrow(rr)) return(invisible(NULL))
  cmp <- compare_levels(R, rr)
  n_all <- nrow(cmp)
  cmp <- cmp[cmp$found, ]
  s <- compare_summary(cmp)
  s$sim <- simn
  out[[simn]] <<- s
  mx <- max(s$maxrel, na.rm = TRUE)
  w <- s[which.max(s$maxrel), ]
  summ[[simn]] <<- data.frame(country = cn, sim = simn, compared = nrow(cmp), report_only = n_all - nrow(cmp), maxrel = mx,
                              worst = paste(w$var, w$at), pass = mx <= TOL, seconds = round(secs, 1), stringsAsFactors = FALSE)
  cat(sprintf("%-12s %-12s compared %6d  max rel diff %.2e  (%s)  %s  %.0f s\n", cn, simn, nrow(cmp), mx, paste(w$var, w$at),
              if (mx <= TOL) "PASS" else "FAIL", secs))
}
# ref0: levels after the redefinitions at the end of mod.gms (what GAMS reports as ref0)
Rv <- new_run(C, b$P, b$L0, b$rules); Rv$L <- b$L0
check(Rv, "ref0", tcal)
base <- list(P = b$P, L0 = b$L0, rules = b$rules)
t1 <- proc.time()[["elapsed"]]
Rb <- run_simulation(C, base, SimPars(), years = yrs, label = "base")
check(Rb, "base", proc.time()[["elapsed"]] - t1)
if (doscen) {
  ex <- jsonlite::fromJSON("builder/examples.json", simplifyVector = FALSE)
  isi <- file.path(refdir, "isi-sim.inc.txt")
  for (s in ex) {
    if (!any(ref$sim == s$name)) next
    SP <- shocks_to_simpars(C, base, s$shocks, fy)
    if (file.exists(isi)) {
      cs <- compare_simpars(SP, read_isi_sim(isi, s$name))
      cat(sprintf("  sim parameters vs isi-sim.inc: max rel diff %.1e\n", max(cs$maxrel)))
    }
    t1 <- proc.time()[["elapsed"]]
    Rs <- tryCatch(run_simulation(C, base, SP, years = yrs, label = s$name), error = function(e) { cat("  FAILED:", conditionMessage(e), "\n"); NULL })
    if (!is.null(Rs)) check(Rs, s$name, proc.time()[["elapsed"]] - t1)
  }
}
res <- do.call(rbind, out)
utils::write.csv(res[, c("sim", "var", "n", "missing", "maxrel", "at", "gams", "r")], file.path("test", sprintf("validation_%s.csv", cn)), row.names = FALSE)
sm <- do.call(rbind, summ)
# per-country summary (parallel runs do not race), merged into test/validation_summary.csv
dir.create(file.path("test", "summary"), showWarnings = FALSE)
utils::write.csv(sm, file.path("test", "summary", paste0(cn, ".csv")), row.names = FALSE)
fs <- list.files(file.path("test", "summary"), pattern = "[.]csv$", full.names = TRUE)
utils::write.csv(do.call(rbind, lapply(fs, utils::read.csv, stringsAsFactors = FALSE)), file.path("test", "validation_summary.csv"), row.names = FALSE)
print(sm, row.names = FALSE)
