# Rebuilds the datasets of all (or the given) countries with the R builder into builder/out/ and compares every set and
# parameter with the workbooks in countries/<Country>/datasets (built by the Python builder of the Excel apps).
# Usage: Rscript builder/check_build.R [gtap codes, comma-separated | all] [--ref DIR]
#   --ref DIR: compare with DIR/<Country>/ (e.g. a build of the current Python builder) instead of countries/<Country>/datasets.
# Writes builder/build_check.csv (or build_check_ref.csv with --ref).
here <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); dirname(normalizePath(sub("^--file=", "", a[1]))) })
root <- dirname(here); setwd(root)
source(file.path(root, "R", "sdgsim.R"))
Sys.setenv(SDGSIM_BUILDER = here); source(file.path(here, "builder.R"))
args <- commandArgs(trailingOnly = TRUE)
ri <- match("--ref", args); refdir <- if (!is.na(ri)) args[ri + 1] else NULL
if (!is.na(ri)) args <- args[-c(ri, ri + 1)]
todo <- if (length(args) && args[1] != "all") strsplit(args[1], ",")[[1]] else COUNTRIES$g
refof <- function(nm) if (is.null(refdir)) file.path("countries", nm, "datasets") else file.path(refdir, nm)
rdw <- function(dir) { D <- new.env(); D$sets <- list(); D$msets <- list(); D$pars <- list(); D$order <- character(0); D$uel <- list(); D$uelset <- new.env(hash = TRUE)
  for (f in list.files(dir, pattern = "-(general|sdg)-data[.]xlsx$", full.names = TRUE)) read_workbook(f, D); D }
cmp <- function(a, b) {
  diffs <- character(0); mx <- 0
  for (n in union(names(a$sets), names(b$sets))) if (!identical(a$sets[[n]], b$sets[[n]])) diffs <- c(diffs, paste("set", n))
  for (n in union(names(a$msets), names(b$msets))) if (!identical(sort(pkeys(a$msets[[n]])), sort(pkeys(b$msets[[n]])))) diffs <- c(diffs, paste("mset", n))
  for (n in union(names(a$pars), names(b$pars))) {
    pa <- a$pars[[n]]; pb <- b$pars[[n]]; ka <- pkeys(pa); kb <- pkeys(pb)
    if (!setequal(ka, kb)) { diffs <- c(diffs, paste("par keys", n)); next }
    if (!length(ka)) next
    d <- max(abs(vapply(ka, function(k) pa[[k]], 0) - vapply(ka, function(k) pb[[k]], 0)) / pmax(abs(vapply(ka, function(k) pb[[k]], 0)), 1))
    if (d > 1e-9) diffs <- c(diffs, sprintf("par %s %.1e", n, d)); mx <- max(mx, d)
  }
  list(diffs = diffs, mx = mx)
}
res <- list()
for (g in todo) {
  nm <- COUNTRIES$name[COUNTRIES$g == g]; out <- file.path(here, "out", nm); t0 <- Sys.time()
  r <- tryCatch({
    unlink(out, recursive = TRUE)
    ctx <- build(g, out = out)
    # the Excel apps re-built some countries with --robust / --short (see their build logs): rebuild the same way
    lg <- readLines(file.path(refof(nm), sprintf("%s-build-log.txt", ctx$pfx)), warn = FALSE)
    rob <- any(grepl("^- Robust build", lg)); sh <- any(grepl("^- Simulation period", lg))
    if (rob || sh) { unlink(out, recursive = TRUE); ctx <- build(g, robust = rob, short = sh, out = out) }
    lg2 <- readLines(file.path(out, sprintf("%s-build-log.txt", ctx$pfx)), warn = FALSE)
    c <- cmp(rdw(out), rdw(refof(nm)))
    data.frame(country = nm, gtap = g, options = paste(c(if (rob) "robust", if (sh) "short"), collapse = " "), log_identical = identical(lg, lg2),
               differences = length(c$diffs), maxrel = c$mx, detail = paste(head(c$diffs, 6), collapse = "; "),
               seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), stringsAsFactors = FALSE)
  }, error = function(e) data.frame(country = nm, gtap = g, options = "", log_identical = FALSE, differences = NA, maxrel = NA,
                                     detail = paste("FAILED:", conditionMessage(e)), seconds = NA, stringsAsFactors = FALSE))
  print(r, row.names = FALSE); res[[g]] <- r
}
out <- do.call(rbind, res)
utils::write.csv(out, file.path(here, if (is.null(refdir)) "build_check.csv" else "build_check_ref.csv"), row.names = FALSE)
