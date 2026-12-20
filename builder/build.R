# Builds country datasets.  Rscript builder/build.R <gtap codes, comma-separated | all> [--robust] [--short] [--out DIR] [--install]
#   default output builder/out/<Country>/;  --install writes into countries/<Country>/datasets/ (replaces the workbooks)
args <- commandArgs(trailingOnly = TRUE)
here <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); dirname(normalizePath(sub("^--file=", "", a[1]))) })
Sys.setenv(SDGSIM_BUILDER = here)
source(file.path(here, "builder.R"))
if (!length(args)) stop("usage: Rscript builder/build.R <gtap codes|all> [--robust] [--short] [--out DIR] [--install]")
todo <- if (args[1] == "all") COUNTRIES$g else strsplit(args[1], ",")[[1]]
oi <- match("--out", args); outdir <- if (!is.na(oi)) args[oi + 1] else NULL
for (g in todo) {
  tryCatch({
    nm <- COUNTRIES$name[COUNTRIES$g == g]
    out <- if ("--install" %in% args) file.path(dirname(here), "countries", nm, "datasets") else if (!is.null(outdir)) file.path(outdir, nm) else NULL
    t0 <- Sys.time()
    c <- build(g, robust = "--robust" %in% args, short = "--short" %in% args, out = out)
    cat(sprintf("OK %s %s %d notes, %d assumptions (%.0f s) -> %s\n", g, c$name, length(c$notes), length(c$assump),
                as.numeric(difftime(Sys.time(), t0, units = "secs")), c$out))
  }, error = function(e) cat("FAILED", g, conditionMessage(e), "\n"))
}
