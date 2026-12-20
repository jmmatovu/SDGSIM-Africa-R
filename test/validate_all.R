# Validates all countries (ref0 and base) against the GAMS results, several countries in parallel R processes.
# Usage: Rscript test/validate_all.R [workers] [Country ...]. Logs: test/logs/<Country>.log
args <- commandArgs(trailingOnly = TRUE)
here <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); if (length(a)) dirname(dirname(normalizePath(sub("^--file=", "", a[1])))) else getwd() })
setwd(here)
nw <- if (length(args) >= 1) as.integer(args[1]) else 4L
cs <- if (length(args) >= 2) args[-1] else list.dirs(file.path("test", "reference"), full.names = FALSE, recursive = FALSE)
TO2035 <- c("CentralAfricanRep", "Congo", "Guinea", "Malawi")   # their GAMS reference paths end in 2035
rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
dir.create(file.path("test", "logs"), showWarnings = FALSE)
queue <- cs; running <- list()
start <- function(cn) {
  a <- c("test/validate.R", cn, "noscen", if (cn %in% TO2035) "2035")
  log <- file.path("test", "logs", paste0(cn, ".log"))
  done <- file.path("test", "logs", paste0(cn, ".done"))
  unlink(done)
  # write a .done marker when the worker exits (system2 with wait = FALSE gives no handle)
  scr <- sprintf("st <- system2(%s, %s, stdout = %s, stderr = %s); writeLines(as.character(st), %s)",
                 deparse(rs), paste(deparse(a), collapse = ""), deparse(log), deparse(log), deparse(done))
  system2(rs, c("-e", shQuote(scr)), wait = FALSE)
  cat(format(Sys.time(), "%H:%M:%S"), "start", cn, "\n")
  done
}
while (length(queue) || length(running)) {
  fin <- names(running)[vapply(running, file.exists, TRUE)]
  for (cn in fin) { cat(format(Sys.time(), "%H:%M:%S"), "done ", cn, "exit", readLines(running[[cn]]), "\n"); running[[cn]] <- NULL }
  while (length(queue) && length(running) < nw) { cn <- queue[1]; queue <- queue[-1]; running[[cn]] <- start(cn) }
  Sys.sleep(5)
}
s <- utils::read.csv(file.path("test", "validation_summary.csv"), stringsAsFactors = FALSE)
print(s, row.names = FALSE)
