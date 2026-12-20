# Background job of the app (separate R process): Rscript app/job.R <root> <jobfile.json>
# job: {kind: calibrate|run|microsim|dasp, country, scenarios, final_year, run_id}; progress and the result are written
# to <jobfile>.status.json ({state, message, frac, result, log}).
args <- commandArgs(trailingOnly = TRUE)
root <- args[1]; jf <- args[2]
setwd(root)
source(file.path(root, "R", "sdgsim.R"))
job <- jsonlite::fromJSON(jf, simplifyVector = FALSE)
sf <- paste0(jf, ".status.json")
logv <- character(0)
put <- function(state, msg, frac, result = "") {
  logv <<- c(logv, sprintf("%s  %s", format(Sys.time(), "%H:%M:%S"), msg))
  if (length(logv) > 400) logv <<- tail(logv, 400)
  tmp <- paste0(sf, ".tmp")
  writeLines(jsonlite::toJSON(list(state = state, message = msg, frac = frac, result = result, pid = Sys.getpid(), log = logv),
                              auto_unbox = TRUE), tmp)
  file.rename(tmp, sf)
}
pr <- function(m, f) put("RUNNING", m, f)
put("RUNNING", sprintf("%s %s started", job$kind, job$country), 0)
res <- tryCatch({
  if (job$kind == "calibrate") { d <- calibrate(job$country, progress = pr); paste("calibration", d$status) }
  else if (job$kind == "run") run(job$country, as.character(unlist(job$scenarios)), final_year = job$final_year, progress = pr)
  else if (job$kind == "microsim") { st <- settings(job$country)
    do.call(microsim, c(list(job$country, job$run_id), microsim_options(st), list(progress = pr))); job$run_id }
  else if (job$kind == "dasp") { run_dasp(job$country, job$run_id, job$options, function(m, f = 0) pr(m, f)); job$run_id }
  else stop("unknown job ", job$kind)
}, error = function(e) { put("FAILED", conditionMessage(e), 1, ""); quit(status = 1) })
put("DONE", sprintf("%s finished: %s", job$kind, res), 1, res)
