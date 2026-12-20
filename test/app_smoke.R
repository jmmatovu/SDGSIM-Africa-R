# Headless smoke test of the Shiny app: every page's outputs are rendered with shiny::testServer (no browser), the
# scenario manager / shock designer write and remove a test scenario, and a background job (microsimulation of the
# latest run) is run through app/job.R.   Usage: Rscript test/app_smoke.R [Country]
suppressPackageStartupMessages({ library(shiny); library(DT); library(plotly) })
here <- local({ a <- grep("^--file=", commandArgs(FALSE), value = TRUE); dirname(dirname(normalizePath(sub("^--file=", "", a[1])))) })
setwd(here); Sys.setenv(SDGSIM_ROOT = here)
cn <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "Uganda"
src <- readLines("app/app.R"); src <- src[!grepl("^shinyApp", src)]
owd <- setwd("app"); eval(parse(text = src), envir = globalenv()); setwd(owd)
ui <- app_ui(); stopifnot(inherits(ui, "shiny.tag.list") || inherits(ui, "shiny.tag"))
ok <- function(what, expr) { r <- tryCatch({ force(expr); "ok" }, error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(sprintf("%-46s %s\n", what, r)); invisible(r == "ok") }
res <- c()
testServer(server, {
  session$setInputs(country = cn); session$flushReact()
  res["home"] <<- ok("Home: country info, runs", { output$home_info; output$home_runs })
  res["help"] <<- ok("Help: README/API rendered", stopifnot(length(md_file(file.path(ROOT, "README.md"))) > 0))
  wb <- workbook_files(cn)
  session$setInputs(wb_file = wb[1], wb_sheet = "Sets")
  res["data"] <<- ok("Data: SAM, workbook sheet, build log", { output$sam_tab; output$wb_tab; output$build_log })
  res["years"] <<- ok("Simulation years", output$years_info)
  sc0 <- scenarios(cn)
  session$setInputs(scen_name = "smoke-test", scen_desc = "app smoke test", scen_add = 1); session$flushReact()
  res["scen"] <<- ok("Scenario manager: list, add", { output$scen_tab; stopifnot("smoke-test" %in% vapply(scenarios(cn), `[[`, "", "name")) })
  session$setInputs(des_scen = "smoke-test", des_param = "pwm", des_mode = "pct", des_value = 20, des_from = 2025, des_to = 2027,
                    des_items = "c-petr", des_byyear = TRUE); session$flushReact()
  ci <- country_info(cn); yrs <- ci$years[ci$years > ci$base_year]
  session$setInputs(des_matrix_cell_edit = list(row = 1, col = which(yrs == 2026), value = "35")); session$flushReact()
  session$setInputs(des_add = 1); session$flushReact()
  sh <- Filter(function(s) s$name == "smoke-test", scenarios(cn))[[1]]$shocks
  res["designer"] <<- ok("Shock designer: items x years matrix -> profile", {
    output$des_desc; output$des_matrix; output$des_shocks
    stopifnot(length(sh) == 1, sh[[1]]$profile[["2026"]] == 35, sh[[1]]$profile[["2025"]] == 20) })
  save_scenarios(cn, sc0)
  res["run"] <<- ok("Run & monitor (no job), calibration report", { output$job_bar; output$job_log; output$calib_info; output$calib_plot; output$calib_solve })
  r <- runs(cn); r <- r[vapply(r, function(d) d$run_id != "calib", TRUE)]
  if (length(r)) {
    id <- r[[1]]$run_id
    session$setInputs(res_run = id, res_table = "macro", res_view = "levels"); session$flushReact()
    session$setInputs(res_ind = "gdp_real"); session$flushReact()
    res["results"] <<- ok(paste("Results: dashboard, chart, table, files", id), { output$dash_kpi; output$dash_gdp; output$dash_pov; output$res_plot; output$res_tab; output$res_files })
    session$setInputs(res_table = "meso", res_view = "% diff vs base"); session$flushReact()
    session$setInputs(res_ind = unique(results(cn, id, "meso")$indicator)[1]); session$flushReact()
    res["results2"] <<- ok("Results: meso table, % diff vs base", { output$res_item_ui; output$res_tab })
    session$setInputs(ms_run = id); session$flushReact()
    res["microsim"] <<- ok("Microsimulation page", { output$ms_info; output$ms_tab; if (has_microsim(cn, id)) { output$ms_p0; output$ms_gic } })
  }
  sf <- file.path(country_dir(cn), "settings.json"); had <- file.exists(sf); if (had) old <- readLines(sf)
  st0 <- settings(cn)
  res["settings"] <<- ok("Settings: save (partial inputs keep the other values)", {
    session$setInputs(set_final = st0$final_year, set_save = 1); session$flushReact()
    st1 <- settings(cn); stopifnot(identical(st1$microsim$seed, st0$microsim$seed), identical(st1$rep_first, st0$rep_first)) })
  if (had) writeLines(old, sf) else unlink(sf)
})
# background job through app/job.R (microsimulation of the latest run)
r <- runs(cn); r <- r[vapply(r, function(d) d$run_id != "calib", TRUE)]
if (length(r)) {
  jf <- start_job(list(kind = "microsim", country = cn, run_id = r[[1]]$run_id)); t0 <- Sys.time()
  repeat { s <- job_status(jf); if (s$state %in% c("DONE", "FAILED") || difftime(Sys.time(), t0, units = "secs") > 900) break; Sys.sleep(2) }
  res["job"] <- ok(sprintf("Background job (microsim): %s in %.0f s", s$state, as.numeric(difftime(Sys.time(), t0, units = "secs"))), stopifnot(s$state == "DONE"))
}
cat(sprintf("\n%d of %d checks passed\n", sum(res), length(res)))
