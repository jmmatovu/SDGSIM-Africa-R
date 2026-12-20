# SDGSIM Studio (R / Shiny): Home, Help, Data (SAM and workbooks), Simulation years, Scenario manager, Shock
# designer, Run & monitor, Calibration report, Results (dashboard, tables, charts, comparison, downloads),
# Microsimulation, Distribution (DASP), Settings. Long jobs (calibration, runs, microsimulation) run in a separate R process (app/job.R).
suppressPackageStartupMessages({ library(shiny); library(DT); library(plotly) })
APPDIR <<- normalizePath(if (file.exists("app.R")) "." else "app", winslash = "/")
ROOT <<- normalizePath(Sys.getenv("SDGSIM_ROOT", file.path(APPDIR, "..")), winslash = "/")
local({ owd <- setwd(ROOT); on.exit(setwd(owd)); source(file.path(ROOT, "R", "sdgsim.R")) })
set_root(ROOT)
JOBDIR <<- file.path(tempdir(), "sdgsim-jobs"); dir.create(JOBDIR, showWarnings = FALSE)
for (f in c("helpers.R", "ui.R", "server_data.R", "server_scen.R", "server_run.R", "server_results.R", "dasp_page.R"))
  source(file.path(APPDIR, f), local = FALSE)

server <- function(input, output, session) {
  rv <- reactiveValues(country = countries()[1], scen = NULL, job = NULL, jobstat = NULL, runs_tick = 0, scen_tick = 0)
  observeEvent(input$country, { rv$country <- input$country; rv$scen_tick <- rv$scen_tick + 1; rv$runs_tick <- rv$runs_tick + 1 }, ignoreInit = FALSE)
  server_data(input, output, session, rv)
  server_scen(input, output, session, rv)
  server_run(input, output, session, rv)
  server_results(input, output, session, rv)
  server_dasp(input, output, session, rv)
}

shinyApp(ui = app_ui(), server = server)
