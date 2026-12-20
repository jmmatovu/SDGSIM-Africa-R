# Server: run & monitor, calibration report

server_run <- function(input, output, session, rv) {
  observe({
    rv$scen_tick; c <- rv$country; req(c)
    v <- scenarios(c); nm <- vapply(v, `[[`, "", "name")
    act <- nm[vapply(v, function(s) isTRUE(s$active %||% TRUE), TRUE)]
    updateCheckboxGroupInput(session, "run_scen", choices = nm, selected = act)
  })
  busy <- function() !is.null(rv$job) && (rv$jobstat$state %||% "STARTING") %in% c("STARTING", "RUNNING")
  observeEvent(input$btn_calib, {
    if (busy()) return(showNotification("A job is running", type = "warning"))
    rv$job <- start_job(list(kind = "calibrate", country = rv$country)); rv$jobstat <- NULL
  })
  observeEvent(input$btn_run, {
    if (busy()) return(showNotification("A job is running", type = "warning"))
    sc <- setdiff(input$run_scen %||% character(0), "base")
    rv$job <- start_job(list(kind = "run", country = rv$country, scenarios = as.list(sc),
                             final_year = if (is.na(input$run_final)) NULL else as.integer(input$run_final)))
    rv$jobstat <- NULL
  })
  observeEvent(input$btn_ms, {
    if (busy()) return(showNotification("A job is running", type = "warning"))
    req(input$ms_run)
    rv$job <- start_job(list(kind = "microsim", country = rv$country, run_id = input$ms_run)); rv$jobstat <- NULL
  })
  observe({
    if (is.null(rv$job)) return()
    s <- job_status(rv$job)
    old <- isolate(rv$jobstat$state)
    rv$jobstat <- s
    if (s$state %in% c("STARTING", "RUNNING")) invalidateLater(1000)
    else if (!identical(old, s$state)) {
      showNotification(s$message, type = if (s$state == "DONE") "message" else "error", duration = 10)
      rv$runs_tick <- isolate(rv$runs_tick) + 1
    }
  })
  output$job_bar <- renderUI({
    s <- rv$jobstat
    if (is.null(s)) return(p(class = "muted", "No job started in this session."))
    pc <- round(100 * as.numeric(s$frac %||% 0))
    tagList(p(tags$b(s$state), " - ", s$message),
            div(style = "background:#eee;border-radius:4px;height:16px;width:100%",
                div(style = sprintf("background:#f28c28;height:16px;border-radius:4px;width:%d%%", pc))))
  })
  output$job_log <- renderText({ s <- rv$jobstat; if (is.null(s)) "" else paste(unlist(s$log), collapse = "\n") })
  # ---------------- calibration report
  calibdir <- reactive({ rv$runs_tick; file.path(country_dir(rv$country), "results", "calib") })
  output$calib_info <- renderUI({
    f <- file.path(calibdir(), "run.json")
    if (!file.exists(f)) return(p("The model of ", rv$country, " has not been calibrated in this folder yet (Run page: Calibrate model)."))
    d <- jsonlite::fromJSON(f, simplifyVector = FALSE)
    p(tags$b(d$status), " - ", d$message, " - finished ", d$finished, "; solves: ", d$solves$optimal, " optimal of ", d$solves$total, ".")
  })
  output$calib_plot <- renderPlotly({
    f <- file.path(calibdir(), "macro.csv"); req(file.exists(f))
    m <- utils::read.csv(f, stringsAsFactors = FALSE)
    m <- m[m$indicator %in% c("gdp_growth", "gdp_growth_target") & m$year > min(m$year), ]
    plot_ly(m, x = ~year, y = ~value, color = ~indicator, type = "scatter", mode = "lines+markers") %>%
      layout(title = "Real GDP growth: model vs target (%)", yaxis = list(title = "%"))
  })
  output$calib_solve <- renderDT({ f <- file.path(calibdir(), "solve.csv"); req(file.exists(f)); dt(num_cols(utils::read.csv(f, stringsAsFactors = FALSE), 10), 10) })
}
