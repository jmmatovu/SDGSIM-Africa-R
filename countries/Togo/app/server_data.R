# Server: home, data, years, settings

server_data <- function(input, output, session, rv) {
  output$home_info <- renderUI({
    c <- rv$country; req(c)
    ci <- tryCatch(country_info(c), error = function(e) NULL)
    if (is.null(ci)) return(p("No data for ", c))
    mi <- tryCatch(microsim_info(c), error = function(e) list(tier = "-"))
    k <- function(l, v) div(class = "kpi", div(class = "muted", l), tags$b(v))
    tagList(k("Country", ci$name), k("Dataset", ci$dataset), k("Base year", ci$base_year),
            k("Years", paste(range(ci$years), collapse = "-")), k("GDP (US$ mn)", fmtn(ci$gdp_usd_mn, 0)),
            k("Population ('000)", fmtn(ci$population, 0)), k("SAM accounts", ci$n_accounts), k("Microsimulation", mi$tier))
  })
  output$home_runs <- renderDT({
    rv$runs_tick; c <- rv$country; req(c)
    r <- runs(c)
    if (!length(r)) return(dt(data.frame(info = "no runs yet")))
    dt(do.call(rbind, lapply(r, function(d) data.frame(run_id = d$run_id, scenarios = paste(unlist(d$scenarios), collapse = ", "),
                                                       status = d$status %||% "", started = d$started %||% "", finished = d$finished %||% "",
                                                       message = d$message %||% "", stringsAsFactors = FALSE))), 10)
  })
  output$sam_tab <- renderDT({ c <- rv$country; req(c); dt(num_cols(sam_matrix(c), 2), 15) })
  observe({ c <- rv$country; req(c); fs <- workbook_files(c); updateSelectInput(session, "wb_file", choices = setNames(fs, basename(fs))) })
  observe({ req(input$wb_file); updateSelectInput(session, "wb_sheet", choices = readxl::excel_sheets(input$wb_file)) })
  output$wb_tab <- renderDT({ req(input$wb_file, input$wb_sheet); dt(sheet_df(input$wb_file, input$wb_sheet), 25) })
  output$build_log <- renderText({
    c <- rv$country; req(c)
    f <- list.files(datadir(c), pattern = "build-log", full.names = TRUE)
    if (length(f)) paste(readLines(f[1], warn = FALSE), collapse = "\n") else "no build log"
  })
  output$years_info <- renderUI({
    c <- rv$country; req(c)
    ci <- country_info(c); st <- settings(c)
    tagList(p("Base year: ", tags$b(ci$base_year), "; solution years: ", tags$b(paste(range(ci$years), collapse = " - ")),
              " (", length(ci$years), " years, solved one by one)."),
            p("Final year of the runs (settings): ", tags$b(st$final_year), "; report years ", st$rep_first, " - ", st$rep_last, "."),
            p(class = "muted", "Change the final year on the Settings page or for one run on the Run page."))
  })
  observe({
    c <- rv$country; req(c); st <- settings(c)
    updateNumericInput(session, "set_final", value = st$final_year); updateNumericInput(session, "set_repf", value = st$rep_first)
    updateNumericInput(session, "set_repl", value = st$rep_last); updateCheckboxInput(session, "set_msafter", value = isTRUE(st$microsim_after_run))
    m <- st$microsim
    updateNumericInput(session, "set_msit", value = m$iterations); updateNumericInput(session, "set_msseed", value = m$seed)
    updateCheckboxInput(session, "set_occ", value = isTRUE(m$occupational_choice)); updateCheckboxInput(session, "set_wrc", value = isTRUE(m$wage_recalibration))
    updateCheckboxInput(session, "set_pe", value = isTRUE(m$price_effects)); updateCheckboxInput(session, "set_mc", value = isTRUE(m$macro_consistency))
    updateNumericInput(session, "run_final", value = st$final_year)
  })
  observeEvent(input$set_save, {
    c <- rv$country; st <- settings(c)
    num <- function(x) { x <- suppressWarnings(as.integer(x)); if (length(x) == 1 && !is.na(x)) x else NULL }
    lg <- function(x) if (is.null(x)) NULL else isTRUE(x)
    put <- function(l, n, v) { if (!is.null(v)) l[[n]] <- v; l }
    st <- put(st, "final_year", num(input$set_final)); st <- put(st, "rep_first", num(input$set_repf)); st <- put(st, "rep_last", num(input$set_repl))
    st <- put(st, "microsim_after_run", lg(input$set_msafter))
    m <- st$microsim
    m <- put(m, "iterations", num(input$set_msit)); m <- put(m, "seed", num(input$set_msseed))
    m <- put(m, "occupational_choice", lg(input$set_occ)); m <- put(m, "wage_recalibration", lg(input$set_wrc))
    m <- put(m, "price_effects", lg(input$set_pe)); m <- put(m, "macro_consistency", lg(input$set_mc))
    st$microsim <- m
    save_settings(c, st)
    showNotification("Settings saved", type = "message")
  })
}
