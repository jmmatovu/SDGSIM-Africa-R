# Server: results (dashboard, chart, table, downloads) and microsimulation

server_results <- function(input, output, session, rv) {
  runlist <- reactive({ rv$runs_tick; c <- rv$country; req(c); r <- runs(c); r[vapply(r, function(d) d$run_id != "calib", TRUE)] })
  observe({
    r <- runlist(); ids <- vapply(r, function(d) d$run_id, "")
    lab <- if (length(r)) paste0(ids, "  (", vapply(r, function(d) paste(unlist(d$scenarios), collapse = ", "), ""), ")") else character(0)
    updateSelectInput(session, "res_run", choices = setNames(ids, lab)); updateSelectInput(session, "ms_run", choices = setNames(ids, lab))
  })
  tab <- reactive({ req(input$res_run, input$res_table); tryCatch(results(rv$country, input$res_run, input$res_table), error = function(e) NULL) })
  observe({ d <- tab(); req(d); if ("indicator" %in% names(d)) updateSelectInput(session, "res_ind", choices = unique(d$indicator)) })
  itemcol <- function(d) intersect(c("item", "cycle", "household", "factor"), names(d))[1]
  output$res_item_ui <- renderUI({ d <- tab(); req(d); ic <- itemcol(d); if (is.na(ic)) return(NULL)
    its <- unique(d[[ic]][d$indicator == input$res_ind]); selectInput("res_item", ic, choices = its, selected = its[1]) })
  viewed <- function(d) {
    keys <- setdiff(names(d), c("scenario", "value", "status", "iterations", "residual", "seconds"))
    if (input$res_view == "levels" || !"value" %in% names(d)) return(d)
    b <- d[d$scenario == "base", c(keys, "value")]; names(b)[ncol(b)] <- "base"
    m <- merge(d, b, by = keys, all.x = TRUE)
    m$value <- if (input$res_view == "diff vs base") m$value - m$base else 100 * (m$value / m$base - 1)
    m$base <- NULL; m
  }
  output$res_plot <- renderPlotly({
    d <- tab(); req(d, "value" %in% names(d), input$res_ind)
    d <- d[d$indicator == input$res_ind, ]
    ic <- itemcol(d); if (!is.na(ic) && !is.null(input$res_item)) d <- d[d[[ic]] == input$res_item, ]
    d <- viewed(d); req(nrow(d))
    plot_ly(d, x = ~year, y = ~value, color = ~scenario, type = "scatter", mode = "lines+markers") %>%
      layout(title = paste(input$res_ind, if (!is.na(ic)) input$res_item else "", "-", input$res_view), yaxis = list(title = ""))
  })
  output$res_tab <- renderDT({ d <- tab(); req(d); dt(num_cols(viewed(d), 4), 25) })
  output$res_files <- renderUI({
    req(input$res_run); d <- file.path(country_dir(rv$country), "results", input$res_run)
    fs <- list.files(d, recursive = TRUE)
    tagList(p("Folder: ", tags$code(d)), tags$ul(lapply(fs, function(f) tags$li(downloadLink(paste0("dl_", gsub("[^A-Za-z0-9]", "_", f)), f)))))
  })
  observe({
    req(input$res_run); d <- file.path(country_dir(rv$country), "results", input$res_run)
    for (f in list.files(d, recursive = TRUE)) local({ ff <- f
      output[[paste0("dl_", gsub("[^A-Za-z0-9]", "_", ff))]] <- downloadHandler(filename = function() basename(ff), content = function(file) file.copy(file.path(d, ff), file)) })
  })
  # ---------------- dashboard
  macro <- reactive({ req(input$res_run); tryCatch(results(rv$country, input$res_run, "macro"), error = function(e) NULL) })
  output$dash_kpi <- renderUI({
    m <- macro(); req(m); fy <- max(m$year); y0 <- min(m$year)
    k <- function(sc) { g <- function(i, y) m$value[m$scenario == sc & m$indicator == i & m$year == y][1]
      div(class = "kpi", div(class = "muted", sc), tags$b(sprintf("%.2f%%", 100 * ((g("gdp_real", fy) / g("gdp_real", y0))^(1 / (fy - y0)) - 1))),
          div(class = "muted", sprintf("GDP growth p.a. %d-%d; unemployment %.1f%%", y0, fy, g("unemployment", fy)))) }
    tagList(lapply(unique(m$scenario), k))
  })
  output$dash_gdp <- renderPlotly({ m <- macro(); req(m); d <- m[m$indicator == "gdp_real", ]
    plot_ly(d, x = ~year, y = ~value, color = ~scenario, type = "scatter", mode = "lines") %>% layout(title = "Real GDP (base-year US$ mn)") })
  output$dash_pov <- renderPlotly({
    s <- tryCatch(results(rv$country, input$res_run, "sdg"), error = function(e) NULL); req(s)
    d <- s[s$indicator == "p0", ]; req(nrow(d))
    plot_ly(d, x = ~year, y = ~value, color = ~scenario, type = "scatter", mode = "lines") %>% layout(title = "Poverty headcount (%)") })
  # ---------------- microsimulation
  output$ms_info <- renderUI({ mi <- microsim_info(rv$country)
    tagList(p(tags$b(mi$tier), " - ", mi$survey, if (!is.null(mi$survey_year)) paste0(" (", mi$survey_year, ")"), "; households ", mi$households,
              ", persons ", mi$persons, "."), p(class = "muted", paste(unlist(mi$notes), collapse = " "))) })
  ms <- reactive({ rv$runs_tick; req(input$ms_run); if (!has_microsim(rv$country, input$ms_run)) return(NULL)
    list(summary = microsim_results(rv$country, input$ms_run, "summary"), gic = microsim_results(rv$country, input$ms_run, "gic")) })
  output$ms_p0 <- renderPlotly({ x <- ms(); req(x); d <- x$summary[x$summary$group == "National" & x$summary$metric == "p0", ]
    plot_ly(d, x = ~year, y = ~value, color = ~scenario, type = "scatter", mode = "lines+markers") %>% layout(title = "Poverty headcount, national (%)") })
  output$ms_gic <- renderPlotly({ x <- ms(); req(x)
    plot_ly(x$gic, x = ~percentile, y = ~growth, color = ~scenario, type = "scatter", mode = "lines") %>% layout(title = "Growth incidence curve (%)") })
  output$ms_tab <- renderDT({ x <- ms(); if (is.null(x)) return(dt(data.frame(info = "no microsimulation results for this run")))
    dt(num_cols(x$summary, 3), 15) })
}
