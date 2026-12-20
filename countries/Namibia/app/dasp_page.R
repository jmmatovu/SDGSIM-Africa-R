# Distributive analysis (DASP): tab and server. The analyses are computed by R/dasp_report.R after the microsimulation; this page
# shows every analysis of dasp_index.csv (tables, curves, surfaces) and runs it again with other options.

DASP_ALL <- "(compare all)"
DASP_PAL <- c("#1F4E78", "#C05000", "#009696", "#7F7F7F", "#548235", "#7030A0", "#BF9000", "#C00000", "#2E75B6", "#00B0F0")
DASP_OPTS <- list(line_factor = c("Poverty line x", 1), relative_line = c("Relative line (x median)", 0.6), partition = c("Quantile groups", 5),
                  transfer_pct = c("Transfer (% of line)", 1), cutoff_k = c("Poverty cut-off k", 0.4))

dasp_ui <- function() tabPanel("Distribution (DASP)", value = "dasp",
  div(class = "card", h3("Distributive analysis (DASP)"),
      fluidRow(column(5, selectInput("da_run", "Run", choices = NULL, width = "100%")), column(3, br(), uiOutput("da_report"))),
      uiOutput("da_info"),
      tags$details(tags$summary("Options of the analysis"),
        fluidRow(column(2, selectInput("da_year", "Analysis year", choices = NULL)),
                 lapply(names(DASP_OPTS), function(k) column(2, numericInput(paste0("da_o_", k), DASP_OPTS[[k]][1], as.numeric(DASP_OPTS[[k]][2]), min = 0)))),
        actionButton("btn_dasp", "Run the analysis", class = "act"), span(class = "muted", "  progress on the page Run & monitor"))),
  div(class = "card",
      fluidRow(column(4, selectInput("da_module", "Module", choices = NULL, width = "100%")), column(8, selectInput("da_id", "Analysis", choices = NULL, width = "100%"))),
      fluidRow(column(4, selectInput("da_variant", "Measure", choices = NULL, width = "100%")), column(5, selectInput("da_dist", "Scenario / year", choices = NULL, width = "100%")),
               column(3, selectInput("da_col", "Chart shows", choices = NULL, width = "100%"))),
      plotlyOutput("da_plot", height = "440px"), uiOutput("da_notes")),
  div(class = "card", DTOutput("da_tab")))

# results of a run, cached until the files change
.dasp_cache <- new.env()
dasp_data <- function(c, rid) {
  if (!isTRUE(nzchar(rid)) || !has_dasp(c, rid)) return(NULL)
  f <- file.path(country_dir(c), "results", rid, "microsim", "dasp_info.json"); k <- paste(f, as.numeric(file.mtime(f)))
  if (!identical(.dasp_cache$key, k)) {
    .dasp_cache$d <- lapply(setNames(nm = c("index", "tables", "curves", "notes", "info")), function(t) dasp_results(c, rid, t)); .dasp_cache$key <- k
  }
  .dasp_cache$d
}
dasp_rows <- function(D, i, v = NULL) {
  q <- if (D$index$kind[D$index$id == i] == "curve") D$curves else D$tables
  q <- q[q$id == i, ]; if (is.null(v)) q else q[q$variant == v, ]
}
dasp_dists <- function(D, i, v) {
  d <- unique(dasp_rows(D, i, v)$dist); if (D$index$kind[D$index$id == i] == "table" && length(d) > 1) c(DASP_ALL, d) else d
}
# wide table in the order of appearance
dasp_wide <- function(r, c, v, first) {
  rr <- unique(r); cc <- unique(c); m <- matrix(NA_real_, length(rr), length(cc), dimnames = list(NULL, cc))
  m[cbind(match(r, rr), match(c, cc))] <- v
  cbind(setNames(data.frame(rr, stringsAsFactors = FALSE), first), as.data.frame(m, check.names = FALSE))
}

#' table and chart of one analysis: list(table, plot)
dasp_view <- function(D, i, v, dist, col) {
  x <- D$index[D$index$id == i, ]; q <- dasp_rows(D, i, v); if (dist != DASP_ALL) q <- q[q$dist == dist, ]
  ti <- paste0(x$title, " - ", v, if (dist %in% c(DASP_ALL, "All scenarios", v)) "" else paste0(", ", dist))
  lay <- function(p, xl, yl, ...) layout(p, title = list(text = ti, font = list(size = 14, color = "#1F4E78")), xaxis = list(title = xl, ...),
                                         yaxis = list(title = yl, gridcolor = "#e5e5e5"), legend = list(orientation = "h", y = -0.2), margin = list(t = 45), barmode = "group")
  p <- plot_ly()
  if (x$kind == "curve") {
    ss <- unique(q$series)
    for (j in seq_along(ss)) {
      g <- q[q$series == ss[j], ]; cl <- DASP_PAL[(j - 1) %% 10 + 1]
      if (length(ss) <= 2 && any(is.finite(g$lb)))
        p <- add_ribbons(p, x = g$x, ymin = g$lb, ymax = g$ub, name = "95% confidence interval", line = list(width = 0), fillcolor = toRGB(cl, 0.18), hoverinfo = "skip")
      p <- add_trace(p, x = g$x, y = g$y, type = "scatter", mode = "lines", name = ss[j], line = list(color = cl, width = 2.2))
    }
    if (x$ref45 == "1") p <- add_trace(p, x = c(0, 1), y = c(0, 1), type = "scatter", mode = "lines", name = "45 degrees", line = list(color = "#999999", dash = "dot", width = 1))
    t <- dasp_wide(q$x, q$series, q$y, x$xlab)
    if (length(ss) == 1 && any(is.finite(q$lb))) { t$LB <- q$lb; t$UB <- q$ub }
    return(list(table = t, plot = lay(p, x$xlab, x$ylab)))
  }
  if (x$kind == "surface") {
    t <- dasp_wide(q$row, q$col, q$value, sprintf("%s (rows), %s (columns)", x$ylab, tolower(x$xlab)))
    m <- as.matrix(t[, -1]); mx <- max(abs(m), 1e-12, na.rm = TRUE)
    p <- plot_ly(x = as.numeric(colnames(m)), y = as.numeric(t[[1]]), z = unname(m), type = "heatmap", zmin = -mx, zmax = mx,
                 colorscale = list(list(0, "#1F4E78"), list(0.5, "#f7f7f7"), list(1, "#C05000")))
    return(list(table = t, plot = lay(p, x$xlab, x$ylab)))
  }
  rr <- unique(q$row); ds <- unique(q$dist)
  for (j in seq_along(ds)) {
    g <- q[q$dist == ds[j], ]; pk <- function(k) { h <- g[g$col == k, ]; h$value[match(rr, h$row)] }
    y <- pk(col); e <- NULL
    if (col == "Estimate" && all(c("LB", "UB") %in% g$col)) e <- list(type = "data", symmetric = FALSE, array = pk("UB") - y, arrayminus = y - pk("LB"), color = "#555555", thickness = 1.2)
    p <- add_trace(p, x = factor(rr, levels = rr), y = y, type = "bar", name = ds[j], marker = list(color = DASP_PAL[(j - 1) %% 10 + 1]), error_y = e)
  }
  t <- if (dist == DASP_ALL) { g <- q[q$col == col, ]; dasp_wide(g$row, g$dist, g$value, col) } else dasp_wide(q$row, q$col, q$value, " ")
  list(table = t, plot = layout(lay(p, "", col), showlegend = length(ds) > 1))
}

server_dasp <- function(input, output, session, rv) {
  observe({
    rv$runs_tick; c <- rv$country; req(c); r <- runs(c); r <- r[vapply(r, function(d) d$run_id != "calib", TRUE)]
    ids <- vapply(r, function(d) d$run_id, ""); ok <- vapply(ids, function(i) has_dasp(c, i), TRUE)
    lab <- if (length(r)) paste0(ids, "  (", vapply(r, function(d) paste(unlist(d$scenarios), collapse = ", "), ""), ")", ifelse(ok, "", "  - not analysed")) else character(0)
    cur <- isolate(input$da_run)
    updateSelectInput(session, "da_run", choices = setNames(ids, lab), selected = if (isTRUE(cur %in% ids)) cur else c(ids[ok], ids)[1])
  })
  D <- reactive({ rv$runs_tick; req(input$da_run); dasp_data(rv$country, input$da_run) })
  folder <- reactive(file.path(country_dir(rv$country), "results", input$da_run, "microsim"))
  keep <- function(id, ch, pref = NULL) { cur <- isolate(input[[id]]); un <- unname(ch)
    updateSelectInput(session, id, choices = ch, selected = if (isTRUE(cur %in% un)) cur else if (isTRUE(pref %in% un)) pref else un[1]) }
  output$da_info <- renderUI({
    d <- D()
    if (is.null(d)) return(p(class = "muted", if (isTRUE(can_dasp(rv$country, input$da_run))) "This run has no distributive analysis yet: open the options and press Run the analysis."
                             else "Run the microsimulation of this run first (page Microsimulation); the analysis follows automatically."))
    i <- d$info
    tagList(p(sprintf("%s; %s households (%s). Reference year %s, analysis year %s; scenarios: %s. Poverty line %s (%s).", i$survey, fmtn(i$households, 0), i$tier,
                      i$reference_year, i$year, paste(unlist(i$scenarios), collapse = ", "), fmtn(i$poverty_line), i$welfare_unit)),
            p(class = "muted", "Standard errors: sampling of the households with their weights, without survey clusters and without the uncertainty of the model.",
              if (i$tier == "synthetic") "Synthetic households: results are illustrative."),
            if (length(i$failed)) p(style = "color:#C00000", paste("Failed:", paste(unlist(i$failed), collapse = "; "))))
  })
  output$da_report <- renderUI({ if (!is.null(D()$info$report)) downloadLink("da_xlsx", "Excel report") })
  output$da_xlsx <- downloadHandler(filename = function() basename(D()$info$report), content = function(f) file.copy(file.path(folder(), basename(D()$info$report)), f))
  observe({
    req(input$da_run); rv$runs_tick; f <- file.path(folder(), "dasp_meta.json"); if (!file.exists(f)) return()
    ys <- unlist(jsonlite::fromJSON(f)$years); i <- D()$info
    updateSelectInput(session, "da_year", choices = ys, selected = i$year %||% max(ys))
    for (k in names(DASP_OPTS)) if (!is.null(i$options[[k]])) updateNumericInput(session, paste0("da_o_", k), value = i$options[[k]])
  })
  observe({ d <- D(); if (is.null(d)) updateSelectInput(session, "da_module", choices = character(0)) else keep("da_module", unique(d$index$module)) })
  observe({ d <- D(); req(d, input$da_module); x <- d$index[d$index$module == input$da_module, ]; req(nrow(x)); keep("da_id", setNames(x$id, x$title)) })
  observe({ d <- D(); req(d, input$da_id %in% d$index$id); keep("da_variant", unique(dasp_rows(d, input$da_id)$variant)) })
  valid <- reactive({ d <- D(); req(d, input$da_id %in% d$index$id, input$da_variant %in% dasp_rows(d, input$da_id)$variant); d })
  observe({
    d <- valid(); keep("da_dist", dasp_dists(d, input$da_id, input$da_variant)); x <- d$index[d$index$id == input$da_id, ]
    keep("da_col", if (x$kind == "table") unique(dasp_rows(d, input$da_id, input$da_variant)$col) else "-", x$chart)
  })
  view <- reactive({
    d <- valid(); req(input$da_dist %in% dasp_dists(d, input$da_id, input$da_variant)); x <- d$index[d$index$id == input$da_id, ]
    col <- input$da_col; if (x$kind == "table") req(col %in% dasp_rows(d, input$da_id, input$da_variant)$col)
    dasp_view(d, input$da_id, input$da_variant, input$da_dist, col)
  })
  output$da_plot <- renderPlotly(view()$plot)
  output$da_notes <- renderUI({
    d <- valid(); x <- d$index[d$index$id == input$da_id, ]; n <- d$notes
    n <- n[n$id == x$id & n$variant %in% c("", input$da_variant) & (n$dist %in% c("", input$da_dist) | input$da_dist == DASP_ALL), ]
    tagList(p(class = "muted", paste("DASP:", x$command)), lapply(unique(c(x$note[nzchar(x$note)], n$text)), p))
  })
  output$da_tab <- renderDT({ t <- view()$table; for (n in names(t)) if (is.numeric(t[[n]])) t[[n]] <- signif(t[[n]], 6); dt(t, 25) })
  observeEvent(input$btn_dasp, {
    if (!is.null(rv$job) && (rv$jobstat$state %||% "STARTING") %in% c("STARTING", "RUNNING")) return(showNotification("A job is running", type = "warning"))
    req(input$da_run); if (!can_dasp(rv$country, input$da_run)) return(showNotification("Run the microsimulation of this run first", type = "warning"))
    o <- list(year = as.integer(input$da_year)); for (k in names(DASP_OPTS)) if (isTRUE(is.finite(input[[paste0("da_o_", k)]]))) o[[k]] <- input[[paste0("da_o_", k)]]
    if (!is.null(o$partition)) o$partition <- as.integer(max(2, min(20, o$partition)))
    rv$job <- start_job(list(kind = "dasp", country = rv$country, run_id = input$da_run, options = o)); rv$jobstat <- NULL
    showNotification("Distributive analysis started", type = "message")
  })
}
