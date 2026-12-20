# Server: scenario manager and shock designer

server_scen <- function(input, output, session, rv) {
  scen <- reactive({ rv$scen_tick; c <- rv$country; req(c); scenarios(c) })
  savesc <- function(v) { save_scenarios(rv$country, v); rv$scen_tick <- rv$scen_tick + 1 }
  sel_name <- function() { i <- input$scen_tab_rows_selected; v <- scen(); if (length(i)) v[[i[1]]]$name else NULL }
  output$scen_tab <- renderDT({
    v <- scen()
    dt(data.frame(name = vapply(v, function(s) s$name, ""), active = vapply(v, function(s) isTRUE(s$active %||% TRUE), TRUE),
                  shocks = vapply(v, function(s) length(s$shocks %||% list()), 0L), description = vapply(v, function(s) s$description %||% "", ""),
                  stringsAsFactors = FALSE), 20, selection = "single")
  })
  observeEvent(input$scen_add, {
    v <- scen(); n <- trimws(input$scen_name)
    if (!nzchar(n) || n %in% vapply(v, `[[`, "", "name")) return(showNotification("Name empty or already used", type = "error"))
    savesc(c(v, list(list(name = n, description = input$scen_desc, active = TRUE, shocks = list()))))
  })
  observeEvent(input$scen_copy, {
    v <- scen(); s <- sel_name(); n <- trimws(input$scen_name); req(s)
    if (!nzchar(n) || n %in% vapply(v, `[[`, "", "name")) return(showNotification("Give a new name", type = "error"))
    x <- v[[which(vapply(v, `[[`, "", "name") == s)]]; x$name <- n; if (nzchar(input$scen_desc)) x$description <- input$scen_desc
    savesc(c(v, list(x)))
  })
  observeEvent(input$scen_rename, {
    v <- scen(); s <- sel_name(); n <- trimws(input$scen_name); req(s)
    if (s == "base") return(showNotification("'base' cannot be renamed", type = "error"))
    if (!nzchar(n) || n %in% vapply(v, `[[`, "", "name")) return(showNotification("Give a new name", type = "error"))
    i <- which(vapply(v, `[[`, "", "name") == s); v[[i]]$name <- n; savesc(v)
  })
  observeEvent(input$scen_toggle, { v <- scen(); s <- sel_name(); req(s); i <- which(vapply(v, `[[`, "", "name") == s)
    v[[i]]$active <- !isTRUE(v[[i]]$active %||% TRUE); savesc(v) })
  observeEvent(input$scen_delete, { v <- scen(); s <- sel_name(); req(s)
    if (s == "base") return(showNotification("'base' is required", type = "error"))
    savesc(v[vapply(v, `[[`, "", "name") != s]) })
  observeEvent(input$scen_examples, {
    ex <- jsonlite::fromJSON(file.path(ROOT, "builder", "examples.json"), simplifyVector = FALSE)
    v <- scen(); have <- vapply(v, `[[`, "", "name")
    add <- lapply(ex[!vapply(ex, `[[`, "", "name") %in% have], function(s) list(name = s$name, description = s$description, active = TRUE,
                                                                                  shocks = lapply(s$shocks, function(sh) { sh$excel_items <- NULL; sh })))
    savesc(c(v, add)); showNotification(sprintf("%d example scenarios added", length(add)))
  })
  # ---------------- designer
  cat_ <- shock_catalog(); ids <- vapply(cat_, `[[`, "", "id")
  observe({ v <- scen(); nm <- vapply(v, `[[`, "", "name"); updateSelectInput(session, "des_scen", choices = nm, selected = isolate(input$des_scen) %||% nm[1]) })
  updateSelectInput(session, "des_param", choices = setNames(ids, vapply(cat_, `[[`, "", "label")))
  cur <- reactive({ req(input$des_param); cat_[[match(input$des_param, ids)]] })
  observe({ s <- cur(); updateSelectInput(session, "des_mode", choices = s$modes)
    its <- tryCatch(domain_items(rv$country, s$domain), error = function(e) character(0))
    updateSelectizeInput(session, "des_items", choices = its, selected = character(0)) })
  output$des_desc <- renderUI(p(class = "muted", cur()$description, " Unit: ", cur()$unit, "."))
  years <- reactive({ c <- rv$country; req(c); ci <- country_info(c); y <- ci$years; y[y > ci$base_year] })
  mat <- reactiveVal(NULL)
  observe({
    its <- input$des_items; s <- cur(); y <- years(); v <- input$des_value %||% 0
    rows <- if (length(its)) its else "(all)"
    fr <- if (is.na(input$des_from %||% NA)) y[1] else input$des_from; to <- if (is.na(input$des_to %||% NA)) max(y) else input$des_to
    m <- as.data.frame(matrix(NA_real_, length(rows), length(y), dimnames = list(NULL, y)), check.names = FALSE)
    m[, y >= fr & y <= to] <- v
    mat(cbind(item = rows, m))
  })
  output$des_matrix <- renderDT(datatable(mat(), rownames = FALSE, editable = list(target = "cell", disable = list(columns = 0)),
                                          options = list(scrollX = TRUE, dom = "t", pageLength = 100)))
  observeEvent(input$des_matrix_cell_edit, { m <- mat(); e <- input$des_matrix_cell_edit
    m[e$row, e$col + 1] <- suppressWarnings(as.numeric(e$value)); mat(m) })
  shocks_of <- function() { v <- scen(); i <- which(vapply(v, `[[`, "", "name") == input$des_scen); if (length(i)) v[[i]]$shocks %||% list() else list() }
  setshocks <- function(sh) { v <- scen(); i <- which(vapply(v, `[[`, "", "name") == input$des_scen); v[[i]]$shocks <- sh; savesc(v) }
  observeEvent(input$des_add, {
    req(input$des_scen)
    if (input$des_scen == "base") return(showNotification("The base scenario has no shocks", type = "error"))
    s <- cur(); its <- as.list(input$des_items %||% character(0))
    base <- list(param = s$id, items = its, from = if (is.na(input$des_from)) NULL else as.integer(input$des_from),
                 to = if (is.na(input$des_to)) NULL else as.integer(input$des_to), mode = input$des_mode, value = input$des_value)
    new <- list()
    if (isTRUE(input$des_byyear)) {
      m <- mat(); y <- names(m)[-1]
      prof <- lapply(seq_len(nrow(m)), function(r) { v <- unlist(m[r, -1]); v <- v[!is.na(v)]; as.list(setNames(v, y[!is.na(unlist(m[r, -1]))])) })
      same <- length(unique(lapply(prof, unlist))) == 1
      if (same) { sh <- base; sh$profile <- prof[[1]]; new <- list(sh) }
      else new <- lapply(seq_len(nrow(m)), function(r) { sh <- base; sh$items <- list(m$item[r]); sh$profile <- prof[[r]]; sh })
    } else new <- list(base)
    setshocks(c(shocks_of(), new)); showNotification(sprintf("%d shock(s) added to %s", length(new), input$des_scen))
  })
  observeEvent(input$des_clear, setshocks(list()))
  observeEvent(input$des_del, { i <- input$des_shocks_rows_selected; req(length(i)); sh <- shocks_of(); setshocks(sh[-i[1]]) })
  output$des_shocks <- renderDT({
    sh <- shocks_of()
    if (!length(sh)) return(dt(data.frame(info = "no shocks")))
    dt(do.call(rbind, lapply(sh, function(x) data.frame(param = x$param, items = paste(unlist(x$items), collapse = ", "), mode = x$mode %||% "",
                                                        value = x$value %||% NA, from = x$from %||% NA, to = x$to %||% NA,
                                                        profile = if (is.null(x$profile)) "" else paste(names(x$profile), unlist(x$profile), sep = ":", collapse = " "),
                                                        stringsAsFactors = FALSE))), 20, selection = "single")
  })
}
