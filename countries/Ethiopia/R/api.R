# Public API (API.md). All file paths go through country_dir(c) (data.R).

.readjson <- function(f) jsonlite::fromJSON(f, simplifyVector = FALSE)
.writejson <- function(f, d) writeLines(jsonlite::toJSON(d, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA), f, useBytes = TRUE)

#' country folders (multi-country layout) or the single country (single-country mode)
countries <- function() {
  sc <- single_country_dir()
  if (!is.null(sc)) return(basename(sc))
  d <- file.path(root_dir(), "countries")
  if (!dir.exists(d)) return(character(0))
  x <- list.dirs(d, full.names = FALSE, recursive = FALSE)
  sort(x[!startsWith(x, ".") & dir.exists(file.path(d, x, "datasets"))])
}

.NAMES <- c(CotedIvoire = "Cote d'Ivoire", DRCongo = "DR Congo", CentralAfricanRep = "Central African Republic",
            SierraLeone = "Sierra Leone", SouthAfrica = "South Africa", BurkinaFaso = "Burkina Faso", EquatorialGuinea = "Equatorial Guinea")

#' name, iso, dataset, base_year, years, survey, gdp_usd_mn, population, n_accounts
country_info <- function(c) {
  D <- load_data(c)
  t2 <- getset(D, "t2")
  S <- D$pars$sam
  r <- precs(S)
  accs <- unique(c(r$k[, 1], r$k[, 2]))
  h <- getset(D, "h"); c_ <- getset(D, "c"); gov <- getset(D, "insgov"); row <- getset(D, "insrow")
  inv <- c(getset(D, "inv"), getset(D, "dstk"))
  sm <- function(a, b) { m <- r$k[, 1] %in% a & r$k[, 2] %in% b; sum(r$v[m]) }
  gdp <- sm(c_, h) + sm(c_, gov) + sm(c_, inv) + sm(c_, row) - sm(row, c_)
  by <- if (length(t2)) as.integer(t2[1]) else 0L
  pop <- if (!is.null(D$pars$pop0)) pg(D$pars$pop0, "total", as.character(by)) else NaN
  hs <- if (!is.null(D$pars$hhsurvey) && !pempty(D$pars$hhsurvey)) "household survey" else NULL
  list(name = if (c %in% names(.NAMES)) .NAMES[[c]] else c, iso = D$iso, dataset = paste0(c, by), base_year = by,
       years = as.integer(t2), survey = hs, gdp_usd_mn = round(gdp, 1), population = pop, n_accounts = length(accs))
}

.default_settings <- function(c) {
  D <- load_data(c)
  t2 <- as.integer(getset(D, "t2"))
  rf <- if (!length(getset(D, "tminrep"))) t2[1] else as.integer(getset(D, "tminrep")[1])
  rl <- if (!length(getset(D, "tmaxrep"))) t2[length(t2)] else as.integer(getset(D, "tmaxrep")[1])
  list(final_year = t2[length(t2)], rep_first = rf, rep_last = rl, pov_years = as.list(unique(c(t2[1], rl, t2[length(t2)]))),
       microsim_after_run = TRUE,
       microsim = list(iterations = 5L, seed = 20240101L, occupational_choice = TRUE, wage_recalibration = TRUE,
                       price_effects = TRUE, macro_consistency = TRUE, years = "default"))
}

#' keyword options of microsim() from the settings of a country
microsim_options <- function(st) {
  m <- st$microsim %||% list()
  yrs <- m$years %||% "default"
  list(iterations = as.integer(m$iterations %||% 5), seed = as.integer(m$seed %||% 20240101),
       occupational_choice = isTRUE(m$occupational_choice %||% TRUE), wage_recalibration = isTRUE(m$wage_recalibration %||% TRUE),
       price_effects = isTRUE(m$price_effects %||% TRUE), macro_consistency = isTRUE(m$macro_consistency %||% TRUE),
       years = if (identical(yrs, "default") || is.null(yrs)) NULL else if (identical(yrs, "all")) "all" else as.integer(unlist(yrs)),
       dasp = isTRUE(m$dasp %||% TRUE), dasp_options = m$dasp_options)
}

#' settings of a country (settings.json merged over the defaults)
settings <- function(c) {
  d <- .default_settings(c)
  f <- file.path(country_dir(c), "settings.json")
  # empty values in the file (e.g. a cleared input) fall back to the defaults
  drop_empty <- function(x) { if (is.list(x)) { x <- lapply(x, drop_empty); x[vapply(x, length, 0L) > 0] } else x }
  if (file.exists(f)) d <- utils::modifyList(d, drop_empty(.readjson(f)))
  d
}
save_settings <- function(c, d) { .writejson(file.path(country_dir(c), "settings.json"), d); invisible(NULL) }

.BASE_SCEN <- list(name = "base", description = "business as usual", active = TRUE, shocks = list())

#' scenarios of a country (scenarios.json; created with a single 'base' scenario if missing)
scenarios <- function(c) {
  f <- file.path(country_dir(c), "scenarios.json")
  if (!file.exists(f)) { v <- list(.BASE_SCEN); save_scenarios(c, v); return(v) }
  v <- .readjson(f)
  if (!any(vapply(v, function(s) identical(s$name, "base"), TRUE))) v <- c(list(.BASE_SCEN), v)
  v
}
save_scenarios <- function(c, v) {
  if (!any(vapply(v, function(s) identical(s$name, "base"), TRUE))) stop("scenario 'base' is required")
  v <- lapply(v, function(s) { s$shocks <- lapply(s$shocks %||% list(), function(sh) { sh$items <- as.list(unlist(sh$items)); sh }); s })
  .writejson(file.path(country_dir(c), "scenarios.json"), v)
  invisible(NULL)
}

# ------------------------------------------------------------------ calibration cache (per R session)
.CACHE <- new.env()
.datastamp <- function(c) max(file.mtime(list.files(datadir(c), full.names = TRUE)))

#' calibrate (or take from the session cache) country c: list(C, Rref, infos, P, L0, rules, PC, stamp)
get_base <- function(c, progress = function(m, f) NULL, force = FALSE) {
  st <- .datastamp(c)
  b <- .CACHE[[c]]
  if (!force && !is.null(b) && identical(b$stamp, st)) return(b)
  progress(paste("Reading data of", c), 0)
  D <- load_data(c)
  C <- prepare(D)
  calibrate_params(C)
  if (isTRUE(C$sdgmodel)) calibrate_sdg(C)
  res <- calibrate_model(C, progress = function(m, f) progress(m, 0.02 + 0.9 * f))
  bb <- base_from_ref0(res$ref)
  P <- bb$P
  P$mpcapgov <- pcopy(C$mpcapgov0); P$mtfp <- pcopy(C$mtfp0)
  PC <- poverty_calib(C, res$ref$L)
  b <- list(C = C, Rref = res$ref, infos = res$info, P = P, L0 = bb$L0, rules = res$ref$rules, PC = PC, stamp = st)
  assign(c, b, envir = .CACHE)
  b
}

.years_to <- function(C, fy) C$t[as.integer(C$t) <= fy]
.write_tables <- function(dir, tabs) for (n in names(tabs)) .wcsv(tabs[[n]], file.path(dir, paste0(n, ".csv")))
.now <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3")

#' base run / calibration; writes countries/<c>/results/calib/
calibrate <- function(c, progress = function(msg, frac) NULL) {
  dir <- file.path(country_dir(c), "results", "calib"); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  d <- list(run_id = "calib", country = c, scenarios = list("base"), started = .now())
  tryCatch({
    b <- get_base(c, progress = progress, force = TRUE)
    C <- b$C; yrs <- C$t
    inf <- b$infos
    iref <- inf[inf$stage == "ref0", ]; ical <- inf[inf$stage != "ref0", ]
    tabs <- report_tables("base", b$Rref, yrs, iref, b$PC, gdptarget = TRUE)
    tabs$solve <- rbind(data.frame(scenario = "calibration", year = as.integer(ical$year), status = ical$status, iterations = as.integer(ical$iterations),
                                   residual = ical$residual, seconds = ical$seconds, stringsAsFactors = FALSE), tabs$solve)
    .write_tables(dir, tabs)
    nopt <- sum(inf$status == "Optimal")
    d <- c(d, list(years = as.list(as.integer(c(yrs[1], yrs[length(yrs)]))), finished = .now(), status = "OK",
                   message = sprintf("calibration: base-year residual %.1e; SAM balancing sumabsdef %.1e", inf$residual0[1], C$sumabsdef %||% 0),
                   solves = list(total = nrow(inf), optimal = nopt)))
    progress("Calibration finished", 1)
  }, error = function(e) {
    d <<- c(d, list(finished = .now(), status = "FAILED", message = conditionMessage(e), solves = list(total = 0, optimal = 0)))
    .writejson(file.path(dir, "run.json"), d)
    stop(e)
  })
  .writejson(file.path(dir, "run.json"), d)
  d
}

#' solve the base and the chosen scenarios year by year; writes countries/<c>/results/<run_id>/. Returns run_id.
run <- function(c, scenario_names = character(0), final_year = NULL, progress = function(msg, frac) NULL) {
  st <- settings(c)
  allsc <- scenarios(c)
  nms <- unique(c("base", scenario_names))
  sel <- lapply(nms, function(n) { i <- which(vapply(allsc, function(s) identical(s$name, n), TRUE)); if (!length(i)) stop("unknown scenario ", n); allsc[[i[1]]] })
  repeat {
    rid <- format(Sys.time(), "%Y%m%d-%H%M%S"); dir <- file.path(country_dir(c), "results", rid)
    if (!dir.exists(dir)) break
    Sys.sleep(1)
  }
  dir.create(dir, recursive = TRUE)
  d <- list(run_id = rid, country = c, scenarios = as.list(nms), started = .now(), finished = "", status = "RUNNING", message = "",
            solves = list(total = 0, optimal = 0))
  .writejson(file.path(dir, "run.json"), d)
  ntot <- 0; nopt <- 0
  tryCatch({
    b <- get_base(c, progress = function(m, f) progress(m, 0.3 * f))
    C <- b$C
    fy <- if (is.null(final_year)) as.integer(st$final_year) else as.integer(final_year)
    fy <- min(fy, as.integer(C$t[length(C$t)]))
    yrs <- .years_to(C, fy)
    d$years <- as.list(c(as.integer(yrs[1]), fy))
    base <- list(P = b$P, L0 = b$L0, rules = b$rules)
    tabs <- list()
    for (si in seq_along(sel)) {
      s <- sel[[si]]; nm <- as.character(s$name)
      SP <- shocks_to_simpars(C, base, s$shocks %||% list(), fy)
      a <- apply_simpars(C, base, SP)
      R <- new_run(C, a$P, b$L0, a$rules, sim = a$sim)
      frac0 <- 0.3 + 0.7 * (si - 1) / length(sel)
      infos <- solve_run(R, yrs, label = paste0("Scenario ", nm, ":"), stop_on_fail = FALSE,
                         progress = function(m, f) progress(m, frac0 + 0.7 * f / length(sel)))
      ntot <- ntot + nrow(infos); nopt <- nopt + sum(infos$status == "Optimal")
      k <- which(infos$status != "Optimal")
      ry <- if (!length(k)) yrs else yrs[seq_len(k[1] - 1)]
      tb <- report_tables(nm, R, ry, infos, b$PC)
      for (n in names(tb)) tabs[[n]] <- if (is.null(tabs[[n]])) tb[[n]] else rbind(tabs[[n]], tb[[n]])
    }
    .write_tables(dir, tabs)
    d$status <- if (nopt == ntot) "OK" else "FAILED"
    d$message <- if (nopt == ntot) "all solves optimal" else sprintf("%d solve(s) failed; results reported up to the year before the first failure", ntot - nopt)
    if (isTRUE(st$microsim_after_run %||% TRUE)) {
      d$microsim <- tryCatch({ do.call(microsim, c(list(c, rid), microsim_options(st), list(progress = function(m, f) progress(paste("Microsimulation:", m), 0.99)))); "OK" },
                             error = function(e) paste("FAILED:", conditionMessage(e)))
    }
  }, error = function(e) {
    d$status <<- "FAILED"; d$message <<- conditionMessage(e); d$finished <<- .now(); d$solves <<- list(total = ntot, optimal = nopt)
    .writejson(file.path(dir, "run.json"), d)
    stop(e)
  })
  d$finished <- .now(); d$solves <- list(total = ntot, optimal = nopt)
  .writejson(file.path(dir, "run.json"), d)
  progress(sprintf("Run %s finished", rid), 1)
  rid
}

#' run.json of every run of country c, newest first
runs <- function(c) {
  rd <- file.path(country_dir(c), "results")
  if (!dir.exists(rd)) return(list())
  out <- list()
  for (r in list.dirs(rd, full.names = FALSE, recursive = FALSE)) {
    f <- file.path(rd, r, "run.json")
    if (file.exists(f)) { x <- tryCatch(.readjson(f), error = function(e) NULL); if (!is.null(x)) out[[length(out) + 1]] <- x }
  }
  if (!length(out)) return(out)
  out[order(vapply(out, function(d) as.character(d$started %||% ""), ""), decreasing = TRUE)]
}

#' result table of a run (macro, meso, gov, sdg, education, poverty, labour, solve, microlink)
results <- function(c, run_id, table) {
  f <- file.path(country_dir(c), "results", run_id, paste0(table, ".csv"))
  if (!file.exists(f)) stop("no table ", table, " in run ", run_id, " of ", c)
  hdr <- strsplit(gsub('"', "", readLines(f, n = 1)), ",")[[1]]
  cc <- c(scenario = "character", item = "character", indicator = "character", var = "character", household = "character",
          factor = "character", cycle = "character", group = "character")
  utils::read.csv(f, stringsAsFactors = FALSE, na.strings = c("NaN", "NA"), colClasses = cc[names(cc) %in% hdr])
}
