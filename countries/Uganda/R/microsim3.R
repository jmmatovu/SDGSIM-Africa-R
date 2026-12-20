# Microsimulation, part 3: driver, results, Excel report

.wcsv <- function(df, f) utils::write.csv(df, f, row.names = FALSE, na = "NaN")

#' Run the microsimulation on the results of run `run_id` (needs microlink.csv); writes results/<run_id>/microsim/
# files for the distributive analysis (dasp_report.R): households by scenario and year;
# hh[["s y"]] = list(factor by household type, welfare, income components)
dasp_export <- function(folder, country, tag, mb, M, sims, yrs, by, hh) {
  H <- M$H; ys <- yrs[yrs == by | yrs %% 5 == 0 | yrs == yrs[length(yrs)]]
  g9 <- function(x) { x <- as.numeric(x); ifelse(is.finite(x), sprintf("%.9g", x), "") }
  D <- list(hhid = as.character(H$hhid), area = as.character(H$area), region = as.character(H$region), cgehh = as.character(H$cgehh),
            hsize = g9(H$hsize), wgt = g9(H$wgt), pline = g9(H$pline))
  ed <- rep(NA_real_, nrow(H))
  if (!is.null(M$P)) {
    ok <- M$P$age >= 15 & is.finite(as.numeric(M$P$educ_years))
    m <- tapply(as.numeric(M$P$educ_years)[ok], M$ph[ok], max)
    ed[as.integer(names(m))] <- as.numeric(m)
  }
  D$educ <- ifelse(is.na(ed), "", sprintf("%g", ed))
  for (g in MS_GROUPS) D[[paste0("w_", g)]] <- g9(H[[paste0("w_", g)]])
  W <- list()
  for (s in sims) for (y in ys) {
    r <- hh[[paste(s, y)]]
    if (is.null(r)) next
    f <- unlist(r[[1]]); f <- f[order(names(f), method = "radix")]
    W[[length(W) + 1]] <- data.frame(scenario = s, year = y, cgehh = names(f), factor = sprintf("%.12g", f), stringsAsFactors = FALSE)
    D[[paste("y", s, y, sep = "|")]] <- g9(r[[2]])
    if (!is.null(M$P)) for (k in c("wage", "farm", "se", "oth")) D[[paste(k, s, y, sep = "|")]] <- g9(r[[3]][[if (k == "oth") "other" else k]])
  }
  csv <- function(d, f) {
    q <- function(x) { x <- enc2utf8(as.character(x)); i <- grepl("[\",\n]", x); x[i] <- paste0("\"", gsub("\"", "\"\"", x[i]), "\""); x }
    con <- file(file.path(folder, f), "wb"); on.exit(close(con))
    writeLines(c(paste(q(names(d)), collapse = ","), do.call(paste, c(lapply(unname(d), q), list(sep = ",")))), con, useBytes = TRUE)
  }
  csv(D, "dasp_data.csv"); csv(do.call(rbind, W), "dasp_weights.csv")
  .writejson(file.path(folder, "dasp_meta.json"), list(country = country, tag = tag, tier = mb$tier, survey = mb$meta$survey %||% "",
             welfare_unit = mb$meta$welfare_unit %||% "", base_year = by, final_year = yrs[length(yrs)], years = as.list(ys), scenarios = as.list(sims)))
  invisible(NULL)
}

microsim <- function(c, run_id, iterations = 5, seed = 20240101, occupational_choice = TRUE, wage_recalibration = TRUE,
                     price_effects = TRUE, macro_consistency = TRUE, years = NULL, progress = function(msg, frac) NULL,
                     dasp = TRUE, dasp_options = NULL) {
  t0 <- proc.time()[["elapsed"]]
  rdir <- file.path(country_dir(c), "results", run_id)
  lf <- file.path(rdir, "microlink.csv")
  if (!file.exists(lf)) stop("run ", run_id, " has no microlink.csv - run the scenarios again")
  out <- file.path(rdir, "microsim"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
  logv <- character(0)
  say <- function(m, f) { logv <<- c(logv, m); progress(m, f) }
  say(sprintf("Microsimulation of %s, run %s - reading the micro database", c, run_id), 0.02)
  b <- get_base(c); C <- b$C
  mb <- load_microbase(c)
  if (is.null(mb)) stop("no micro database and no poverty data for ", c)
  say(sprintf("micro database: %s - %s (%d households%s)", mb$tier, mb$meta$survey %||% "", nrow(mb$H),
              if (is.null(mb$P)) ")" else sprintf(", %d persons)", nrow(mb$P))), 0.05)
  M <- micro_model(mb, logv); logv <- M$log
  progress(logv[length(logv)], 0.1)
  ld <- utils::read.csv(lf, colClasses = c(scenario = "character", var = "character", item = "character"), na.strings = character(0))
  L <- link_data(ld, C)
  sims <- c(L$scenarios[L$scenarios == "base"], L$scenarios[L$scenarios != "base"])
  ry <- L$years
  sy <- as.integer(mb$meta$survey_year %||% ry[1])
  by <- min(max(sy, ry[1]), ry[length(ry)])
  yrs <- if (is.null(years)) ry[ry >= by & (ry == by | ry %% 5 == 0 | ry == ry[length(ry)])]
         else if (identical(years, "all")) ry[ry >= by]
         else sort(unique(as.integer(years)[as.integer(years) >= by & as.integer(years) <= ry[length(ry)] & as.integer(years) %in% ry]))
  if (!(by %in% yrs)) yrs <- c(by, yrs)
  # a scenario is simulated only for the years that the CGE model solved
  solved <- lapply(setNames(sims, sims), function(s) unique(ld$year[ld$scenario == s & ld$var == "pop"]))
  notes <- as.list(unlist(mb$meta$notes))
  for (s in sims) {
    miss <- setdiff(yrs, solved[[s]])
    if (!length(miss)) next
    msg <- if (!(by %in% solved[[s]])) sprintf("Scenario %s is left out: the CGE model has no solution for the reference year %d.", s, by)
           else sprintf("Scenario %s: the CGE model has no solution for %s; these years are left out (no growth incidence curve and income table if the final year is missing).",
                        s, paste(miss, collapse = ", "))
    notes <- c(notes, list(msg))
    say(paste("***", msg), 0.1)
  }
  sims <- sims[vapply(sims, function(s) by %in% solved[[s]], TRUE)]
  if (!length(sims)) stop("no scenario has CGE results for the reference year ", by)
  opt <- list(occupational_choice = occupational_choice && !is.null(M$P), wage_recalibration = wage_recalibration,
              price_effects = price_effects, macro_consistency = macro_consistency)
  say(sprintf("survey year %d, reference year %d; years %s; scenarios %s", sy, by, paste(yrs, collapse = ", "), paste(sims, collapse = ", ")), 0.1)
  H <- M$H; z <- as.numeric(H$pline)
  groups <- c("National", "Rural", "Urban")
  gmask <- list(National = rep(TRUE, nrow(H)), Rural = H$area == "rural", Urban = H$area == "urban")
  regs <- sort(unique(setdiff(as.character(H$region), "")))
  if (length(regs) >= 2 && length(regs) <= 20) for (r in regs) { groups <- c(groups, r); gmask[[r]] <- as.character(H$region) == r }
  summ <- list(); dec <- list(); labt <- list(); inc <- list(); shk <- list(); store <- list(); hhr <- list()
  npts <- length(sims) * length(yrs); k <- 0
  for (s in sims) for (y in yrs) {
    k <- k + 1
    if (!(y %in% solved[[s]])) next
    sh <- ms_shocks(L, C, s, y, by)
    shk[[length(shk) + 1]] <- shock_rows(sh, s, y)
    pt <- ms_point(M, sh, opt, iterations, seed + y)          # common random numbers across scenarios
    pw <- pt$w_h * as.numeric(H$hsize)
    for (g in groups) {
      m <- gmask[[g]]; if (!any(m)) next
      v <- ms_summary(pt$welfare[m], z[m], pw[m])
      summ[[length(summ) + 1]] <- data.frame(scenario = s, year = y, group = g, metric = names(v), value = unname(v), stringsAsFactors = FALSE)
    }
    dec[[length(dec) + 1]] <- data.frame(scenario = s, year = y, decile = 1:10, mean_welfare = quantile_means(pt$welfare, pw, 10))
    store[[paste(s, y)]] <- list(pt$welfare, pw)
    hhr[[paste(s, y)]] <- list(sh$pop, pt$welfare, pt$comp)
    if (!is.null(M$P)) {
      wp <- pt$w_h[M$ph]
      for (Lt in M$labtypes) for (o in 1:4) {
        msk <- M$P$labtype == Lt & M$P$working_age == 1 & pt$occ == o
        labt[[length(labt) + 1]] <- data.frame(scenario = s, year = y, labtype = Lt, occupation = OCC_NAMES[o], persons = sum(wp[msk]), stringsAsFactors = FALSE)
      }
    }
    if (y == yrs[length(yrs)]) {
      o <- order(as.numeric(H$welfare)); pw0 <- as.numeric(H$wgt * H$hsize)
      cw <- cumsum(pw0[o]) / sum(pw0)
      grp <- integer(nrow(H)); grp[o] <- pmin(floor(cw * 10 - 1e-12), 9)
      for (d in 0:9) {
        m <- grp == d; ww <- pt$w_h[m]; av <- function(v) sum(v[m] * ww) / sum(ww)
        inc[[length(inc) + 1]] <- data.frame(scenario = s, decile = d + 1, wage = av(pt$comp$wage), farm = av(pt$comp$farm),
                                             selfemp = av(pt$comp$se), other = av(pt$comp$other), price_index = av(pt$comp$pidx), stringsAsFactors = FALSE)
      }
    }
    nat <- summ[[length(summ) - length(groups) + 1]]
    say(sprintf("  %-14s %d  headcount %6.2f%%  Gini %5.2f   (%.0f s)", s, y, nat$value[nat$metric == "p0"], nat$value[nat$metric == "gini"],
                proc.time()[["elapsed"]] - t0), 0.1 + 0.85 * k / npts)
  }
  fy <- yrs[length(yrs)]
  b0 <- if (!is.null(store[[paste("base", fy)]])) do.call(quantile_means, c(store[[paste("base", fy)]], list(100))) else NULL
  gic <- do.call(rbind, lapply(sims, function(s) {
    if (is.null(store[[paste(s, fy)]])) return(NULL)
    a <- do.call(quantile_means, c(store[[paste(s, by)]], list(100))); bq <- do.call(quantile_means, c(store[[paste(s, fy)]], list(100)))
    data.frame(scenario = s, percentile = 1:100, growth = 100 * (bq / a - 1),
               vs_base = if (is.null(b0) || s == "base") NaN else 100 * (bq / b0 - 1), stringsAsFactors = FALSE)
  }))
  dasp_export(out, c, paste0(c, "-", run_id), mb, M, sims, yrs, by, hhr)
  rb <- function(l, cols) if (length(l)) do.call(rbind, l) else as.data.frame(setNames(replicate(length(cols), character(0), simplify = FALSE), cols))
  tabs <- list(summary = rb(summ), deciles = rb(dec), gic = gic,
               labour = rb(labt, c("scenario", "year", "labtype", "occupation", "persons")), income = rb(inc), shocks = rb(shk))
  for (n in names(tabs)) .wcsv(tabs[[n]], file.path(out, paste0(n, ".csv")))
  info <- list(country = c, run_id = run_id, tier = mb$tier, survey = mb$meta$survey %||% "", survey_year = sy, base_year = by, final_year = fy,
               years = as.list(yrs), scenarios = as.list(sims), groups = as.list(groups), households = nrow(H),
               persons = if (is.null(M$P)) 0L else nrow(M$P), population_million = sum(H$wgt * H$hsize) / 1e6,
               welfare_unit = mb$meta$welfare_unit %||% "", options = opt, iterations = iterations, seed = seed,
               mlogit_pseudo_r2 = if (is.nan(M$pseudo_r2)) NULL else M$pseudo_r2, notes = notes,
               generated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), seconds = round(proc.time()[["elapsed"]] - t0, 1))
  rep <- file.path(out, sprintf("SDGSIM-Microsim-%s-%s.xlsx", c, run_id))
  ok <- tryCatch({ write_microsim_report(rep, tabs, info); TRUE }, error = function(e) { logv <<- c(logv, paste("Excel report not written:", conditionMessage(e))); FALSE })
  if (ok) info$report <- rep
  .writejson(file.path(out, "info.json"), info)
  say(sprintf("done in %.0f s", proc.time()[["elapsed"]] - t0), if (dasp) 0.9 else 1)
  # distributive analysis; an error there does not change the results of the microsimulation
  if (dasp) tryCatch(dasp_run(out, dasp_options %||% list(), function(m, f = 0) say(m, 0.9 + 0.1 * f)),
                     error = function(e) say(paste("*** distributive analysis (DASP) failed:", conditionMessage(e)), 1))
  writeLines(logv, file.path(out, "log.txt"))
  info
}

#' result table of the microsimulation of a run (summary, deciles, gic, labour, income, shocks) or "info" (list)
microsim_results <- function(c, run_id, table) {
  d <- file.path(country_dir(c), "results", run_id, "microsim")
  if (table == "info") return(jsonlite::fromJSON(file.path(d, "info.json"), simplifyVector = FALSE))
  f <- file.path(d, paste0(table, ".csv"))
  if (!file.exists(f)) stop("no microsimulation table ", table, " for run ", run_id, " of ", c)
  utils::read.csv(f, stringsAsFactors = FALSE, na.strings = c("NaN", "NA"),
                  colClasses = c(scenario = "character"))
}
#' distributive analysis (DASP) of the simulated households of a run; options: see DASP_OPTIONS in dasp_report.R
run_dasp <- function(c, run_id, options = list(), progress = NULL)
  dasp_run(file.path(country_dir(c), "results", run_id, "microsim"), options, progress)
#' results of the distributive analysis: "index", "tables", "curves", "notes" (data frames) or "info" (list)
dasp_results <- function(c, run_id, table = "tables") {
  d <- file.path(country_dir(c), "results", run_id, "microsim")
  if (table == "info") return(jsonlite::fromJSON(file.path(d, "dasp_info.json"), simplifyVector = FALSE))
  x <- utils::read.csv(file.path(d, paste0("dasp_", table, ".csv")), colClasses = "character", na.strings = character(0), encoding = "UTF-8")
  for (n in intersect(c("value", "x", "y", "lb", "ub"), names(x))) x[[n]] <- suppressWarnings(as.numeric(x[[n]]))
  x
}
has_dasp <- function(c, run_id) file.exists(file.path(country_dir(c), "results", run_id, "microsim", "dasp_info.json"))
can_dasp <- function(c, run_id) dasp_has_data(file.path(country_dir(c), "results", run_id, "microsim"))
has_microsim <- function(c, run_id) file.exists(file.path(country_dir(c), "results", run_id, "microsim", "info.json"))
can_microsim <- function(c, run_id) file.exists(file.path(country_dir(c), "results", run_id, "microlink.csv"))

write_microsim_report <- function(path, tabs, info) {
  S <- tabs$summary
  lab <- setNames(MS_METRICS$label, MS_METRICS$metric)
  yrs <- sort(unique(S$year))
  nat <- S[S$group == "National", ]
  head <- do.call(rbind, lapply(unique(S$scenario), function(s) do.call(rbind, lapply(MS_METRICS$metric, function(m) {
    v <- vapply(yrs, function(y) { x <- nat$value[nat$scenario == s & nat$year == y & nat$metric == m]; if (length(x)) x[1] else NaN }, 0)
    as.data.frame(c(list(scenario = s, indicator = lab[[m]]), setNames(as.list(v), as.character(yrs))), check.names = FALSE, stringsAsFactors = FALSE)
  }))))
  S2 <- S; S2$indicator <- ifelse(S2$metric %in% names(lab), lab[S2$metric], S2$metric)
  cover <- data.frame(item = c("Country", "Run", "Micro database", "Survey", "Survey year", "Reference year (shocks = 1)", "Final year",
                               "Scenarios", "Households", "Persons", "Population represented (million)", "Welfare unit", "Options",
                               "Iterations", "Occupation logit pseudo-R2", "Generated"),
                      value = as.character(c(info$country, info$run_id, info$tier, info$survey, info$survey_year, info$base_year, info$final_year,
                                             paste(unlist(info$scenarios), collapse = ", "), info$households, info$persons,
                                             round(info$population_million, 3), info$welfare_unit,
                                             paste(names(info$options), unlist(info$options), sep = "=", collapse = "; "), info$iterations,
                                             if (is.null(info$mlogit_pseudo_r2)) "-" else format(info$mlogit_pseudo_r2), info$generated)),
                      stringsAsFactors = FALSE)
  method <- data.frame(step = c("1 Reweighting", "2 Occupations", "3 Incomes", "4 Prices", "5 Welfare", "Notes"),
    description = c("Household weights grow with the CGE population of rural / urban households (h-rur / h-urb).",
      "Persons tier only: multinomial logit (wage employee / non-farm self-employed / farmer / not working) on working-age persons; job queuing (random Gumbel draws) moves people until employment of each labour type (f-labn/f-labs/f-labt) matches the CGE change in agricultural (farmers) and non-agricultural (wage, self-employed) employment.",
      "Persons tier: wages scale with the CGE average wage of the labour type (new wage earners: Mincer wage + random residual; mean re-calibrated); farm / self-employment income per worker with CGE value added per worker in agriculture / informal activities; other income with CGE non-labour income per capita. Other tiers: CGE per-capita income of the household type.",
      "Household Cobb-Douglas price index over 5 consumption groups (food, health+education, housing+energy, durables, other) with CGE composite prices (PQ) weighted by CGE household consumption.",
      "Welfare = base welfare x income ratio / price index; median over iterations; optional macro consistency: mean of rural / urban welfare rescaled to the CGE change in real per-capita consumption.",
      paste(unlist(info$notes), collapse = " ")), stringsAsFactors = FALSE)
  labour <- if (nrow(tabs$labour)) tabs$labour else data.frame(note = sprintf("No person-level micro data (tier %s): no labour-market results.", info$tier))
  sheets <- list(Cover = cover, Headline = head, Summary = S2, Deciles = tabs$deciles, GIC = tabs$gic, `Labour market` = labour,
                 `Income sources` = tabs$income, `CGE shocks` = tabs$shocks, Method = method)
  writexl::write_xlsx(sheets, path)
  path
}
