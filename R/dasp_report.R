# Distributive analysis (DASP) of the simulated households: runs all modules of daspr (R/daspr, GPL-3, with the corrections of
# R/dasp_fast.R) on the results of the microsimulation.  Same input, output and numbers as sdgsim/dasp_report.py (Python).
#
#   dasp_has_data(folder)                       are there household results in this folder?
#   dasp_run(folder, options, progress)         runs the analysis, writes the files, returns the info list
#
# Input  (result folder of the microsimulation): dasp_data.csv, dasp_weights.csv, dasp_meta.json
# Output (same folder): dasp_index.csv, dasp_tables.csv, dasp_curves.csv, dasp_notes.csv, dasp_info.csv, dasp_info.json,
#                       dasp_log.txt, SDGSIM-DASP-<tag>.xlsx
# options: year, scenarios, modules, line_factor, epsilon, theta, relative_line, der_alpha, partition, transfer_pct, cutoff_k,
#          grid (see .dasp_options; NULL = default).  progress: function(message, fraction).

.dasp_modules <- c("Inequality", "Poverty", "Curves", "Decomposition", "Dominance", "Polarization", "Pro-poor growth", "Targeting",
                   "Poverty elasticities", "Progressivity and incidence", "Tools", "Multidimensional")
.dasp_options <- function() list(year = NULL, scenarios = NULL, modules = NULL, line_factor = 1.0, epsilon = c(0.5, 1.0), theta = 0:2,
                                 relative_line = 0.6, der_alpha = c(0.5, 1.0), partition = 5L, transfer_pct = 1.0, cutoff_k = 0.4,
                                 grid = 50L)
.dasp_optnames <- c("year", "scenarios", "modules", "line_factor", "epsilon", "theta", "relative_line", "der_alpha", "partition",
                    "transfer_pct", "cutoff_k", "grid")
.dasp_cons <- c(food = "Food", hlthedu = "Health and education", housing = "Housing and energy", durables = "Durables", other = "Other")
.dasp_inc <- c(wage = "Wages", farm = "Farm income", se = "Non-farm self-employment", oth = "Other income")

# id: module, DASP commands, title, kind, x axis, y axis, 45-degree line, chart column of a table, note
.dasp_catalog <- function() {
  r <- list(
    c("ineq", "Inequality", "igini, iatkinson, ientropy, icvar", "Inequality indices", "table", "", "", "0", "Estimate", ""),
    c("ineq_grp", "Inequality", "igini, ientropy", "Inequality by population group", "table", "", "", "0", "Estimate", ""),
    c("conc", "Inequality", "igini (ranking variable)", "Concentration coefficients of income sources and consumption groups", "table", "", "", "0", "Estimate", "Households are ranked by total welfare.  A negative coefficient means that the poor receive more than the rich."),
    c("pov", "Poverty", "ifgt, iwatts, isst", "Poverty indices", "table", "", "", "0", "Estimate", "Relative poverty lines are estimated from the sample; their standard errors include the uncertainty of the line."),
    c("pov_grp", "Poverty", "ifgt, iwatts, isst", "Poverty by population group", "table", "", "", "0", "Estimate", ""),
    c("lorenz", "Curves", "clorenz", "Lorenz curves", "curve", "Cumulated population share", "Cumulated welfare share", "1", "", ""),
    c("glorenz", "Curves", "clorenz (generalized, absolute)", "Generalized and absolute Lorenz curves", "curve", "Cumulated population share", "Welfare", "0", "", ""),
    c("cconc", "Curves", "clorenz (ranking variable)", "Concentration curves of income sources and consumption groups", "curve", "Population share, ranked by welfare", "Cumulated share", "1", "", ""),
    c("cfgt", "Curves", "cfgt", "FGT curves (poverty for every poverty line)", "curve", "Poverty line", "FGT index", "0", "", ""),
    c("cquantile", "Curves", "cquantile", "Quantile curves (Pen's parade)", "curve", "Percentile", "Welfare", "0", "", ""),
    c("cdensity", "Curves", "cdensity", "Density of welfare", "curve", "Welfare", "Density", "0", "", "Gaussian kernel."),
    c("ccdf", "Curves", "ccdf", "Cumulative distribution of welfare", "curve", "Welfare", "Population share below", "0", "", ""),
    c("dfgt", "Decomposition", "dfgt_group", "FGT poverty by groups: contributions", "table", "", "", "0", "Rel.Contr%", ""),
    c("dent", "Decomposition", "dentropy_group", "Generalized entropy: within and between groups", "table", "", "", "0", "Rel.Contr%", ""),
    c("dgini", "Decomposition", "dgini_group", "Gini by groups: within, between, overlap", "table", "", "", "0", "Rel.Contr%", ""),
    c("dsrc", "Decomposition", "dgini_source", "Gini by income source and consumption group", "table", "", "", "0", "Rel.Contr%", ""),
    c("dtc", "Decomposition", "dtcpov", "Transient and chronic poverty over the simulated years", "table", "", "", "0", "Estimate", "The periods are the simulated years of the same households along the scenario (not an observed panel)."),
    c("dompov", "Dominance", "dompov, dicfgt", "Poverty dominance: difference of FGT curves", "curve", "Poverty line", "Distribution 2 - distribution 1", "0", "", ""),
    c("domineq", "Dominance", "domineq, diclorenz", "Inequality and welfare dominance: difference of Lorenz curves", "curve", "Percentile", "Distribution 2 - distribution 1", "0", "", ""),
    c("dombd", "Dominance", "dombdpov", "Bidimensional poverty dominance: welfare and food consumption", "surface", "Poverty line of food consumption", "Poverty line of welfare", "0", "", "Difference of the share of people poor in both dimensions."),
    c("pola", "Polarization", "ipola, ipolfw", "Polarization indices", "table", "", "", "0", "Estimate", ""),
    c("dipola", "Polarization", "dipola", "Polarization: alienation, identification, correlation", "table", "", "", "0", "Estimate", ""),
    c("gic", "Pro-poor growth", "gicur", "Growth incidence curves", "curve", "Percentile", "Growth of welfare", "0", "", ""),
    c("propoor", "Pro-poor growth", "ipropoor", "Pro-poor growth indices", "table", "", "", "0", "Estimate", "The growth is pro-poor if the Ravallion-Chen index or the poverty-equivalent growth rate (PEGR) exceeds the growth rate of the mean.  Blank: undefined, because growth is too small to move anybody over the poverty line or some poor households have zero welfare."),
    c("cpprimal", "Pro-poor growth", "cpropoor (primal)", "Pro-poor curves: difference of FGT curves", "curve", "Poverty line", "Difference", "0", "", "The growth is pro-poor where the curve is below zero."),
    c("cpdual", "Pro-poor growth", "cpropoor (dual)", "Pro-poor curves: difference of quantiles", "curve", "Percentile", "Difference", "0", "", "The growth is pro-poor where the curve is above zero."),
    c("targ", "Targeting", "itargetg", "Impact on poverty of a transfer to a group", "table", "", "", "0", "Impact.pop", ""),
    c("ogt", "Targeting", "ogtpr", "Optimal allocation of a transfer budget over groups", "table", "", "", "0", "Opt.transfer", ""),
    c("elg", "Poverty elasticities", "efgt_growth", "Elasticity of poverty to growth", "table", "", "", "0", "Estimate", ""),
    c("eli", "Poverty elasticities", "efgt_gini", "Elasticity of poverty to inequality (Gini)", "table", "", "", "0", "Estimate", ""),
    c("ela", "Poverty elasticities", "efgt_ineq", "Elasticity of poverty to inequality: analytic and simulated", "table", "", "", "0", "Analytic", ""),
    c("elc", "Poverty elasticities", "efgt_comp", "Poverty impact and elasticity by component", "table", "", "", "0", "Elasticity", ""),
    c("prog_gain", "Progressivity and incidence", "iprog", "Progressivity of the gains of a scenario", "table", "", "", "0", "Estimate", "The gain (or loss) of welfare compared with base in the final year is treated as a transfer, ranked by welfare in base.  If the mean gain is negative or close to zero the Kakwani index has no useful interpretation."),
    c("prog_src", "Progressivity and incidence", "iprog", "Progressivity of income sources", "table", "", "", "0", "Estimate", "Each source is treated as a transfer that is added to the rest of welfare."),
    c("cprog", "Progressivity and incidence", "cprog", "Progressivity curves", "curve", "Percentile", "Difference of curves", "0", "", "Progressive where the curve is above zero."),
    c("bian", "Progressivity and incidence", "bian", "Benefit incidence by quantile group", "table", "", "", "0", "Estimate", "Share of every quantile group of welfare in the gain of a scenario, an income source or a consumption group."),
    c("imbi", "Progressivity and incidence", "imbi", "Marginal benefit incidence (regions)", "table", "", "", "0", "Estimate", ""),
    c("imean", "Tools", "imean", "Mean welfare", "table", "", "", "0", "Estimate", ""),
    c("iprop", "Tools", "iprop", "Population by welfare class", "table", "", "", "0", "Estimate", "Classes by welfare in poverty lines: extreme poor < 0.5, poor 0.5-1, vulnerable 1-1.5, middle 1.5-3, upper > 3."),
    c("quinsh", "Tools", "quinsh", "Welfare shares of quantile groups", "table", "", "", "0", "Estimate", ""),
    c("af", "Multidimensional", "imdpov", "Multidimensional poverty (Alkire-Foster)", "table", "", "", "0", "Estimate", ""),
    c("af_dim", "Multidimensional", "imdpov", "Contribution of the dimensions to multidimensional poverty", "table", "", "", "0", "Estimate", ""),
    c("moda", "Multidimensional", "imoda", "Overlapping deprivations (MODA)", "table", "", "", "0", "Estimate", ""),
    c("mdi", "Multidimensional", "imdi", "Multidimensional inequality index", "table", "", "", "0", "Estimate", "Dimensions: the five consumption groups."),
    c("mdi_dim", "Multidimensional", "imdi", "Contribution of the dimensions to multidimensional inequality", "table", "", "", "0", "Estimate", ""),
    c("ungr", "Multidimensional", "ungroup", "Distribution rebuilt from decile shares (ungroup)", "curve", "Cumulated population share", "Cumulated welfare share", "1", "", "Test of the ungroup method: the simulated deciles are ungrouped into 1000 incomes."),
    c("ungr_gini", "Multidimensional", "ungroup, igini", "Gini of the households and of the ungrouped distribution", "table", "", "", "0", "Micro data", ""))
  m <- as.data.frame(do.call(rbind, r), stringsAsFactors = FALSE)
  names(m) <- c("id", "module", "command", "title", "kind", "xlab", "ylab", "ref45", "chart", "note")
  m
}

# ============================================================================================ loading daspr
.DASP <- new.env()

#' Environment with the functions of daspr (files of `dir`) and the corrections of dasp_fast.R; loaded once.
#' dir: folder daspr; default <root_dir()>/R/daspr.
dasp_load <- function(dir = NULL) {
  if (is.null(dir)) {
    if (!is.null(.DASP$env)) return(.DASP$env)
    dir <- file.path(root_dir(), "R", "daspr")
  }
  f <- list.files(dir, pattern = "\\.R$", full.names = TRUE)
  if (!length(f)) stop("the files of daspr are not in ", dir)
  e <- new.env(parent = asNamespace("stats"))      # base and stats only: names of the model cannot interfere
  for (x in f) sys.source(x, envir = e, keep.source = FALSE)
  h <- new.env(parent = baseenv())
  sys.source(file.path(dirname(normalizePath(dir)), "dasp_fast.R"), envir = h, keep.source = FALSE)
  h$.dasp_overrides(e)
  .DASP$env <- e
  e
}

# ============================================================================================ input
dasp_has_data <- function(folder) all(file.exists(file.path(folder, c("dasp_data.csv", "dasp_weights.csv", "dasp_meta.json"))))

.dasp_readcsv <- function(path, chr) {
  h <- names(utils::read.csv(path, nrows = 1, check.names = FALSE, colClasses = "character", encoding = "UTF-8"))
  cl <- stats::setNames(rep(NA_character_, length(h)), h)
  cl[intersect(chr, h)] <- "character"
  utils::read.csv(path, check.names = FALSE, colClasses = cl, na.strings = character(0), encoding = "UTF-8")
}

.dasp_input <- function(folder) {
  meta <- jsonlite::fromJSON(file.path(folder, "dasp_meta.json"), simplifyVector = TRUE)
  w <- .dasp_readcsv(file.path(folder, "dasp_weights.csv"), c("scenario", "cgehh"))
  list(meta = meta, data = .dasp_readcsv(file.path(folder, "dasp_data.csv"), c("hhid", "area", "region", "cgehh")),
       fac = stats::setNames(as.numeric(w$factor), paste(w$scenario, as.integer(w$year), w$cgehh, sep = "\r")))
}

#' Welfare of one scenario and year: y (welfare), x (welfare in the national poverty line), weights, components
.dasp_dist <- function(A, data, s, y, fac, zbar, inc) {
  d <- list(s = s, year = y)
  d$y <- as.numeric(data[[sprintf("y|%s|%d", s, y)]])
  d$x <- d$y * (zbar / as.numeric(data$pline))
  f <- unname(fac[paste(s, y, data$cgehh, sep = "\r")])
  d$f <- ifelse(is.na(f), 1, f)
  d$w <- as.numeric(data$wgt) * d$f
  d$d <- A$dasp_design(weight = d$w)
  d$cons <- stats::setNames(lapply(names(.dasp_cons), function(k) d$y * as.numeric(data[[paste0("w_", k)]])), .dasp_cons)
  if (inc) {
    m <- vapply(names(.dasp_inc), function(k) as.numeric(data[[sprintf("%s|%s|%d", k, s, y)]]), d$y)
    t <- rowSums(m)
    sh <- m / ifelse(t > 0, t, 1)
    sh[!(t > 0), ] <- rep(c(0, 0, 0, 1), each = sum(!(t > 0)))
    d$inc <- stats::setNames(lapply(seq_along(.dasp_inc), function(j) d$y * sh[, j]), .dasp_inc)
  }
  d
}

# ============================================================================================ collector of the results
.dasp_out <- function() {
  O <- new.env()
  O$used <- character(0); O$tables <- list(); O$curves <- list(); O$notes <- list()
  E4 <- c("Estimate", "STE", "LB", "UB")
  use <- function(i) if (!(i %in% O$used)) O$used <- c(O$used, i)
  add <- function(i, variant, dist, row, col, value)
    O$tables[[length(O$tables) + 1L]] <- list(id = i, variant = variant, dist = dist, row = row, col = col, value = value)
  # a table with several rows: t = result of daspr or data frame
  O$table <- function(i, variant, dist, t, rows = NULL, cols = NULL) {
    use(i)
    if (!is.data.frame(t)) t <- t$table
    if (is.null(cols)) cols <- names(t)
    if (is.null(rows)) rows <- rownames(t)
    add(i, variant, dist, rep(rows, length(cols)), rep(cols, each = length(rows)), as.numeric(unlist(t[cols], use.names = FALSE)))
  }
  # one row per label: L = list of tables, the last row of each is taken
  O$rows <- function(i, variant, dist, labels, L, cols = E4) {
    use(i)
    v <- vapply(L, function(t) { if (!is.data.frame(t)) t <- t$table; as.numeric(t[nrow(t), cols]) }, numeric(length(cols)))
    add(i, variant, dist, rep(labels, each = length(cols)), rep(cols, length(labels)), as.numeric(v))
  }
  # series: named list of ordinates
  O$series <- function(i, variant, dist, x, series, lb = NULL, ub = NULL) {
    use(i)
    na <- rep(NA_real_, length(x))
    for (k in names(series))
      O$curves[[length(O$curves) + 1L]] <- list(id = i, variant = variant, dist = dist, series = k, x = x, y = as.numeric(series[[k]]),
                                                lb = if (is.null(lb)) na else lb, ub = if (is.null(ub)) na else ub)
  }
  # curve of daspr: first column = x, other columns = series (name: one label instead), or a difference with its band
  O$curve <- function(i, variant, dist, c, name = NULL) {
    d <- c$data
    lo <- intersect(c("lb", "LB"), names(d)); up <- intersect(c("ub", "UB"), names(d))
    y <- if ("dif" %in% names(d)) list(Difference = d$dif) else as.list(d[setdiff(names(d)[-1], c(lo, up))])
    if (!is.null(name)) names(y) <- name
    O$series(i, variant, dist, d[[1]], y, if (length(lo)) d[[lo]], if (length(up)) d[[up]])
  }
  O$note <- function(i, variant, dist, text) O$notes[[length(O$notes) + 1L]] <- c(id = i, variant = variant, dist = dist, text = text)
  O
}

.dasp_upper <- function(s) paste0(toupper(substr(s, 1, 1)), substring(s, 2))
.dasp_lower <- function(s) paste0(tolower(substr(s, 1, 1)), substring(s, 2))

# ============================================================================================ the analysis
#' Runs the distributive analysis on the microsimulation results in `folder` and writes the tables there.
#' dir: folder with the files of daspr (default: see dasp_load)
dasp_run <- function(folder, options = list(), progress = NULL, dir = NULL) {
  clock <- function() proc.time()[["elapsed"]]
  t0 <- clock()
  opt <- .dasp_options()
  for (k in names(options)) if (!is.null(options[[k]])) {
    v <- unlist(options[[k]], use.names = FALSE)
    if (length(v)) opt[[k]] <- v
  }
  for (k in c("epsilon", "theta", "der_alpha")) if (!is.numeric(opt[[k]])) opt[[k]] <- as.numeric(opt[[k]])
  log <- character(0)
  say <- function(m, fr = 0) { log <<- c(log, m); if (!is.null(progress)) progress(m, fr) }
  if (!dasp_has_data(folder))
    stop("no household results for the distributive analysis in ", folder, " - run the microsimulation again", call. = FALSE)
  jit <- compiler::enableJIT(0)          # compiling the many small functions costs more time than it saves
  on.exit(compiler::enableJIT(jit), add = TRUE)
  A <- dasp_load(dir)
  inp <- .dasp_input(folder)
  meta <- inp$meta; data <- inp$data; fac <- inp$fac
  say(sprintf("Distributive analysis (DASP) of %s: %d households", meta$country, nrow(data)), 0.01)
  O <- .dasp_out()
  by <- as.integer(meta$base_year)
  years <- as.integer(meta$years)
  Y <- if (is.null(opt$year)) 0L else as.integer(opt$year)
  if (is.na(Y) || Y == 0L) Y <- as.integer(meta$final_year)
  if (!(Y %in% years))
    stop(sprintf("year %d is not in the household results (%s)", Y, paste(years, collapse = ", ")), call. = FALSE)
  inc <- meta$tier == "persons"
  hs <- as.numeric(data$hsize)
  pl <- as.numeric(data$pline)
  w0 <- as.numeric(data$wgt) * hs
  zb <- sum(w0 * pl) / sum(w0)
  z <- zb * as.numeric(opt$line_factor)
  scen <- as.character(meta$scenarios)
  sims <- if (is.null(opt$scenarios)) scen else scen[scen %in% c("base", opt$scenarios)]
  miss <- sims[!(sprintf("y|%s|%d", sims, Y) %in% names(data))]
  sims <- setdiff(sims, miss)
  for (s in miss) O$note("", "", s, sprintf("Scenario %s has no results for %d and is left out.", s, Y))
  dist <- function(s, y) .dasp_dist(A, data, s, y, fac, zb, inc)
  ref <- dist(if ("base" %in% scen) "base" else scen[1], by)
  D <- stats::setNames(list(ref), sprintf("%d (reference)", by))
  if (Y != by) for (s in sims) D[[paste(s, Y)]] <- dist(s, Y)
  B <- D[[paste("base", Y)]]
  comp <- list()         # comparisons: label, distribution 1, distribution 2
  if (Y != by) {
    for (d in D[-1]) comp[[length(comp) + 1L]] <- list(l = sprintf("%s: %d compared with %d", d$s, Y, by), a = ref, b = d)
    if (!is.null(B)) for (d in D[-1]) if (d$s != "base")
      comp[[length(comp) + 1L]] <- list(l = sprintf("%s compared with base, %d", d$s, Y), a = B, b = d)
  }
  G <- list()
  for (v in c("area", "region")) {
    g <- as.character(data[[v]]); u <- unique(g)
    if (length(u) >= 2 && (v == "area" || (length(u) <= 40 && !("" %in% u)))) G[[paste("by", v)]] <- g
  }
  n <- as.integer(opt$grid)
  part <- as.integer(opt$partition)
  mods <- if (is.null(opt$modules)) .dasp_modules else as.character(opt$modules)
  ALL <- "All scenarios"
  LD <- names(D)
  al3 <- 0:2
  if (length(unique(pl)) > 1)
    O$note("pov", "", "", "The poverty line differs between households: welfare is expressed in the mean poverty line for the poverty measures.")
  pct <- as.numeric(opt$transfer_pct)

  over <- function(f) lapply(D, f)
  src <- function(d) {
    pos <- function(S) S[vapply(S, sum, 0) > 0]
    c(if (!is.null(d$inc)) list("Income sources" = pos(d$inc)), list("Consumption groups" = pos(d$cons)))
  }
  share <- vapply(names(.dasp_cons), function(k) sum(w0 * as.numeric(data[[paste0("w_", k)]])) / sum(w0), 0)

  m_inequality <- function() {
    V <- list("Gini" = function(d) A$igini(d$y, hsize = hs, design = d$d),
              "Absolute Gini" = function(d) A$igini(d$y, type = "abs", hsize = hs, design = d$d))
    for (e in opt$epsilon) V[[sprintf("Atkinson (epsilon = %g)", e)]] <- local({
      e <- e; function(d) A$iatkinson(d$y, epsilon = e, hsize = hs, design = d$d) })
    for (t in opt$theta) V[[sprintf("Entropy (theta = %g%s)", t, if (t == 0) ", mean log deviation" else if (t == 1) ", Theil" else "")]] <- local({
      t <- t; function(d) A$ientropy(d$y, theta = t, hsize = hs, design = d$d) })
    V[["Coefficient of variation"]] <- function(d) A$icvar(d$y, hsize = hs, design = d$d)
    for (v in names(V)) O$rows("ineq", v, ALL, LD, over(V[[v]]))
    for (l in LD) {
      d <- D[[l]]
      for (gn in names(G)) {
        O$table("ineq_grp", paste0("Gini, ", gn), l, A$igini(d$y, group = G[[gn]], hsize = hs, design = d$d))
        O$table("ineq_grp", paste0("Theil, ", gn), l, A$ientropy(d$y, theta = 1, group = G[[gn]], hsize = hs, design = d$d))
      }
      S <- src(d)
      for (sn in names(S))
        O$rows("conc", sn, l, names(S[[sn]]), lapply(S[[sn]], function(v) A$igini(v, rank = d$y, hsize = hs, design = d$d)))
    }
  }

  m_poverty <- function() {
    r <- as.numeric(opt$relative_line)
    V <- list("Headcount (FGT0)" = function(d, g = NULL) A$ifgt(d$x, z, 0, group = g, hsize = hs, design = d$d),
              "Poverty gap (FGT1)" = function(d, g = NULL) A$ifgt(d$x, z, 1, group = g, hsize = hs, design = d$d),
              "Severity (FGT2)" = function(d, g = NULL) A$ifgt(d$x, z, 2, group = g, hsize = hs, design = d$d),
              "Watts" = function(d, g = NULL) A$iwatts(d$x, z, group = g, hsize = hs, design = d$d),
              "Sen-Shorrocks-Thon" = function(d, g = NULL) A$isst(d$x, z, group = g, hsize = hs, design = d$d))
    # opl = "median" of daspr uses perc = 0.4 in the standard error
    med <- function(d, a) A$ifgt(d$y, NULL, a, opl = "quantile", perc = 0.5, prop = r, hsize = hs, design = d$d)
    W <- stats::setNames(list(function(d) A$ifgt(d$x, z, 2, index = "ede", hsize = hs, design = d$d),
                              function(d) med(d, 0), function(d) med(d, 1),
                              function(d) A$ifgt(d$y, NULL, 0, opl = "mean", prop = 0.5, hsize = hs, design = d$d)),
                         c("Equally distributed gap (FGT2, EDE)", sprintf("Relative: headcount, line %g x median", r),
                           sprintf("Relative: gap, line %g x median", r), "Relative: headcount, line 0.5 x mean"))
    VW <- c(V, W)
    for (v in names(VW)) O$rows("pov", v, ALL, LD, over(VW[[v]]))
    for (l in LD) for (gn in names(G)) for (v in names(V)) O$table("pov_grp", paste0(v, ", ", gn), l, V[[v]](D[[l]], G[[gn]]))
  }

  m_curves <- function() {
    hi <- max(vapply(D, function(d) A$.wtd_quantile(d$y, d$w * hs, 0.95), 0))
    allc <- function(i, v, f) {
      for (l in LD) O$curve(i, v, ALL, f(D[[l]], NULL), l)
      if (!is.null(G[["by area"]])) for (l in LD)
        O$curve(i, if (v != ALL) paste0(v, ", by area") else "By area", l, f(D[[l]], G[["by area"]]))
    }
    allc("lorenz", ALL, function(d, g) A$clorenz(d$y, d$w, hs, g, n = n))
    allc("glorenz", "Generalized", function(d, g) A$clorenz(d$y, d$w, hs, g, type = "gen", n = n))
    allc("glorenz", "Absolute", function(d, g) A$clorenz(d$y, d$w, hs, g, type = "abs", n = n))
    for (a in al3) allc("cfgt", sprintf("alpha = %d", a), function(d, g) A$cfgt(d$x, a, d$w, hs, g, min = 0, max = 2 * z, n = n))
    allc("cquantile", "Welfare", function(d, g) A$cquantile(d$y, d$w, hs, g, "none", 0, 0.99, n))
    allc("cquantile", "Welfare / mean", function(d, g) A$cquantile(d$y, d$w, hs, g, "nor", 0, 0.99, n))
    allc("cdensity", ALL, function(d, g) A$cdensity(d$y, d$w, hs, g, 0, hi, n))
    allc("ccdf", ALL, function(d, g) A$ccdf(d$y, d$w, hs, g, 0, hi, n))
    for (l in LD) {
      d <- D[[l]]; S <- src(d)
      for (sn in names(S)) {
        O$curve("cconc", sn, l, A$clorenz(d$y, d$w, hs, n = n), "Lorenz curve of welfare")
        for (k in names(S[[sn]])) O$curve("cconc", sn, l, A$clorenz(S[[sn]][[k]], d$w, hs, rank = d$y, n = n), k)
      }
    }
  }

  m_decomposition <- function() {
    for (l in LD) {
      d <- D[[l]]
      for (gn in names(G)) {
        g <- G[[gn]]
        for (a in al3) O$table("dfgt", sprintf("alpha = %d, %s", a, gn), l, A$dfgt_group(d$x, g, z, a, hsize = hs, design = d$d))
        for (t in opt$theta) O$table("dent", sprintf("theta = %g, %s", t, gn), l, A$dentropy_group(d$y, g, t, hsize = hs, design = d$d))
        O$table("dgini", .dasp_upper(gn), l, A$dgini_group(d$y, g, hsize = hs, design = d$d))
      }
      S <- src(d)
      for (sn in names(S)) O$table("dsrc", sn, l, A$dgini_source(S[[sn]], names = names(S[[sn]]), hsize = hs, design = d$d))
    }
    if (length(years) > 1) for (s in sims) {
      ys <- years[years <= Y & sprintf("y|%s|%d", s, years) %in% names(data)]
      if (length(ys) < 2) next
      X <- vapply(ys, function(y) as.numeric(data[[sprintf("y|%s|%d", s, y)]]) * (zb / pl), pl)
      lab <- sprintf("%s %d-%d", s, ys[1], ys[length(ys)])
      for (a in al3) O$table("dtc", sprintf("Jalan-Ravallion, alpha = %d", a), lab, A$dtcpov(X, z, a, "jr", hsize = hs, design = ref$d))
      O$table("dtc", "Duclos-Araar-Giles, alpha = 2", lab, A$dtcpov(X, z, 2, "dag", hsize = hs, design = ref$d))
    }
  }

  m_dominance <- function() {
    u <- seq_along(hs); h2 <- c(hs, hs); g <- rep(1:2, each = length(hs))
    cross <- function(r, txt, fmt) {
      q <- utils::head(r$intersections, 6)
      if (length(q)) sprintf(txt, paste(sprintf(fmt, q), collapse = ", ")) else ""
    }
    for (cc in comp) {
      a <- cc$a; b <- cc$b; l <- cc$l
      dd <- A$dasp_design(weight = c(a$w, b$w), psu = c(u, u))
      x <- c(a$x, b$x); y <- c(a$y, b$y)
      txt <- sprintf(" Distribution 1: %s %d; distribution 2: %s %d.", a$s, a$year, b$s, b$year)
      for (o in 1:3) {
        r <- A$dompov(x, order = o, hsize1 = h2, group = g, design1 = dd, min = 0, max = 2 * z, n = n)
        v <- sprintf("Order %d (%s)", o, c("headcount", "poverty gap", "severity")[o])
        O$curve("dompov", v, l, r)
        O$note("dompov", v, l, paste0(r$conclusion, cross(r, " Crossing at: %s.", "%.6g"), txt))
      }
      for (t in c("rel", "gen")) {
        v <- if (t == "rel") "Lorenz curves (inequality)" else "Generalized Lorenz curves (welfare)"
        r <- A$domineq(y, hsize1 = h2, group = g, design1 = dd, type = t, n = n)
        O$curve("domineq", v, l, r)
        O$note("domineq", v, l, paste0(r$conclusion, cross(r, " Crossing at percentile: %s.", "%.3f"), txt))
      }
      zf <- z * share[["food"]]
      r <- A$dombdpov(x, c(a$cons$Food * (zb / pl), b$cons$Food * (zb / pl)), group = g, alpha1 = 0, alpha2 = 0, hsize1 = h2, design1 = dd,
                      min1 = 0.2 * z, max1 = 2 * z, min2 = 0.2 * zf, max2 = 2 * zf, par1 = 9, par2 = 9)
      for (v in c("Difference", "t value")) {
        m <- as.data.frame(matrix(if (v == "Difference") r$grid$dif else r$grid$t, length(r$z1)))
        names(m) <- sprintf("%.5g", r$z2)
        O$table("dombd", v, l, m, rows = sprintf("%.5g", r$z1))
      }
      O$note("dombd", "Difference", l, paste0(r$conclusion, txt))
    }
  }

  m_polarization <- function() {
    for (a in opt$der_alpha) {
      T <- over(function(d) A$dipola(d$y, a, hsize = hs, design = d$d))
      O$rows("dipola", sprintf("alpha = %g", a), ALL, LD, T, names(T[[1]]$table))
      O$rows("pola", sprintf("Duclos-Esteban-Ray (alpha = %g)", a), ALL, LD, T)
    }
    O$rows("pola", "Foster-Wolfson", ALL, LD, over(function(d) A$ipolfw(d$y, hsize = hs, design = d$d)))
    if (!is.null(G[["by area"]])) for (l in LD)
      O$table("pola", "Foster-Wolfson, by area", l, A$ipolfw(D[[l]]$y, group = G[["by area"]], hsize = hs, design = D[[l]]$d))
  }

  m_propoor <- function() {
    W <- A$dasp_design(weight = as.numeric(data$wgt))
    for (cc in comp) {
      a <- cc$a; b <- cc$b; l <- cc$l; h1 <- hs * a$f; h2 <- hs * b$f
      r <- A$gicur(a$x, b$x, pline = z, n = n, hsize1 = h1, hsize2 = h2, design = W)
      O$curve("gic", "Growth rate", l, r, "Growth of the quantile")
      O$series("gic", "Growth rate", l, r$data$p, list("Growth of the mean" = rep(r$mean_growth, nrow(r$data))))
      O$note("gic", "Growth rate", l, sprintf("Growth of mean welfare: %.2f %%. Mean growth of the poor: %s.", 100 * r$mean_growth,
                                             if (is.finite(r$poor_growth)) sprintf("%.2f %%", 100 * r$poor_growth) else "-"))
      for (al in al3) O$table("propoor", sprintf("alpha = %d", al), l, A$ipropoor(a$x, b$x, z, al, hsize1 = h1, hsize2 = h2, design = W))
      for (al in 0:1) for (ap in c("abs", "rel"))
        O$curve("cpprimal", sprintf("%s, order %d", if (ap == "abs") "Absolute" else "Relative", al + 1L), l,
                A$cpropoor(a$x, b$x, TRUE, al, ap, min = 0, max = 2 * z, n = n, hsize1 = h1, hsize2 = h2, design = W))
      nm <- c("Change of the quantile", "Growth of the quantile", "Growth of the quantile - growth of the mean")
      for (k in 1:3) O$curve("cpdual", nm[k], l, A$cpropoor(a$x, b$x, FALSE, crv = k, n = n, hsize1 = h1, hsize2 = h2, design = W))
    }
  }

  m_targeting <- function() {
    tr <- z * pct / 100
    O$note("targ", "", "", sprintf("Lump-sum: %.6g per person of the group (%g %% of the poverty line); proportional: %g %% of income.", tr, pct, pct))
    O$note("ogt", "", "", sprintf("Budget: %.6g per person of the population (%g %% of the poverty line).", tr, pct))
    for (l in LD) for (gn in names(G)) {
      d <- D[[l]]; g <- G[[gn]]
      for (a in al3) {
        O$table("targ", sprintf("Lump-sum, alpha = %d, %s", a, gn), l, A$itargetg(d$x, g, z, a, "lump", constam = tr, hsize = hs, design = d$d))
        O$table("targ", sprintf("Proportional, alpha = %d, %s", a, gn), l, A$itargetg(d$x, g, z, a, "prop", prop = pct, hsize = hs, design = d$d))
      }
      for (a in 1:2) O$table("ogt", sprintf("alpha = %d, %s", a, gn), l, A$ogtpr(d$x, g, z, a, tr, 50, hsize = hs, design = d$d))
    }
  }

  m_elasticities <- function() {
    for (a in al3) {
      v <- sprintf("alpha = %d", a)
      O$rows("elg", v, ALL, LD, over(function(d) A$efgt_growth(d$x, z, a, hsize = hs, design = d$d)))
      O$rows("eli", v, ALL, LD, over(function(d) A$efgt_gini(d$x, z, a, hsize = hs, design = d$d)))
      O$rows("ela", v, ALL, LD, over(function(d) {
        e <- A$efgt_ineq(d$x, z, a, hsize = hs, design = d$d)$table$Estimate
        data.frame(Analytic = e[1], Simulated = e[2])
      }), c("Analytic", "Simulated"))
      for (l in LD) {
        d <- D[[l]]; S <- src(d)
        for (gn in names(G)) O$table("elg", paste0(v, ", ", gn), l, A$efgt_growth(d$x, z, a, G[[gn]], hsize = hs, design = d$d))
        for (sn in names(S)) {
          Sx <- lapply(S[[sn]], function(q) q * (zb / pl))
          O$table("elc", paste0(v, ", ", .dasp_lower(sn)), l, A$efgt_comp(Sx, pline = z, alpha = a, weight = d$w, hsize = hs, design = d$d),
                  rows = c(names(Sx), "Within", "Between"))
        }
      }
    }
  }

  m_progressivity <- function() {
    rg <- G[["by region"]]
    ixn <- c(kakwani = "Kakwani", reynolds = "Reynolds-Smolensky")
    if (!is.null(B)) {
      T <- list()
      for (d in D[-1]) {
        g <- d$y - B$y
        if (d$s == "base" || !(max(abs(g)) > 1e-9 * mean(B$y))) next
        if (abs(sum(B$w * hs * g)) < 1e-9 * sum(B$w * hs * B$y)) next
        T[[d$s]] <- g
      }
      if (length(T)) for (ix in names(ixn))
        O$rows("prog_gain", ixn[[ix]], ALL, names(T), lapply(T, function(g) A$iprog(g, B$y, ix, "transfer", hsize = hs, design = B$d)))
      for (s in names(T)) {
        g <- T[[s]]; l <- sprintf("%s, gain %d", s, Y)
        O$table("bian", "Gain of the scenario", l, A$bian(g, B$y, weight = B$w, partition = part, hsize = hs, design = B$d))
        O$curve("cprog", "Gain of the scenario (TR)", ALL, A$cprog(g, B$y, B$w, hs, type = "transfer", appr = "tr", n = n), s)
        O$curve("cprog", "Gain of the scenario (IR)", ALL, A$cprog(g, B$y, B$w, hs, type = "transfer", appr = "ir", n = n), s)
        if (!is.null(rg)) O$table("imbi", "Gain of the scenario", l, A$imbi(g, B$y, rg, B$w, hs, part))
      }
    }
    for (l in LD) {
      d <- D[[l]]; SS <- src(d)
      for (sn in names(SS)) {
        S <- SS[[sn]]
        if (sn == "Income sources") {
          for (ix in names(ixn))
            O$rows("prog_src", ixn[[ix]], l, names(S), lapply(S, function(v) A$iprog(v, d$y - v, ix, "transfer", hsize = hs, design = d$d)))
          for (k in names(S)) {
            O$curve("cprog", "Income sources (TR)", l, A$cprog(S[[k]], d$y - S[[k]], d$w, hs, type = "transfer", appr = "tr", n = n), k)
            O$curve("cprog", "Income sources (IR)", l, A$cprog(S[[k]], d$y - S[[k]], d$w, hs, type = "transfer", appr = "ir", n = n), k)
          }
        }
        for (k in names(S)) {
          O$table("bian", k, l, A$bian(S[[k]], d$y, weight = d$w, partition = part, hsize = hs, design = d$d))
          if (!is.null(rg)) O$table("imbi", k, l, A$imbi(S[[k]], d$y, rg, d$w, hs, part))
        }
      }
    }
    if (is.null(rg)) O$note("bian", "", "", "The marginal benefit incidence (imbi) needs regions; the household data of this country have none.")
  }

  m_tools <- function() {
    O$rows("imean", "National", ALL, LD, over(function(d) A$imean(d$y, hsize = hs, design = d$d)))
    C <- c("Extreme poor", "Poor", "Vulnerable", "Middle", "Upper")
    for (l in LD) {
      d <- D[[l]]
      for (gn in names(G)) O$table("imean", .dasp_upper(gn), l, A$imean(d$y, group = G[[gn]], hsize = hs, design = d$d))
      O$table("iprop", "Welfare class", l, A$iprop(C[findInterval(d$x / z, c(0.5, 1, 1.5, 3)) + 1L], value = C, hsize = hs, design = d$d))
      for (K in sort(unique(c(part, 10L)))) for (t in c("share", "cum"))
        O$table("quinsh", sprintf("%s, %d groups", if (t == "share") "Shares" else "Cumulated shares", K), l,
                A$quinsh(d$y, weight = d$w, partition = K, type = t, hsize = hs, design = d$d))
    }
  }

  m_multidimensional <- function() {
    adj <- zb / pl
    use <- names(.dasp_cons)[names(.dasp_cons) != "other" & share > 0]
    ck <- as.numeric(opt$cutoff_k)
    ed <- suppressWarnings(as.numeric(data$educ))
    he <- any(is.finite(ed))
    nu <- length(use)
    W <- if (he) c(1 / 3, rep(1 / 3 / nu, nu), 1 / 3) else c(0.5, rep(0.5 / nu, nu))
    cut <- unname(c(z, z * share[use], if (he) 6))
    O$note("af", "", "", paste0(sprintf(
      "Dimensions and cut-offs: welfare below the poverty line; consumption of %s below the poverty line times the mean budget share%s. ",
      paste(tolower(.dasp_cons[use]), collapse = ", "),
      if (he) "; no adult with 6 years of schooling (schooling does not change in the simulation)" else ""),
      sprintf("Weights: %s. A person is poor if the weighted share of deprivations is at least %g.",
              if (he) "one third each for welfare, consumption groups, schooling" else "one half for welfare, one half for the consumption groups", ck)))
    for (l in LD) {
      d <- D[[l]]
      X <- do.call(cbind, c(list(Welfare = d$x), lapply(d$cons[.dasp_cons[use]], function(v) v * adj), if (he) list(Schooling = ed)))
      t <- A$imdpov(X, cut, W, ck, hsize = hs, design = d$d)
      O$table("af", "National", l, t)
      O$table("af_dim", "National", l, t$contrib, rows = colnames(X), cols = c("Estimate", "STE"))
      if (!is.null(G[["by area"]])) O$table("af", "By area", l, A$imdpov(X, cut, W, ck, group = G[["by area"]], hsize = hs, design = d$d))
      O$table("moda", "National", l, A$imoda(X, cut, hsize = hs, design = d$d))
    }
    S <- over(function(d) do.call(cbind, src(d)[["Consumption groups"]]))
    M <- lapply(LD, function(l) A$imdi(S[[l]], weight = D[[l]]$w, hsize = hs, design = D[[l]]$d))
    O$rows("mdi", "National", ALL, LD, M, "Estimate")
    for (j in seq_along(LD)) O$table("mdi_dim", "National", LD[j], M[[j]]$contrib, rows = colnames(S[[j]]), cols = "Estimate")
    T <- list()
    for (l in LD) {
      d <- D[[l]]
      L <- A$clorenz(d$y, d$w, hs, n = 10)$data
      u <- A$ungroup(L$p[-1], L$curve[-1], 1000)
      O$curve("ungr", "National", l, A$clorenz(d$y, d$w, hs, n = n), "Simulated households")
      O$curve("ungr", "National", l, A$clorenz(u$y, u$weight, n = n), "Ungrouped from deciles")
      T[[l]] <- data.frame("Micro data" = A$igini(d$y, hsize = hs, design = d$d)$table$Estimate,
                           "Ungrouped" = A$igini(u$y, u$weight)$table$Estimate, check.names = FALSE)
    }
    O$rows("ungr_gini", "National", ALL, LD, T, c("Micro data", "Ungrouped"))
  }

  F <- list(m_inequality, m_poverty, m_curves, m_decomposition, m_dominance, m_polarization, m_propoor, m_targeting, m_elasticities,
            m_progressivity, m_tools, m_multidimensional)
  bad <- character(0)
  for (i in seq_along(F)) {
    nm <- .dasp_modules[i]
    if (!(nm %in% mods)) next
    t1 <- clock()
    e <- tryCatch({ suppressWarnings(F[[i]]()); NULL }, error = function(e) conditionMessage(e))     # one module must not stop the others
    if (!is.null(e)) bad <- c(bad, paste0(nm, ": ", e))
    say(if (is.null(e)) sprintf("  %-28s %.1f s", nm, clock() - t1) else sprintf("  %-28s FAILED: %s", nm, e), 0.05 + 0.85 * i / length(F))
  }
  info <- list(country = meta$country, tag = meta$tag, survey = meta$survey, tier = meta$tier, households = nrow(data), reference_year = by,
               year = Y, scenarios = sims, poverty_line = z, welfare_unit = meta$welfare_unit, failed = bad,
               options = stats::setNames(lapply(.dasp_optnames, function(k) opt[[k]]), .dasp_optnames),
               generated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"))
  R <- .dasp_frames(O)
  .dasp_write(folder, R)
  rep <- file.path(folder, sprintf("SDGSIM-DASP-%s.xlsx", meta$tag))
  e <- tryCatch({ .dasp_excel(rep, R, info); NULL }, error = function(e) conditionMessage(e))
  if (is.null(e)) info$report <- rep else say(paste("Excel report not written:", e), 0.98)
  info$seconds <- round(clock() - t0, 1)
  .dasp_text(file.path(folder, "dasp_info.json"), .dasp_json(info))
  k <- setdiff(names(info), "options")
  val <- vapply(k, function(q) {
    v <- info[[q]]
    if (q == "scenarios") paste(v, collapse = " ") else if (q == "failed") paste(v, collapse = "; ") else
      if (is.numeric(v)) .dasp_repr(v) else as.character(v)
  }, "")
  .dasp_text(file.path(folder, "dasp_info.csv"), paste0(paste(c("key", .dasp_q(k)), c("value", .dasp_q(val)), sep = ",", collapse = "\n"), "\n"))
  say(sprintf("distributive analysis: %d analyses, %d table values, %d curve points, %.0f s", length(O$used), nrow(R$tables), nrow(R$curves),
              clock() - t0), 1)
  .dasp_text(file.path(folder, "dasp_log.txt"), paste(log, collapse = "\n"))
  info
}

# ============================================================================================ output files
.dasp_num <- function(v) { r <- sprintf("%.10g", v); r[!is.finite(v)] <- ""; r }
.dasp_q <- function(s) {
  i <- grepl("[\",\r\n]", s)
  s[i] <- paste0("\"", gsub("\"", "\"\"", s[i], fixed = TRUE), "\"")
  s
}

#' The collected results as data frames
.dasp_frames <- function(O) {
  long <- function(L, n, fixed, vec) {
    k <- if (length(L)) vapply(L, function(q) length(q[[vec[1]]]), 0L) else integer(0)
    r <- c(lapply(stats::setNames(fixed, fixed), function(f) rep(vapply(L, function(q) as.character(q[[f]]), ""), k)),
           lapply(stats::setNames(vec, vec), function(f) unlist(lapply(L, `[[`, f), use.names = FALSE)))
    r <- lapply(r, function(x) if (is.null(x)) character(0) else x)
    as.data.frame(r[n], stringsAsFactors = FALSE)
  }
  nt <- c("id", "variant", "dist", "text")
  N <- if (length(O$notes)) as.data.frame(do.call(rbind, O$notes), stringsAsFactors = FALSE) else
    stats::setNames(data.frame(character(0), character(0), character(0), character(0)), nt)
  C <- .dasp_catalog()
  list(index = C[C$id %in% O$used, ], notes = N[nt],
       tables = long(O$tables, c("id", "variant", "dist", "row", "col", "value"), c("id", "variant", "dist"), c("row", "col", "value")),
       curves = long(O$curves, c("id", "variant", "dist", "series", "x", "y", "lb", "ub"), c("id", "variant", "dist", "series"), c("x", "y", "lb", "ub")))
}

# text file with the line ends of the system
.dasp_text <- function(path, text) {
  h <- file(path, "w")
  on.exit(close(h))
  writeLines(enc2utf8(text), h, sep = "", useBytes = TRUE)
}

.dasp_csv <- function(path, d) {
  h <- file(path, "wb")
  on.exit(close(h))
  rows <- do.call(paste, c(unname(lapply(d, function(x) if (is.numeric(x)) .dasp_num(x) else .dasp_q(enc2utf8(as.character(x))))), sep = ","))
  writeLines(c(paste(names(d), collapse = ","), if (nrow(d)) rows), h, sep = "\n", useBytes = TRUE)
}

.dasp_write <- function(folder, R) for (k in c("index", "tables", "curves", "notes")) .dasp_csv(file.path(folder, sprintf("dasp_%s.csv", k)), R[[k]])

# number as Python writes it (shortest text that gives the same number)
.dasp_repr <- function(v) {
  if (is.integer(v)) return(sprintf("%d", v))
  for (d in 15:17) { s <- sprintf(paste0("%.", d, "g"), v); if (as.numeric(s) == v) break }
  if (grepl("^-?[0-9]+$", s)) paste0(s, ".0") else s
}

.dasp_json <- function(x, ind = "", name = "") {
  str <- function(s) {
    u <- utf8ToInt(enc2utf8(s))
    if (any(u > 65535)) u <- unlist(lapply(u, function(c) if (c > 65535) c(55296 + (c - 65536) %/% 1024, 56320 + (c - 65536) %% 1024) else c))
    p <- vapply(u, function(c) if (c == 34) "\\\"" else if (c == 92) "\\\\" else if (c == 10) "\\n" else if (c == 13) "\\r" else if (c == 9) "\\t" else
      if (c < 32 || c > 126) sprintf("\\u%04x", as.integer(c)) else intToUtf8(c), "")
    paste0("\"", paste(p, collapse = ""), "\"")
  }
  if (is.null(x)) return("null")
  i2 <- paste0(ind, " ")
  if (is.list(x)) {
    q <- vapply(names(x), function(k) paste0(i2, str(k), ": ", .dasp_json(x[[k]], i2, k)), "")
    return(paste0("{\n", paste(q, collapse = ",\n"), "\n", ind, "}"))
  }
  one <- function(v) if (is.logical(v)) (if (is.na(v)) "null" else if (v) "true" else "false") else if (is.numeric(v)) .dasp_repr(v) else str(v)
  if (length(x) != 1 || name %in% c("scenarios", "modules", "failed", "epsilon", "theta", "der_alpha")) {
    if (!length(x)) return("[]")
    return(paste0("[\n", paste0(i2, vapply(seq_along(x), function(j) one(x[j]), ""), collapse = ",\n"), "\n", ind, "]"))
  }
  one(x)
}

# ============================================================================================ Excel report
.dasp_excel <- function(path, R, info) {
  wb <- openxlsx::createWorkbook()
  style <- openxlsx::createStyle
  hd <- style(fgFill = "#1F3864", fontColour = "#FFFFFF", textDecoration = "bold")
  bf <- style(textDecoration = "bold")
  put <- function(s, x, row, col = 1) openxlsx::writeData(wb, s, x, startRow = row, startCol = col, colNames = FALSE)
  openxlsx::addWorksheet(wb, "Contents")
  put("Contents", "SDGSIM - distributive analysis (DASP)", 1)
  openxlsx::addStyle(wb, "Contents", style(textDecoration = "bold", fontSize = 14), 1, 1)
  ks <- c("country", "tag", "survey", "tier", "households", "reference_year", "year", "poverty_line", "welfare_unit", "generated")
  put("Contents", data.frame(c(gsub("_", " ", ks), "scenarios")), 2)
  for (j in seq_along(ks)) put("Contents", info[[ks[j]]], 1 + j, 2)
  put("Contents", paste(info$scenarios, collapse = ", "), 12, 2)
  put("Contents", "The charts of the tables and curves are in the application.", 13)
  put("Contents", as.data.frame(t(c("Sheet", "Module", "DASP command", "Analysis", "Note"))), 14)
  openxlsx::addStyle(wb, "Contents", hd, 14, 1:5)
  openxlsx::setColWidths(wb, "Contents", 1:5, c(14, 26, 34, 64, 100))
  ix <- R$index
  if (nrow(ix)) put("Contents", ix[c("module", "command", "title", "note")], 15, 2)
  nkey <- paste(R$notes$id, R$notes$variant, R$notes$dist, sep = "\r")
  tab <- split(R$tables, factor(R$tables$id, levels = ix$id))
  cur <- split(R$curves, factor(R$curves$id, levels = ix$id))
  for (j in seq_len(nrow(ix))) {
    i <- ix$id[j]; curve <- ix$kind[j] == "curve"
    openxlsx::writeFormula(wb, "Contents", sprintf("HYPERLINK(\"#'%s'!A1\", \"%s\")", i, i), startRow = 14 + j, startCol = 1)
    openxlsx::addWorksheet(wb, i)
    openxlsx::setColWidths(wb, i, 1, 44)
    txt <- c(ix$title[j], paste0("DASP: ", ix$command[j], if (nzchar(ix$note[j])) paste0("   ", ix$note[j])), R$notes$text[nkey == paste(i, "", "", sep = "\r")])
    txr <- seq_along(txt)
    at <- length(txt) + 2
    bold <- hr <- hc <- integer(0); body <- heads <- list()
    d <- if (curve) cur[[i]] else tab[[i]]
    key <- paste(d$variant, d$dist, sep = "\r")
    for (k in unique(key)) {
      q <- d[key == k, ]
      r <- if (curve) q$x else q$row
      ur <- unique(r); ri <- match(r, ur); sq <- seq_along(r)
      if (curve) {
        b <- is.finite(q$lb)
        ri <- c(ri, ri[b], ri[b]); cl <- c(q$series, rep("LB", sum(b)), rep("UB", sum(b))); v <- c(q$y, q$lb[b], q$ub[b])
        sq <- c(sq, sq[b] + 0.3, sq[b] + 0.6)
      } else { cl <- q$col; v <- q$value }
      o <- order(sq); ri <- ri[o]; cl <- cl[o]; v <- v[o]
      cols <- unique(cl[order(ri)])
      m <- matrix(NA_real_, length(ur), length(cols))
      v[!is.finite(v)] <- NA
      m[cbind(ri, match(cl, cols))] <- v
      nt <- R$notes$text[nkey == paste(i, k, sep = "\r")]
      txt <- c(txt, sprintf("%s  |  %s", q$variant[1], q$dist[1]), nt)
      txr <- c(txr, at + 0:length(nt))
      bold <- c(bold, at)
      at <- at + 1 + length(nt)
      txt <- c(txt, if (curve) ix$xlab[j] else ""); txr <- c(txr, at)
      heads[[length(heads) + 1L]] <- list(at, cols)
      hr <- c(hr, rep(at, length(cols) + 1)); hc <- c(hc, 1:(length(cols) + 1))
      if (!curve) { txt <- c(txt, ur); txr <- c(txr, at + seq_along(ur)) }
      body[[length(body) + 1L]] <- list(at + seq_along(ur), if (curve) cbind(ur, m) else m)
      at <- at + length(ur) + 2
    }
    # all numbers in one call, then the texts (a call of writeData is slow)
    if (length(body)) {
      M <- matrix(NA_real_, at - 2, max(vapply(body, function(b) ncol(b[[2]]), 0L)))
      for (b in body) M[b[[1]], seq_len(ncol(b[[2]]))] <- b[[2]]
      put(i, as.data.frame(M), 1, if (curve) 1 else 2)
    }
    for (h in heads) put(i, as.data.frame(t(h[[2]])), h[[1]], 2)
    if (!curve) { x <- rep(NA_character_, max(txr)); x[txr] <- txt; put(i, data.frame(x), 1) } else for (g in split(seq_along(txr), cumsum(c(1, diff(txr) != 1)))) put(i, data.frame(txt[g]), txr[g[1]])
    openxlsx::addStyle(wb, i, style(textDecoration = "bold", fontSize = 13), 1, 1)
    if (length(bold)) openxlsx::addStyle(wb, i, bf, bold, 1)
    if (length(hr)) openxlsx::addStyle(wb, i, hd, hr, hc)
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}
