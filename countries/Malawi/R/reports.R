# Report tables (macro, meso, gov, sdg, education, poverty, labour, solve, microlink) computed from the solution
# levels. Monetary values in base-year US$ million (SAM units; the scaling factor scaling0('sam') is removed),
# people in the units of the population data (thousands), rates in %, prices and quantities as indices (base = 100).

.ind <- function(...) { x <- list(...); data.frame(indicator = vapply(x, `[`, "", 1), label = vapply(x, `[`, "", 2),
                                                   unit = vapply(x, `[`, "", 3), group = vapply(x, `[`, "", 4), stringsAsFactors = FALSE) }
.IND <- list(
  macro = .ind(c("gdp_real", "Real GDP (market prices)", "base-year US$ mn", "GDP"), c("gdp_growth", "Real GDP growth", "%", "GDP"),
               c("gdp_growth_target", "GDP growth target (gdpgrw)", "%", "GDP"), c("gdp_fc_real", "Real GDP at factor cost", "base-year US$ mn", "GDP"),
               c("gdp_per_capita", "Real GDP per capita", "base-year US$", "GDP"), c("gdp_nominal", "Nominal GDP", "US$ mn", "GDP"),
               c("cons_real", "Household consumption", "base-year US$ mn", "Demand"), c("gov_cons", "Government consumption", "base-year US$ mn", "Demand"),
               c("inv_real", "Fixed investment", "base-year US$ mn", "Demand"), c("absorption", "Absorption", "base-year US$ mn", "Demand"),
               c("exports", "Exports", "base-year US$ mn", "Trade"), c("imports", "Imports", "base-year US$ mn", "Trade"),
               c("exr", "Exchange rate", "index", "Prices"), c("exr_real", "Real exchange rate (EXR/DPI)", "index", "Prices"),
               c("cpi", "Consumer price index", "index", "Prices"), c("dpi", "Domestic producer price index", "index", "Prices"),
               c("tfp_avg", "Average TFP (VA-weighted)", "index", "Productivity"),
               c("unemployment", "Unemployment rate (labour)", "%", "Labour"), c("labour_supply", "Labour supply", "'000", "Labour"),
               c("population", "Population", "'000", "Population"), c("gov_rev_gdp", "Government revenue", "% of GDP", "Government"),
               c("gov_spend_gdp", "Government spending (current + investment)", "% of GDP", "Government"),
               c("gov_deficit_gdp", "Government deficit", "% of GDP", "Government"),
               c("gov_borrowing_gdp", "Government net borrowing (domestic + foreign)", "% of GDP", "Government"),
               c("inv_gdp", "Fixed investment", "% of GDP", "Demand"), c("foreign_savings_gdp", "Foreign savings", "% of GDP", "Trade")),
  meso = .ind(c("output", "Output", "base-year US$ mn", "activity"), c("va", "Value added", "base-year US$ mn", "activity"),
              c("employment", "Labour employment", "'000", "activity"), c("price", "Price", "index", "activity"), c("tfp", "TFP", "index", "activity"),
              c("exports", "Exports", "base-year US$ mn", "commodity"), c("imports", "Imports", "base-year US$ mn", "commodity"),
              c("consumption", "Household consumption", "base-year US$ mn", "commodity"),
              c("gov_consumption", "Government consumption", "base-year US$ mn", "commodity"),
              c("wage", "Wage", "index", "factor"), c("income", "Income", "US$ mn", "factor/household/institution"),
              c("consumption_pc", "Consumption per capita", "base-year US$", "household"), c("population", "Population", "'000", "household")),
  gov = .ind(c("revenue_gdp", "Revenue", "% of GDP", "Government"), c("spending_gdp", "Spending", "% of GDP", "Government"),
             c("deficit_gdp", "Deficit", "% of GDP", "Government"), c("borrowing_gdp", "Net borrowing", "% of GDP", "Government"),
             c("consumption", "Consumption", "base-year US$ mn", "Government"), c("investment", "Investment", "base-year US$ mn", "Government"),
             c("tdomscal", "Domestic tax scaling (TDOMSCAL)", "", "Government")),
  sdg = .ind(c("u5mr", "Under-five mortality", "per 1000 live births", "SDG 3"), c("matmr", "Maternal mortality", "per 100000 live births", "SDG 3"),
             c("watar", "Access to safe water", "% of population", "SDG 6"), c("sanar", "Access to basic sanitation", "% of population", "SDG 6"),
             c("p0", "Poverty headcount", "%", "SDG 1")),
  education = .ind(c("enrolment", "Enrolment", "'000", "SDG 4"), c("gross_enrolment", "Gross enrolment rate", "%", "SDG 4"),
                   c("entry_rate", "Net intake rate (grade 1)", "%", "SDG 4"), c("promotion_rate", "Promotion rate", "%", "SDG 4"),
                   c("repetition_rate", "Repetition rate", "%", "SDG 4"), c("dropout_rate", "Dropout rate", "%", "SDG 4"),
                   c("continuation_rate", "Continuation from previous cycle", "%", "SDG 4"), c("completion_rate", "Cohort completion rate", "%", "SDG 4"),
                   c("graduates", "Graduates", "'000", "SDG 4"), c("quality", "Educational quality", "index", "SDG 4")),
  poverty = .ind(c("p0", "Poverty headcount", "%", "Poverty"), c("p1", "Poverty gap", "%", "Poverty"),
                 c("gini", "Gini coefficient", "index", "Inequality"), c("consumption_pc", "Real consumption per capita", "base-year US$", "Poverty")),
  labour = .ind(c("labour_supply", "Labour supply", "'000", "Labour"), c("employment", "Employment", "'000", "Labour"),
                c("unemployment_rate", "Unemployment rate", "%", "Labour"), c("wage", "Wage", "index", "Labour")),
  solve = .ind(c("status", "Solve status", "", "Solve"), c("iterations", "Iterations", "", "Solve"), c("residual", "Max residual", "", "Solve"),
               c("seconds", "Solve time", "s", "Solve")))

#' catalogue of the indicators of a result table
indicators <- function(table) { d <- .IND[[as.character(table)]]; if (is.null(d)) .ind()[0, ] else d }

#' row accumulator: add(...) appends a row (named values); df() returns the data frame
.acc <- function(cols) {
  e <- new.env(); e$l <- lapply(cols, function(x) vector(if (x == "n") "numeric" else if (x == "i") "integer" else "character", 0)); e$n <- 0L
  nm <- names(cols); e$buf <- vector("list", 256L); e$nb <- 0L
  list(add = function(...) { e$nb <- e$nb + 1L; if (e$nb > length(e$buf)) length(e$buf) <- 2L * length(e$buf); e$buf[[e$nb]] <- list(...) },
       df = function() {
         b <- e$buf[seq_len(e$nb)]
         out <- lapply(seq_along(nm), function(j) { v <- unlist(lapply(b, `[[`, j), use.names = FALSE)
           if (cols[[j]] == "n") as.numeric(v) else if (cols[[j]] == "i") as.integer(v) else as.character(v) })
         names(out) <- nm
         as.data.frame(out, stringsAsFactors = FALSE)
       })
}

.AGEGRP <- c(cedup1 = "agep", cedus = "ages", cedut = "aget")

#' all report tables of one scenario run. Returns named list of data frames.
report_tables <- function(scen, R, years, infos, PC, gdptarget = FALSE) {
  C <- R$C; L <- R$L; P <- R$P
  l <- function(n, ...) lev(L, n, pk(...))
  ssam <- pg(C$scaling0, "sam"); slab <- pg(C$scaling0, "qlab")
  if (ssam == 0) ssam <- 1; if (slab == 0) slab <- 1
  mac <- .acc(c(scenario = "s", year = "i", indicator = "s", value = "n"))
  mes <- .acc(c(scenario = "s", year = "i", group = "s", item = "s", indicator = "s", value = "n"))
  gov <- .acc(c(scenario = "s", year = "i", indicator = "s", value = "n"))
  sdg <- .acc(c(scenario = "s", year = "i", indicator = "s", value = "n"))
  edu <- .acc(c(scenario = "s", year = "i", cycle = "s", indicator = "s", value = "n"))
  pov <- .acc(c(scenario = "s", year = "i", household = "s", indicator = "s", value = "n"))
  lab <- .acc(c(scenario = "s", year = "i", factor = "s", indicator = "s", value = "n"))
  lnk <- .acc(c(scenario = "s", year = "i", var = "s", item = "s", value = "n"))
  labf <- C$flab[C$flab %in% C$fvafn]
  va00 <- ssum(C$a, function(aa) pg(C$pva00, aa) * pg(C$qva00, aa))
  prevgdp <- NA
  for (t in years) {
    y <- as.integer(t)
    m <- function(ind, v) mac$add(scen, y, ind, v)
    gdp <- l("GDPREAL", t) / ssam
    m("gdp_real", gdp)
    m("gdp_growth", if (is.na(prevgdp)) 0 else 100 * (gdp / prevgdp - 1))
    if (gdptarget) m("gdp_growth_target", if (t == C$tmin) 0 else 100 * pg(C$gdpgrw, t))
    prevgdp <- gdp
    m("gdp_fc_real", l("GDPREALFC", t) / ssam)
    gdpn <- l("GDPNOM", t)
    m("gdp_nominal", gdpn / ssam)
    cons <- ssum(C$c, function(cc) ssum(C$h, function(h) pg(C$pq00, cc) * l("QH", cc, h, t))) / ssam
    gcons <- ssum(C$c, function(cc) pg(C$pq00, cc) * l("QG", cc, t)) / ssam
    inv <- ssum(C$c, function(cc) ssum(C$inv, function(iv) pg(C$pq00, cc) * l("QINV", cc, iv, t))) / ssam
    dst <- ssum(C$c, function(cc) pg(C$pq00, cc) * (pg(P$qdstg, cc, t) + l("NGOVPAYSCAL", "dstkngov", t) * pg(P$qdstdng, cc, t))) / ssam
    ex <- ssum(C$c, function(cc) pg(C$pwe00, cc) * l("QE", cc, t)) * C$exr00 / ssam
    im <- ssum(C$c, function(cc) pg(C$pwm00, cc) * l("QM", cc, t)) * C$exr00 / ssam
    m("cons_real", cons); m("gov_cons", gcons); m("inv_real", inv); m("absorption", cons + gcons + inv + dst)
    m("exports", ex); m("imports", im)
    m("exr", 100 * l("EXR", t)); m("cpi", 100 * l("CPI", t)); m("dpi", 100 * l("DPI", t) / C$dpi00)
    m("exr_real", 100 * l("EXR", t) / (l("DPI", t) / C$dpi00))
    m("tfp_avg", 100 * ssum(C$a, function(aa) if (pg(C$alphava00, aa) == 0) 0 else pg(C$pva00, aa) * pg(C$qva00, aa) * l("ALPHAVA", aa, t) / pg(C$alphava00, aa)) / va00)
    lsup <- ssum(labf, function(ff) ssum(C$ins, function(i) l("QFINS", i, ff, t)))
    unemp <- ssum(labf, function(ff) l("UERAT", ff, t) * ssum(C$ins, function(i) l("QFINS", i, ff, t)))
    m("unemployment", if (lsup == 0) 0 else 100 * unemp / lsup)
    m("labour_supply", lsup / slab)
    popt <- l("POP", "total", t) / slab
    m("population", popt)
    m("gdp_per_capita", gdp / popt * 1000)
    govinv <- ssum(C$fcap, function(ff) ssum(C$insgov, function(g) l("PK", ff, t) * l("DKINS", g, ff, t)))
    m("gov_rev_gdp", 100 * l("YG", t) / gdpn)
    m("gov_spend_gdp", 100 * (l("EG", t) + govinv) / gdpn)
    m("gov_deficit_gdp", 100 * (l("EG", t) + govinv - l("YG", t)) / gdpn)
    borrow <- l("NDFG", t) + l("NFFG", t) * l("EXR", t)
    m("gov_borrowing_gdp", 100 * borrow / gdpn)
    invn <- ssum(C$c, function(cc) ssum(C$inv, function(iv) l("PQ", cc, t) * l("QINV", cc, iv, t)))
    m("inv_gdp", 100 * invn / gdpn)
    m("foreign_savings_gdp", 100 * l("FSAV", t) * l("EXR", t) / gdpn)
    g <- function(ind, v) gov$add(scen, y, ind, v)
    g("revenue_gdp", 100 * l("YG", t) / gdpn); g("spending_gdp", 100 * (l("EG", t) + govinv) / gdpn)
    g("deficit_gdp", 100 * (l("EG", t) + govinv - l("YG", t)) / gdpn); g("borrowing_gdp", 100 * borrow / gdpn)
    g("consumption", gcons)
    g("investment", ssum(C$fcap, function(ff) ssum(C$insgov, function(gg) pg(C$pk00, ff) * l("DKINS", gg, ff, t))) / ssam)
    g("tdomscal", l("TDOMSCAL", t))
    for (x in C$acgovrec) if (pg(C$govrec00, x) != 0) g(paste0("rec_", x, "_gdp"), 100 * l("GOVREC", x, t) / gdpn)
    for (x in C$acgovspnd) if (pg(C$govspnd00, x) != 0) g(paste0("spnd_", x, "_gdp"), 100 * l("GOVSPND", x, t) / gdpn)
    me <- function(gr, it, ind, v) mes$add(scen, y, gr, it, ind, v)
    for (aa in C$a) {
      me("activity", aa, "output", pg(C$pa00, aa) * l("QA", aa, t) / ssam)
      me("activity", aa, "va", pg(C$pva00, aa) * l("QVA", aa, t) / ssam)
      me("activity", aa, "employment", ssum(labf, function(ff) l("QF", ff, aa, t)) / slab)
      me("activity", aa, "price", 100 * l("PA", aa, t))
      if (pg(C$alphava00, aa) != 0) me("activity", aa, "tfp", 100 * l("ALPHAVA", aa, t) / pg(C$alphava00, aa))
    }
    for (cc in C$c) {
      if (cc %in% C$ce) me("commodity", cc, "exports", pg(C$pwe00, cc) * l("QE", cc, t) * C$exr00 / ssam)
      if (cc %in% C$cm) me("commodity", cc, "imports", pg(C$pwm00, cc) * l("QM", cc, t) * C$exr00 / ssam)
      if (pg(C$pq00, cc) != 0) me("commodity", cc, "price", 100 * l("PQ", cc, t) / pg(C$pq00, cc))
      me("commodity", cc, "consumption", ssum(C$h, function(h) pg(C$pq00, cc) * l("QH", cc, h, t)) / ssam)
      if (pg(C$qg00, cc) != 0) me("commodity", cc, "gov_consumption", pg(C$pq00, cc) * l("QG", cc, t) / ssam)
    }
    for (ff in C$f) {
      if (!(ff %in% C$fvafn)) next
      me("factor", ff, "wage", 100 * l("WF", ff, t) / pg(C$wf00, ff))
      me("factor", ff, "employment", ssum(C$a, function(aa) l("QF", ff, aa, t)) / (if (ff %in% C$flab) slab else ssam))
      me("factor", ff, "income", l("YF", ff, t) / ssam)
    }
    for (h in C$h) {
      me("household", h, "income", l("YI", h, t) / ssam)
      me("household", h, "consumption", l("EH", h, t) / l("CPI", t) / ssam)
      me("household", h, "consumption_pc", (l("EH", h, t) / l("CPI", t) / ssam) / (l("POP", h, t) / slab) * 1000)
      me("household", h, "population", l("POP", h, t) / slab)
    }
    me("institution", "gov", "income", l("YG", t) / ssam)
    for (s in C$sdgstd) sdg$add(scen, y, s, l("SDGVAL", s, t))
    if (isTRUE(C$sdgmodel)) for (cc in C$cedu) {
      cyc <- if (cc %in% C$cedup1) "primary" else if (cc %in% C$cedus) "secondary" else if (cc %in% C$cedut) "tertiary" else cc
      e <- function(ind, v) edu$add(scen, y, cyc, ind, v)
      grs <- C$grd[vapply(C$grd, function(gx) thas(C$mcedugrd, cc, gx), TRUE)]
      enr <- ssum(grs, function(gx) l("QENR", cc, gx, t))
      e("enrolment", enr / slab)
      agk <- if (cc %in% C$cedup1) "cedup1" else if (cc %in% C$cedus) "cedus" else "cedut"
      pa <- lev(R$L0, "POP", pk(.AGEGRP[[agk]], t)); if (pa == 0) pa <- pg(C$pop0, .AGEGRP[[agk]], t)
      if (pa != 0) e("gross_enrolment", 100 * enr / pa)
      if (cc %in% C$cedup1) e("entry_rate", 100 * l("SHREDU", "neting1", cc, t))
      e("promotion_rate", 100 * l("SHREDU", "prom", cc, t))
      e("repetition_rate", 100 * l("SHREDU", "rep", cc, t))
      e("dropout_rate", 100 * l("SHREDU", "dropout", cc, t))
      if (pg(C$shredu00, "grdcont", cc) != 0) e("continuation_rate", 100 * l("SHREDU", "grdcont", cc, t))
      e("completion_rate", 100 * l("SHREDU", "prom", cc, t)^pg(C$yrcyc, cc) * (if (cc %in% C$cedup1) l("SHREDU", "neting1", cc, t) else 1))
      gmax <- grs[vapply(grs, function(gx) thas(C$mcedugrdmax, cc, gx), TRUE)]
      e("graduates", ssum(gmax, function(gx) l("SHREDU", "prom", cc, t) * l("QENR", cc, gx, t)) / slab)
      e("quality", 100 * l("EDUQUAL", cc, t))
    }
    for (ff in labf) {
      ls_ <- ssum(C$ins, function(i) l("QFINS", i, ff, t))
      lab$add(scen, y, ff, "labour_supply", ls_ / slab)
      lab$add(scen, y, ff, "employment", ssum(C$a, function(aa) l("QF", ff, aa, t)) / slab)
      lab$add(scen, y, ff, "unemployment_rate", 100 * l("UERAT", ff, t))
      lab$add(scen, y, ff, "wage", 100 * l("WF", ff, t) / pg(C$wf00, ff))
    }
    lab$add(scen, y, "total", "labour_supply", lsup / slab)
    lab$add(scen, y, "total", "unemployment_rate", if (lsup == 0) 0 else 100 * unemp / lsup)
    microlink_rows(lnk, C, L, scen, t, labf)
  }
  pv <- poverty_indicators(C, L, PC, years)
  if (!is.null(pv)) for (i in seq_len(nrow(pv))) {
    pov$add(scen, pv$year[i], pv$household[i], pv$indicator[i], pv$value[i])
    if (pv$household[i] == "total" && pv$indicator[i] == "p0") sdg$add(scen, pv$year[i], "p0", pv$value[i])
  }
  sd <- sdg$df(); sd <- sd[order(sd$year), , drop = FALSE]
  sol <- data.frame(scenario = rep(scen, nrow(infos)), year = as.integer(infos$year), status = infos$status,
                    iterations = as.integer(infos$iterations), residual = infos$residual, seconds = infos$seconds, stringsAsFactors = FALSE)
  list(macro = mac$df(), meso = mes$df(), gov = gov$df(), sdg = sd, education = edu$df(), poverty = pov$df(), labour = lab$df(),
       solve = sol, microlink = lnk$df())
}

.INFORMAL <- c("food", "text", "wood", "omnf", "cons", "trad", "hotl", "tran", "osrv", "furn", "prfd", "prgr",
               "prfi", "meat", "bvtb", "oman", "csrv")
#' informal non-farm activities (small-scale manufacturing, construction, trade, hotels, transport, other services)
informal_activities <- function(C) C$a[sub("^a-", "", C$a) %in% .INFORMAL]

#' CGE variables used by the microsimulation (levels in model units)
microlink_rows <- function(lnk, C, L, scen, t, labf) {
  y <- as.integer(t)
  l <- function(n, ...) lev(L, n, pk(...))
  p <- function(v, it, x) lnk$add(scen, y, v, it, x)
  agr <- C$a[C$a %in% C$aagr]
  inf <- informal_activities(C)
  for (h in C$h) {
    p("pop", h, l("POP", h, t)); p("yi", h, l("YI", h, t))
    p("ylab", h, ssum(labf, function(ff) l("YIF", h, ff, t)))
    p("cons_pc", h, l("EH", h, t) / l("CPI", t) / l("POP", h, t))
  }
  for (ff in labf) {
    q <- ssum(C$a, function(aa) l("QF", ff, aa, t))
    p("wage", ff, if (q == 0) 0 else ssum(C$a, function(aa) l("WF", ff, t) * l("WFDIST", ff, aa, t) * l("QF", ff, aa, t)) / q)
    p("emp_ag", ff, ssum(agr, function(aa) l("QF", ff, aa, t)))
    p("emp_nag", ff, q - ssum(agr, function(aa) l("QF", ff, aa, t)))
  }
  vapw <- function(as) { n <- ssum(as, function(aa) ssum(labf, function(ff) l("QF", ff, aa, t))); if (n == 0) NaN else ssum(as, function(aa) l("PVA", aa, t) * l("QVA", aa, t)) / n }
  p("va_farm", "", vapw(agr)); p("va_se", "", vapw(inf))
  for (cc in C$c) {
    p("pq", cc, l("PQ", cc, t))
    for (h in C$h) { q <- l("QH", cc, h, t); if (q != 0) p("qh", paste(cc, h, sep = "|"), q) }
  }
  p("cpi", "", l("CPI", t))
  invisible(NULL)
}
