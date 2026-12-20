# SDGSIM input workbooks for an African country: <iso>-general-data.xlsx and <iso>-sdg-data.xlsx.
# R port of builder/workbooks.py. The non-SAM model labels of the Sierra Leone dataset (gdxdump of
# sln-general-data.gdx, symbol ac) are stored in builder/data/sl_labels.txt (no GAMS needed).

gdx_labels <- function() readLines(file.path(BUILDER_DIR, "data", "sl_labels.txt"), warn = FALSE)

build_general <- function(ctx, N, priv) {
  W <- new_wb("general", sprintf("%s 2017", ctx$name))
  R <- sam_rows(N); Cc <- sam_cols(N)
  inN <- function(r, c) !is.na(N[sam_key(r, c)])
  cls <- SCLASS[priv]
  agr <- priv[cls == "agr"]; ind <- priv[cls %in% c("min", "man", "util", "cons")]
  man <- priv[cls == "man"]; mins <- priv[cls == "min"]
  sern <- priv[!priv %in% agr & !priv %in% ind]
  privx <- c(priv, "edung", "healthng"); privx <- privx[inN(paste0("a-", privx), paste0("c-", privx))]
  sern <- c(sern[sern %in% privx], c("edung", "healthng")[c("edung", "healthng") %in% privx])
  gov <- GOV[inN(paste0("a-", GOV), paste0("c-", GOV))]
  A <- c(paste0("a-", privx), paste0("a-", gov))
  Cset <- unique(c(R[startsWith(R, "c-")], Cc[startsWith(Cc, "c-")]))
  cA <- paste0("c-", substring(A, 3))
  C <- c(cA, sort(Cset[!Cset %in% cA], method = "radix"))
  F_lab <- c("f-labn", "f-labs", "f-labt"); F_gcap <- paste0("f-cap", gov)
  F <- c(F_lab, "f-lab", "f-capprv", F_gcap, "f-land")
  INV <- c("inv-prv", paste0("inv-", gov))
  extra <- c("total", "ngov", "hhd", "ageg1", "agelabent", "agelab", "agep", "ages", "aget", "ageplast", "ageslast", "agetlast",
             "trngovgov", "subcomz", "trrowgov", "trgovrow", "trgovngov", "ndfgov", "nffgov", "trngovrow", "trfacrow", "nffngov",
             "fdiz", "dkngov", "mps", "tins", "uerat", "cpi", "approach", "welfareindex", "p0", "gini", "group", "numobs",
             "tfplagtrd", "shrdkgov", "prodelasva", "prodelasva2", "grwexpeclag", "gdppcdol", "exr00dol", "netprfrat", "sam", "qlab",
             "sigmat", "sigmaq", "marg-m", "marg-e", "gov", "row",
             "prmngr", "u5mr", "matmr", "watar", "sanar", "dummy", "qhpc", "edu-qual", "wage-prem", "goal", "baseyr", "1990",
             "neting1", "prom", "grdcont", "rep", "dropout", "grdexit", "grd1", "grd2", "grd3", "grd4", "grd5", "grd6")
  ac <- unique(c(A, C, F, "h-rur", "h-urb", "gov", "row", "tax-com", "tax-imp", "tax-act", "tax-exp", "tax-dir", "marg-d",
                 "cap-ngov", "cap-gov", "cap-row", INV, "dstk", extra))
  acc <- sort(unique(c(R, Cc)), method = "radix")
  ac <- c(ac, acc[!acc %in% ac])
  for (x in gdx_labels()) if (!x %in% ac && !grepl("^(a-|c-|f-lab-|f-cap|inv-)", x)) ac <- c(ac, x)
  # ---- time sets
  s <- W$sym("t11", "set", "t11", "all years (incl. years before the simulation period)", "model template"); for (y in T11) s$add(y)
  s <- W$sym("t1", "set", "t11", "all potential years for model simulations", "model template"); for (y in YEARS) s$add(y)
  s <- W$sym("t2", "set", "t1", "auxiliary time set identical to t as defined initially", "model template"); for (y in BASE:ctx$t2end) s$add(y)
  s <- W$sym("tminrep", "set", "t1", "first year in standard reports", "set to 2022 (assumption)", TRUE); s$add("2022")
  s <- W$sym("tmaxrep", "set", "t1", "last year in standard reports", "set to 2030 (assumption)", TRUE); s$add("2030")
  s <- W$sym("tpovdata", "set", "t1", "year of the poverty data", "survey / WDI"); s$add(ctx$povyear)
  s <- W$sym("ac", "set", "*", "global set: SAM accounts and model labels", "GTAP 11b SAM restructured + SDGSIM labels"); for (a in ac) s$add(a)
  sset <- function(name, items, desc, dom = "ac", src = "GTAP 11b SAM restructured") { s <- W$sym(name, "set", dom, desc, src); for (x in items) s$add(x); s }
  sset("a", A, "activities")
  sset("aprv", paste0("a-", privx), "private activities")
  sset("aagr", paste0("a-", agr), "agricultural activities (report set)", "a")
  sset("aind", paste0("a-", ind), "industrial activities (report set)", "a")
  sset("aindmin", paste0("a-", mins), "mining (report set)", "a")
  sset("aindman", paste0("a-", man), "manufacturing (report set)", "a")
  sset("asernongov", paste0("a-", sern), "non-government services (report set)", "a")
  sset("c", C, "commodities")
  k <- substring(C, 3)
  sset("cagr", C[k %in% agr], "agricultural commodities (report set)", "c")
  sset("cind", C[k %in% ind], "industrial commodities (report set)", "c")
  sset("cindmin", C[k %in% mins], "mining commodities (report set)", "c")
  sset("cindman", C[k %in% man], "manufactured commodities (report set)", "c")
  sset("csernongov", C[k %in% sern], "non-government services (report set)", "c")
  sset("f", F, "factors")
  sset("flab", c(F_lab, "f-lab"), "labour (by highest education cycle completed) and the labour aggregate", "f")
  sset("fcap", c("f-capprv", F_gcap), "capital", "f")
  sset("fcapgov", F_gcap, "government capital", "f")
  sset("fcapgovinf2", F_gcap, "government capital (infrastructure-type treatment)", "f")
  sset("ins", c("h-rur", "h-urb", "gov", "row"), "institutions")
  sset("h", c("h-rur", "h-urb"), "households (rural / urban)", "ins")
  sset("hrur", "h-rur", "rural households", "h")
  sset("insgov", "gov", "government", "ins")
  sset("insngov", "ngov", "non-government (aggregate)", "ac")
  sset("insrow", "row", "rest of the world", "ins")
  sset("tacd", character(0), "domestic trade and transport margins (none: GTAP values at purchaser prices)", "ac")
  taxes <- c("tax-com", "tax-imp", "tax-act", "tax-exp", "tax-dir"); taxes <- taxes[taxes %in% R]
  sset("tax", taxes, "tax accounts")
  sset("taximp", "tax-imp", "import tariffs", "tax")
  sset("taxcom", "tax-com", "sales taxes on commodities", "tax")
  sset("taxact", taxes[taxes == "tax-act"], "taxes on production and factor use", "tax")
  sset("taxexp", taxes[taxes == "tax-exp"], "export taxes (GTAP)", "tax")
  sset("capins", c("cap-ngov", "cap-gov", "cap-row"), "capital accounts of institutions")
  emp <- list(c("ced", "c", "commodities with export demand elasticity"), c("cencet", "c", "commodities not in CET"),
              c("ghg", "ac", "greenhouse gases"), c("insngo", "ins", "non-government organisations"),
              c("intdomrow", "ac", "interest payments"), c("tace", "ac", "export margins"), c("tacm", "ac", "import margins"),
              c("taxva", "tax", "value-added taxes on factors"), c("taxvac", "tax", "VAT on commodities"), c("subcom", "ac", "commodity subsidies"),
              c("capfin", "ac", "financial capital accounts"), c("fcapgovinf", "f", "government infrastructure capital (special)"))
  for (e in emp) sset(e[1], character(0), paste0(e[3], " (none in this dataset)"), e[2])
  sset("hpovcpi", "h-rur", "household whose CPI determines changes in the poverty line", "h")
  W$sym("mhpov", "set", c("ac", "ac"), "household aggregation for poverty reports (none)", "-")
  sset("inv", INV, "investment by capital type")
  sset("dstk", "dstk", "stock change")
  s <- W$sym("mfcapinv", "set", c("ac", "ac"), "capital stock -> investment account", "SDGSIM convention")
  s$add(c("f-capprv", "inv-prv")); for (g in gov) s$add(c(paste0("f-cap", g), paste0("inv-", g)))
  s <- W$sym("mactinv", "set", c("ac", "ac"), "activity -> investment account (capital used)", "SDGSIM convention")
  for (a in A) { g <- substring(a, 3); s$add(c(a, if (g %in% gov) paste0("inv-", g) else "inv-prv")) }
  s <- W$sym("mfacnest", "set", c("ac", "ac"), "labour types nested in the labour aggregate", "SDGSIM convention")
  for (f in F_lab) s$add(c(f, "f-lab"))
  W$sym("mapaggreg", "set", c("ac", "ac"), "aggregation of accounts (none)", "-")
  # ---- SAM
  s <- W$sym("sam", "par", c("ac", "ac"), "Social accounting matrix 2017 in SDGSIM format (US$ million)",
             sprintf(paste0("GTAP 11b (2017) SAM of %s restructured: government services by function, labour by education, rural/urban ",
                     "households, capital account by institution and investment type, transfers from WDI"), ctx$name))
  order <- ac[ac %in% c(R, Cc)]
  red_rows <- c(paste0("inv-", gov), "cap-gov", "cap-row", "h-rur", "h-urb")
  ro <- match(R, order); co <- match(Cc, order); o <- order(ro, co)
  for (i in o) s$add(c(R[i], Cc[i]), pyround(N[[i]], 6), red = R[i] %in% red_rows || Cc[i] %in% red_rows)
  ctx$wb <- list(A = A, C = C, F_lab = F_lab, F_gcap = F_gcap, gov = gov, privx = privx, agr = agr, taxes = taxes)
  build_general2(ctx, N, W, ac)
}

build_general2 <- function(ctx, N, W, ac) {
  A <- ctx$wb$A; C <- ctx$wb$C; F_lab <- ctx$wb$F_lab; F_gcap <- ctx$wb$F_gcap; gov <- ctx$wb$gov
  privx <- ctx$wb$privx; agr <- ctx$wb$agr; taxes <- ctx$wb$taxes
  R <- sam_rows(N); Cc <- sam_cols(N)
  ng <- function(r, c) { v <- N[sam_key(r, c)]; if (is.na(v)) 0 else v[[1]] }
  # ---- growth, closures, rules
  g <- ctx$series("NY.GDP.MKTP.KD.ZG"); gy <- as.integer(names(g))
  hist <- g[gy %in% 2010:2019]
  lt <- min(max(if (length(hist)) sum(hist) / length(hist) else 4.5, 2.0), ctx$lt_cap)
  s <- W$sym("gdpgrw", "par", "t1", "real GDP growth at factor cost (%/100)",
             sprintf("WDI NY.GDP.MKTP.KD.ZG 2018-2024; later years assumption %.1f%% (2010-19 average, bounded 2-%.0f%%)", lt, ctx$lt_cap))
  for (y in (BASE + 1):2040) {
    gv <- g[as.character(y)]
    if (!is.na(gv) && y <= 2024) {
      v <- min(max(gv[[1]], -3.0), 12.0)
      s$add(y, pyround(v / 100, 5), red = v != gv[[1]])
      if (v != gv[[1]]) ctx$A("GDP growth", sprintf(paste0("%d: WDI growth %.1f%% bounded to %.1f%% (the TFP calibration cannot follow large ",
                                                         "one-year shocks)"), y, gv[[1]], v))
    } else s$add(y, pyround(lt / 100, 5), red = TRUE)
  }
  s <- W$sym("tfp010", "par", c("a", "t1"), "TFP index in the base year", "model convention"); for (a in A) s$add(c(a, BASE), 1)
  s <- W$sym("tfpelastrd0", "par", c("a", "t1"), "elasticity of TFP with respect to trade", "template default", TRUE); for (a in A) s$add(c(a, BASE), 0.001)
  s <- W$sym("mtfp0", "par", c("a", "f"), "TFP depends on public capital (value = relative strength)",
             paste0("SDGSIM convention: other government, transport and energy capital raise TFP in all private activities; ",
                    "agricultural public capital in agriculture only (assumption)"))
  for (a in paste0("a-", privx)) {
    for (fg in c("f-capogov", "f-capinftrns", "f-capinfenr")) if (fg %in% F_gcap) s$add(c(a, fg), 1, red = fg == "f-capinfenr")
    if (substring(a, 3) %in% agr && "f-capinfagr" %in% F_gcap) s$add(c(a, "f-capinfagr"), 1, red = TRUE)
  }
  for (x in list(list("govclos0", 1, "government closure (1 = domestic taxes scaled)"), list("siclos0", 5, "savings-investment closure"),
                 list("rowclos0", 1, "rest-of-world closure (flexible exchange rate)"))) {
    s <- W$sym(x[[1]], "par", "t1", x[[3]], "template default", TRUE); s$add(BASE, x[[2]])
  }
  s <- W$sym("govspndrule0", "par", c("ac", "t1"), "government spending rules (2 = share of GDP)", "template default", TRUE)
  for (g_ in gov) { s$add(c(paste0("c-", g_), BASE), 2); s$add(c(paste0("f-cap", g_), BASE), 2) }
  for (c in C) if (!substring(c, 3) %in% gov && abs(ng(c, "gov")) > 0) s$add(c(c, BASE), 2)
  for (x in c("trngovgov", "subcomz", "trrowgov")) s$add(c(x, BASE), 2)
  s <- W$sym("govrecrule0", "par", c("ac", "t1"), "government receipt rules (2 = share of GDP)", "template default", TRUE)
  rr <- c(setNames(rep(2, length(taxes)), taxes), trgovrow = 2, trgovngov = 1, ndfgov = 2, nffgov = 2)
  for (x in names(rr)) s$add(c(x, BASE), rr[[x]])
  s <- W$sym("ngovpayrule0", "par", c("ac", "t1"), "non-government payment rules", "template default", TRUE)
  for (x in c("trngovrow", "trfacrow", "nffngov", "fdiz", "dkngov")) s$add(c(x, BASE), 2)
  s <- W$sym("facclos0", "par", c("f", "t1"), "factor market closures (2 = endogenous unemployment, 1 = full employment)", "template default", TRUE)
  for (f in F_lab) s$add(c(f, BASE), 2)
  for (f in c("f-capprv", "f-land")) s$add(c(f, BASE), 1)
  s <- W$sym("govinv0", "par", c("f", "t11"), "government investment by capital type in the years before the base year (US$ mn)",
             "2017 = SAM public investment by function; earlier years back-cast at 5.5% real growth", TRUE)
  for (g_ in gov) {
    v17 <- sum(N[R == paste0("inv-", g_)])
    for (y in 2013:2017) s$add(c(paste0("f-cap", g_), y), pyround(v17 / 1.055^(2017 - y), 4))
  }
  s <- W$sym("govsergrw", "par", "c", "real growth of government services (reference path)", "template default", TRUE)
  for (g_ in gov) s$add(paste0("c-", g_), 0.055)
  s <- W$sym("deprcap", "par", c("f", "t1"), "depreciation rates", "template default", TRUE)
  s$add(c("f-capprv", BASE), 0.045); for (g_ in gov) s$add(c(paste0("f-cap", g_), BASE), 0.035)
  # ---- population
  grp <- list()
  for (lo in seq(0, 75, 5)) {
    code <- sprintf("SP.POP.%02d%02d", lo, lo + 4)
    fe <- ctx$series(paste0(code, ".FE")); ma <- ctx$series(paste0(code, ".MA"))
    ys <- union(names(fe), names(ma))
    grp[[as.character(lo)]] <- setNames(vapply(ys, function(y) ((if (is.na(fe[y])) 0 else fe[[y]]) + (if (is.na(ma[y])) 0 else ma[[y]])) / 1000, 0), ys)
  }
  tot <- ctx$series("SP.POP.TOTL") / 1000
  last <- max(as.integer(names(tot)))
  proj <- function(d, y) {
    if (!is.na(d[as.character(y)])) return(d[[as.character(y)]])
    ys <- sort(as.integer(names(d))); n <- length(ys)
    g5 <- (d[[as.character(ys[n])]] / d[[as.character(ys[n - 5])]])^0.2 - 1
    v <- d[[as.character(ys[n])]]
    if (y > ys[n]) for (yy in (ys[n] + 1):y) v <- v * (1 + max(g5 - 0.0004 * (yy - ys[n]), 0.003))
    v
  }
  rshare <- ctx$rur
  s <- W$sym("pop0", "par", c("ac", "t11"), "population ('000) by household, age cohort and total",
             sprintf(paste0("WDI SP.POP.TOTL and 5-year age groups (2017-%d); projections (red) continue recent growth, slowing 0.04 pp a ",
                     "year; single-year cohorts = 5-year groups / 5; rural/urban split WDI SP.RUR.TOTL.ZS 2017"), last))
  agelab <- c()
  for (y in YEARS) {
    g5 <- function(lo) proj(grp[[as.character(lo)]], y)
    red <- y > last; T <- proj(tot, y)
    al <- sum(vapply(seq(15, 60, 5), g5, 0)); agelab[as.character(y)] <- pyround(al, 3)
    s$add(c("total", y), pyround(T, 3), red)
    s$add(c("agelab", y), pyround(al, 3), red)
    s$add(c("ageg1", y), pyround(g5(5) / 5, 3), red)
    s$add(c("agep", y), pyround(g5(5) * 4 / 5 + g5(10) * 2 / 5, 3), red)
    s$add(c("ageplast", y), pyround(g5(10) / 5, 3), red)
    s$add(c("ages", y), pyround(g5(10) * 3 / 5 + g5(15) * 3 / 5, 3), red)
    s$add(c("ageslast", y), pyround(g5(15) / 5, 3), red)
    s$add(c("aget", y), pyround(g5(15) * 2 / 5 + g5(20) * 2 / 5, 3), red)
    s$add(c("agetlast", y), pyround(g5(20) / 5, 3), red)
    s$add(c("agelabent", y), pyround(g5(15) / 5, 3), red)
    if (y == BASE) { s$add(c("h-rur", y), pyround(T * rshare, 3)); s$add(c("h-urb", y), pyround(T * (1 - rshare), 3)) }
  }
  ctx$pop17 <- proj(tot, BASE)
  ctx$agelab <- agelab; ctx$last <- last
  build_general3(ctx, N, W, ac)
}

build_general3 <- function(ctx, N, W, ac) {
  A <- ctx$wb$A; C <- ctx$wb$C; F_lab <- ctx$wb$F_lab; gov <- ctx$wb$gov
  R <- sam_rows(N); Cc <- sam_cols(N)
  ng <- function(r, c) { v <- N[sam_key(r, c)]; if (is.na(v)) 0 else v[[1]] }
  last <- ctx$last
  # ---- labour
  lf <- ctx$near("SL.TLF.TOTL.IN", BASE, 3)$v
  uer <- ctx$near("SL.UEM.TOTL.ZS", BASE, 3, 5.0)$v
  wbill <- vapply(F_lab, function(f) sum(N[R == f & startsWith(Cc, "a-")]), 0)
  rel <- c(`f-labn` = 1.0, `f-labs` = 2.5, `f-labt` = 5.0)
  persons <- wbill / rel[F_lab]; pt <- sum(persons)
  ue <- c(`f-labn` = max(uer / 100 * 0.8, 0.02), `f-labs` = max(uer / 100 * 1.3, 0.03), `f-labt` = max(uer / 100 * 1.1, 0.03))
  emp <- lf / 1000 * persons / pt * (1 - ue[F_lab])
  ctx$A("Labour by education", sprintf(paste0("employment by type from GTAP wage bills with relative wages 1 / 2.5 / 5 (none-primary / ",
        "secondary / tertiary) and the WDI labour force %.0f thousand; unemployment rates from WDI SL.UEM.TOTL.ZS %.1f%% ",
        "scaled 0.8 / 1.3 / 1.1 by type"), lf / 1000, uer))
  s <- W$sym("qfbase0", "par", c("f", "a"), "employment by labour type and activity ('000 workers, 2017)",
             "labour force WDI SL.TLF.TOTL.IN; types from wage bills (assumed relative wages); equal wages within a type", TRUE)
  for (f in F_lab) {
    wb_ <- vapply(A, function(a) ng(f, a), 0); tw <- sum(wb_)
    for (a in A) if (wb_[[a]] > 0) s$add(c(f, a), pyround(emp[[f]] * wb_[[a]] / tw, 4))
  }
  s <- W$sym("uerat00", "par", "f", "unemployment rate by labour type, base year", "WDI SL.UEM.TOTL.ZS scaled (assumption)", TRUE)
  for (f in names(ue)) s$add(f, pyround(ue[[f]], 4))
  s <- W$sym("ueratmin", "par", c("f", "t1"), "minimum unemployment rate", "template default", TRUE)
  for (f in F_lab) s$add(c(f, BASE), pyround(min(0.02, ue[[f]] * 0.5), 4))
  s <- W$sym("wfreselas", "par", c("f", "ac"), "reservation wage elasticities", "template default", TRUE)
  for (f in F_lab) { s$add(c(f, "uerat"), -0.5); s$add(c(f, "cpi"), 1) }
  s <- W$sym("qfacgrw0", "par", c("f", "t1"), "growth of labour and land supply",
             "labour = growth of the 15-64 population (WDI/projection); land 1% (assumption)")
  al <- ctx$agelab
  for (y in (BASE + 1):2040) {
    gr <- al[[as.character(y)]] / al[[as.character(y - 1)]] - 1
    for (f in F_lab) s$add(c(f, y), pyround(gr, 5), red = y > last)
    s$add(c("f-land", y), 0.01, red = TRUE)
  }
  # ---- elasticities (GTAP)
  el <- gtap_elas(ctx); sq <- el$sq; pe <- el$pe
  s <- W$sym("tradelas", "par", c("c", "ac"), "Armington (sigmaq) and CET (sigmat) elasticities",
             "sigmaq: GTAP 11b ESBD (import-weighted); sigmat: 2 (assumption); government services 2", FALSE)
  pm <- c(edung = "educ", healthng = "heal")
  bmap <- function(k) if (k %in% names(pm)) pm[[k]] else k
  for (c in C) {
    b <- bmap(substring(c, 3))
    s$add(c(c, "sigmat"), 2.0, red = TRUE)
    s$add(c(c, "sigmaq"), pyround(if (b %in% names(sq)) sq[[b]] else 2.0, 3), red = !b %in% names(sq))
  }
  s <- W$sym("prodelasva", "par", "a", "elasticity of substitution between factors (value added)", "GTAP 11b ESBV (value-added weighted); government activities 0.5")
  for (a in A) { k <- bmap(substring(a, 3)); s$add(a, pyround(max(if (k %in% names(pe)) pe[[k]] else 0.5, 0.1), 3), red = !k %in% names(pe)) }
  s <- W$sym("prodelasva2", "par", c("f", "a"), "elasticity of substitution among labour types", "template default", TRUE)
  for (a in A) s$add(c("f-lab", a), 3.1)
  # ---- LES
  food <- c("cere", "vegf", "ocrp", "lvst", "fish", "food")
  grpmap <- function(k) if (k %in% food) "food" else if (k %in% c("edung", "healthng")) "hlthedu" else if (k %in% c("real", "elec", "watr")) "housing" else
    if (k %in% c("mach", "metl", "wood")) "durables" else "other"
  s <- W$sym("leselas1", "par", c("c", "h"), "LES expenditure elasticities by commodity and household", ctx$les_src, is.null(ctx$survey))
  cde <- cde_income_elasticities(ctx)
  for (c in C) {
    k <- substring(c, 3)
    if (k %in% gov) next
    if (!any(R == c & Cc %in% c("h-rur", "h-urb"))) next
    for (ha in list(c("h-rur", "rural"), c("h-urb", "urban"))) {
      if (!is.null(ctx$survey)) {
        les <- ctx$survey$les
        v <- les$elasticity[les$area == ha[2] & les$group == grpmap(k)][1]
      } else {
        b <- bmap(k); v <- if (b %in% names(cde)) cde[[b]] else 1.0
        v <- v * (if (ha[2] == "rural" && grpmap(k) != "food") 1.05 else 1.0)
      }
      s$add(c(c, ha[1]), pyround(min(max(v, 0.1), 3.0), 4))
    }
  }
  s <- W$sym("frisch", "par", "h", "Frisch parameter (LES)", ctx$frisch_src, is.null(ctx$survey))
  for (h in names(ctx$frisch)) s$add(h, pyround(ctx$frisch[[h]], 3))
  s <- W$sym("savelas", "par", "h", "savings elasticity", "template default", TRUE); s$add("h-rur", 0.001); s$add("h-urb", 0.001)
  s <- W$sym("savtaxadj", "par", c("ac", "h"), "savings / tax adjustment switches", "template default", TRUE)
  for (x in c("mps", "tins")) for (h in c("h-rur", "h-urb")) s$add(c(x, h), 1)
  # ---- poverty
  s <- W$sym("povmodule", "par", "ac", "poverty module settings", "template default", TRUE); s$add("approach", 2); s$add("welfareindex", 1)
  s <- W$sym("povdata", "par", c("h", "ac"), "poverty headcount and Gini by household group", ctx$pov_src, ctx$pov_red)
  for (h in names(ctx$pov)) {
    d <- ctx$pov[[h]]
    s$add(c(h, "p0"), pyround(d$p0, 4)); s$add(c(h, "gini"), pyround(d$gini, 4))
    s$add(c(h, "group"), if (h == "h-rur") 1 else 2); s$add(c(h, "numobs"), as.integer(d$obs %||% 1000L))
  }
  W$sym("hhdsurvey", "par", c("ac", "ac"), "household survey records for the poverty module (none: lognormal approach)", "empty (model defaults)")
  # ---- finance, misc
  s <- W$sym("debt00", "par", c("ac", "ac"), "initial debt stocks (switches)", "template default", TRUE)
  for (k in list(c("row", "gov"), c("row", "ngov"), c("ngov", "gov"))) s$add(k, 1)
  s <- W$sym("fintrat0", "par", c("ac", "t1"), "interest rate on foreign government debt", "template default (concessional 1.5%)", TRUE)
  for (y in BASE:2040) s$add(c("gov", y), 0.015)
  s <- W$sym("gintrat0", "par", c("ac", "t1"), "interest rate on domestic debt", "assumption 10%", TRUE)
  for (y in BASE:2040) s$add(c("ngov", y), 0.10)
  s <- W$sym("shrndfgms0", "par", "t1", "share of domestic financing from money creation", "template default", TRUE); s$add(BASE, 0.01)
  gdp <- ctx$gdp
  s <- W$sym("miscdata", "par", "ac", "miscellaneous data", "GDP per capita from the SAM (US$) and WDI population; SAM in US$")
  for (x in list(list("tfplagtrd", 10, TRUE), list("shrdkgov", 0.25, TRUE), list("prodelasva", 0.7, TRUE), list("prodelasva2", 0.8, TRUE),
                 list("grwexpeclag", 2, TRUE), list("gdppcdol", pyround(gdp * 1e6 / (ctx$pop17 * 1000), 2), FALSE),
                 list("exr00dol", 1, FALSE), list("netprfrat", 0.1, TRUE))) s$add(x[[1]], x[[2]], x[[3]])
  s <- W$sym("scaling0", "par", "ac", "scaling of SAM values and labour quantities", "model setting (SAM total near 10^4)")
  s$add("sam", 10^(3 - floor(log10(gdp))))
  s$add("qlab", if (lf / 1000 > 2000) 0.1 else 1.0)
  emp <- list(list("govspndgrw0", c("ac", "t1"), "growth of government spending items"), list("govspndgdp0", c("ac", "t1"), "GDP shares of government spending"),
              list("govspndabs0", c("ac", "t1"), "absorption shares of government spending"), list("govrecgrw0", c("ac", "t1"), "growth of government receipts"),
              list("govrecgdp0", c("ac", "t1"), "GDP shares of government receipts"), list("govrecabs0", c("ac", "t1"), "absorption shares of government receipts"),
              list("taxrate0", c("ac", "ac", "t1"), "tax rates"), list("pwegrw", c("c", "t1"), "world export price growth"),
              list("pwmgrw", c("c", "t1"), "world import price growth"), list("qegrw", c("c", "t1"), "export demand growth"),
              list("DRF0", "t1", "change in foreign reserves"), list("fdebtrelief0", c("ac", "t1"), "foreign debt relief"),
              list("labpartrat0", "t1", "labour force participation rate"), list("leselas2", c("c", "h", "ac"), "LES elasticities (alternative)"),
              list("mpcapgov0", "t1", "marginal product of government capital"), list("ngovpayabs0", c("ac", "t1"), "non-government payments (absorption shares)"),
              list("ngovpaygdp0", c("ac", "t1"), "non-government payments (GDP shares)"), list("ngovpaygrw0", c("ac", "ac", "ac", "t1"), "non-government payment growth"),
              list("govcapstk00", "f", "government capital stocks"), list("shrdkgov0", c("f", "t1"), "share of government in investment"),
              list("shrhome", c("c", "h", "ac"), "home consumption shares"), list("hhsurvey", c("ac", "ac"), "household survey records (none: lognormal approach)"),
              list("debtgrw", c("ac", "ac", "t1"), "growth of debt stocks"))
  for (e in emp) W$sym(e[[1]], "par", e[[2]], e[[3]], "empty (model defaults)")
  list(W = W, ac = ac)
}

build_sdg <- function(ctx, ac) {
  W <- new_wb("sdg", sprintf("%s 2017", ctx$name))
  edu <- c("c-edupg", "c-edusg", "c-edutg")
  sset <- function(name, items, desc, dom = "ac", src = "SDGSIM SDG module") { s <- W$sym(name, "set", dom, desc, src); for (x in items) s$add(x); s }
  sset("sdg", c("p0", "u5mr", "matmr", "watar", "sanar"), "SDG indicators in the model")
  sset("p0", "p0", "poverty headcount", "sdg"); sset("u5mr", "u5mr", "under-five mortality rate", "sdg")
  sset("matmr", "matmr", "maternal mortality ratio", "sdg"); sset("watar", "watar", "access to basic drinking water", "sdg")
  sset("sanar", "sanar", "access to basic sanitation", "sdg")
  sset("cedu", edu, "education cycles", "c")
  sset("cedup1", "c-edupg", "primary cycle", "c"); sset("cedus", "c-edusg", "secondary cycle", "c"); sset("cedut", "c-edutg", "tertiary cycle", "c")
  sset("grd", paste0("grd", 1:6), "grades within a cycle")
  s <- W$sym("sdgkeyindic", "par", c("ac", "ac"), "SDG indicators: 1990, base year (2017) and goal",
             "WDI (UN IGME U5MR, WHO MMR, JMP water and sanitation), nearest year to 2017; goals illustrative (2030)")
  for (kc in list(c("u5mr", "SH.DYN.MORT"), c("matmr", "SH.STA.MMRT"), c("watar", "SH.H2O.BASW.ZS"), c("sanar", "SH.STA.BASS.ZS"))) {
    k <- kc[1]; n <- ctx$near(kc[2], BASE, 6); v <- n$v; v90 <- ctx$near(kc[2], 1990, 5)$v
    if (is.null(v)) {
      v <- c(u5mr = 80.0, matmr = 400.0, watar = 60.0, sanar = 30.0)[[k]]
      ctx$A("SDG data", sprintf("%s base value missing in WDI: %.0f assumed", k, v))
    }
    if (k %in% c("watar", "sanar")) v <- min(v, 99.0)
    s$add(c(k, "baseyr"), pyround(v, 2))
    if (!is.null(v90) && v90 != 0) s$add(c(k, "1990"), pyround(v90, 2))
    goal <- if (k %in% c("u5mr", "matmr")) pyround(v * 0.5, 1) else pyround(v + 0.5 * (100 - v), 1)
    s$add(c(k, "goal"), goal, red = TRUE)
    ctx$note(sprintf("SDG %s: base %.1f (%s), goal %.1f (illustrative)", k, v, .s(n$y), goal))
  }
  p0 <- ctx$p0_nat
  s$add(c("p0", "baseyr"), pyround(100 * p0, 1)); s$add(c("p0", "goal"), pyround(50 * p0, 1), red = TRUE)
  s <- W$sym("ext_sdg0", "par", "sdg", "extreme (best attainable) values for mortality indicators", "template default", TRUE)
  s$add("u5mr", 2.5); s$add("matmr", 3)
  s <- W$sym("trgyrsdg", "set", c("ac", "ac", "t1"), "target years for the calibration of the logistic functions", "template", TRUE)
  for (k in c("u5mr", "matmr", "watar", "sanar")) s$add(c(k, "dummy", "2030"))
  bc <- list(c("neting1", "c-edupg"), c("prom", "c-edupg"), c("prom", "c-edusg"), c("prom", "c-edutg"), c("grdcont", "c-edusg"), c("grdcont", "c-edutg"))
  for (x in bc) s$add(c(x, "2030"))
  el <- list(u5mr = c(`c-healthg` = -0.5, `f-capinftrns` = -0.048, qhpc = -0.2, watar = -0.097, sanar = -0.097),
             matmr = c(`c-healthg` = -0.5, `f-capinftrns` = -0.048, qhpc = -0.2, watar = -0.086, sanar = -0.086),
             watar = c(`c-infwat` = 0.7, `f-capinftrns` = 0.1, qhpc = 0.2),
             sanar = c(`c-infwat` = 0.7, `f-capinftrns` = 0.1, qhpc = 0.2))
  eel <- c(`edu-qual` = 1, `f-capinftrns` = 0.1, qhpc = 0.5, u5mr = 0.1)
  s <- W$sym("sdgelas", "par", c("ac", "ac", "ac"), "elasticities of the SDG and education indicators with respect to their determinants",
             "MAMS literature defaults (template) - ASSUMPTION: replace with country estimates", TRUE)
  for (k in names(el)) for (dd in names(el[[k]])) s$add(c(k, "dummy", dd), el[[k]][[dd]])
  wps <- c(0.001, 0.001, 0.2, 0.2, 0.2, 0.2)
  for (i in seq_along(bc)) { for (dd in names(eel)) s$add(c(bc[[i]], dd), eel[[dd]]); s$add(c(bc[[i]], "wage-prem"), wps[i]) }
  # education
  durp <- ctx$near("SE.PRM.DURS", BASE, 6, 6.0)$v; durs <- ctx$near("SE.SEC.DURS", BASE, 6, 6.0)$v
  durp <- as.integer(pyround(min(max(durp, 4), 6))); durs <- as.integer(pyround(min(max(durs, 4), 6)))
  s <- W$sym("qenr00", "par", "c", "number enrolled by cycle in the base year ('000)", "WDI enrolment (nearest year to 2017)")
  pop <- ctx$pop17
  dflt <- c(`c-edupg` = pop * 0.17, `c-edusg` = pop * 0.08, `c-edutg` = pop * 0.008)
  for (cc in list(c("c-edupg", "SE.PRM.ENRL"), c("c-edusg", "SE.SEC.ENRL"), c("c-edutg", "SE.TER.ENRL"))) {
    n <- ctx$near(cc[2], BASE, 6)
    if (!is.null(n$v) && n$v != 0) s$add(cc[1], pyround(n$v / 1000, 3), red = !identical(as.integer(n$y), BASE))
    else { s$add(cc[1], pyround(dflt[[cc[1]]], 3), red = TRUE); ctx$A("Education", sprintf("%s enrolment missing in WDI: %.0f thousand assumed", cc[1], dflt[[cc[1]]])) }
  }
  s <- W$sym("yrcyc", "par", "c", "years in each school cycle", "WDI SE.PRM.DURS / SE.SEC.DURS; tertiary 4 (assumption)")
  s$add("c-edupg", durp); s$add("c-edusg", durs); s$add("c-edutg", 4, red = TRUE)
  s <- W$sym("shrenr00", "par", c("c", "ac"), "base-year share of enrolment by grade", "geometric decline by grade (assumption)", TRUE)
  for (x in list(list("c-edupg", durp, 0.92), list("c-edusg", durs, 0.88), list("c-edutg", 4L, 0.85))) {
    w <- x[[3]]^(0:(x[[2]] - 1)); for (i in seq_len(x[[2]])) s$add(c(x[[1]], paste0("grd", i)), pyround(w[i] / sum(w), 4))
  }
  rep_p <- ctx$near("SE.PRM.REPT.ZS", BASE, 8, 8.0)$v / 100
  rep_s <- ctx$near("SE.SEC.REPT.ZS", BASE, 8, 5.0)$v / 100
  trans <- min(ctx$near("SE.SEC.PROG.ZS", BASE, 8, 75.0)$v / 100, 0.95)
  s <- W$sym("shredu0", "par", c("ac", "c", "t11"), "student behaviour rates in the base year (entry, promotion, repetition, dropout, continuation)",
             sprintf("WDI: repetition primary %.3f, secondary %.3f, transition primary->secondary %.3f; other rates assumed (red)", rep_p, rep_s, trans))
  y <- as.character(BASE)
  s$add(c("neting1", "c-edupg", y), 0.90, red = TRUE)
  s$add(c("rep", "c-edupg", y), pyround(min(rep_p, 0.25), 4)); s$add(c("rep", "c-edusg", y), pyround(min(rep_s, 0.2), 4))
  s$add(c("rep", "c-edutg", y), 0.03, red = TRUE)
  s$add(c("dropout", "c-edupg", y), 0.06, red = TRUE); s$add(c("dropout", "c-edusg", y), 0.08, red = TRUE); s$add(c("dropout", "c-edutg", y), 0.10, red = TRUE)
  for (c in edu) s$add(c("prom", c, y), pyround(1 - s$get(c("rep", c, y)) - s$get(c("dropout", c, y)), 4))
  s$add(c("grdcont", "c-edusg", y), pyround(trans, 4)); s$add(c("grdcont", "c-edutg", y), 0.30, red = TRUE)
  s$add(c("grdexit", "c-edusg", y), pyround(1 - trans, 4)); s$add(c("grdexit", "c-edutg", y), 0.70, red = TRUE)
  shredu <- s
  s <- W$sym("mchdc", "set", c("ac", "ac"), "government service -> private complement (household demand)", "SDGSIM convention")
  s$add(c("c-healthg", "c-healthng")); for (c in edu) s$add(c(c, c))
  s <- W$sym("mflabc", "set", c("f", "c"), "labour type -> highest education cycle completed", "SDGSIM convention")
  s$add(c("f-labn", "c-edupg")); s$add(c("f-labs", "c-edusg")); s$add(c("f-labt", "c-edutg"))
  s <- W$sym("mwageprem", "set", c("c", "f", "f"), "wage premium relevant for the decision to continue", "SDGSIM convention")
  s$add(c("c-edupg", "f-labs", "f-labn")); s$add(c("c-edusg", "f-labs", "f-labn")); s$add(c("c-edutg", "f-labt", "f-labs"))
  s <- W$sym("mcedugrdlabent", "set", c("c", "ac"), "grade after which students leaving the cycle join the labour force", "assumption", TRUE)
  s$add(c("c-edusg", paste0("grd", min(3L, durs))))
  s <- W$sym("shrlabent0", "par", c("c", "t1"), "labour-force entry share of those leaving a cycle", "template default", TRUE)
  s$add(c("c-edusg", y), 0.9); s$add(c("c-edutg", y), 0.985)
  s <- W$sym("deprlab", "par", c("f", "t1"), "attrition of the labour force (retirement, mortality)", "template default", TRUE)
  s$add(c("f-labn", y), 0.03); s$add(c("f-labs", y), 0.025); s$add(c("f-labt", y), 0.02)
  s <- W$sym("sdgscen", "par", c("ac", "ac", "ac"), "determinant values at which the goal would be reached (logistic calibration)",
             "template default (MAMS) - ASSUMPTION", TRUE)
  for (k in c("u5mr", "matmr")) {
    dv <- c(`c-healthg` = if (k == "u5mr") 2.4 else 4.8, `f-capinftrns` = 1.886, qhpc = 2, watar = 2.561, sanar = 4.5)
    for (dd in names(dv)) s$add(c(k, "dummy", dd), dv[[dd]])
  }
  for (k in c("watar", "sanar")) { dv <- c(`c-infwat` = 4, `f-capinftrns` = 1.886, qhpc = 4.15); for (dd in names(dv)) s$add(c(k, "dummy", dd), dv[[dd]]) }
  ki <- W$syms[["sdgkeyindic"]]; kk <- ki$keys()
  for (i in seq_along(kk)) if (kk[[i]][2] == "goal" && kk[[i]][1] != "p0") s$add(c(kk[[i]][1], "dummy", "goal"), ki$v[i])
  gvs <- c(0.99, 0.95, 0.94, 0.92, 0.96, 0.60)
  for (i in seq_along(bc)) {
    bv <- shredu$get(c(bc[[i]], as.character(BASE))) %||% 0.5
    gv <- min(max(gvs[i], bv + 0.5 * (1 - bv)), 0.995)
    s$add(c(bc[[i]], "goal"), pyround(gv, 3))
  }
  dv <- c(`edu-qual` = 3.25, `f-capinftrns` = 2.5, qhpc = 2.5, u5mr = 0.75, `wage-prem` = 1.1)
  for (x in bc) for (dd in names(dv)) s$add(c(x, dd), dv[[dd]])
  emp <- list(list("qenrnewoth0", c("c", "ac", "t1"), "other new entrants (e.g. adults) by grade"),
              list("shrlabent20", c("f", "t1"), "labour-force participation of those leaving school"),
              list("eduqualgrw", c("c", "t1"), "growth of education quality"), list("fpelas00", c("ac", "f", "a"), "productivity elasticities"),
              list("sdgshr", c("ac", "ac", "ac"), "shares in composite determinants"))
  for (e in emp) W$sym(e[[1]], "par", e[[2]], e[[3]], "empty (model defaults)")
  labels <- unique(unlist(lapply(W$syms, function(s) unlist(s$keys()))))
  list(W = W, labels = labels)
}
