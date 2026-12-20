# Builds the SDGSIM/MAMS dataset of one African country (base year 2017). R port of builder/build_country.py.
# Sources: GTAP 11b SAM (gtap_sam.R) and parameters (ESBD, ESBV, INCP, SUBP; <GTAP>/default, read-only); WDI
# (builder/data/wdi/wdi_long.csv, download_wdi.R); household surveys (builder/data/surveys/<iso>-*.csv, surveys.R).
# Output: <out>/<iso>-general-data.xlsx, <iso>-sdg-data.xlsx, <iso>-build-log.txt. Assumptions are RED in the
# workbooks and listed in the build log. (The GAMS .inc load files of the Python builder are not written: the R
# model reads the workbooks directly.)

BASE <- 2017L
YEARS <- BASE:2050L
T11 <- 1991:2050
FOLD_TAXACT <- FALSE
GOV <- c("ogov", "inftrns", "infwat", "infagr", "infenr", "edupg", "edusg", "edutg", "healthg")

.BENV <- new.env()
wdi_all <- function() {
  if (is.null(.BENV$wdi)) .BENV$wdi <- utils::read.csv(file.path(BUILDER_DIR, "data", "wdi", "wdi_long.csv"), stringsAsFactors = FALSE)
  .BENV$wdi
}

#' country context: data access and the list of assumptions
new_ctx <- function(gcode) {
  cc <- COUNTRIES[COUNTRIES$g == gcode, ]
  if (!nrow(cc)) stop("unknown GTAP country code ", gcode)
  x <- new.env()
  x$g <- gcode; x$iso <- cc$iso; x$name <- cc$name; x$pfx <- tolower(cc$iso); x$ds <- paste0(cc$name, "2017")
  d <- wdi_all(); x$w <- d[d$iso3 == x$iso, ]
  x$assump <- list(); x$notes <- character(0)
  x$drop_va <- 5e-4; x$lt_cap <- 7.0; x$t2end <- 2040L
  x$series <- function(code) { s <- x$w[x$w$indicator_code == code, ]; setNames(as.numeric(s$value), s$year) }
  x$near <- function(code, year = BASE, maxgap = 5, default = NULL) {
    s <- x$series(code)
    if (!length(s)) return(list(v = default, y = NULL))
    ys <- as.integer(names(s)); o <- order(abs(ys - year), -ys); b <- o[1]
    if (abs(ys[b] - year) <= maxgap) list(v = s[[b]], y = ys[b]) else list(v = default, y = NULL)
  }
  x$A <- function(topic, text) x$assump[[length(x$assump) + 1]] <- c(topic, text)
  x$note <- function(text) x$notes <- c(x$notes, text)
  x$survey <- local({
    p <- file.path(BUILDER_DIR, "data", "surveys", sprintf("%s-survey-summary.csv", x$pfx))
    q <- file.path(BUILDER_DIR, "data", "surveys", sprintf("%s-les-parameters.csv", x$pfx))
    out <- NULL
    if (file.exists(p) && file.exists(q)) tryCatch({
      s <- utils::read.csv(p, stringsAsFactors = FALSE); l <- utils::read.csv(q, stringsAsFactors = FALSE)
      if (all(c("rural", "urban") %in% s$area) && nrow(l) >= 8) out <- list(summary = s, les = l)
    }, error = function(e) NULL)
    out
  })
  x
}

# ----------------------------------------------------------------------------- GTAP parameters
gpar <- function(name) {
  if (is.null(.BENV[[name]])) {
    d <- utils::read.csv(file.path(GTAP_DIR, "default", paste0(name, ".csv")), stringsAsFactors = FALSE)
    names(d) <- c("k", "reg", "v"); .BENV[[name]] <- d
  }
  .BENV[[name]]
}
.gdict <- function(name, reg) { d <- gpar(name); d <- d[d$reg == reg, ]; setNames(d$v, d$k) }
.dget <- function(d, k, dflt) { v <- d[k]; ifelse(is.na(v), dflt, v) }

#' value-weighted Armington (ESBD) and VA substitution (ESBV) elasticities by aggregated sector
gtap_elas <- function(ctx) {
  esbd <- .gdict("ESBD", ctx$g); esbv <- .gdict("ESBV", ctx$g)
  g <- load_gsam(); k <- g[g$reg == ctx$g, ]
  mi <- startsWith(k$r, "m_"); imp <- tapply(k$v[mi], substring(k$r[mi], 3), sum)
  vi <- k$r %in% c("Land", "NatRes", "UnSkLab", "SkLab", "Capital") & startsWith(k$c, "a_"); va <- tapply(k$v[vi], substring(k$c[vi], 3), sum)
  sq <- c(); pe <- c()
  for (i in seq_len(nrow(AGG))) {
    gs <- strsplit(AGG$gtap[i], " ")[[1]]; s <- AGG$code[i]
    wq <- pmax(.dget(imp, gs, 0), 1e-9); sq[s] <- sum(wq * .dget(esbd, gs, 2.0)) / sum(wq)
    wv <- pmax(.dget(va, gs, 0), 1e-9); pe[s] <- sum(wv * .dget(esbv, gs, 0.5)) / sum(wv)
  }
  list(sq = sq, pe = pe)
}

#' income elasticities of the GTAP CDE demand system (INCPAR e, SUBPAR b) at the 2017 budget shares:
#' eta_i = [e_i (1 - a_i) + sum_k s_k e_k a_k] / sum_k s_k e_k + a_i - sum_k s_k a_k,  a = 1 - b
cde_income_elasticities <- function(ctx) {
  e <- .gdict("INCP", ctx$g); b <- .gdict("SUBP", ctx$g)
  g <- load_gsam(); k <- g[g$reg == ctx$g & g$c == "PRIV" & grepl("^[dm]_", g$r), ]
  cons <- tapply(k$v, substring(k$r, 3), sum); cons <- cons[cons > 0]
  s <- cons / sum(cons); i <- names(s)
  ei <- .dget(e, i, 1); a <- 1 - .dget(b, i, 0.5)
  E <- sum(s * ei); SA <- sum(s * a); SEA <- sum(s * ei * a)
  eta <- (ei * (1 - a) + SEA) / E + a - SA
  sc <- G2S[i]
  out <- tapply(cons * eta, sc, sum); wt <- tapply(cons, sc, sum)
  (out / wt)[wt > 0]
}

# ----------------------------------------------------------------------------- mutable SAM (hash of "row|col")
nnew <- function(vec = numeric(0)) { N <- new.env(hash = TRUE); for (k in names(vec)) N[[k]] <- vec[[k]]; N }
nvec <- function(N) { k <- ls(N, sorted = TRUE); if (!length(k)) return(numeric(0)); setNames(unlist(mget(k, envir = N)), k) }
nget <- function(N, r, c) { v <- N[[paste(r, c, sep = "|")]]; if (is.null(v)) 0 else v }
nhas <- function(N, r, c) !is.null(N[[paste(r, c, sep = "|")]])
nset <- function(N, r, c, v) N[[paste(r, c, sep = "|")]] <- v
ninc <- function(N, r, c, v) { k <- paste(r, c, sep = "|"); o <- N[[k]]; N[[k]] <- (if (is.null(o)) 0 else o) + v }
nadd <- function(N, r, c, v) if (abs(v) > 1e-12) ninc(N, r, c, v)
npop <- function(N, r, c) { k <- paste(r, c, sep = "|"); v <- N[[k]]; if (is.null(v)) return(0); rm(list = k, envir = N); v }
nkeys <- function(N) { k <- ls(N, sorted = TRUE); data.frame(r = sub("[|].*$", "", k), c = sub("^[^|]*[|]", "", k), k = k, stringsAsFactors = FALSE) }
nsum <- function(N, f) { K <- nkeys(N); s <- f(K$r, K$c); if (!any(s)) 0 else sum(unlist(mget(K$k[s], envir = N))) }
ndropsmall <- function(N, eps = 1e-9) { for (k in ls(N)) if (abs(N[[k]]) < eps) rm(list = k, envir = N) }
ntotals <- function(N) sam_totals(nvec(N))

.s <- function(x) if (is.null(x)) "None" else as.character(x)
.isacc <- function(x, p) startsWith(x, p)

# ----------------------------------------------------------------------------- SAM
build_sam <- function(ctx) {
  rs <- raw_sam(ctx$g); N0 <- rs$N
  neg <- names(N0)[sam_cols(N0) == "INV" & N0 < 0]
  for (k in neg) ctx$A("Investment", sprintf("negative investment demand %s set to zero (GTAP stock changes)", sub("[|].*$", "", k)))
  N0 <- clean_and_balance(N0[!names(N0) %in% neg])
  # activities without value added or with negligible output (GTAP placeholders): supply -> imports, rebalance
  R <- sam_rows(N0); C <- sam_cols(N0)
  tot0 <- sum(N0[startsWith(R, "f-")])
  drop <- character(0)
  for (a in sort(method = "radix", unique(C[startsWith(C, "a-")]))) {
    va <- sum(N0[C == a & startsWith(R, "f-")]); out <- sum(N0[R == a])
    if (va <= ctx$drop_va * tot0 || out <= 1e-4 * tot0) drop <- c(drop, a)
  }
  for (a in drop) {
    R <- sam_rows(N0); C <- sam_cols(N0)
    mvr <- R == a
    N0 <- sam_add(N0[!(mvr | C == a)], rep("row", sum(mvr)), C[mvr], N0[mvr])
    ctx$A("Sectors", sprintf("%s dropped (value added below %.2f%% of GDP in GTAP); its supply is imported", a, 100 * ctx$drop_va))
  }
  # re-exports: exports may not exceed 98% of domestic output (net the excess against imports of the commodity)
  R <- sam_rows(N0); C <- sam_cols(N0)
  for (c in sort(method = "radix", unique(R[startsWith(R, "c-")]))) {
    X <- sum(N0[C == c & startsWith(R, "a-")]); E <- sam_get(N0, c, "row"); tx <- sam_get(N0, "tax-exp", c)
    if (E - tx > 0.98 * X) {
      d <- E - tx - 0.98 * X; M <- sam_get(N0, "row", c)
      d <- if (M > 0) min(d, M) else 0
      # (Python would fail on a missing export cell; with X = -1e-13 from round-off the test can only pass here)
      if (d > 0 && !is.na(N0[sam_key(c, "row")])) {
        N0[sam_key(c, "row")] <- N0[sam_key(c, "row")] - d; N0[sam_key("row", c)] <- N0[sam_key("row", c)] - d
        ctx$A("Re-exports", sprintf("%s: exports reduced by %.1f US$ mn (re-exports netted against imports)", c, d))
        drop <- c(drop, c)
      }
    }
  }
  if (length(drop)) N0 <- clean_and_balance(N0, rel = 0)
  N <- nnew(N0)
  add <- function(r, c, v) nadd(N, r, c, v)
  gdp0 <- nsum(N, function(r, c) startsWith(r, "f-")) + nsum(N, function(r, c) r %in% c("tax-com", "tax-imp", "tax-act"))
  ctx$gdp <- gdp0
  ctx$note(sprintf("GTAP 11b SAM %s: GDP at market prices %.0f US$ million (2017), %d cells", ctx$g, gdp0, length(N0)))
  sectors <- AGG$code
  # ---- 1. split government sectors (admn, educ, heal) into government services by function and a private part
  ed_sh <- lapply(c("SE.XPD.PRIM.ZS", "SE.XPD.SECO.ZS", "SE.XPD.TERT.ZS"), function(cd) ctx$near(cd, BASE, 6)$v)
  if (all(vapply(ed_sh, function(x) !is.null(x) && x > 0, TRUE))) {
    ed_sh <- unlist(ed_sh); t <- sum(ed_sh)
    eshare <- c(edupg = ed_sh[1] / t, edusg = ed_sh[2] / t, edutg = ed_sh[3] / t)
    ctx$note(paste0("government education split from WDI SE.XPD.PRIM/SECO/TERT.ZS: ",
                    paste(sprintf("%s %.3f", names(eshare), eshare), collapse = ", ")))
  } else {
    eshare <- c(edupg = 0.45, edusg = 0.35, edutg = 0.20)
    ctx$A("Education split", "government education spending by level 0.45/0.35/0.20 (no WDI data)")
  }
  ashare <- c(inftrns = 0.10, infwat = 0.03, infagr = 0.05, infenr = 0.04); ashare["ogov"] <- 1 - sum(ashare)
  ctx$A("Government services by function", paste0("public administration (GTAP osg) bought by government split into transport ",
        "0.10, water 0.03, agriculture 0.05, energy 0.04 and other government 0.78 (no functional budget data)"))
  parts <- list(educ = eshare, heal = c(healthg = 1.0), admn = ashare)
  privmap <- c(admn = "osrv", educ = "edung", heal = "healthng")
  for (s in c("admn", "educ", "heal")) {
    a <- paste0("a-", s); c <- paste0("c-", s)
    X <- nget(N, a, c); G <- nget(N, c, "gov")
    if (X <= 0) next
    E <- nget(N, c, "row") - nget(N, "tax-exp", c)
    gov_out <- max(min(G, X * 0.999, X - E / 0.85), 0.0)
    sg <- gov_out / X
    K <- nkeys(N); K <- K[K$c == a, ]; col <- setNames(unlist(mget(K$k, envir = N)), K$r)
    labs <- col[names(col) %in% c("f-labn", "f-labsk")]; labtot <- sum(labs)
    mix <- if (labtot != 0) labs / labtot else c(`f-labn` = 0.5, `f-labsk` = 0.5)
    va_other <- sum(col[names(col) %in% c("f-capprv", "f-land", "tax-act")])
    for (part in names(parts[[s]])) {
      ga <- paste0("a-", part); gc <- paste0("c-", part); w <- sg * parts[[s]][[part]]
      for (r in names(col)) if (startsWith(r, "c-")) add(r, ga, w * col[[r]])
      for (f in names(mix)) add(f, ga, w * (labtot + va_other) * mix[[f]])
      add(ga, gc, w * X); add(gc, "gov", w * X)
    }
    for (r in names(col)) nset(N, r, a, col[[r]] * (1 - sg))
    nset(N, a, c, X * (1 - sg)); nset(N, c, "gov", G - gov_out)
    ctx$note(sprintf("split %s: government share of output %.3f", s, sg))
  }
  # minimum government health and education services (half of WDI public spending), moved from other government
  govo <- function(p) nget(N, paste0("a-", p), paste0("c-", p))
  shift <- function(src, dst, amt) {
    Xs <- govo(src)
    if (Xs <= 0 || amt <= 0) return(0)
    f <- min(amt / Xs, 0.6); as <- paste0("a-", src); ad <- paste0("a-", dst)
    K <- nkeys(N); K <- K[K$c == as, ]
    for (i in seq_len(nrow(K))) { v <- N[[K$k[i]]] * f; N[[K$k[i]]] <- N[[K$k[i]]] - v; add(K$r[i], ad, v) }
    v <- Xs * f
    ninc(N, as, paste0("c-", src), -v); add(ad, paste0("c-", dst), v)
    ninc(N, paste0("c-", src), "gov", -v); add(paste0("c-", dst), "gov", v)
    v
  }
  for (it in list(list("SH.XPD.GHED.GD.ZS", c(healthg = 1.0), "health"), list("SE.XPD.TOTL.GD.ZS", eshare, "education"))) {
    nr <- ctx$near(it[[1]], BASE, 5); r_ <- nr$v
    if (is.null(r_) || r_ == 0) next
    prts <- it[[2]]
    tgt <- 0.5 * r_ / 100 * gdp0; cur <- sum(vapply(names(prts), govo, 0))
    if (cur < tgt) {
      moved <- sum(vapply(names(prts), function(p) shift("ogov", p, (tgt - cur) * prts[[p]]), 0))
      ctx$A("Government services", sprintf(paste0("government %s services raised from %.1f%% to %.1f%% of GDP (half of WDI %s %s ",
            "%.1f%%), moved from other government services (GTAP books part of public %s spending under public administration)"),
            it[[3]], 100 * cur / gdp0, 100 * (cur + moved) / gdp0, it[[1]], .s(nr$y), r_, it[[3]]))
    }
  }
  # rename the private parts (admn -> osrv, educ -> edung, heal -> healthng)
  for (s in names(privmap)) {
    p <- privmap[[s]]
    for (on in list(c(paste0("a-", s), paste0("a-", p)), c(paste0("c-", s), paste0("c-", p)))) {
      old <- on[1]; new <- on[2]
      K <- nkeys(N); K <- K[K$r == old | K$c == old, ]
      for (i in seq_len(nrow(K))) { v <- npop(N, K$r[i], K$c[i]); add(if (K$r[i] == old) new else K$r[i], if (K$c[i] == old) new else K$c[i], v) }
    }
  }
  ndropsmall(N)
  # ---- 1b. production taxes (FOLD_TAXACT = FALSE in the Python builder: kept in the tax-act account)
  # ---- 2. skilled labour -> secondary (f-labs) and tertiary (f-labt) completers
  t55 <- c(paste0("a-", GOV), "a-edung", "a-healthng", "a-finc", "a-comm", "a-busi")
  K <- nkeys(N); K <- K[K$r == "f-labsk", ]
  for (i in seq_len(nrow(K))) {
    v <- npop(N, K$r[i], K$c[i]); tt <- if (K$c[i] %in% t55) 0.55 else 0.30
    add("f-labt", K$c[i], v * tt); add("f-labs", K$c[i], v * (1 - tt))
  }
  npop(N, "HH", "f-labsk")
  ctx$N <- N; ctx$gdp0 <- gdp0; ctx$eshare <- eshare; ctx$sectors <- sectors
  build_sam2(ctx)
}

build_sam2 <- function(ctx) {
  N <- ctx$N; gdp0 <- ctx$gdp0
  add <- function(r, c, v) nadd(N, r, c, v)
  acts <- function() { K <- nkeys(N); sort(method = "radix", unique(K$c[startsWith(K$c, "a-")])) }
  # every activity needs labour: at least 5% of value added (taken from capital and land)
  for (a in acts()) {
    lab <- sum(vapply(c("f-labn", "f-labs", "f-labt"), function(f) nget(N, f, a), 0))
    oth <- vapply(c("f-capprv", "f-land"), function(f) nget(N, f, a), 0); oth <- oth[oth > 0]
    va <- lab + sum(oth)
    if (va > 0 && lab < 0.05 * va && length(oth)) {
      x <- 0.05 * va - lab
      for (f in names(oth)) ninc(N, f, a, -x * oth[[f]] / sum(oth))
      add("f-labn", a, x)
      ctx$A("Labour", sprintf("%s has (almost) no labour payments in GTAP: labour set to 5%% of value added", a))
    }
  }
  # every private activity needs capital: at least 5% of value added (taken from land and labour)
  for (a in acts()) {
    if (substring(a, 3) %in% GOV) next
    cap <- nget(N, "f-capprv", a)
    oth <- vapply(c("f-land", "f-labn", "f-labs", "f-labt"), function(f) nget(N, f, a), 0); oth <- oth[oth > 0]
    va <- cap + sum(oth)
    if (va > 0 && cap < 0.05 * va && length(oth)) {
      x <- 0.05 * va - cap
      for (f in names(oth)) ninc(N, f, a, -x * oth[[f]] / sum(oth))
      add("f-capprv", a, x)
      ctx$A("Capital", sprintf("%s has (almost) no capital payments in GTAP: capital set to 5%% of value added", a))
    }
  }
  # factor and tax accounts pay their whole income to households / government
  tt <- ntotals(N); rt <- tt$rt
  pairs <- rbind(cbind(c("f-labn", "f-labs", "f-labt", "f-capprv", "f-land"), "HH"), cbind(c("tax-com", "tax-imp", "tax-act", "tax-exp"), "gov"))
  for (i in seq_len(nrow(pairs))) {
    acc <- pairs[i, 1]; payee <- pairs[i, 2]
    K <- nkeys(N)
    if (!any(K$r == acc)) next
    others <- nsum(N, function(r, c) c == acc & r != payee)
    nset(N, payee, acc, rt[[acc]] - others)
  }
  tt <- ntotals(N)
  for (inst in c("HH", "gov")) add("SAV", inst, tt$rt[[inst]] - tt$ct[[inst]])
  tt <- ntotals(N); add("INV", "SAV", tt$rt[["SAV"]] - tt$ct[["SAV"]])
  ctx$A("Labour by education", paste0("GTAP skilled labour split into f-labs (secondary) and f-labt (tertiary): tertiary share 0.55 ",
        "in government, education, health, finance, communication and business services, 0.30 elsewhere; GTAP unskilled ",
        "labour = f-labn (no or primary education)"))
  # ---- 3. external and fiscal flows not in GTAP: remittances, budget grants, social transfers, tax revenue
  nr <- ctx$near("BX.TRF.PWKR.CD.DT", BASE, 3); rem <- min((nr$v %||% 0) / 1e6, 0.15 * gdp0)
  no <- ctx$near("DT.ODA.ODAT.CD", BASE, 3); grant <- min(max(no$v %||% 0, 0) / 1e6 * 0.30, 0.05 * gdp0)
  soc <- 0.01 * gdp0
  ctx$A("Transfers", sprintf(paste0("remittances = WDI BX.TRF.PWKR.CD.DT %s (%.0f US$ mn); budget grants = 30%% of net ODA (WDI ",
        "DT.ODA.ODAT.CD %s) = %.0f; government transfers to households = 1%% of GDP (%.0f) - illustrative"), .s(nr$y), rem, .s(no$y), grant, soc))
  add("HH", "row", rem); add("SAV", "HH", rem); add("SAV", "row", -rem)
  add("gov", "row", grant); add("SAV", "gov", grant); add("SAV", "row", -grant)
  add("HH", "gov", soc); add("SAV", "gov", -soc); add("SAV", "HH", soc)
  taxes <- nsum(N, function(r, c) r == "gov" & startsWith(c, "tax-"))
  nt <- ctx$near("GC.TAX.TOTL.GD.ZS", BASE, 4); trat <- nt$v
  top <- 0
  if (!is.null(trat) && trat != 0) {
    top <- max(0, trat / 100 * gdp0 - taxes)
    ctx$note(sprintf("tax revenue GTAP %.1f%% of GDP; WDI GC.TAX.TOTL.GD.ZS %s %.1f%%", 100 * taxes / gdp0, .s(nt$y), trat))
  } else ctx$A("Direct taxes", "no WDI tax revenue data: GTAP taxes kept")
  if (top > 0) {
    add("tax-dir", "HH", top); add("gov", "tax-dir", top); add("SAV", "HH", -top); add("SAV", "gov", top)
    ctx$A("Direct taxes", sprintf(paste0("household direct taxes raised by %.0f US$ mn (%.1f%% of GDP) so that total tax revenue matches WDI ",
          "(GTAP covers few income taxes)"), top, 100 * top / gdp0))
  }
  # minimum savings: households 5% of income, government 1% of GDP; shortfalls covered by transfers from abroad
  tt <- ntotals(N); hhinc <- tt$rt[["HH"]]; hhsav <- nget(N, "SAV", "HH")
  if (hhsav < 0.05 * hhinc) {
    x <- 0.05 * hhinc - hhsav
    add("HH", "row", x); add("SAV", "HH", x); add("SAV", "row", -x)
    ctx$A("Transfers", sprintf(paste0("household savings below 5%% of income: additional private transfers from abroad of %.0f US$ mn ",
          "(%.1f%% of GDP) instead of foreign savings"), x, 100 * x / gdp0))
  }
  govsav <- nget(N, "SAV", "gov")
  if (govsav < 0.01 * gdp0) {
    x <- 0.01 * gdp0 - govsav
    add("gov", "row", x); add("SAV", "gov", x); add("SAV", "row", -x)
    ctx$A("Transfers", sprintf(paste0("government savings below 1%% of GDP: additional budget support from abroad of %.0f US$ mn ",
          "(%.1f%% of GDP) instead of foreign savings"), x, 100 * x / gdp0))
  }
  # ---- 4. households: rural / urban
  hh_split(ctx, N)
  build_sam3(ctx)
}

#' HH -> h-rur / h-urb
hh_split <- function(ctx, N) {
  add <- function(r, c, v) nadd(N, r, c, v)
  nr <- ctx$near("SP.RUR.TOTL.ZS", BASE, 2, 50.0); rur <- nr$v / 100
  ctx$rur_share_pop <- rur
  sv <- ctx$survey
  if (!is.null(sv)) {
    sm <- sv$summary; rownames(sm) <- sm$area
    ratio <- sm["urban", "pc_consumption_usd"] / sm["rural", "pc_consumption_usd"]
    les <- sv$les
    fs <- c(rural = les$budget_share[les$area == "rural" & les$group == "food"][1], urban = les$budget_share[les$area == "urban" & les$group == "food"][1])
    src <- sprintf("survey %s %s", if ("survey" %in% names(sm)) sm$survey[1] else "?", if ("year" %in% names(sm)) sm$year[1] else "?")
  } else {
    ratio <- 2.0; fs <- c(rural = 0.60, urban = 0.45); src <- "assumption"
    ctx$A("Rural / urban households", paste0("urban per-capita consumption = 2.0 x rural; food budget shares 0.60 rural, ",
          "0.45 urban (no household survey)"))
  }
  ratio <- min(max(ratio, 1.1), 4.0)
  thC <- rur / (rur + (1 - rur) * ratio)
  ctx$note(sprintf(paste0("households: rural population share %.3f (WDI %s); urban/rural per-capita consumption %.2f (%s); ",
           "rural share of consumption %.3f"), rur, .s(nr$y), ratio, src, thC))
  # consumption: RAS on the 2-column matrix, seeded by food / non-food weights
  food <- c("c-cere", "c-vegf", "c-ocrp", "c-lvst", "c-fish", "c-food")
  K <- nkeys(N); K <- K[K$c == "HH" & startsWith(K$r, "c-"), ]
  cons <- setNames(unlist(mget(K$k, envir = N)), K$r)
  C <- sum(cons); Cfood <- sum(cons[names(cons) %in% food])
  isf <- names(cons) %in% food
  fr <- ifelse(isf, fs[["rural"]] / max(Cfood / C, 1e-6), (1 - fs[["rural"]]) / max(1 - Cfood / C, 1e-6))
  fu <- ifelse(isf, fs[["urban"]] / max(Cfood / C, 1e-6), (1 - fs[["urban"]]) / max(1 - Cfood / C, 1e-6))
  seed <- cbind(cons * thC * fr, cons * (1 - thC) * fu)
  tgt <- c(thC * C, (1 - thC) * C)
  for (it in 1:200) {
    s <- rowSums(seed); ok <- abs(s) > 1e-12
    seed[ok, ] <- seed[ok, ] * (cons[ok] / s[ok])
    for (j in 1:2) seed[, j] <- seed[, j] * (tgt[j] / sum(seed[, j]))
  }
  # factor income: land and unskilled labour mostly rural, skilled labour and capital mostly urban
  fac <- vapply(c("f-labn", "f-labs", "f-labt", "f-capprv", "f-land"), function(f) npop(N, "HH", f), 0)
  Y <- sum(fac)
  other <- vapply(c("gov", "row"), function(c) npop(N, "HH", c), 0)
  tax <- npop(N, "tax-dir", "HH"); sav <- npop(N, "SAV", "HH")
  for (r in names(cons)) npop(N, r, "HH")
  rs <- c(`f-land` = 0.90, `f-labn` = min(0.95, rur * 1.10), `f-labs` = 0.25, `f-labt` = 0.10)
  s_avg <- sav / (Y + sum(other))
  target <- (thC * C + 0.2 * tax) / (1 - s_avg)
  rem_r <- target - sum(fac[names(rs)] * rs) - other[["row"]] * 0.4 - other[["gov"]] * rur
  kr <- if (fac[["f-capprv"]] > 0) rem_r / fac[["f-capprv"]] else 0.3
  kr <- min(max(kr, 0.05), 0.80)
  rs["f-capprv"] <- kr
  ctx$A("Rural / urban households", sprintf(paste0("factor income shares of rural households: land 0.90, unskilled labour %.2f, secondary ",
        "labour 0.25, tertiary labour 0.10, capital %.2f (capital share solved so that both groups save the same ",
        "share of income); remittances 40%% rural; direct taxes 20%% rural"), rs[["f-labn"]], kr))
  if (kr %in% c(0.05, 0.80)) ctx$note(sprintf("NOTE capital share of rural households at its bound (%.2f): savings rates differ by group", kr))
  inc <- c(`h-rur` = 0, `h-urb` = 0)
  for (f in names(fac)) {
    v <- fac[[f]]; add("h-rur", f, v * rs[[f]]); add("h-urb", f, v * (1 - rs[[f]]))
    inc["h-rur"] <- inc[["h-rur"]] + v * rs[[f]]; inc["h-urb"] <- inc[["h-urb"]] + v * (1 - rs[[f]])
  }
  for (c in names(other)) {
    v <- other[[c]]; sh <- if (c == "row") 0.4 else rur
    add("h-rur", c, v * sh); add("h-urb", c, v * (1 - sh))
    inc["h-rur"] <- inc[["h-rur"]] + v * sh; inc["h-urb"] <- inc[["h-urb"]] + v * (1 - sh)
  }
  for (j in 1:2) {
    h <- c("h-rur", "h-urb")[j]
    for (i in seq_along(cons)) add(names(cons)[i], h, seed[i, j])
    th <- if (h == "h-rur") 0.2 else 0.8
    add("tax-dir", h, tax * th)
    s <- inc[[h]] - tax * th - sum(seed[, j])
    add("SAV", h, s)
    ctx$note(sprintf("%s: income %.0f, consumption %.0f, savings %.0f (%.1f%% of income)", h, inc[[h]], sum(seed[, j]), s, 100 * s / inc[[h]]))
    if (s < 0) ctx$note(sprintf("WARNING %s savings negative", h))
  }
}

build_sam3 <- function(ctx) {
  N <- ctx$N; gdp0 <- ctx$gdp0
  add <- function(r, c, v) nadd(N, r, c, v)
  # ---- 5. capital accounts: institutions' savings and investment by capital type
  hsav <- c(`h-rur` = npop(N, "SAV", "h-rur"), `h-urb` = npop(N, "SAV", "h-urb"))
  govsav <- npop(N, "SAV", "gov"); rowsav <- npop(N, "SAV", "row"); npop(N, "INV", "SAV")
  K <- nkeys(N); K <- K[K$c == "INV", ]
  invcol <- setNames(unlist(mget(K$k, envir = N)), K$r); invtot <- sum(invcol)
  for (r in names(invcol)) npop(N, r, "INV")
  pshare <- 0.25; G0 <- pshare * invtot
  F_row <- max(0.10 * G0, min(0.4 * max(rowsav, 0), G0 - govsav))
  D_dom <- max(0.02 * invtot, G0 - govsav - F_row)
  G_inv <- govsav + F_row + D_dom
  if (G_inv > 0.6 * invtot) {
    x <- G_inv - 0.6 * invtot
    sh <- c(`h-rur` = ctx$rur_share_pop, `h-urb` = 1 - ctx$rur_share_pop)
    for (h in names(sh)) { add(h, "gov", x * sh[[h]]); hsav[h] <- hsav[[h]] + x * sh[[h]] }
    govsav <- govsav - x; G_inv <- 0.6 * invtot
    ctx$A("Government investment", sprintf(paste0("government savings exceed 60%% of total investment: %.0f US$ mn (%.1f%% of GDP) ",
          "transferred to households instead"), x, 100 * x / gdp0))
  }
  ctx$A("Government investment", sprintf(paste0("public investment = %.0f%% of total investment (%.0f US$ mn, %.1f%% of GDP), financed by ",
        "government savings %.0f, foreign project loans %.0f and domestic borrowing %.0f"),
        100 * G_inv / invtot, G_inv, 100 * G_inv / gdp0, govsav, F_row, D_dom))
  gshare <- c(inftrns = 0.38, infenr = 0.14, infwat = 0.07, infagr = 0.06, healthg = 0.07, edupg = 0.06, edusg = 0.05, edutg = 0.03, ogov = 0.14)
  ctx$A("Public investment by function", paste0("shares: ", paste(sprintf("%s %.2f", names(gshare), gshare), collapse = ", "),
        " (typical African public investment programmes; replace with the country's capital budget)"))
  for (r in names(invcol)) {
    v <- invcol[[r]]
    for (k in names(gshare)) add(r, paste0("inv-", k), v * G_inv / invtot * gshare[[k]])
    add(r, "inv-prv", v * (1 - G_inv / invtot))
  }
  add("cap-gov", "gov", govsav); add("cap-gov", "cap-row", F_row); add("cap-gov", "cap-ngov", D_dom)
  for (k in names(gshare)) add(paste0("inv-", k), "cap-gov", G_inv * gshare[[k]])
  add("cap-row", "row", rowsav); add("cap-ngov", "cap-row", rowsav - F_row)
  for (h in names(hsav)) add("cap-ngov", h, hsav[[h]])
  add("inv-prv", "cap-ngov", invtot - G_inv)
  # ---- 6. exports at most 90% of domestic output (after all restructuring); excess netted against imports
  changed <- FALSE
  K <- nkeys(N)
  for (c in sort(method = "radix", unique(K$r[startsWith(K$r, "c-")]))) {
    X <- nsum(N, function(r, cc) cc == c & startsWith(r, "a-")); E <- nget(N, c, "row"); tx <- nget(N, "tax-exp", c)
    if ((E != 0 || tx != 0) && (X <= 0 || E - tx <= 1e-6 * max(X, 1.0))) {
      npop(N, c, "row"); npop(N, "tax-exp", c); changed <- TRUE
      ctx$A("Exports", sprintf("%s: exports without domestic output removed", c)); next
    }
    if (E > 0 && E - tx > 0.90 * X) {
      d <- min(E - tx - 0.90 * X, E)
      nset(N, c, "row", E - d)
      M <- nget(N, "row", c); dm <- min(d, M)
      if (dm > 0) nset(N, "row", c, M - dm)
      changed <- TRUE
      ctx$A("Exports", sprintf("%s: exports reduced by %.1f US$ mn to 90%% of domestic output", c, d))
    }
  }
  if (changed) { ndropsmall(N); v <- clean_and_balance(nvec(N), rel = 0); rm(list = ls(N), envir = N); for (k in names(v)) N[[k]] <- v[[k]] }
  # ---- 7. check
  ndropsmall(N)
  v <- nvec(N); imb <- imbalance(v); gap <- if (length(imb)) max(abs(imb)) else 0
  ctx$note(sprintf("SDGSIM SAM: %d accounts, %d cells, max imbalance %.6f", length(unique(c(sam_rows(v), sam_cols(v)))), length(v), gap))
  if (gap > 1e-4 * gdp0) stop("SAM not balanced: ", paste(names(imb), signif(imb, 4), collapse = ", "))
  priv <- ctx$sectors[!ctx$sectors %in% c("admn", "educ", "heal") & vapply(ctx$sectors, function(s) nhas(N, paste0("a-", s), paste0("c-", s)), TRUE)]
  ctx$gshare <- gshare
  list(N = v, priv = priv)
}

#' rural share, poverty, Gini, Frisch and the source texts used by the workbooks
household_params <- function(ctx, N) {
  ctx$rur <- ctx$near("SP.RUR.TOTL.ZS", BASE, 2, 50.0)$v / 100
  sv <- ctx$survey
  pop <- ctx$near("SP.POP.TOTL", BASE, 1)$v / 1000
  R <- sam_rows(N); C <- sam_cols(N)
  cons <- vapply(c("h-rur", "h-urb"), function(h) sum(N[C == h & startsWith(R, "c-")]), 0)
  pc <- c(`h-rur` = cons[["h-rur"]] * 1e6 / (pop * 1000 * ctx$rur), `h-urb` = cons[["h-urb"]] * 1e6 / (pop * 1000 * (1 - ctx$rur)))
  if (!is.null(sv)) {
    sm <- sv$summary; rownames(sm) <- sm$area
    sname <- sprintf("%s %s", if ("survey" %in% names(sm)) sm$survey[1] else "survey", if ("year" %in% names(sm)) sm$year[1] else "")
    yr <- if ("year" %in% names(sm)) as.integer(substr(as.character(sm$year[1]), 1, 4)) else 2018L
    ctx$pov <- list(`h-rur` = list(p0 = sm["rural", "poverty_p0"], gini = sm["rural", "gini"], obs = as.integer(sm["rural", "obs"])),
                    `h-urb` = list(p0 = sm["urban", "poverty_p0"], gini = sm["urban", "gini"], obs = as.integer(sm["urban", "obs"])))
    ctx$pov_src <- sprintf("%s microdata (national poverty line), rural / urban", sname); ctx$pov_red <- FALSE
    ctx$povyear <- min(max(yr, BASE), 2030L)
    ctx$frisch <- c(`h-rur` = sm["rural", "frisch"], `h-urb` = sm["urban", "frisch"])
    ctx$frisch_src <- sprintf("%s per-capita consumption, Lluch-Powell-Williams: -36*cpc^-0.36", sname)
    ctx$les_src <- sprintf("%s Working-Leser Engel curves by group (food, health+education, housing, durables, other) mapped to commodities", sname)
  } else {
    n <- ctx$near("SI.POV.NAHC", BASE, 8)
    if (is.null(n$v)) { n <- ctx$near("SI.POV.DDAY", BASE, 8, 35.0); src <- sprintf("WDI SI.POV.DDAY (US$2.15 a day) %s", .s(n$y)) }
    else src <- sprintf("WDI SI.POV.NAHC (national line) %s", .s(n$y))
    nat <- n$v / 100
    pr <- min(nat * 1.3, 0.95); pu <- max((nat - ctx$rur * pr) / (1 - ctx$rur), 0.02)
    g <- ctx$near("SI.POV.GINI", BASE, 10, 40.0); gi <- g$v / 100
    ctx$pov <- list(`h-rur` = list(p0 = pr, gini = gi * 0.9), `h-urb` = list(p0 = pu, gini = gi))
    ctx$pov_src <- sprintf("%s; rural = 1.3 x national, urban residual; Gini WDI SI.POV.GINI %s (rural 0.9 x) - replace with survey values", src, .s(g$y))
    ctx$pov_red <- TRUE
    ctx$povyear <- BASE
    ctx$A("Poverty", paste0("no household survey: ", ctx$pov_src))
    ctx$frisch <- -36 * pmax(pc, 50)^(-0.36)
    ctx$frisch_src <- "Lluch-Powell-Williams -36*cpc^-0.36 with per-capita consumption from the SAM (US$)"
    ctx$les_src <- paste0("GTAP 11b CDE demand system (INCPAR, SUBPAR) income elasticities at 2017 budget shares; rural non-food ",
                          "+5% (no household survey)")
  }
  ctx$p0_nat <- ctx$rur * ctx$pov[["h-rur"]]$p0 + (1 - ctx$rur) * ctx$pov[["h-urb"]]$p0
}

#' build the dataset of GTAP country gcode into folder out (default builder/out/<Country>)
build <- function(gcode, robust = FALSE, short = FALSE, out = NULL) {
  BLOG$lines <- character(0)
  ctx <- new_ctx(gcode)
  ctx$out <- out %||% file.path(BUILDER_DIR, "out", ctx$name)
  if (robust) {
    ctx$drop_va <- 3e-3; ctx$lt_cap <- 5.0
    ctx$A("Robust build", paste0("second attempt: sectors below 0.3% of GDP dropped and long-run growth capped at 5% ",
          "(the first build did not solve over the whole period)"))
  }
  if (short) {
    ctx$t2end <- 2035L
    ctx$A("Simulation period", paste0("the model is solved 2017-2035 (it did not solve up to 2040 with this dataset); ",
          "use Simulation years to try a later final year after improving the data"))
  }
  dir.create(ctx$out, recursive = TRUE, showWarnings = FALSE)
  b <- build_sam(ctx); N <- b$N
  household_params(ctx, N)
  g <- build_general(ctx, N, b$priv); Wg <- g$W
  s <- build_sdg(ctx, g$ac); Ws <- s$W
  acset <- Wg$syms[["ac"]]
  years <- as.character(T11)
  for (x in sort(s$labels, method = "radix")) if (!acset$has(x) && !x %in% years && x != "dummy") acset$add(x)
  if (!acset$has("dummy")) acset$add("dummy")
  Wg$write(file.path(ctx$out, sprintf("%s-general-data.xlsx", ctx$pfx)))
  Ws$write(file.path(ctx$out, sprintf("%s-sdg-data.xlsx", ctx$pfx)))
  lg <- c(sprintf("%s SDGSIM dataset (base year 2017) - build log", ctx$name), "", ctx$notes, "", "ASSUMPTIONS (shown in red in the workbooks)",
          vapply(ctx$assump, function(a) sprintf("- %s: %s", a[1], a[2]), ""))
  con <- file(file.path(ctx$out, sprintf("%s-build-log.txt", ctx$pfx)), "w", encoding = "UTF-8"); writeLines(lg, con); close(con)
  ctx
}
