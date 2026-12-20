# mod.gms: automated set definitions and parameter calibration (sections "SAM corrections and automated set
# definitions" and "Parameter definitions"), part 1: sets, GDP, Frisch, data fills. Statement order follows mod.gms.

calibrate_params <- function(C) {
  calib_sets(C)
  calib_params2(C)
  invisible(C)
}

calib_sets <- function(C) {
  S <- C$S
  sam <- function(i, j) sv(S, i, j)
  a <- C$a; c <- C$c; f <- C$f; ins <- C$ins; h <- C$h
  insgov <- C$insgov; insrow <- C$insrow; flab <- C$flab; fcap <- C$fcap; fcapgov <- C$fcapgov
  capins <- C$capins; inv <- C$inv; dstk <- C$dstk; tax <- C$tax
  taximp <- C$taximp; taxexp <- C$taxexp; taxcom <- C$taxcom; taxact <- C$taxact
  tacd <- C$tacd; tace <- C$tace; tacm <- C$tacm
  acnt <- S$acc
  hh <- C$h; C$hh <- hh

  # ---------------- time sets (data1.gms)
  t1 <- C$t1; t2 <- C$t2
  t <- t2; C$t <- t
  tmin <- t[1]; tnotmin <- t[-1]
  C$tmin <- tmin; C$tnotmin <- tnotmin
  C$tmin2 <- if (length(t) >= 2) t[2] else ""
  C$tmin3 <- if (length(t) >= 3) t[3] else ""
  C$prev <- setNames(t[-length(t)], t[-1])
  C$ordt1 <- setNames(seq_along(t1), t1)
  C$tsolnb <- C$ordt1[[t[length(t)]]] - C$ordt1[[tmin]]
  if (!length(C$tminrep)) C$tminrep <- tmin
  if (!length(C$tmaxrep)) C$tmaxrep <- t[length(t)]

  # ---------------- SAM correction for exportables with negligible domestic sales
  for (cc in c) {
    x <- ssum(a, function(aa) sam(aa, cc)) - (ssum(insrow, function(r) sam(cc, r)) - ssum(taxexp, function(tx) sam(tx, cc)) -
                                                 ssum(tace, function(tx) sam(tx, cc)))
    if (abs(x) < 1e-6 && sany(insrow, function(r) sam(cc, r) != 0))
      for (r in insrow) setsam(S, cc, r, ssum(a, function(aa) sam(aa, cc)) + ssum(taxexp, function(tx) sam(tx, cc)) +
                                 ssum(tace, function(tx) sam(tx, cc)))
  }
  for (x in acnt) setsam(S, x, x, 0)
  settotals(S)

  # ---------------- institution and account sets
  C$insd <- minus(ins, insrow)
  insdng <- h; C$insdng <- insdng
  C$insng <- c(h, insrow)
  C$insnh <- sub_set(ins, function(x) x %in% insgov || x %in% insrow)
  C$insdnh <- sub_set(ins, function(x) x %in% insgov)
  C$hurb <- sub_set(h, function(x) length(C$hrur) > 0 && !(x %in% C$hrur))
  C$taxdir <- sub_set(tax, function(tx) sany(f, function(ff) sam(tx, ff) != 0) || sany(ins, function(i) sam(tx, i) != 0))
  capinsdng <- sub_set(capins, function(ci) sany(insdng, function(i) sam(ci, i) != 0)); C$capinsdng <- capinsdng
  capgov <- sub_set(capins, function(ci) sany(insgov, function(i) sam(ci, i) != 0))
  caprow <- sub_set(capins, function(ci) sany(insrow, function(i) sam(ci, i) != 0))
  C$capgov <- capgov; C$caprow <- caprow
  mcapins <- TSet(); for (ci in capins) for (i in ins) if (sam(ci, i) != 0) tadd(mcapins, ci, i)
  C$mcapins <- mcapins
  mfcapinv <- C$mfcapinv
  invprv <- sub_set(inv, function(iv) (sany(capinsdng, function(ci) sam(iv, ci) != 0) || sany(caprow, function(ci) sam(iv, ci) != 0)) &&
                      !sany(fcapgov, function(fg) thas(mfcapinv, fg, iv)))
  C$invprv <- invprv
  mactinv <- C$mactinv
  for (aa in a) for (iv in invprv) if (sany(f, function(ff) thas(mfcapinv, ff, iv) && sam(ff, aa) != 0)) tadd(mactinv, aa, iv)
  C$invgov <- sub_set(inv, function(iv) sany(capgov, function(ci) sam(iv, ci) != 0) && !(iv %in% invprv))
  C$fcapngo <- sub_set(fcap, function(ff) !(ff %in% fcapgov) && !sany(acnt, function(x) sam(ff, x) != 0))
  if (length(C$fcapngo)) unsupported("NGO capital (fcapngo) is not ported")

  # factor sets
  fexog <- sub_set(f, function(ff) !(ff %in% flab || ff %in% fcap || sany(f, function(fp) thas(C$mfacnest, fp, ff))))
  if (C$sdgmodel) fexog <- minus(fexog, flab)
  C$fexog <- fexog
  C$fcapprv <- minus(fcap, fcapgov)
  fprvmax <- smax(minus(fcap, fcapgov), function(fp) ssum(a, function(aa) sam(fp, aa)))
  C$fcapprv1 <- sub_set(fcap, function(ff) !(ff %in% fcapgov) && ssum(a, function(aa) sam(ff, aa)) >= fprvmax)
  mfcapgova <- TSet()
  for (fg in fcapgov) for (aa in a) if (sany(inv, function(iv) thas(mfcapinv, fg, iv) && thas(mactinv, aa, iv))) tadd(mfcapgova, fg, aa)
  C$mfcapgova <- mfcapgova
  fvafn <- sub_set(f, function(ff) ssum(a, function(aa) sam(ff, aa)) != 0 && !(ff %in% fcapgov))
  C$fvafn <- fvafn
  C$fvafncap <- inter(fcap, fvafn)
  C$fvanotvafn <- sub_set(f, function(ff) ssum(a, function(aa) sam(ff, aa)) != 0 && !(ff %in% fvafn))
  mfcapgovc <- TSet()
  for (fg in fcapgov) for (cc in c) if (sany(a, function(aa) thas(mfcapgova, fg, aa) && sam(aa, cc) != 0)) tadd(mfcapgovc, fg, cc)
  C$mfcapgovc <- mfcapgovc
  C$fcapgovser <- sub_set(fcapgov, function(fg) !(fg %in% C$fcapgovinf2))
  if (length(C$fcapgovser)) unsupported("government service capital outside fcapgovinf2 (DKGOVDEF1/2) is not ported")
  C$cinf <- character(0)
  C$cinf2 <- sub_set(c, function(cc) sany(C$fcapgovinf2, function(fg) thas(mfcapgovc, fg, cc)))

  # factor nest
  mfa2 <- TSet()
  for (ff in f) for (fp in f) for (aa in a) if (sam(ff, aa) != 0 && thas(C$mfacnest, ff, fp)) tadd(mfa2, ff, fp, aa)
  for (rep in 1:2) {
    new <- character(0)
    for (ff in f) for (fp in f) for (aa in a)
      if (sany(f, function(fpp) thas(mfa2, fpp, ff, aa)) && thas(C$mfacnest, ff, fp)) new <- c(new, pk(ff, fp, aa))
    for (k in new) assign(k, TRUE, envir = mfa2)
  }
  C$mfa2 <- mfa2
  m2 <- tmat(mfa2)
  fagg <- if (nrow(m2)) sub_set(f, function(ff) any(m2[, 2] == ff)) else character(0)
  C$fagg <- fagg
  mfagg <- TSet()
  for (ff in f) for (fp in f) for (aa in a)
    if (thas(mfa2, ff, fp, aa) || sany(fagg, function(fg) thas(mfa2, fg, fp, aa) && thas(mfa2, ff, fg, aa))) tadd(mfagg, ff, fp, aa)
  C$mfagg <- mfagg
  C$fdis <- sub_set(f, function(ff) ssum(a, function(aa) sam(ff, aa)) != 0 && !(ff %in% fcapgov))
  mfa <- TSet()
  for (ff in f) for (aa in a)
    if (sam(ff, aa) != 0 && !sany(f, function(fp) thas(mfa2, ff, fp, aa)) && !(ff %in% fcapgov)) tadd(mfa, ff, aa)
  for (ff in f) for (aa in a)
    if (!thas(mfa, ff, aa) && sany(f, function(fp) thas(mfa2, fp, ff, aa)) && !sany(f, function(fp) thas(mfa2, ff, fp, aa))) tadd(mfa, ff, aa)
  C$mfa <- mfa
  C$faggtop <- sub_set(f, function(ff) sany(a, function(aa) thas(mfa, ff, aa)))

  # commodity sets
  C$cd <- sub_set(c, function(cc) ssum(a, function(aa) sam(aa, cc)) - (ssum(insrow, function(r) sam(cc, r)) -
                     ssum(taxexp, function(tx) sam(tx, cc)) - ssum(tace, function(tx) sam(tx, cc))) > 1e-6)
  C$ce <- sub_set(c, function(cc) sany(insrow, function(r) sam(cc, r) != 0) || cc %in% C$cencet)
  C$cecet <- sub_set(C$ce, function(cc) !(cc %in% C$cencet)); C$cecet0 <- C$cecet
  C$cm <- sub_set(c, function(cc) sany(insrow, function(r) sam(r, cc) != 0)); C$cmarm <- C$cm
  C$ct <- sub_set(c, function(cc) sany(tacd, function(x) sam(cc, x) != 0) || sany(tace, function(x) sam(cc, x) != 0) ||
                     sany(tacm, function(x) sam(cc, x) != 0))

  # SDG sets
  mchdc <- C$mchdc
  for (cc in c) if (sany(c, function(cp) thas(mchdc, cc, cp))) tadd(mchdc, cc, cc)
  sdgscen <- C$sdgscen
  sdgk <- precs(sdgscen)
  hasscen <- function(s, cc = NA) { if (is.null(sdgk)) return(FALSE); ok <- sdgk$k[, 1] == s; if (!is.na(cc)) ok <- ok & sdgk$k[, 3] == cc; any(ok) }
  C$sdgstd <- sub_set(C$sdg, function(s) hasscen(s))
  msdgstd <- TSet(); for (s in C$sdg) for (cc in c) if (hasscen(s, cc)) tadd(msdgstd, s, cc)
  C$msdgstd <- msdgstd
  for (cc in c)
    if (!(sany(c, function(cp) thas(mchdc, cc, cp)) || sany(c, function(cp) thas(mchdc, cp, cc))) &&
        (cc %in% C$cedu || sany(C$sdg, function(s) thas(msdgstd, s, cc)))) tadd(mchdc, cc, cc)
  C$csdg <- sub_set(c, function(cc) sany(C$sdg, function(s) thas(msdgstd, s, cc)))
  mm <- tmat(mchdc)
  if (nrow(mm)) {
    o <- order(match(mm[, 1], c), match(mm[, 2], c))
    C$chd <- unique(mm[o, 1])
  } else C$chd <- character(0)
  C$sdgsing <- character(0); C$msdgdual <- TSet()
  C$cedunp1 <- minus(C$cedu, C$cedup1)
  behav <- c("neting1", "prom", "grdcont", "grdexit", "rep", "dropout"); C$behav <- behav
  C$behavlog <- c("prom", "grdcont", "neting1")
  mbehavres <- TSet(c("rep|prom", "dropout|prom", "grdexit|grdcont")); C$mbehavres <- mbehavres
  behavres <- sub_set(behav, function(b) sany(behav, function(bp) thas(mbehavres, b, bp))); C$behavres <- behavres
  mb2 <- TSet()
  for (b in behavres) for (bp in behavres) if (sany(C$behavlog, function(l) thas(mbehavres, b, l) && thas(mbehavres, bp, l))) tadd(mb2, b, bp)
  C$mbehavres2 <- mb2
  C$insngovagg <- "ngovagg"; C$insgovagg <- "govagg"
  ceduord <- setNames(seq_along(C$cedu), C$cedu)
  C$cedumax <- if (length(C$cedu)) C$cedu[length(C$cedu)] else character(0)
  C$grdcont010 <- Par(); C$demot010 <- Par()
  for (x in C$cedu) for (y in C$cedu) {
    if (ceduord[[x]] - ceduord[[y]] == 1) pset(C$grdcont010, 1, x, y)
    if (ceduord[[y]] - ceduord[[x]] == 1) pset(C$demot010, 1, x, y)
  }
  # education grade structure (data2.gms)
  grd <- C$grd
  ordgrd <- setNames(seq_along(grd), grd); C$ordgrd <- ordgrd
  mcedugrd <- TSet(); for (cc in C$cedu) for (g in grd) if (ordgrd[[g]] <= pg(C$yrcyc, cc)) tadd(mcedugrd, cc, g)
  C$mcedugrd <- mcedugrd
  mg <- tmat(mcedugrd)
  mx <- TSet(); mn <- TSet()
  for (cc in unique(mg[, 1])) {
    gs <- mg[mg[, 1] == cc, 2]; og <- ordgrd[gs]
    tadd(mx, cc, gs[which.max(og)]); tadd(mn, cc, gs[which.min(og)])
  }
  C$mcedugrdmax <- mx; C$mcedugrdmin <- mn
  mgg <- TSet()
  for (g in grd) for (gp in grd) if (sany(C$cedu, function(cc) thas(mcedugrd, cc, g)) && ordgrd[[g]] - ordgrd[[gp]] == 1) tadd(mgg, g, gp)
  C$mgrdgrd2 <- mgg
  C$total <- "total"
  shredu0 <- C$shredu0
  mbr <- TSet(); for (b in behavres) for (cc in c) if (pg(shredu0, b, cc, tmin) != 0) tadd(mbr, b, cc)
  C$mbehavresc <- mbr

  # ---------------- rule-item sets (data1.gms)
  C$acngovpay <- c("trngovrow", "trfacrow", "nffngov", "fdiz", "trrowngov", "dkngov", "dstkngov")
  C$acngovpayscal <- c("trngovrow", "trfacrow", "nffngov", "fdiz", "trrowngov", "dstkngov")
  acgovspnd <- c("trngovgov", "trrowgov", "qgz", "dkgovz", "ktrngovgov", "subcomz")
  C$acgovspndscal <- c("trngovgov", "trrowgov", "ktrngovgov", "subcomz")
  C$acgovrec <- union_set(c("trgovngov", "trgovrow", "ndfgov", "nffgov", "tax-dom"), tax)
  C$acgovrecscal <- union_set("trgovngov", tax)
  C$taxind <- sub_set(tax, function(tx) tx %in% taxexp || tx %in% taximp || tx %in% taxact || tx %in% taxcom)
  macgovdem <- TSet()
  for (cc in c) if (sany(insgov, function(g) sam(cc, g) != 0)) tadd(macgovdem, cc, cc)
  for (ff in fcap) if (sany(inv, function(iv) thas(mfcapinv, ff, iv) && sany(capgov, function(cg) sam(iv, cg) != 0))) tadd(macgovdem, ff, ff)
  for (x in acgovspnd) tadd(macgovdem, x, x)
  C$macgovdem <- macgovdem
  md1 <- sort(unique(tmat(macgovdem)[, 1]))
  C$acgovspnd <- c(acgovspnd, md1[!(md1 %in% acgovspnd)])

  # ---------------- GDP, gdpindex
  sm <- function(r, cc) { s <- 0; for (i in r) for (j in cc) s <- s + sam(i, j); s }
  GDPNOM00 <- sm(c, h) + sm(a, h) + sm(c, insgov) + sm(c, inv) + sm(c, dstk) + sm(c, insrow) - sm(insrow, c)
  C$gdpnom00 <- GDPNOM00
  gdpgrw <- C$gdpgrw
  gdpindex <- Par(); pset(gdpindex, 1, tmin)
  d0 <- 1
  for (tt in tnotmin) { pset(gdpindex, d0 * (1 + pg(gdpgrw, tt)), tt); d0 <- pg(gdpindex, tt) }
  C$gdpindex <- gdpindex
  C$absnom00 <- sm(c, h) + sm(a, h) + sm(c, insgov) + sm(c, inv) + sm(c, dstk)

  # ---------------- Frisch
  frisch <- C$frisch; if (is.null(frisch)) { frisch <- Par(); C$frisch <- frisch }
  pop0 <- C$pop0
  if (length(hh) == 1 && pg(pop0, hh[1], tmin) == 0) pset(pop0, pg(pop0, "total", tmin), hh[1], tmin)
  for (x in hh) if (pg(pop0, x, tmin) == 0) data_error(sprintf("population data (pop0) missing for household %s in the base year", x))
  if (!sany(hh, function(x) pg(frisch, x) != 0)) {
    md <- C$miscdata
    if (pg(md, "gdppcdol") == 0) data_error("neither frisch nor miscdata('gdppcdol') provided")
    uscpi <- c("1970" = 38.8, "2010" = 218.056, "2011" = 224.939, "2012" = 229.594, "2013" = 232.957, "2014" = 236.736,
               "2015" = 237.017, "2016" = 240.007, "2017" = 245.12, "2018" = 251.107, "2019" = 255.657)
    gdppcusd <- (GDPNOM00 / pg(pop0, "total", tmin)) / pg(md, "exr00dol")
    for (x in hh) {
      ypclcu <- ssum(c, function(cc) sam(cc, x)) / pg(pop0, x, tmin)
      ypcusd <- ypclcu / pg(md, "exr00dol") * (GDPNOM00 / sm(c, hh)) * (pg(md, "gdppcdol") / gdppcusd)
      u <- if (is.na(uscpi[tmin])) 245.12 else uscpi[[tmin]]
      ypc70 <- ypcusd / (u / uscpi[["1970"]])
      pset(frisch, -36 * ypc70^(-0.36), x)
    }
  }

  # diagnostics-data.inc fills
  if (is.null(C$savelas)) C$savelas <- Par()
  for (x in insdng) if (pg(C$savelas, x) == 0 && sany(capins, function(ci) sam(ci, x) != 0)) pset(C$savelas, EPS, x)
  if (is.null(C$tfpexoggrw)) C$tfpexoggrw <- Par()
  for (aa in a) for (tt in tnotmin) if (pg(C$tfpexoggrw, aa, tt) == 0) pset(C$tfpexoggrw, pg(C$miscdata, "tfpexoggrw"), aa, tt)
  if (is.null(C$govspndgrw0)) C$govspndgrw0 <- Par()
  for (cc in c) {
    if (!sany(insgov, function(g) sam(cc, g) != 0)) next
    b <- pg(C$govspndgrw0, cc, tmin)
    for (tt in t) if (pg(C$govspndgrw0, cc, tt) == 0) pset(C$govspndgrw0, if (b != 0) b else pg(gdpgrw, tt), cc, tt)
  }
  for (ff in f) {
    if (!sany(inv, function(iv) thas(mfcapinv, ff, iv) && sany(capgov, function(cg) sam(iv, cg) != 0))) next
    b <- pg(C$govspndgrw0, ff, tmin)
    for (tt in t) if (pg(C$govspndgrw0, ff, tt) == 0) pset(C$govspndgrw0, if (b != 0) b else pg(gdpgrw, tt), ff, tt)
  }
  netprfrat <- Par()
  for (ff in C$fvafncap) {
    if (ssum(a, function(aa) sam(ff, aa)) != 0) pset(netprfrat, pg(C$miscdata, "netprfrat"), ff)
    if (pg(netprfrat, ff) < 0.01 || pg(netprfrat, ff) > 0.99) data_error("miscdata('netprfrat') missing or outside [0.01,0.99]")
  }
  C$netprfrat <- netprfrat
  if (pg(C$miscdata, "tfplagtrd") == 0) data_error("missing value for miscdata('tfplagtrd')")
  if (is.null(C$ngovpaygdp0)) C$ngovpaygdp0 <- Par()
  if (pg(C$ngovpaygdp0, "dstkngov", tmin) == 0)
    pset(C$ngovpaygdp0, ssum(dstk, function(d) ssum(capinsdng, function(ci) sam(d, ci))) / GDPNOM00, "dstkngov", tmin)
  tradelas <- C$tradelas
  for (cc in c) {
    if (!(cc %in% C$ce) || (cc %in% C$ce && !(cc %in% C$cd))) pset(tradelas, 0, cc, "sigmat")
    if (!(cc %in% C$cm) || (cc %in% C$cm && !(cc %in% C$cd))) pset(tradelas, 0, cc, "sigmaq")
  }
  if (is.null(C$prodelasva)) C$prodelasva <- Par()
  if (is.null(C$prodelasva2)) C$prodelasva2 <- Par()
  for (aa in a) if (scol(S, aa) == 0) { pset(C$prodelasva, 0, aa); pclear(C$prodelasva2, NA, aa) }
  prodelasac <- C$prodelasac; if (is.null(prodelasac)) { prodelasac <- Par(); C$prodelasac <- prodelasac }
  for (cc in c) {
    pset(prodelasac, 8, cc)                               # template: prodelasac(c) = 8
    if (ssum(a, function(aa) sam(aa, cc)) == 0) pset(prodelasac, 0, cc)
  }
  if (is.null(C$leselas1)) C$leselas1 <- Par()
  r <- precs(C$leselas1); if (!is.null(r)) for (i in seq_along(r$v)) if (sam(r$k[i, 1], r$k[i, 2]) == 0) rm(list = r$keys[i], envir = C$leselas1)
  for (nm in c("pwegrw", "pwmgrw")) {
    if (is.null(C[[nm]])) assign(nm, Par(), envir = C)
    st <- if (nm == "pwegrw") C$ce else C$cm
    r <- precs(C[[nm]]); if (!is.null(r)) for (i in seq_along(r$v)) if (!(r$k[i, 1] %in% st)) rm(list = r$keys[i], envir = C[[nm]])
  }
  invisible(C)
}

#' Exogenous tax-rate paths (taxrate0 data relative to the base year): x0(i,t) = x0(i,tmin)*rate(t)/rate(tmin).
.taxrate_path <- function(x0, taxrate0, taxset, items, t, tmin) {
  for (i in items) {
    base <- ssum(taxset, function(tx) pg(taxrate0, tx, i, tmin))
    if (base == 0) next
    for (tt in t) pset(x0, pg(x0, i, tmin) * ssum(taxset, function(tx) pg(taxrate0, tx, i, tt)) / base, i, tt)
  }
}
