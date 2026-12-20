# mod.gms parameter calibration, part 2: prices and quantities, trade, production, factors, incomes, savings,
# demand, government, investment, stocks, TFP (statement order follows mod.gms).

calib_params2 <- function(C) {
  S <- C$S
  sam <- function(i, j) sv(S, i, j)
  ROW <- function(x) srow(S, x); COL <- function(x) scol(S, x)
  a <- C$a; c <- C$c; f <- C$f; ins <- C$ins; h <- C$h; hh <- C$hh
  insgov <- C$insgov; insrow <- C$insrow; flab <- C$flab; fcap <- C$fcap; fcapgov <- C$fcapgov
  capins <- C$capins; inv <- C$inv; dstk <- C$dstk; tax <- C$tax
  taximp <- C$taximp; taxexp <- C$taxexp; taxcom <- C$taxcom; taxact <- C$taxact; taxdir <- C$taxdir
  tacd <- C$tacd; tace <- C$tace; tacm <- C$tacm
  acnt <- S$acc
  t <- C$t; tmin <- C$tmin; tnotmin <- C$tnotmin; t1 <- C$t1; prev <- C$prev
  cd <- C$cd; ce <- C$ce; cm <- C$cm; ct <- C$ct
  insdng <- C$insdng; capinsdng <- C$capinsdng; capgov <- C$capgov; caprow <- C$caprow
  mcapins <- C$mcapins; mfcapinv <- C$mfcapinv; mactinv <- C$mactinv
  fvafn <- C$fvafn; mfa <- C$mfa; mfa2 <- C$mfa2; mfagg <- C$mfagg; fagg <- C$fagg
  gdpgrw <- C$gdpgrw; gdpindex <- C$gdpindex; GDPNOM00 <- C$gdpnom00; ABSNOM00 <- C$absnom00
  pop0 <- C$pop0; frisch <- C$frisch; tradelas <- C$tradelas; prodelasac <- C$prodelasac
  netprfrat <- C$netprfrat; md <- C$miscdata
  P <- function() Par()
  g1 <- function(p, ...) pg(p, ...)
  taxrate0 <- C$taxrate0

  # ---------------- prices and quantities
  EXR00 <- 1; C$exr00 <- EXR00
  psup <- 1
  PDS00 <- P(); PE00 <- P(); PX00 <- P(); PXAC00 <- P(); PA00 <- P()
  for (cc in cd) pset(PDS00, psup, cc)
  for (cc in ce) pset(PE00, psup, cc)
  for (cc in c) if (cc %in% cd || cc %in% ce) pset(PX00, psup, cc)
  for (aa in a) for (cc in c) if (sam(aa, cc) != 0) pset(PXAC00, psup, aa, cc)
  for (aa in a) pset(PA00, 1, aa)
  QA00 <- P(); QVA00 <- P(); PVA00 <- P(); QXAC00 <- P(); QX00 <- P(); QE00 <- P()
  for (aa in a) {
    pset(QA00, COL(aa) / g1(PA00, aa), aa)
    pset(QVA00, ssum(f, function(ff) sam(ff, aa)), aa)
    pset(PVA00, if (g1(QVA00, aa) == 0) 0 else ssum(f, function(ff) sam(ff, aa)) / g1(QVA00, aa), aa)
  }
  iva0 <- P()
  for (aa in a) for (tt in t) pset(iva0, g1(QVA00, aa) / g1(QA00, aa), aa, tt)
  for (aa in a) for (cc in c) if (sam(aa, cc) != 0) pset(QXAC00, sam(aa, cc) / g1(PXAC00, aa, cc), aa, cc)
  for (cc in c) {
    x <- ssum(a, function(aa) sam(aa, cc))
    if (x != 0) pset(QX00, x / g1(PX00, cc), cc)
    if (sany(insrow, function(r) sam(cc, r) != 0))
      pset(QE00, (ssum(insrow, function(r) sam(cc, r)) - ssum(taxexp, function(tx) sam(tx, cc)) - ssum(tace, function(tx) sam(tx, cc))) / g1(PE00, cc), cc)
  }
  qegrw <- C$qegrw; if (is.null(qegrw)) { qegrw <- P(); C$qegrw <- qegrw }
  for (cc in c) for (tt in tnotmin) if (pg(qegrw, cc, tt) == 0) pset(qegrw, pg(qegrw, cc, C$tmin2), cc, tt)
  for (cc in c) for (tt in t) if (pg(qegrw, cc, tt) == 0 && sany(insrow, function(r) sam(cc, r) != 0)) pset(qegrw, pg(gdpgrw, tt), cc, tt)
  te00 <- P(); te0 <- P()
  for (cc in c) {
    x <- ssum(insrow, function(r) sam(cc, r))
    if (x != 0) pset(te00, ssum(taxexp, function(tx) sam(tx, cc)) / x, cc)
    for (tt in t) pset(te0, g1(te00, cc), cc, tt)
  }
  .taxrate_path(te0, taxrate0, taxexp, c, t, tmin)
  QD00 <- P(); PDD00 <- P(); PM00 <- P(); QM00 <- P(); PWM00 <- P(); tm00 <- P(); tm0 <- P()
  for (cc in cd) pset(QD00, g1(QX00, cc) - g1(QE00, cc), cc)
  for (cc in c) if (g1(QD00, cc) != 0) pset(PDD00, (g1(PDS00, cc) * g1(QD00, cc) + ssum(tacd, function(x) sam(x, cc))) / g1(QD00, cc), cc)
  for (cc in c) { pset(PM00, g1(PDD00, cc), cc); if (g1(QD00, cc) == 0) pset(PM00, 1, cc) }
  for (cc in cm) pset(QM00, (ssum(insrow, function(r) sam(r, cc)) + ssum(taximp, function(tx) sam(tx, cc)) + ssum(tacm, function(x) sam(x, cc))) / g1(PM00, cc), cc)
  for (cc in c) {
    if (g1(QM00, cc) != 0) pset(PWM00, (ssum(insrow, function(r) sam(r, cc)) / EXR00) / g1(QM00, cc), cc)
    x <- ssum(insrow, function(r) sam(r, cc))
    if (x != 0) pset(tm00, ssum(taximp, function(tx) sam(tx, cc)) / x, cc)
    for (tt in t) pset(tm0, g1(tm00, cc), cc, tt)
  }
  .taxrate_path(tm0, taxrate0, taximp, c, t, tmin)
  QQ00 <- P(); PQ00 <- P(); tq00 <- P(); tq0 <- P()
  for (cc in c) {
    if (cc %in% cd || cc %in% cm) pset(QQ00, g1(QD00, cc) + g1(QM00, cc), cc)
    if (g1(QQ00, cc) != 0) pset(PQ00, (ROW(cc) - ssum(insrow, function(r) sam(cc, r))) / g1(QQ00, cc), cc)
    if (g1(QQ00, cc) != 0) pset(tq00, ssum(taxcom, function(tx) sam(tx, cc)) / (g1(PQ00, cc) * g1(QQ00, cc)), cc)
    for (tt in t) pset(tq0, g1(tq00, cc), cc, tt)
  }
  .taxrate_path(tq0, taxrate0, taxcom, c, t, tmin)
  # trade margins
  icd0 <- P(); ice0 <- P(); icm0 <- P()
  for (x in ct) {
    shd <- ssum(tacd, function(z) sam(x, z) / COL(z)); she <- ssum(tace, function(z) sam(x, z) / COL(z)); shm <- ssum(tacm, function(z) sam(x, z) / COL(z))
    for (cc in c) for (tt in t) {
      if (g1(QD00, cc) != 0) pset(icd0, (shd * ssum(tacd, function(z) sam(z, cc)) / g1(PQ00, x)) / g1(QD00, cc), x, cc, tt)
      if (g1(QE00, cc) != 0) pset(ice0, (she * ssum(tace, function(z) sam(z, cc)) / g1(PQ00, x)) / g1(QE00, cc), x, cc, tt)
      if (g1(QM00, cc) != 0) pset(icm0, (shm * ssum(tacm, function(z) sam(z, cc)) / g1(PQ00, x)) / g1(QM00, cc), x, cc, tt)
    }
  }
  PWE00 <- P()
  for (cc in c) if (g1(QE00, cc) != 0)
    pset(PWE00, (g1(PE00, cc) + ssum(ct, function(x) g1(PQ00, x) * g1(ice0, x, cc, tmin))) / ((1 - g1(te0, cc, tmin)) * EXR00), cc)
  PWM0 <- P(); PWE0 <- P()
  for (cc in c) {
    d1 <- g1(PWM00, cc); pset(PWM0, d1, cc, tmin)
    d2 <- g1(PWE00, cc); pset(PWE0, d2, cc, tmin)
    for (tt in tnotmin) {
      d1 <- d1 * (1 + pg(C$pwmgrw, cc, tt)); pset(PWM0, d1, cc, tt)
      d2 <- d2 * (1 + pg(C$pwegrw, cc, tt)); pset(PWE0, d2, cc, tt)
    }
  }
  QE0 <- P()
  for (cc in c) { d1 <- g1(QE00, cc); pset(QE0, d1, cc, tmin); for (tt in tnotmin) { d1 <- d1 * (1 + pg(qegrw, cc, tt)); pset(QE0, d1, cc, tt) } }
  C$qebar0 <- pcopy(QE0)
  # activity taxes
  ta00 <- P(); ta0 <- P()
  for (aa in a) { pset(ta00, ssum(taxact, function(tx) sam(tx, aa)) / ROW(aa), aa); for (tt in t) pset(ta0, g1(ta00, aa), aa, tt) }
  .taxrate_path(ta0, taxrate0, taxact, a, t, tmin)
  tva00 <- P(); tva0 <- P()
  theta0 <- P()
  for (aa in a) for (cc in c) if (g1(PXAC00, aa, cc) != 0)
    pset(theta0, ((sam(aa, cc) + ssum(h, function(x) pg(C$shrhome, aa, cc, x) * sam(aa, x))) / g1(PXAC00, aa, cc)) / g1(QA00, aa), aa, cc)
  QINTA00 <- P(); ica0 <- P(); inta0 <- P(); PINTA00 <- P()
  for (aa in a) {
    pset(QINTA00, ssum(c, function(cc) if (g1(PQ00, cc) != 0) sam(cc, aa) / g1(PQ00, cc) else 0), aa)
    for (cc in c) for (tt in t) if (g1(QINTA00, aa) != 0 && g1(PQ00, cc) != 0) pset(ica0, sam(cc, aa) / g1(PQ00, cc) / g1(QINTA00, aa), cc, aa, tt)
    for (tt in t) pset(inta0, g1(QINTA00, aa) / g1(QA00, aa), aa, tt)
    pset(PINTA00, ssum(c, function(cc) g1(ica0, cc, aa, tmin) * g1(PQ00, cc)), aa)
  }
  ica00 <- P(); for (aa in a) for (cc in c) pset(ica00, g1(ica0, cc, aa, tmin), cc, aa)
  C$ica00 <- ica00
  # price indices
  cwts <- P(); dwts <- P()
  totc <- ssum(c, function(cc) ssum(h, function(x) sam(cc, x)))
  for (cc in c) for (x in h) if (sam(cc, x) != 0) pset(cwts, sam(cc, x) / totc, cc, x)
  dfn <- function(cp) ssum(a, function(aa) sam(aa, cp)) - (ssum(insrow, function(r) sam(cp, r)) - ssum(tace, function(z) sam(z, cp)))
  dden <- ssum(c, dfn)
  for (cc in c) pset(dwts, dfn(cc) / dden, cc)
  cpiind <- ssum(c, function(cc) ssum(h, function(x) g1(cwts, cc, x) * g1(PQ00, cc)))
  CPI00 <- 1
  DPI00 <- ssum(cd, function(cc) g1(dwts, cc) * g1(PDS00, cc))
  # elasticities
  for (aa in a) if (pg(C$prodelasva, aa) == 0) pset(C$prodelasva, pg(md, "prodelasva"), aa)
  for (ff in f) for (aa in a) if (pg(C$prodelasva2, ff, aa) == 0 && sany(f, function(fp) thas(C$mfacnest, fp, ff))) pset(C$prodelasva2, pg(md, "prodelasva2"), ff, aa)
  for (aa in a) if (COL(aa) == 0) pset(C$prodelasva, 0, aa)
  rho_q <- P(); rho_t0 <- P(); rho_va <- P(); rho_va2 <- P(); rho_ac <- P()
  for (cc in c) {
    if (cc %in% cm && cc %in% cd) pset(rho_q, 1 / pg(tradelas, cc, "sigmaq") - 1, cc)
    if (cc %in% C$cecet && cc %in% cd) for (tt in t) pset(rho_t0, 1 / pg(tradelas, cc, "sigmat") + 1, cc, tt)
    if (pg(prodelasac, cc) != 0) pset(rho_ac, 1 / pg(prodelasac, cc) - 1, cc)
  }
  for (aa in a) pset(rho_va, 1 / pg(C$prodelasva, aa) - 1, aa)
  for (ff in f) for (aa in a) if (sany(f, function(fp) thas(mfa2, fp, ff, aa))) pset(rho_va2, 1 / pg(C$prodelasva2, ff, aa) - 1, ff, aa)
  delta_ac <- P(); alpha_ac <- P()
  for (cc in c) {
    pe <- pg(prodelasac, cc)
    if (pe == 0) next
    den <- ssum(a, function(aa) if (sam(aa, cc) != 0) g1(PXAC00, aa, cc) * g1(QXAC00, aa, cc)^(1 / pe) else 0)
    for (aa in a) if (sam(aa, cc) != 0) pset(delta_ac, g1(PXAC00, aa, cc) * g1(QXAC00, aa, cc)^(1 / pe) / den, aa, cc)
    if (sany(a, function(aa) g1(delta_ac, aa, cc) != 0)) {
      rr <- g1(rho_ac, cc)
      pset(alpha_ac, g1(QX00, cc) / (ssum(a, function(aa) if (g1(delta_ac, aa, cc) != 0) g1(delta_ac, aa, cc) * g1(QXAC00, aa, cc)^(-rr) else 0))^(-1 / rr), cc)
    }
  }

  # ---------------- depreciation, capital
  depr0 <- P()
  for (ff in fcap) for (tt in t) pset(depr0, pg(C$deprcap, ff, tt), ff, tt)
  for (ff in flab) for (tt in t) pset(depr0, pg(C$deprlab, ff, tt), ff, tt)
  for (ff in f) for (tt in t) if (g1(depr0, ff, tt) == 0) pset(depr0, g1(depr0, ff, tmin), ff, tt)
  depr00 <- P(); for (ff in f) pset(depr00, g1(depr0, ff, tmin), ff)
  qfbase <- C$qfbase
  for (ff in fcap) { g <- ssum(a, function(aa) sam(ff, aa)); if (g == 0) next; pset(qfbase, g / (g1(netprfrat, ff) + g1(depr00, ff)), ff, "total") }
  qf2base <- P()
  for (ff in f) for (x in acnt) {
    if (sam(ff, x) == 0) next
    if (pg(qfbase, ff, x) == 0) {
      if (pg(qfbase, ff, "total") != 0) pset(qf2base, pg(qfbase, ff, "total") * sam(ff, x) / ssum(acnt, function(y) sam(ff, y)), ff, x)
      else pset(qf2base, sam(ff, x), ff, x)
    }
  }
  r <- precs(qfbase); if (!is.null(r)) for (i in seq_along(r$v)) if (r$k[i, 2] != "total") psetk(qf2base, r$keys[i], r$v[i])
  QF00 <- P()
  for (ff in f) for (aa in a) if (g1(qf2base, ff, aa) != 0) pset(QF00, g1(qf2base, ff, aa), ff, aa)
  qfacgrw0 <- C$qfacgrw0; if (is.null(qfacgrw0)) { qfacgrw0 <- P(); C$qfacgrw0 <- qfacgrw0 }
  for (ff in f) for (tt in tnotmin) if (pg(qfacgrw0, ff, tt) == 0) pset(qfacgrw0, pg(qfacgrw0, ff, C$tmin2), ff, tt)
  for (ff in fcap) for (tt in tnotmin) pset(qfacgrw0, pg(gdpgrw, tt), ff, tt)
  QF0 <- P()
  for (ff in f) for (aa in a) {
    d1 <- g1(QF00, ff, aa); pset(QF0, d1, ff, aa, tmin)
    for (tt in tnotmin) { d1 <- d1 * (1 + pg(qfacgrw0, ff, tt)); pset(QF0, d1, ff, aa, tt) }
  }
  for (rep in 1:3) for (ff in f) for (aa in a) for (tt in t)
    if (g1(QF0, ff, aa, tt) == 0) pset(QF0, ssum(f, function(fp) if (thas(mfa2, fp, ff, aa)) g1(QF0, fp, aa, tt) else 0), ff, aa, tt)
  for (ff in f) for (aa in a) pset(QF00, g1(QF0, ff, aa, tmin), ff, aa)
  QFS00 <- P(); for (ff in fvafn) pset(QFS00, ssum(a, function(aa) g1(QF00, ff, aa)), ff)
  # institutional shares in factor income
  shif00 <- P(); shif0 <- P()
  for (i in ins) for (ff in f) {
    d <- ROW(ff) - ssum(taxdir, function(tx) sam(tx, ff))
    if (ROW(ff) != 0 && d != 0) pset(shif00, sam(i, ff) / d, i, ff)
  }
  for (i in ins) for (ff in f) for (tt in t) pset(shif0, g1(shif00, i, ff), i, ff, tt)
  for (ff in f) for (tt in t) {
    s <- ssum(ins, function(i) g1(shif0, i, ff, tt))
    if (s == 0) next
    for (i in ins) if (g1(shif0, i, ff, tt) != 0) pset(shif0, g1(shif0, i, ff, tt) / s, i, ff, tt)
  }
  uerat00 <- C$uerat00; if (is.null(uerat00)) { uerat00 <- P(); C$uerat00 <- uerat00 }
  UERAT0 <- P(); for (ff in f) for (tt in t) pset(UERAT0, pg(uerat00, ff), ff, tt)
  QFINS00 <- P()
  for (i in ins) for (ff in f) if (COL(ff) != 0 && ff %in% fvafn) pset(QFINS00, g1(shif00, i, ff) * g1(QFS00, ff) / (1 - pg(uerat00, ff)), i, ff)
  pop00 <- P()
  r <- precs(pop0); for (i in seq_along(r$v)) if (r$k[i, 2] == tmin) pset(pop00, r$v[i], r$k[i, 1])
  pset(pop00, ssum(hh, function(x) g1(pop00, x)), "total")
  QFINS0 <- P()
  for (i in ins) for (ff in f) {
    if (!(COL(ff) != 0 && ff %in% fvafn)) next
    v <- g1(QFINS00, i, ff); pset(QFINS0, v, i, ff, tmin)
    for (tt in tnotmin) { v <- v * (1 + pg(qfacgrw0, ff, tt)) + (if (ff %in% flab) 0 else pg(C$qfinsadj0, i, ff, tt)); pset(QFINS0, v, i, ff, tt) }
  }
  if (!C$sdgmodel) for (tt in t) {
    s0 <- ssum(ins, function(i) ssum(flab, function(ff) g1(QFINS00, i, ff)))
    st <- ssum(ins, function(i) ssum(flab, function(ff) g1(QFINS0, i, ff, tt)))
    for (i in ins) for (ff in flab) pset(QFINS0, g1(QFINS0, i, ff, tt) * (pg(pop0, "agelab", tt) * s0 / g1(pop00, "agelab")) / st, i, ff, tt)
  }
  qfinslab0 <- P(); for (i in ins) for (ff in flab) for (tt in t) pset(qfinslab0, g1(QFINS0, i, ff, tt), i, ff, tt)
  qfhhtot0 <- P()
  for (ff in C$fexog) {
    if (ff %in% flab) next
    v <- ssum(hh, function(x) g1(QFINS0, x, ff, tmin)); pset(qfhhtot0, v, ff, tmin)
    for (tt in tnotmin) { v <- v * (1 + pg(qfacgrw0, ff, tt)); pset(qfhhtot0, v, ff, tt) }
  }
  # wages
  wfa <- P(); WF00 <- P()
  for (ff in f) for (aa in a) if (g1(QF00, ff, aa) != 0) pset(wfa, sam(ff, aa) / g1(QF00, ff, aa), ff, aa)
  for (ff in fagg) for (aa in a) if (g1(QF00, ff, aa) != 0)
    pset(wfa, ssum(f, function(fp) if (sam(fp, aa) != 0 && thas(mfagg, fp, ff, aa)) sam(fp, aa) else 0) / g1(QF00, ff, aa), ff, aa)
  for (ff in f) {
    s1 <- ssum(a, function(aa) sam(ff, aa)); s2 <- ssum(a, function(aa) g1(QF00, ff, aa))
    if (s1 != 0 && s2 != 0) pset(WF00, s1 / s2, ff)
  }
  mg <- tmat(mfagg)
  for (ff in fagg) {
    s <- 0; if (nrow(mg)) for (k in which(mg[, 2] == ff)) s <- s + sam(mg[k, 1], mg[k, 3])
    pset(WF00, s / ssum(a, function(aa) g1(QF00, ff, aa)), ff)
  }
  PVAAVG00 <- ssum(a, function(aa) g1(PVA00, aa) * g1(QVA00, aa)) / ssum(a, function(aa) g1(QVA00, aa))
  phi_wf0 <- P()
  for (ff in f) for (x in c("qhpc", "pva", "erat", "uerat", "cpi")) if (pg(C$wfreselas, ff, x) != 0) pset(phi_wf0, pg(C$wfreselas, ff, x), ff, x)
  for (ff in flab) {
    if (!sany(acnt, function(x) sam(ff, x) != 0)) next
    for (x in c("qhpc", "pva", "erat")) pset(phi_wf0, 0, ff, x)
  }
  ueratmin <- C$ueratmin; if (is.null(ueratmin)) { ueratmin <- P(); C$ueratmin <- ueratmin }
  for (ff in f) for (tt in t) if (pg(ueratmin, ff, tt) == 0) pset(ueratmin, pg(ueratmin, ff, tmin), ff, tt)
  WFDIST00 <- P()
  for (ff in f) for (aa in a) if (sam(ff, aa) != 0 && g1(WF00, ff) != 0) pset(WFDIST00, g1(wfa, ff, aa) / g1(WF00, ff), ff, aa)
  for (ff in fagg) for (aa in a) if (g1(WF00, ff) != 0 && g1(wfa, ff, aa) != 0) pset(WFDIST00, g1(wfa, ff, aa) / g1(WF00, ff), ff, aa)
  fcapprvlowlim <- TSet()
  for (ff in fvafn) for (aa in a) if (ff %in% C$fcapprv1 && g1(QF00, ff, aa) != 0) tadd(fcapprvlowlim, ff, aa)
  C$fcapprvlowlim <- fcapprvlowlim
  shropsurp00 <- P()
  for (ff in f) for (aa in a) if (!(ff %in% fvafn) && sam(ff, aa) != 0) pset(shropsurp00, sam(ff, aa) / (g1(PVA00, aa) * g1(QVA00, aa)), ff, aa)
  # CES value added
  delta_va <- P()
  for (aa in a) {
    ra <- g1(rho_va, aa)
    den <- ssum(f, function(fp) if (fp %in% fvafn) g1(WFDIST00, fp, aa) * g1(WF00, fp) * g1(QF00, fp, aa)^(1 + ra) else 0)
    for (ff in f) if (thas(mfa, ff, aa)) pset(delta_va, g1(WFDIST00, ff, aa) * g1(WF00, ff) * g1(QF00, ff, aa)^(1 + ra) / den, ff, aa)
  }
  FPRD00 <- P(); mm <- tmat(mfa); if (nrow(mm)) for (k in seq_len(nrow(mm))) pset(FPRD00, 1, mm[k, 1], mm[k, 2])
  ALPHAVA00 <- P()
  for (aa in a) {
    ra <- g1(rho_va, aa)
    s <- ssum(f, function(ff) if (g1(delta_va, ff, aa) != 0) g1(delta_va, ff, aa) * (g1(FPRD00, ff, aa) * g1(QF00, ff, aa))^(-ra) else 0)
    if (s != 0) pset(ALPHAVA00, g1(QVA00, aa) / s^(-1 / ra), aa)
  }
  delta_va2 <- P(); alpha_va200 <- P()
  m2 <- tmat(mfa2)
  if (nrow(m2)) for (k in seq_len(nrow(m2))) {
    ff <- m2[k, 1]; fp <- m2[k, 2]; aa <- m2[k, 3]
    r2 <- g1(rho_va2, fp, aa)
    den <- ssum(f, function(fpp) if (thas(mfa2, fpp, fp, aa)) g1(WFDIST00, fpp, aa) * g1(WF00, fpp) * g1(QF00, fpp, aa)^(1 + r2) else 0)
    pset(delta_va2, g1(WFDIST00, ff, aa) * g1(WF00, ff) * g1(QF00, ff, aa)^(1 + r2) / den, ff, fp, aa)
  }
  for (fp in f) for (aa in a) {
    if (!sany(f, function(ff) thas(mfa2, ff, fp, aa))) next
    r2 <- g1(rho_va2, fp, aa)
    s <- ssum(f, function(ff) if (thas(mfa2, ff, fp, aa)) g1(delta_va2, ff, fp, aa) * g1(QF00, ff, aa)^(-r2) else 0)
    pset(alpha_va200, g1(QF00, fp, aa) / s^(-1 / r2), fp, aa)
  }
  QINT00 <- P()
  for (cc in c) for (aa in a) if (g1(PQ00, cc) != 0 && sam(cc, aa) != 0) pset(QINT00, sam(cc, aa) / g1(PQ00, cc), cc, aa)
  QT00 <- P()
  for (x in ct) pset(QT00, (ssum(tacd, function(z) sam(x, z)) + ssum(tace, function(z) sam(x, z)) + ssum(tacm, function(z) sam(x, z))) / g1(PQ00, x), x)
  delta_t0 <- P(); alpha_t0 <- P()
  for (cc in C$cecet) {
    if (!(cc %in% cd)) next
    rt <- g1(rho_t0, cc, tmin)
    d <- 1 / (1 + g1(PDS00, cc) / g1(PE00, cc) * (g1(QE00, cc) / g1(QD00, cc))^(rt - 1))
    for (tt in t) {
      pset(delta_t0, d, cc, tt)
      rr <- g1(rho_t0, cc, tt)
      pset(alpha_t0, g1(QX00, cc) / (d * g1(QE00, cc)^rr + (1 - d) * g1(QD00, cc)^rr)^(1 / rr), cc, tt)
    }
  }
  delta_q0 <- P(); alpha_q0 <- P()
  for (cc in c) {
    if (!(cc %in% cm && cc %in% cd)) next
    rq <- g1(rho_q, cc)
    pre <- (g1(PM00, cc) / g1(PDD00, cc)) * (g1(QM00, cc) / g1(QD00, cc))^(1 + rq)
    d <- pre / (1 + pre)
    for (tt in t) {
      pset(delta_q0, d, cc, tt)
      pset(alpha_q0, g1(QQ00, cc) / (d * g1(QM00, cc)^(-rq) + (1 - d) * g1(QD00, cc)^(-rq))^(-1 / rq), cc, tt)
    }
  }
  qfpc0 <- P()
  for (i in ins) for (ff in C$fexog) for (tt in t) if (!(ff %in% flab) && g1(pop00, i) != 0) pset(qfpc0, g1(QFINS00, i, ff) / g1(pop00, i), i, ff, tt)

  # ---------------- incomes, transfers
  YI00 <- P(); YF00 <- P(); YIF00 <- P()
  for (i in insdng) pset(YI00, ROW(i), i)
  for (ff in f) pset(YF00, ssum(acnt, function(x) sam(ff, x)), ff)
  for (i in ins) for (ff in f) pset(YIF00, sam(i, ff), i, ff)
  trnsfr00 <- P(); trnsfrpc00 <- P()
  insdnh <- C$insdnh
  for (x in insdnh) for (r in insrow) pset(trnsfr00, sam(x, r) / EXR00, x, r)
  for (x in hh) for (r in insrow) pset(trnsfrpc00, sam(x, r) / (EXR00 * g1(pop00, x)), x, r)
  for (ff in f) for (r in insrow) pset(trnsfr00, sam(ff, r) / EXR00, ff, r)
  for (x in insdnh) for (g in insgov) pset(trnsfr00, sam(x, g) / CPI00, x, g)
  for (r in insrow) for (g in insgov) pset(trnsfr00, sam(r, g) / EXR00, r, g)
  for (x in hh) for (g in insgov) pset(trnsfrpc00, sam(x, g) / (CPI00 * g1(pop00, x)), x, g)
  trgrw <- P()
  for (g in insgov) for (r in insrow) for (tt in t) {
    if (sam(g, r) != 0) pset(trgrw, pg(C$govrecgrw0, "trgovrow", tt), g, r, tt)
    if (sam(r, g) != 0) pset(trgrw, pg(C$govspndgrw0, "trrowgov", tt), r, g, tt)
  }
  for (g in insgov) for (x in insdng) for (tt in t)
    if (sam(g, x) != 0 && g1(trgrw, g, x, tt) == 0) pset(trgrw, pg(C$govrecgrw0, "trgovngov", tt), g, x, tt)
  ngp <- C$ngovpaygrw0
  for (x in insdng) for (r in insrow) for (tt in t) {
    if (sam(x, r) != 0) pset(trgrw, pg(ngp, "trngovrow", x, r, tt), x, r, tt)
    if (sam(r, x) != 0) pset(trgrw, pg(ngp, "trrowngov", r, x, tt), r, x, tt)
  }
  for (ff in f) for (r in insrow) for (tt in t) if (sam(ff, r) != 0) pset(trgrw, pg(ngp, "trfacrow", ff, r, tt), ff, r, tt)
  for (x in hh) for (r in insrow) for (tt in tnotmin)
    if (sam(x, r) != 0 && g1(trgrw, x, r, tt) == 0)
      pset(trgrw, pg(gdpgrw, tt) - (pg(pop0, "total", tt) / pg(pop0, "total", prev[[tt]]) - 1), x, r, tt)
  for (i in ins) for (ip in ins) for (tt in t) if (g1(trgrw, i, ip, tt) == 0 && sam(i, ip) != 0) pset(trgrw, pg(gdpgrw, tt), i, ip, tt)
  for (ff in f) for (r in insrow) for (tt in t) if (g1(trgrw, ff, r, tt) == 0 && sam(ff, r) != 0) pset(trgrw, pg(gdpgrw, tt), ff, r, tt)
  grow_path <- function(P00) {
    out <- P(); r <- precs(P00)
    if (!is.null(r)) for (i in seq_along(r$v)) {
      x <- r$v[i]; k <- r$keys[i]; psetk(out, pk(k, tmin), x)
      for (tt in tnotmin) { x <- x * (1 + pgk(trgrw, pk(k, tt))); psetk(out, pk(k, tt), x) }
    }
    out
  }
  TRNSFR0 <- grow_path(trnsfr00); TRNSFRPC0 <- grow_path(trnsfrpc00)
  tf0 <- P()
  for (ff in f) for (tt in t) if (COL(ff) != 0) pset(tf0, ssum(taxdir, function(tx) sam(tx, ff)) / COL(ff), ff, tt)
  .taxrate_path(tf0, taxrate0, taxdir, f, t, tmin)
  for (ff in f) for (tt in tnotmin) { x <- ssum(taxdir, function(tx) pg(taxrate0, tx, ff, tt)); if (x != 0) pset(tf0, x, ff, tt) }
  TRII00 <- P(); for (i in ins) for (x in insdng) pset(TRII00, sam(i, x), i, x)
  TRII0 <- grow_path(TRII00)
  shii00 <- P(); shii0 <- P()
  for (i in ins) for (x in insdng) {
    if (sam(i, x) == 0) next
    pset(shii00, sam(i, x) / (COL(x) - ssum(taxdir, function(tx) sam(tx, x)) - ssum(capins, function(ci) sam(ci, x))), i, x)
  }
  r <- precs(shii00); if (!is.null(r)) for (i in seq_along(r$v)) for (tt in t) psetk(shii0, pk(r$keys[i], tt), r$v[i])
  # savings
  savcalib0 <- P()
  for (i in insdng) { pset(savcalib0, 2, i); if (ssum(capins, function(ci) sam(ci, i)) < 0) pset(savcalib0, 1, i) }
  mps0 <- P(); for (x in h) pset(mps0, 0.24, x, t1[1])
  MPS0 <- P(); MPS00 <- P()
  for (i in insdng) {
    savi <- ssum(capins, function(ci) if (thas(mcapins, ci, i)) sam(ci, i) else 0)
    dispy <- COL(i) - ssum(taxdir, function(tx) sam(tx, i))
    if (g1(savcalib0, i) == 1) {
      for (tt in t) {
        pset(MPS0, if (g1(mps0, i, tt) != 0) g1(mps0, i, tt) else g1(mps0, i, tmin), i, tt)
        if (g1(MPS0, i, tt) == 0) pset(MPS0, savi / dispy, i, tt)
      }
      pset(MPS00, g1(MPS0, i, tmin), i)
    } else if (g1(savcalib0, i) == 2) {
      pset(MPS00, savi / dispy, i)
      for (tt in t) pset(MPS0, if (g1(mps0, i, tt) != 0 && g1(mps0, i, tmin) != 0) g1(MPS00, i) * g1(mps0, i, tt) / g1(mps0, i, tmin) else g1(MPS00, i), i, tt)
    }
  }
  TINS00 <- P(); tinsbar0 <- P()
  for (i in insdng) {
    x <- ssum(taxdir, function(tx) sam(tx, i))
    if (x != 0) pset(TINS00, x / COL(i), i)
    for (tt in t) pset(tinsbar0, g1(TINS00, i), i, tt)
  }
  .taxrate_path(tinsbar0, taxrate0, taxdir, insdng, t, tmin)
  savtaxadj <- C$savtaxadj
  mps010 <- P(); tins010 <- P()
  if (sany(h, function(x) pg(savtaxadj, "mps", x) != 0)) for (i in insdng) pset(mps010, pg(savtaxadj, "mps", i), i)
  if (pempty(mps010)) for (i in insdng) if (sany(capins, function(ci) sam(ci, i) != 0)) pset(mps010, 1, i)
  if (sany(h, function(x) pg(savtaxadj, "tins", x) != 0)) for (i in insdng) pset(tins010, pg(savtaxadj, "tins", i), i)
  if (pempty(tins010)) for (i in insdng) if (sany(taxdir, function(tx) sam(tx, i) != 0)) pset(tins010, 1, i)
  rho_sav0 <- P(); for (i in ins) pset(rho_sav0, pg(C$savelas, i), i)
  mpsbar0 <- P()
  for (i in insdng) for (tt in t) {
    if (!(g1(pop00, i) != 0 && g1(MPS0, i, tt) != 0)) next
    pset(mpsbar0, g1(MPS0, i, tt) / ((((1 - g1(TINS00, i)) * g1(YI00, i) / g1(pop00, i))^pg(C$savelas, i))), i, tt)
  }
  INSSAV00 <- P(); alpha_sav00 <- P()
  for (i in insdng) {
    pset(INSSAV00, ssum(capins, function(ci) if (thas(mcapins, ci, i)) sam(ci, i) else 0), i)
    v <- (g1(INSSAV00, i) / g1(pop00, i) - g1(MPS00, i) * (1 - g1(TINS00, i)) * g1(YI00, i) / g1(pop00, i)) / CPI00
    if (abs(v) < 1e-12) v <- 0
    pset(alpha_sav00, v, i)
  }
  # household demand (LES)
  EH00 <- P(); QH00 <- P()
  for (x in h) {
    pset(EH00, ssum(c, function(cc) sam(cc, x)) + ssum(a, function(aa) sam(aa, x)), x)
    for (cc in c) if (g1(PQ00, cc) != 0 && sam(cc, x) != 0) pset(QH00, sam(cc, x) / g1(PQ00, cc), cc, x)
  }
  # government
  YG00 <- ssum(insgov, COL)
  EG00 <- YG00 - ssum(capins, function(ci) ssum(insgov, function(g) if (thas(mcapins, ci, g)) sam(ci, g) else 0))
  QG00 <- P(); QG0 <- P()
  for (cc in c) {
    if (g1(PQ00, cc) != 0) pset(QG00, ssum(insgov, function(g) sam(cc, g) / g1(PQ00, cc)), cc)
    v <- g1(QG00, cc); pset(QG0, v, cc, tmin)
    for (tt in tnotmin) { v <- v * (1 + pg(C$govspndgrw0, cc, tt)); pset(QG0, v, cc, tt) }
  }
  qg010 <- P(); for (cc in c) for (tt in t) if (sany(insgov, function(g) sam(cc, g) != 0)) pset(qg010, 1, cc, cc, tt)
  GSAV00 <- ssum(capins, function(ci) ssum(insgov, function(g) if (thas(mcapins, ci, g)) sam(ci, g) else 0))
  # HD services
  mchdc <- C$mchdc
  mchdins <- TSet()
  for (x in C$chd) {
    if (ssum(c, function(cc) if (thas(mchdc, x, cc)) g1(QG00, cc) else 0) != 0) tadd(mchdins, x, "govagg")
    if (ssum(c, function(cc) if (thas(mchdc, x, cc)) g1(QQ00, cc) - g1(QG00, cc) else 0) > 1e-6) tadd(mchdins, x, "ngovagg")
  }
  C$mchdins <- mchdins
  C$chdces <- character(0); C$chdprfsub <- C$chd
  QHD0 <- P(); QHDAGG0 <- P()
  for (x in C$chd) for (tt in t) {
    pset(QHD0, ssum(c, function(cc) if (thas(mchdc, x, cc)) g1(QG0, cc, tt) else 0), x, "govagg", tt)
    pset(QHD0, ssum(c, function(cc) if (thas(mchdc, x, cc)) g1(QQ00, cc) * g1(gdpindex, tt) - g1(QG0, cc, tt) else 0), x, "ngovagg", tt)
    pset(QHDAGG0, g1(QHD0, x, "govagg", tt) + g1(QHD0, x, "ngovagg", tt), x, tt)
  }
  QHDAGG00 <- P(); for (x in C$chd) pset(QHDAGG00, g1(QHDAGG0, x, tmin), x)
  # LES calibration
  leselas1 <- C$leselas1
  for (cc in c) for (x in h) if (sam(cc, x) != 0 && pg(leselas1, cc, x) == 0) data_error(sprintf("missing leselas1 for %s, %s", cc, x))
  budshr <- P()
  for (x in h) {
    den <- ssum(c, function(cp) sam(cp, x)) + ssum(a, function(ap) sam(ap, x))
    for (cc in c) if (sam(cc, x) != 0) pset(budshr, sam(cc, x) / den, cc, x)
    if (sany(a, function(aa) sam(aa, x) != 0)) unsupported("home consumption (sam(a,h)) is not ported")
  }
  for (x in h) {
    el <- ssum(c, function(cc) g1(budshr, cc, x) * pg(leselas1, cc, x))
    if (el == 0) next
    for (cc in c) if (pg(leselas1, cc, x) != 0) pset(leselas1, pg(leselas1, cc, x) / el, cc, x)
  }
  beta_m00 <- P(); beta_m0 <- P(); gamma_m <- P()
  for (cc in c) for (x in h) {
    pset(beta_m00, g1(budshr, cc, x) * pg(leselas1, cc, x), cc, x)
    for (tt in t) pset(beta_m0, g1(beta_m00, cc, x), cc, x, tt)
    if (g1(budshr, cc, x) != 0)
      pset(gamma_m, (((ssum(c, function(cp) sam(cp, x)) + ssum(a, function(ap) sam(ap, x))) / g1(PQ00, cc)) *
                       (g1(budshr, cc, x) + g1(beta_m00, cc, x) / pg(frisch, x))) / g1(pop00, x), cc, x)
  }
  for (x in h) {
    sb <- ssum(c, function(cc) g1(pop00, x) * g1(gamma_m, cc, x) * g1(PQ00, cc))
    fr2 <- -g1(EH00, x) / (g1(EH00, x) - sb)
    if (abs(pg(frisch, x) - fr2) > 1e-6) data_error(sprintf("inconsistent LES parameters for %s (Frisch %g vs %g)", x, pg(frisch, x), fr2))
  }
  # investment
  QINV00 <- P(); capcomp0 <- P()
  for (cc in c) for (iv in inv) if (g1(PQ00, cc) != 0 && sam(cc, iv) != 0) pset(QINV00, sam(cc, iv) / g1(PQ00, cc), cc, iv)
  for (ff in fcap) {
    tot <- 0
    for (cc in c) {
      v <- ssum(inv, function(iv) if (thas(mfcapinv, ff, iv) && g1(PQ00, cc) != 0) sam(cc, iv) / g1(PQ00, cc) else 0)
      if (v != 0) { pset(capcomp0, v, cc, ff, tmin); tot <- tot + v }
    }
    for (cc in c) {
      if (g1(capcomp0, cc, ff, tmin) == 0) next
      v <- g1(capcomp0, cc, ff, tmin) / tot
      for (tt in t) pset(capcomp0, v, cc, ff, tt)
    }
  }
  PK00 <- P()
  for (ff in fcap) pset(PK00, ssum(c, function(cc) ssum(inv, function(iv) if (thas(mfcapinv, ff, iv)) g1(capcomp0, cc, ff, tmin) * g1(PQ00, cc) else 0)), ff)
  qdstg00 <- P(); qdstdng00 <- P()
  for (cc in c) {
    if (!(g1(PQ00, cc) != 0 && sany(dstk, function(d) sam(cc, d) != 0))) next
    pset(qdstg00, ssum(dstk, function(d) (sam(cc, d) / ssum(c, function(cp) sam(cp, d))) *
                         ssum(capins, function(ci) if (sany(insgov, function(g) sam(ci, g) != 0)) sam(d, ci) else 0) / g1(PQ00, cc)), cc)
    pset(qdstdng00, ssum(dstk, function(d) (sam(cc, d) / ssum(c, function(cp) sam(cp, d))) *
                           ssum(capins, function(ci) if (sany(insdng, function(x) sam(ci, x) != 0)) sam(d, ci) else 0) / g1(PQ00, cc)), cc)
  }
  qdstg0 <- P(); qdstdng0 <- P()
  for (cc in c) for (tt in t) { pset(qdstg0, g1(qdstg00, cc), cc, tt); pset(qdstdng0, g1(qdstdng00, cc), cc, tt) }
  FSAV00 <- ssum(capins, function(ci) ssum(insrow, function(r) if (thas(mcapins, ci, r)) sam(ci, r) else 0)) / EXR00
  fdi00 <- P(); fdi0 <- P()
  for (r in insrow) pset(fdi00, ssum(inv, function(iv) ssum(caprow, function(cr) sam(iv, cr))) / EXR00, r)
  for (r in insrow) pset(fdi0, g1(fdi00, r), r, tmin)
  d0 <- ssum(insrow, function(r) g1(fdi00, r))
  for (tt in tnotmin) {
    for (r in insrow) pset(fdi0, d0 * (1 + pg(ngp, "fdiz", "fdiz", r, tt)), r, tt)
    d0 <- ssum(insrow, function(r) g1(fdi0, r, tt))
  }
  NFFG00 <- ssum(capins, function(ci) ssum(insgov, function(g) if (thas(mcapins, ci, g)) ssum(caprow, function(cr) sam(ci, cr)) else 0)) / EXR00
  NFFDNG00 <- ssum(capinsdng, function(ci) ssum(caprow, function(cr) sam(ci, cr))) / EXR00
  NDFG00 <- ssum(capgov, function(cg) ssum(capinsdng, function(ci) sam(cg, ci)))
  NFFG0 <- P(); NFFDNG0 <- P(); NDFG0 <- P()
  for (tt in t) { pset(NFFG0, NFFG00, tt); pset(NFFDNG0, NFFDNG00, tt); pset(NDFG0, NDFG00, tt) }
  nffggrw <- P(); nffdnggrw <- P(); ndfggrw2 <- P()
  for (tt in t) {
    if (NFFG00 > 0) pset(nffggrw, pg(C$govrecgrw0, "nffgov", tt), tt)
    if (NFFDNG00 > 0) pset(nffdnggrw, ssum(capinsdng, function(ci) ssum(insrow, function(r) pg(ngp, "nffngov", ci, r, tt))), tt)
    if (NDFG00 != 0) pset(ndfggrw2, pg(C$govrecgrw0, "ndfgov", tt), tt)
  }
  for (z in list(list(NFFG0, nffggrw, NFFG00), list(NFFDNG0, nffdnggrw, NFFDNG00), list(NDFG0, ndfggrw2, NDFG00))) {
    if (pempty(z[[2]])) next
    x <- z[[3]]
    for (tt in tnotmin) { x <- x * (1 + pg(z[[2]], tt)); pset(z[[1]], x, tt) }
  }
  DRF00 <- 0
  DRF0 <- if (is.null(C$drf0)) P() else pcopy(C$drf0)
  pset(DRF0, DRF00, tmin)
  fsavalt <- NFFG00 + NFFDNG00 + ssum(insrow, function(r) g1(fdi0, r, tmin)) - g1(DRF0, tmin)
  if (abs(fsavalt - FSAV00) > 1e-5) data_error(sprintf("inconsistent foreign savings in the SAM (FSAV00 = %g, sum of financing = %g)", FSAV00, fsavalt))
  for (i in ins) if (g1(MPS0, i, tmin) != 0 && i %in% insdng && !(i %in% hh)) pset(rho_sav0, EPS, i)
  # investment shares
  gfcfshr0 <- P()
  shrinvcapins <- function(iv, ci) { s <- ssum(inv, function(ivp) sam(ivp, ci)); if (s == 0) 0 else sam(iv, ci) / s }
  for (ff in fcap) for (i in C$insng) {
    v <- ssum(inv, function(iv) if (thas(mfcapinv, ff, iv)) ssum(capins, function(ci) if (thas(mcapins, ci, i)) shrinvcapins(iv, ci) else 0) else 0)
    for (tt in t) pset(gfcfshr0, v, ff, i, tt)
  }
  INVVALDNG00 <- ssum(inv, function(iv) ssum(capinsdng, function(ci) sam(iv, ci)))
  INVVAL00 <- P()
  totsavdng <- ssum(capins, function(ci) ssum(insdng, function(x) sam(ci, x)))
  for (x in insdng) pset(INVVAL00, INVVALDNG00 * ssum(capins, function(ci) sam(ci, x)) / totsavdng, x)
  # domestic tax scaling indicators td01
  td010 <- P()
  for (tx in tax) for (tt in t) if (sany(acnt, function(x) (x %in% ins || x %in% f) && sam(tx, x) != 0)) for (x in acnt) pset(td010, 1, tx, x, tt)
  for (tx in c(taxcom, taxact)) for (tt in t) if (sany(acnt, function(x) sam(tx, x) != 0)) for (x in acnt) pset(td010, 1, tx, x, tt)
  for (tt in t) { pset(td010, 1, "tax-dir", "h-rur", tt); pset(td010, 1, "tax-dir", "h-urb", tt) }
  r <- precs(td010)
  for (i in seq_along(r$v)) {
    tx <- r$k[i, 1]; x <- r$k[i, 2]
    del <- FALSE
    if (tx == "taxfac") del <- TRUE
    else if (tx %in% taxdir) del <- (!(x %in% ins) || sam(tx, x) == 0 || !(x %in% insdng))
    else if (tx %in% taxcom) del <- (!(x %in% c) || sam(tx, x) == 0)
    else if (tx %in% taxact) del <- (!(x %in% a) || sam(tx, x) == 0)
    if (!(tx %in% tax)) del <- TRUE
    if (del) rm(list = r$keys[i], envir = td010)
  }
  GDPNOMASHR00 <- P()
  den <- ssum(a, function(aa) g1(PVA00, aa) * g1(QVA00, aa))
  for (aa in a) pset(GDPNOMASHR00, g1(PVA00, aa) * g1(QVA00, aa) / den, aa)
  GDPREAL00 <- GDPNOM00
  # government spending / receipts items
  GOVSPND00 <- P()
  for (ff in fcap) pset(GOVSPND00, ssum(inv, function(iv) if (thas(mfcapinv, ff, iv)) ssum(capins, function(ci) ssum(insgov, function(g) if (thas(mcapins, ci, g)) sam(iv, ci) else 0)) else 0), ff)
  for (cc in c) pset(GOVSPND00, ssum(insgov, function(g) sam(cc, g)), cc)
  pset(GOVSPND00, ssum(insdng, function(x) ssum(insgov, function(g) sam(x, g))), "trngovgov")
  pset(GOVSPND00, ssum(insrow, function(r) ssum(insgov, function(g) sam(r, g))), "trrowgov")
  pset(GOVSPND00, ssum(c, function(cc) ssum(insgov, function(g) sam(cc, g))), "qgz")
  pset(GOVSPND00, ssum(inv, function(iv) ssum(capins, function(ci) ssum(insgov, function(g) if (thas(mcapins, ci, g)) sam(iv, ci) else 0))), "dkgovz")
  pset(GOVSPND00, ssum(capinsdng, function(ci) ssum(capgov, function(cg) sam(ci, cg))), "ktrngovgov")
  GOVSPNDGDP00 <- P(); GOVSPNDABS00 <- P()
  for (k in pkeys(GOVSPND00)) { psetk(GOVSPNDGDP00, k, GOVSPND00[[k]] / GDPNOM00); psetk(GOVSPNDABS00, k, GOVSPND00[[k]] / ABSNOM00) }
  acgovspnd_all <- unique(c(pkeys(GOVSPND00), C$acgovspnd))
  GOVSPND0 <- P(); GOVSPNDGDP0 <- if (is.null(C$govspndgdp0)) P() else pcopy(C$govspndgdp0)
  GOVSPNDABS0 <- if (is.null(C$govspndabs0)) P() else pcopy(C$govspndabs0)
  for (z in list(list(GOVSPND0, GOVSPND00), list(GOVSPNDGDP0, GOVSPNDGDP00), list(GOVSPNDABS0, GOVSPNDABS00))) {
    Pz <- z[[1]]; P00 <- z[[2]]
    for (x in acgovspnd_all) {
      pset(Pz, pg(P00, x), x, tmin)
      for (tt in tnotmin) if (pg(Pz, x, tt) == 0 && pg(Pz, x, tmin) != 0) pset(Pz, pg(P00, x), x, tt)
    }
  }
  GOVREC00 <- P()
  pset(GOVREC00, ssum(insgov, function(g) ssum(insdng, function(x) sam(g, x))), "trgovngov")
  pset(GOVREC00, ssum(insgov, function(g) ssum(insrow, function(r) sam(g, r))), "trgovrow")
  pset(GOVREC00, ssum(capgov, function(cg) ssum(capinsdng, function(ci) sam(cg, ci))), "ndfgov")
  pset(GOVREC00, ssum(capgov, function(cg) ssum(caprow, function(cr) sam(cg, cr))), "nffgov")
  for (tx in tax) pset(GOVREC00, ssum(acnt, function(x) sam(tx, x)), tx)
  pset(GOVREC00, ssum(tax, function(tx) if (tx %in% taxdir || tx %in% taxact || tx %in% taxcom) ssum(acnt, function(x) sam(tx, x)) else 0) -
         ssum(taxdir, function(tx) ssum(f, function(ff) sam(tx, ff))), "tax-dom")
  GOVREC0 <- P(); GOVRECGDP00 <- P(); GOVRECABS00 <- P()
  GOVRECGDP0 <- if (is.null(C$govrecgdp0)) P() else pcopy(C$govrecgdp0)
  GOVRECABS0 <- if (is.null(C$govrecabs0)) P() else pcopy(C$govrecabs0)
  for (x in pkeys(GOVREC00)) {
    v <- GOVREC00[[x]]
    for (tt in t) pset(GOVREC0, v, x, tt)
    pset(GOVRECGDP00, v / GDPNOM00, x); pset(GOVRECABS00, v / ABSNOM00, x)
    pset(GOVRECGDP0, pg(GOVRECGDP00, x), x, tmin); pset(GOVRECABS0, pg(GOVRECABS00, x), x, tmin)
    for (tt in tnotmin) {
      if (pg(GOVRECGDP0, x, tt) == 0 && pg(GOVRECGDP0, x, tmin) != 0) pset(GOVRECGDP0, pg(GOVRECGDP00, x), x, tt)
      if (pg(GOVRECABS0, x, tt) == 0 && pg(GOVRECABS0, x, tmin) != 0) pset(GOVRECABS0, pg(GOVRECABS00, x), x, tt)
    }
  }
  DKNGABS00 <- P(); DKNGGDP00 <- P()
  for (ff in fcap) {
    v <- ssum(inv, function(iv) if (thas(mfcapinv, ff, iv)) ssum(capins, function(ci) if (ci %in% capinsdng || ci %in% caprow) sam(iv, ci) else 0) else 0)
    pset(DKNGABS00, v / ABSNOM00, ff); pset(DKNGGDP00, v / GDPNOM00, ff)
  }
  TRDGDP00 <- ssum(c, function(cc) ssum(insrow, function(r) sam(cc, r) + sam(r, cc))) / GDPREAL00
  TRDGDPA00 <- P()
  for (aa in a) pset(TRDGDPA00, ssum(c, function(cc) if (g1(theta0, aa, cc) != 0) ssum(insrow, function(r) sam(cc, r) + sam(r, cc)) else 0) /
                       (g1(PVA00, aa) * g1(QVA00, aa)), aa)
  GDPREALFC00 <- GDPNOM00 - ssum(insgov, function(g) ssum(C$taxind, function(tx) sam(g, tx)))
  GDPREALFC0 <- P()
  x <- GDPREALFC00; pset(GDPREALFC0, x, tmin)
  for (tt in tnotmin) { x <- x * (1 + pg(gdpgrw, tt)); pset(GDPREALFC0, x, tt) }
  # non-government payments
  NGOVPAY00 <- P()
  pset(NGOVPAY00, ssum(insdng, function(x) ssum(insrow, function(r) sam(x, r))), "trngovrow")
  pset(NGOVPAY00, ssum(f, function(ff) ssum(insrow, function(r) sam(ff, r))), "trfacrow")
  pset(NGOVPAY00, ssum(capinsdng, function(ci) ssum(caprow, function(cr) sam(ci, cr))), "nffngov")
  pset(NGOVPAY00, ssum(C$invprv, function(iv) ssum(caprow, function(cr) sam(iv, cr))), "fdiz")
  pset(NGOVPAY00, ssum(insrow, function(r) ssum(f, function(ff) sam(r, ff))), "trrowfac")
  pset(NGOVPAY00, ssum(insrow, function(r) ssum(insdng, function(x) sam(r, x))), "trrowngov")
  pset(NGOVPAY00, ssum(inv, function(iv) ssum(capinsdng, function(ci) sam(iv, ci))), "dkngov")
  pset(NGOVPAY00, ssum(dstk, function(d) ssum(capinsdng, function(ci) sam(d, ci))), "dstkngov")
  pset(NGOVPAY00, pg(NGOVPAY00, "dkngov") + pg(NGOVPAY00, "dstkngov"), "gcf")
  pset(NGOVPAY00, ssum(c, function(cc) ssum(insgov, function(g) sam(cc, g))) + ssum(inv, function(iv) ssum(capgov, function(cg) sam(iv, cg))) +
         ssum(dstk, function(d) ssum(capgov, function(cg) sam(d, cg))), "demgov")
  pset(NGOVPAY00, ssum(c, function(cc) ssum(insrow, function(r) sam(r, cc) - sam(cc, r))), "trddef")
  NGOVPAY0 <- P(); NGOVPAYABS00 <- P(); NGOVPAYGDP00 <- P()
  NGOVPAYGDP0 <- pcopy(C$ngovpaygdp0); NGOVPAYABS0 <- if (is.null(C$ngovpayabs0)) P() else pcopy(C$ngovpayabs0)
  for (x in pkeys(NGOVPAY00)) for (tt in t) pset(NGOVPAY0, NGOVPAY00[[x]], x, tt)
  for (x in C$acngovpay) { pset(NGOVPAYABS00, pg(NGOVPAY00, x) / ABSNOM00, x); pset(NGOVPAYGDP00, pg(NGOVPAY00, x) / GDPNOM00, x) }
  for (x in pkeys(NGOVPAY00)) {
    pset(NGOVPAYGDP0, pg(NGOVPAYGDP00, x), x, tmin); pset(NGOVPAYABS0, pg(NGOVPAYABS00, x), x, tmin)
    for (tt in tnotmin) {
      if (pg(NGOVPAYGDP0, x, tt) == 0 && pg(NGOVPAYGDP0, x, tmin) != 0) pset(NGOVPAYGDP0, pg(NGOVPAYGDP00, x), x, tt)
      if (pg(NGOVPAYABS0, x, tt) == 0 && pg(NGOVPAYABS0, x, tmin) != 0) pset(NGOVPAYABS0, pg(NGOVPAYABS00, x), x, tt)
    }
  }
  qfinsadj0 <- P()
  # investment by institution, government capital stocks
  DKINS00 <- P()
  for (ff in fcap) {
    if (g1(PK00, ff) == 0) next
    for (g in insgov) pset(DKINS00, ssum(inv, function(iv) if (thas(mfcapinv, ff, iv)) ssum(capgov, function(cg) sam(iv, cg)) else 0) / g1(PK00, ff), g, ff)
    for (r in insrow) pset(DKINS00, ssum(inv, function(iv) if (thas(mfcapinv, ff, iv)) ssum(caprow, function(cr) sam(iv, cr)) else 0) / g1(PK00, ff), r, ff)
    for (x in insdng)
      pset(DKINS00, (ssum(inv, function(iv) if (thas(mfcapinv, ff, iv)) ssum(capinsdng, function(ci) sam(iv, ci)) else 0) *
                       ssum(capinsdng, function(ci) sam(ci, x)) / ssum(capinsdng, function(ci) ssum(insdng, function(y) sam(ci, y)))) / g1(PK00, ff), x, ff)
  }
  DKINS0 <- P()
  r <- precs(C$dkins0); if (!is.null(r)) for (i in seq_along(r$v)) psetk(DKINS0, r$keys[i], r$v[i] * pg(C$scaling0, "sam"))
  for (k in pkeys(DKINS00)) psetk(DKINS0, pk(k, tmin), DKINS00[[k]])
  for (i in ins) for (ff in C$fvafncap) for (tt in t) pset(DKINS0, g1(DKINS00, i, ff) * g1(gdpindex, tt), i, ff, tt)
  # government capital stocks
  govcapstock <- P()
  govinv <- C$govinv
  t11 <- C$t11
  ordt11 <- setNames(seq_along(t11), t11)
  govsergrw <- C$govsergrw
  for (ff in fcapgov) {
    pset(govcapstock, 0, ff)
    if (sany(t11, function(x) pg(govinv, ff, x) != 0) && sany(c, function(cc) thas(C$mfcapgovc, ff, cc) && pg(govsergrw, cc) != 0)) pset(govcapstock, 1, ff)
    if (sany(t11, function(x) pg(C$govinvpim, ff, x) != 0)) pset(govcapstock, 2, ff)
    if (pg(C$govcapstk00, ff) != 0) pset(govcapstock, 3, ff)
  }
  for (ff in fcapgov)
    if (!(pg(govcapstock, ff) == 1) && pg(govcapstock, ff) == 0 && sany(insgov, function(g) g1(DKINS00, g, ff) != 0))
      data_error(sprintf("no data for the government capital stock %s (govinv0, govinvpim or govcapstk00)", ff))
  for (ff in fcapgov) {
    if (pg(govcapstock, ff) != 1) next
    yrs <- t11[vapply(t11, function(x) pg(govinv, ff, x) != 0, TRUE)]
    mx <- max(ordt11[yrs]); mn <- min(ordt11[yrs])
    govcapnew <- ssum(yrs, function(x) pg(govinv, ff, x) * (1 - g1(depr00, ff))^(mx - ordt11[[x]]))
    shrnondepr <- (1 - g1(depr00, ff))^(1 + mx - mn)
    noyrsgovinv <- function(cc) {
      n <- 0
      for (fx in fcap) for (iv in inv) for (aa in a) {
        if (!(thas(mfcapinv, fx, iv) && thas(mactinv, aa, iv) && sam(aa, cc) != 0)) next
        n <- n + sum(vapply(t11, function(x) pg(govinv, fx, x) != 0, TRUE))
      }
      n
    }
    conrat <- ssum(c, function(cc) if (thas(C$mfcapgovc, ff, cc) && pg(govsergrw, cc) != 0) (1 + pg(govsergrw, cc))^noyrsgovinv(cc) else 0)
    prehist <- govcapnew / (conrat - shrnondepr)
    if (prehist < 0) data_error(sprintf("negative pre-history government capital stock for %s", ff))
    base <- (prehist * shrnondepr + govcapnew) / g1(PK00, ff)
    if (base < 0) data_error(sprintf("negative base-year government capital stock for %s", ff))
    for (g in insgov) {
      if (!sany(inv, function(iv) thas(mfcapinv, ff, iv) && sany(capins, function(ci) thas(mcapins, ci, g) && sam(iv, ci) != 0))) next
      pset(QFINS00, base, g, ff)
    }
  }
  for (ff in fcapgov) for (g in insgov) if (pg(govcapstock, ff) == 3) pset(QFINS00, pg(C$govcapstk00, ff), g, ff)
  for (i in ins) for (ff in fcapgov) {
    v <- g1(QFINS00, i, ff); pset(QFINS0, v, i, ff, tmin)
    if (!(i %in% insgov)) next
    for (tt in tnotmin) { v <- v * (1 + ssum(c, function(cc) if (thas(C$mfcapgovc, ff, cc)) pg(C$govspndgrw0, cc, tt) else 0)); pset(QFINS0, v, i, ff, tt) }
  }
  for (i in ins) for (ff in fcapgov) {
    pset(DKINS0, g1(DKINS00, i, ff), i, ff, tmin)
    if (!(i %in% insgov)) next
    v <- g1(DKINS00, i, ff)
    for (tt in tnotmin) { if (pg(C$govspndgrw0, ff, tt) == 0) next; v <- v * (1 + pg(C$govspndgrw0, ff, tt)); pset(DKINS0, v, i, ff, tt) }
  }
  for (g in insgov) for (ff in fcapgov) for (tt in tnotmin) {
    if (pg(C$govspndgrw0, ff, tt) != 0) next
    pset(DKINS0, g1(QFINS0, g, ff, tt) * (ssum(c, function(cc) if (thas(C$mfcapgovc, ff, cc)) pg(C$govspndgrw0, cc, tt) else 0) + g1(depr00, ff)), g, ff, tt)
  }
  shrdkgov0 <- P(); for (ff in C$fcapgovinf2) for (tt in t) pset(shrdkgov0, 1, ff, tt)
  DKGOV00 <- P(); for (ff in fcapgov) pset(DKGOV00, ssum(insgov, function(g) g1(DKINS00, g, ff)) / g1(shrdkgov0, ff, tmin), ff)
  QFCAPRED0 <- P(); for (i in ins) for (ff in fcap) for (tt in t) pset(QFCAPRED0, (1 - g1(depr0, ff, tt)) * g1(QFINS0, i, ff, tt), i, ff, tt)
  C$fintrat <- if (is.null(C$fintrat0)) P() else pcopy(C$fintrat0)
  # TFP and trade weights
  tfplagtrd <- pg(md, "tfplagtrd")
  ordt1 <- C$ordt1
  tfptrdwt0 <- P()
  for (x in t) for (y in t1) { d <- ordt1[[x]] - ordt1[[y]]; if (d >= 0 && d <= tfplagtrd - 1) pset(tfptrdwt0, 1 / tfplagtrd, x, y) }
  for (x in t) {
    s <- ssum(t1, function(y) pg(tfptrdwt0, x, y))
    if (s != 1) pset(tfptrdwt0, 1 - ssum(t1, function(y) if (y == t1[1]) 0 else pg(tfptrdwt0, x, y)), x, t1[1])
  }
  for (k in pkeys(tfptrdwt0)) if (abs(tfptrdwt0[[k]]) < 1e-6) rm(list = k, envir = tfptrdwt0)
  alphavag0 <- P(); for (aa in C$aprv) for (tt in tnotmin) pset(alphavag0, pg(C$tfpexoggrw, aa, tt), aa, tt)
  ALPHAVA20 <- P(); for (aa in a) pset(ALPHAVA20, g1(ALPHAVA00, aa), aa, tmin)
  tfp010 <- C$tfp010; if (is.null(tfp010)) { tfp010 <- P(); C$tfp010 <- tfp010 }
  if (!sany(a, function(aa) pg(tfp010, aa, tmin) != 0)) for (aa in a) pset(tfp010, if (aa %in% C$aprv) 1 else 0, aa, tmin)
  for (aa in a) for (tt in t) if (pg(tfp010, aa, tt) == 0) pset(tfp010, pg(tfp010, aa, tmin), aa, tt)
  for (i in seq_along(t)) { if (i == 1) next; for (aa in a) pset(ALPHAVA20, g1(ALPHAVA20, aa, t[i - 1]) * (1 + g1(alphavag0, aa, t[i - 1])), aa, t[i]) }
  tfpelas0 <- P()
  for (aa in a) for (tt in t) { v <- pg(C$tfpelastrd0, aa, tt); if (v == 0) v <- pg(C$tfpelastrd0, aa, tmin); pset(tfpelas0, v, aa, "trdgdp", tt) }
  mpcapgov0 <- C$mpcapgov0; if (is.null(mpcapgov0)) { mpcapgov0 <- P(); C$mpcapgov0 <- mpcapgov0 }
  mfcaptfp <- TSet(); for (ff in fcap) if (pg(mpcapgov0, ff) != 0) tadd(mfcaptfp, ff, ff)
  mtfp0 <- P()
  r <- precs(C$mtfp0); if (!is.null(r)) for (i in seq_along(r$v)) if (sany(fcap, function(x) thas(mfcaptfp, x, r$k[i, 2]))) psetk(mtfp0, r$keys[i], r$v[i])
  for (ff in f) if ((pg(mpcapgov0, ff) != 0) != sany(a, function(aa) g1(mtfp0, aa, ff) != 0))
    data_error(sprintf("mpcapgov0 and mtfp0 must both be non-zero or both be zero for %s", ff))
  sva <- ssum(f, function(ff) ssum(a, function(aa) sam(ff, aa)))
  mpk00 <- P()
  for (aa in a) for (ff in f) {
    if (!(pg(mpcapgov0, ff) != 0 && g1(mtfp0, aa, ff) != 0)) next
    pset(mpk00, pg(mpcapgov0, ff) * (ssum(f, function(fp) sam(fp, aa)) / sva) * g1(mtfp0, aa, ff), aa, ff)
  }
  for (ff in f) {
    s <- ssum(a, function(aa) g1(mpk00, aa, ff))
    if (s == 0) next
    for (aa in a) if (g1(mpk00, aa, ff) != 0) pset(mpk00, g1(mpk00, aa, ff) * pg(mpcapgov0, ff) / s, aa, ff)
  }
  fpelas0 <- P()
  r <- precs(C$fpelas00); if (!is.null(r)) for (i in seq_along(r$v)) for (tt in t) pset(fpelas0, r$v[i], r$k[i, 2], r$k[i, 3], r$k[i, 1], tt)
  fprdbar0 <- P()
  for (ff in f) for (aa in a) {
    if (!(g1(delta_va, ff, aa) != 0 || sany(f, function(fp) g1(delta_va2, ff, fp, aa) != 0))) next
    v <- 1; pset(fprdbar0, v, ff, aa, tmin)
    for (tt in tnotmin) { v <- v * (1 + pg(C$fprdbargrw, ff, aa, tt)); pset(fprdbar0, v, ff, aa, tt) }
  }
  QHPC00 <- ssum(c, function(cc) ssum(hh, function(x) sam(cc, x))) / g1(pop00, "total")
  GNEPC00 <- (ssum(c, function(cc) ssum(h, function(x) g1(PQ00, cc) * g1(QH00, cc, x))) + ssum(c, function(cc) g1(PQ00, cc) * g1(QG00, cc)) +
              ssum(c, function(cc) ssum(inv, function(iv) g1(PQ00, cc) * g1(QINV00, cc, iv))) +
              ssum(c, function(cc) g1(PQ00, cc) * g1(qdstg00, cc)) + ssum(c, function(cc) g1(PQ00, cc) * g1(qdstdng00, cc))) / g1(pop00, "total")

  # ---------------- store
  st <- list(pds00 = PDS00, pe00 = PE00, px00 = PX00, pxac00 = PXAC00, pa00 = PA00, qa00 = QA00, qva00 = QVA00, pva00 = PVA00,
    iva0 = iva0, qxac00 = QXAC00, qx00 = QX00, qe00 = QE00, qe0 = QE0, te00 = te00, te0 = te0, qd00 = QD00, pdd00 = PDD00,
    pm00 = PM00, qm00 = QM00, pwm00 = PWM00, tm00 = tm00, tm0 = tm0, qq00 = QQ00, pq00 = PQ00, tq00 = tq00, tq0 = tq0,
    icd0 = icd0, ice0 = ice0, icm0 = icm0, pwe00 = PWE00, pwm0 = PWM0, pwe0 = PWE0, ta00 = ta00, ta0 = ta0, tva00 = tva00,
    tva0 = tva0, theta0 = theta0, qinta00 = QINTA00, ica0 = ica0, inta0 = inta0, pinta00 = PINTA00, cwts = cwts, dwts = dwts,
    rho_q = rho_q, rho_t0 = rho_t0, rho_va = rho_va, rho_va2 = rho_va2, rho_ac = rho_ac, delta_ac = delta_ac,
    alpha_ac = alpha_ac, depr0 = depr0, depr00 = depr00, qf00 = QF00, qf0 = QF0, qfs00 = QFS00, shif00 = shif00,
    shif0 = shif0, uerat0 = UERAT0, qfins00 = QFINS00, pop00 = pop00, qfins0 = QFINS0, qfinslab0 = qfinslab0,
    qfhhtot0 = qfhhtot0, wf00 = WF00, wfa = wfa, phi_wf0 = phi_wf0, wfdist00 = WFDIST00, shropsurp00 = shropsurp00,
    delta_va = delta_va, fprd00 = FPRD00, alphava00 = ALPHAVA00, delta_va2 = delta_va2, alpha_va200 = alpha_va200,
    qint00 = QINT00, qt00 = QT00, delta_t0 = delta_t0, alpha_t0 = alpha_t0, delta_q0 = delta_q0, alpha_q0 = alpha_q0,
    qfpc0 = qfpc0, yi00 = YI00, yf00 = YF00, yif00 = YIF00, trnsfr00 = trnsfr00, trnsfrpc00 = trnsfrpc00,
    trnsfr0 = TRNSFR0, trnsfrpc0 = TRNSFRPC0, tf0 = tf0, trii00 = TRII00, trii0 = TRII0, shii00 = shii00,
    shii0 = shii0, mps0 = MPS0, mps00 = MPS00, tins00 = TINS00, tinsbar0 = tinsbar0, mps010 = mps010,
    tins010 = tins010, rho_sav0 = rho_sav0, mpsbar0 = mpsbar0, inssav00 = INSSAV00, alpha_sav00 = alpha_sav00,
    eh00 = EH00, qh00 = QH00, qg00 = QG00, qg0 = QG0, qg010 = qg010, qhd0 = QHD0, qhdagg0 = QHDAGG0,
    qhdagg00 = QHDAGG00, beta_m00 = beta_m00, beta_m0 = beta_m0, gamma_m = gamma_m, budshr = budshr,
    qinv00 = QINV00, capcomp0 = capcomp0, pk00 = PK00, qdstg00 = qdstg00, qdstdng00 = qdstdng00, qdstg0 = qdstg0,
    qdstdng0 = qdstdng0, fdi00 = fdi00, fdi0 = fdi0, nffg0 = NFFG0, nffdng0 = NFFDNG0, ndfg0 = NDFG0, drf0 = DRF0,
    gfcfshr0 = gfcfshr0, invval00 = INVVAL00, td010 = td010, gdpnomashr00 = GDPNOMASHR00, govspnd00 = GOVSPND00,
    govspndgdp00 = GOVSPNDGDP00, govspndabs00 = GOVSPNDABS00, govspnd0 = GOVSPND0, govspndgdp0 = GOVSPNDGDP0,
    govspndabs0 = GOVSPNDABS0, govrec00 = GOVREC00, govrec0 = GOVREC0, govrecgdp00 = GOVRECGDP00,
    govrecabs00 = GOVRECABS00, govrecgdp0 = GOVRECGDP0, govrecabs0 = GOVRECABS0, dkngabs00 = DKNGABS00,
    dknggdp00 = DKNGGDP00, trdgdpa00 = TRDGDPA00, gdprealfc0 = GDPREALFC0, ngovpay00 = NGOVPAY00, ngovpay0 = NGOVPAY0,
    ngovpayabs00 = NGOVPAYABS00, ngovpaygdp00 = NGOVPAYGDP00, ngovpaygdp0 = NGOVPAYGDP0, ngovpayabs0 = NGOVPAYABS0,
    qfinsadj0 = qfinsadj0, dkins00 = DKINS00, dkins0 = DKINS0, shrdkgov0 = shrdkgov0, dkgov00 = DKGOV00,
    qfcapred0 = QFCAPRED0, tfptrdwt0 = tfptrdwt0, alphavag0 = alphavag0, alphava20 = ALPHAVA20, tfpelas0 = tfpelas0,
    mtfp0 = mtfp0, mpk00 = mpk00, fpelas0 = fpelas0, fprdbar0 = fprdbar0, ueratmin = ueratmin, tfp010 = tfp010,
    govcapstock = govcapstock, mpcapgov0 = mpcapgov0, trgrw = trgrw)
  for (nm in names(st)) assign(nm, st[[nm]], envir = C)
  C$exr00 <- EXR00; C$cpi00 <- CPI00; C$dpi00 <- DPI00; C$cpiind <- cpiind; C$pvaavg00 <- PVAAVG00
  C$eg00 <- EG00; C$yg00 <- YG00; C$gsav00 <- GSAV00; C$fsav00 <- FSAV00; C$nffg00 <- NFFG00; C$nffdng00 <- NFFDNG00
  C$ndfg00 <- NDFG00; C$drf00 <- DRF00; C$invvaldng00 <- INVVALDNG00; C$gdpreal00 <- GDPREAL00; C$trdgdp00 <- TRDGDP00
  C$gdprealfc00 <- GDPREALFC00; C$qhpc00 <- QHPC00; C$gnepc00 <- GNEPC00; C$absnom00 <- ABSNOM00
  C$mfcaptfp <- mfcaptfp
  invisible(C)
}
