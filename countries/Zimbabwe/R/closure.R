# Run state, simulation parameters (par-defn-sim.inc), level parameters X0 (fixed values / initial values,
# var-init-0.inc and the X0 parameters of mod.gms) and the closure rules by year.
# Level store L: environment name -> environment of "k1|...|t" -> value.

LevStore <- function() new.env(hash = TRUE, parent = emptyenv())
lev <- function(L, n, k) { d <- L[[n]]; if (is.null(d)) return(0); v <- d[[k]]; if (is.null(v)) 0 else v }
levn <- function(L, n, k) { d <- L[[n]]; if (is.null(d)) return(NULL); d[[k]] }
setlev <- function(L, n, k, v) {
  d <- L[[n]]
  if (is.null(d)) { d <- new.env(hash = TRUE, parent = emptyenv()); assign(n, d, envir = L) }
  assign(k, v, envir = d)
}
copylev <- function(L) {
  out <- LevStore()
  for (n in ls(L, all.names = TRUE)) {
    d <- L[[n]]; e <- new.env(hash = TRUE, parent = emptyenv())
    ks <- ls(d, all.names = TRUE, sorted = FALSE)
    if (length(ks)) list2env(mget(ks, envir = d), envir = e)
    assign(n, e, envir = out)
  }
  out
}
#' copy of a name space of parameters (Par environments are copied, other values shared)
copyns <- function(P) {
  Q <- new.env()
  for (n in ls(P, all.names = TRUE)) { v <- P[[n]]; assign(n, if (is.environment(v)) pcopy(v) else v, envir = Q) }
  Q
}

# ------------------------------------------------------------------ closure rules
#' closure rules of the base (data) extended over all years (diagnostics-clos.inc, template defaults)
base_rules <- function(C) {
  t <- C$t; tmin <- C$tmin
  R <- new.env()
  ext <- function(P) {
    Q <- if (is.null(P)) Par() else pcopy(P)
    r <- precs(Q)
    if (!is.null(r)) {
      items <- unique(apply(r$k[, -ncol(r$k), drop = FALSE], 1, paste, collapse = "|"))
      for (x in items) for (tt in t) if (pgk(Q, pk(x, tt)) == 0) psetk(Q, pk(x, tt), pgk(Q, pk(x, tmin)))
    }
    Q
  }
  gc <- Par(); sc <- Par(); rc <- Par()
  for (tt in t) {
    pset(gc, if (pg(C$govclos0, tt) != 0) pg(C$govclos0, tt) else pg(C$govclos0, tmin), tt)
    pset(sc, if (pg(C$siclos0, tt) != 0) pg(C$siclos0, tt) else pg(C$siclos0, tmin), tt)
    pset(rc, if (pg(C$rowclos0, tt) != 0) pg(C$rowclos0, tt) else pg(C$rowclos0, tmin), tt)
  }
  if (pg(gc, tmin) %in% c(7, 8, 9)) pset(gc, 1, tmin)
  firsts <- function(P) { r <- precs(P); if (is.null(r)) character(0) else unique(r$k[, 1]) }
  gsr <- ext(C$govspndrule0)
  for (x in c("dkgovz", "qgz")) for (tt in t) if (!(x %in% firsts(C$govspndrule0))) pset(gsr, 1, x, tt)
  grr <- ext(C$govrecrule0)
  pset(grr, 1, "tax-dom", tmin)
  for (tt in t) { if (pg(gc, tt) != 1) next; for (tx in c(C$taxdir, C$taxcom, C$taxact)) pset(grr, 1, tx, tt) }
  ngr <- ext(C$ngovpayrule0)
  if (!("dstkngov" %in% firsts(C$ngovpayrule0))) for (tt in t) pset(ngr, 1, "dstkngov", tt)
  R$govclos <- gc; R$siclos <- sc; R$rowclos <- rc
  R$govspndrule <- gsr; R$govrecrule <- grr; R$ngovpayrule <- ngr; R$facclos <- ext(C$facclos0)
  R
}

# ------------------------------------------------------------------ level parameters (X0)
setpath <- function(L, n, P) {
  if (is.null(P)) return(invisible())
  ks <- ls(P, all.names = TRUE, sorted = FALSE)
  d <- L[[n]]
  if (is.null(d)) { d <- new.env(hash = TRUE, parent = emptyenv()); assign(n, d, envir = L) }
  if (length(ks)) list2env(mget(ks, envir = P), envir = d)
}
setconst <- function(L, n, k, v, t) for (tt in t) setlev(L, n, if (k == "") tt else pk(k, tt), v)

#' level parameters X0 after calibration (var-init-0.inc and the X0 definitions of mod.gms)
init_levels <- function(C) {
  L <- LevStore()
  t <- C$t
  sc <- function(n, k, v) setconst(L, n, k, v, t)
  for (aa in C$a) {
    sc("PA", aa, 1); sc("QA", aa, pg(C$qa00, aa)); sc("QVA", aa, pg(C$qva00, aa)); sc("QVA1", aa, pg(C$qva00, aa))
    sc("PVA", aa, pg(C$pva00, aa)); sc("PINTA", aa, pg(C$pinta00, aa)); sc("QINTA", aa, pg(C$qinta00, aa))
    sc("ALPHAVA", aa, pg(C$alphava00, aa)); sc("TRDGDPA", aa, pg(C$trdgdpa00, aa)); sc("GDPNOMASHR", aa, pg(C$gdpnomashr00, aa))
    for (cc in C$c) {
      if (pg(C$qxac00, aa, cc) != 0) { sc("QXAC", pk(aa, cc), pg(C$qxac00, aa, cc)); sc("PXAC", pk(aa, cc), 1) }
      if (pg(C$qint00, cc, aa) != 0) sc("QINT", pk(cc, aa), pg(C$qint00, cc, aa))
    }
    for (ff in C$f) {
      if (pg(C$qf00, ff, aa) != 0) { sc("QF", pk(ff, aa), pg(C$qf00, ff, aa)); sc("QFAGGTOP", pk(ff, aa), pg(C$qf00, ff, aa)) }
      if (pg(C$wfdist00, ff, aa) != 0) sc("WFDIST", pk(ff, aa), pg(C$wfdist00, ff, aa))
      if (pg(C$shropsurp00, ff, aa) != 0) sc("SHROPSURP", pk(ff, aa), pg(C$shropsurp00, ff, aa))
      if (thas(C$fcapprvlowlim, ff, aa)) sc("WFDISTCAP", pk(ff, aa), pg(C$wfdist00, ff, aa))
    }
  }
  setpath(L, "ALPHAVA2", C$alphava20); setpath(L, "FPRD", C$fprdbar0); setpath(L, "TFP01", C$tfp010)
  cp <- list(PDS = C$pds00, PE = C$pe00, PX = C$px00, PDD = C$pdd00, PM = C$pm00, PQ = C$pq00, QX = C$qx00, QD = C$qd00,
             QE = C$qe00, QM = C$qm00, QQ = C$qq00, QT = C$qt00)
  for (cc in C$c) {
    for (n in names(cp)) if (pg(cp[[n]], cc) != 0) sc(n, cc, pg(cp[[n]], cc))
    for (x in C$h) if (pg(C$qh00, cc, x) != 0) sc("QH", pk(cc, x), pg(C$qh00, cc, x))
    for (iv in C$inv) if (pg(C$qinv00, cc, iv) != 0) sc("QINV", pk(cc, iv), pg(C$qinv00, cc, iv))
    sc("QGGRW", cc, 1e-6)
  }
  setpath(L, "TQ", C$tq0); setpath(L, "PWM", C$pwm0); setpath(L, "PWE", C$pwe0); setpath(L, "QG", C$qg0)
  for (ff in C$f) {
    sc("WF", ff, pg(C$wf00, ff)); sc("WFRES", ff, pg(C$wf00, ff)); sc("YF", ff, pg(C$yf00, ff))
    sc("QFSCAL", ff, if (ff %in% C$flab) 0 else 1)
    sc("QFGGRW", ff, 0)
    for (i in C$ins) if (pg(C$yif00, i, ff) != 0) sc("YIF", pk(i, ff), pg(C$yif00, i, ff))
  }
  setpath(L, "UERAT", C$uerat0); setpath(L, "SHIF", C$shif0); setpath(L, "QFINS", C$qfins0)
  setpath(L, "QFCAPRED", C$qfcapred0); setpath(L, "DKINS", C$dkins0); setpath(L, "TRNSFR", C$trnsfr0)
  setpath(L, "TRNSFRPC", C$trnsfrpc0); setpath(L, "TRII", C$trii0)
  r <- precs(C$pop0)
  for (i in seq_along(r$v)) if (r$k[i, 2] %in% t) setlev(L, "POP", r$keys[i], r$v[i])
  for (i in C$insdng) {
    sc("YI", i, pg(C$yi00, i)); sc("TINS", i, pg(C$tins00, i)); sc("INSSAV", i, pg(C$inssav00, i)); sc("INVVAL", i, pg(C$invval00, i))
  }
  setpath(L, "MPS", C$mps0)
  for (x in C$h) sc("EH", x, pg(C$eh00, x))
  for (ff in C$fcap) {
    sc("PK", ff, pg(C$pk00, ff)); sc("DKNGGDP", ff, pg(C$dknggdp00, ff)); sc("DKNGABS", ff, pg(C$dkngabs00, ff))
    if (length(C$insgov)) sc("DKGOV", ff, ssum(C$insgov, function(x) pg(C$dkins00, x, ff)))
  }
  sc0 <- list(CPI = 1, DPI = C$dpi00, EXR = 1, DMPS = 0, DTINS = 0, MPSADJ = 0, TINSADJ = 0, TDOMSCAL = 0, POPSCAL = 1,
              YG = C$yg00, EG = C$eg00, GSAV = C$gsav00, FSAV = C$fsav00, INVVALDNG = C$invvaldng00, GDPNOM = C$gdpnom00,
              ABSNOM = C$absnom00, GDPREAL = C$gdpreal00, TRDGDP = C$trdgdp00, PVAAVG = C$pvaavg00, QHPC = C$qhpc00,
              GNEPC = C$gnepc00, WALRAS = 0, QFLABADJ = 1, QFLABADJ2 = 1, CALTFPGT = 0.001, GOVTRNSFRADJ = 0, GOVTRNSFRADJ2 = 0)
  for (n in names(sc0)) sc(n, "", sc0[[n]])
  setpath(L, "DRF", C$drf0); setpath(L, "NDFG", C$ndfg0); setpath(L, "NFFG", C$nffg0); setpath(L, "NFFDNG", C$nffdng0)
  setpath(L, "GDPREALFC", C$gdprealfc0); setpath(L, "LABPARTRAT", C$labpartrat0t)
  for (x in C$acgovrecscal) sc("GOVRECSCAL", x, 1)
  for (x in C$acgovspndscal) sc("GOVSPNDSCAL", x, 1)
  for (x in C$acngovpay) if (pg(C$ngovpay00, x) != 0) sc("NGOVPAYSCAL", x, 1)
  setpath(L, "GOVRECGDP", C$govrecgdp0); setpath(L, "GOVRECABS", C$govrecabs0); setpath(L, "GOVREC", C$govrec0)
  setpath(L, "GOVSPNDGDP", C$govspndgdp0); setpath(L, "GOVSPNDABS", C$govspndabs0); setpath(L, "GOVSPND", C$govspnd0)
  setpath(L, "NGOVPAYGDP", C$ngovpaygdp0); setpath(L, "NGOVPAYABS", C$ngovpayabs0); setpath(L, "NGOVPAY", C$ngovpay0)
  mh <- tmat(C$mchdins)
  if (nrow(mh)) for (k in seq_len(nrow(mh))) for (tt in t) setlev(L, "QHD", pk(mh[k, 1], mh[k, 2], tt), pg(C$qhd0, mh[k, 1], mh[k, 2], tt))
  setpath(L, "QHDAGG", C$qhdagg0)
  if (C$sdgmodel) {
    setpath(L, "QENR", C$qenr0); setpath(L, "EDUQUAL", C$eduqual0); setpath(L, "SHREDU", C$shredu0t)
    r <- precs(C$shredu00)
    if (!is.null(r)) for (i in seq_along(r$v)) if (r$k[i, 1] %in% C$behavlog) sc("ZEDU", r$keys[i], 1)
    for (s in C$sdgstd) sc("ZSDG", s, 1)
    for (s in C$sdg) if (pg(C$sdgval00, s) != 0) sc("SDGVAL", s, pg(C$sdgval00, s))
  }
  L
}

# ------------------------------------------------------------------ simulation parameters (par-defn-sim.inc)
base_params <- function(C) {
  P <- new.env()
  t <- C$t
  cp <- function(x) if (is.null(x)) Par() else pcopy(x)
  P$tm <- cp(C$tm0); P$te <- cp(C$te0); P$tf <- cp(C$tf0); P$ta <- cp(C$ta0)
  P$tinsbar <- cp(C$tinsbar0); P$tins01 <- cp(C$tins010); P$mps01 <- cp(C$mps010); P$mpsbar <- cp(C$mpsbar0)
  P$rho_sav <- cp(C$rho_sav0)
  P$alpha_sav <- Par(); for (x in C$insdng) for (tt in t) pset(P$alpha_sav, pg(C$alpha_sav00, x), x, tt)
  P$icm <- cp(C$icm0); P$ice <- cp(C$ice0); P$icd <- cp(C$icd0); P$ica <- cp(C$ica0)
  P$iva <- cp(C$iva0); P$inta <- cp(C$inta0); P$theta <- cp(C$theta0); P$capcomp <- cp(C$capcomp0)
  P$alpha_q <- cp(C$alpha_q0); P$delta_q <- cp(C$delta_q0)
  P$rho_t <- cp(C$rho_t0); P$delta_t <- cp(C$delta_t0); P$alpha_t <- cp(C$alpha_t0)
  P$qdstg <- cp(C$qdstg0); P$qdstdng <- cp(C$qdstdng0); P$fdi <- cp(C$fdi0); P$gfcfshr <- cp(C$gfcfshr0)
  P$shii <- cp(C$shii0); P$shif0 <- cp(C$shif0)
  P$depr <- cp(C$depr0); P$qfinsadj <- cp(C$qfinsadj0); P$qfpc <- cp(C$qfpc0); P$qfhhtot <- cp(C$qfhhtot0)
  P$qg01 <- cp(C$qg010); P$qggrwbar <- Par(); P$qfggrwbar <- Par()
  r <- precs(C$govspndgrw0)
  if (!is.null(r)) for (i in seq_along(r$v)) {
    if (r$k[i, 1] %in% C$c) psetk(P$qggrwbar, r$keys[i], r$v[i])
    if (r$k[i, 1] %in% C$f) psetk(P$qfggrwbar, r$keys[i], r$v[i])
  }
  P$alphavag <- cp(C$alphavag0)
  P$tfpelas <- cp(C$tfpelas0); P$tfptrdwt <- cp(C$tfptrdwt0); P$fprdbar <- cp(C$fprdbar0); P$fpelas <- cp(C$fpelas0)
  P$phi_wf <- cp(C$phi_wf0)
  P$phi_edu <- if (C$sdgmodel) cp(C$phi_edu0) else Par(); P$phi_sdg <- if (C$sdgmodel) cp(C$phi_sdg0) else Par()
  P$popadj <- Par()
  P$shrlabent <- cp(C$shrlabent0); P$shrlabent2 <- cp(C$shrlabent20)
  P$qenrnewoth <- cp(C$qenrnewoth0); P$shrgrsing1 <- Par(); P$shrneting1lag <- Par()
  P$grdcont01 <- cp(C$grdcont010); P$demot01 <- cp(C$demot010)
  P$td01 <- cp(C$td010)
  P$govtrnsfr01 <- Par(); for (x in C$hh) for (tt in t) pset(P$govtrnsfr01, 1, x, tt)
  P$mpk <- Par(); r <- precs(C$mpk00); if (!is.null(r)) for (i in seq_along(r$v)) for (tt in t) psetk(P$mpk, pk(r$keys[i], tt), r$v[i])
  P$mtfp <- cp(C$mtfp0); P$mpcapgov <- cp(C$mpcapgov0)
  P$qfins0base <- cp(C$qfins0)
  P$qva10 <- Par(); for (aa in C$a) for (tt in t) pset(P$qva10, pg(C$qva00, aa) * pg(C$gdpindex, tt), aa, tt)
  P$tmscal <- Par()
  for (cc in C$c) { if (sv(C$S, "tax-imp", cc) == 0) next; for (tt in t) pset(P$tmscal, 1, cc, tt) }
  P$beta_m <- cp(C$beta_m0)
  P$shredu0lev <- if (C$sdgmodel) cp(C$shredu0t) else Par()
  P$mps0lev <- cp(C$mps0)
  P$govrecgdp0lev <- cp(C$govrecgdp0); P$govrecabs0lev <- cp(C$govrecabs0)
  P$qfins0lev <- cp(C$qfins0)
  P$tq <- cp(C$tq0)
  P
}

# ------------------------------------------------------------------ run object
new_run <- function(C, P, L0, rules, gdpfix = FALSE, sim = NULL) {
  R <- new.env()
  R$C <- C; R$P <- P; R$L0 <- L0; R$L <- LevStore(); R$gdpfix <- gdpfix; R$rules <- rules
  fu <- setNames(vapply(C$f, function(ff) ff %in% C$fvafn && pg(rules$facclos, ff, C$tmin) == 2, TRUE), C$f)
  R$fuendog <- fu
  fp <- list()
  r <- precs(P$fpelas)
  if (!is.null(r)) for (i in seq_along(r$v)) {
    k <- pk(r$k[i, 1], r$k[i, 2])
    fp[[k]] <- rbind(fp[[k]], data.frame(s = r$k[i, 3], e = r$v[i], stringsAsFactors = FALSE))
  }
  R$fpelasfa <- fp
  if (is.null(sim)) sim <- new_sim()
  R$sim <- sim
  R$yearmodels <- list()
  R
}

#' simulation settings: fixed paths from shocks (environments keyed by strings)
new_sim <- function(start_L0 = FALSE) {
  s <- new.env()
  for (n in c("fix", "gov", "pwm", "pwe", "labpartrat", "uerat", "qggrw", "caltfpgt", "pop", "trnsfrpc"))
    assign(n, new.env(hash = TRUE, parent = emptyenv()), envir = s)
  s$start_L0 <- start_L0
  s
}
simget <- function(R, n, k) R$sim[[n]][[k]]
