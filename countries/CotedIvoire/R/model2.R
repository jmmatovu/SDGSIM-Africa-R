# mod.gms equations, part 2: government, investment, system constraints, macro aggregates

.mctx <- function(Y) {
  R <- Y$R; C <- R$C; P <- R$P; t <- Y$t
  e <- new.env()
  e$v <- function(n, ...) V(Y, n, ...)
  e$vl <- function(n, ...) VL(Y, n, ...)
  e$GRS <- function(tx) V(Y, "GOVRECSCAL", tx)
  e$ngs <- function(x) V(Y, "NGOVPAYSCAL", x)
  e$gss <- function(x) V(Y, "GOVSPNDSCAL", x)
  e$pqd <- function(cc) V(Y, "PQ", cc)
  e$td01 <- function(x, y) pg(P$td01, x, y, t)
  e$invc <- function(cc, iv) sany(C$fcap, function(ff) thas(C$mfcapinv, ff, iv) && pg(P$capcomp, cc, ff, t) != 0)
  e$capinv <- function(ff) sany(C$inv, function(iv) thas(C$mfcapinv, ff, iv))
  e
}
.nz0 <- function(x) !is0(x)

build_equations2 <- function(Y) {
  R <- Y$R; C <- R$C; P <- R$P; S <- C$S
  t <- Y$t; tp <- Y$tp; T0 <- tp == ""
  M <- .mctx(Y); v <- M$v; vl <- M$vl; GRS <- M$GRS; ngs <- M$ngs; gss <- M$gss; pqd <- M$pqd; td01 <- M$td01
  a <- C$a; c <- C$c; f <- C$f; ins <- C$ins; h <- C$h; hh <- C$hh
  insgov <- C$insgov; insrow <- C$insrow; insdng <- C$insdng; fcap <- C$fcap; inv <- C$inv
  taximp <- C$taximp; taxexp <- C$taxexp; taxcom <- C$taxcom; taxact <- C$taxact; taxdir <- C$taxdir
  cm <- C$cm; ce <- C$ce
  EXR <- v("EXR"); CPI <- v("CPI"); TDS <- v("TDOMSCAL")
  shif0 <- function(i, ff) pg(P$shif0, i, ff, t)
  shii <- function(i, x) pg(P$shii, i, x, t)
  govtr <- function(x) xsf(insgov, function(g) (1 + pg(P$govtrnsfr01, x, t) * v("GOVTRNSFRADJ")) *
                             (v("TRNSFRPC", x, g) + pg(P$govtrnsfr01, x, t) * v("GOVTRNSFRADJ2")))
  L0 <- function(n, ...) lev(R$L0, n, pk(..., t))
  # ---------------- government
  yg <- tl()
  for (x in insdng) tpush(yg, v("TINS", x) * v("YI", x))
  for (ff in f) if (pg(P$tf, ff, t) != 0) tpush(yg, pg(P$tf, ff, t) * v("YF", ff))
  for (aa in a) if (pg(P$ta, aa, t) != 0)
    tpush(yg, xsf(taxact, function(tx) (1 + td01(tx, aa) * TDS) * GRS(tx)) * pg(P$ta, aa, t) * v("PA", aa) * v("QA", aa))
  for (cc in c) {
    if (pg(P$tm, cc, t) != 0 && pg(P$tmscal, cc, t) != 0)
      tpush(yg, xsf(taximp, GRS) * pg(P$tm, cc, t) * pg(P$tmscal, cc, t) * v("PWM", cc) * v("QM", cc) * EXR)
    if (pg(P$te, cc, t) != 0) tpush(yg, xsf(taxexp, GRS) * pg(P$te, cc, t) * v("PWE", cc) * v("QE", cc) * EXR)
    tq <- v("TQ", cc)
    if (.nz0(tq)) tpush(yg, xsf(taxcom, function(tx) (1 + td01(tx, cc) * TDS) * GRS(tx)) * tq * v("PQ", cc) * v("QQ", cc))
  }
  for (g in insgov) {
    for (x in insdng) if (shii(g, x) != 0) tpush(yg, v("TRII", g, x))
    for (ff in f) if (shif0(g, ff) != 0) tpush(yg, v("YIF", g, ff))
    for (r in insrow) if (L0("TRNSFR", g, r) != 0) tpush(yg, v("TRNSFR", g, r) * EXR)
  }
  addeq(Y, "YGDEF", "", v("YG"), xsum(yg$l), list("YG", NULL))
  eg <- tl()
  for (cc in c) for (g in insgov) if (sv(S, cc, g) != 0) tpush(eg, pqd(cc) * v("QG", cc))
  for (x in C$insdnh) for (g in insgov) { tr <- v("TRNSFR", x, g); if (.nz0(tr)) tpush(eg, gss("trngovgov") * tr * CPI) }
  gts <- list(); for (x in hh) { gt <- govtr(x); if (.nz0(gt)) gts[[length(gts) + 1]] <- gt * v("POP", x) }
  if (length(gts)) tpush(eg, gss("trngovgov") * xsum(gts) * CPI)
  for (r in insrow) for (g in insgov) { tr <- v("TRNSFR", r, g); if (.nz0(tr)) tpush(eg, gss("trrowgov") * tr * EXR) }
  addeq(Y, "EGDEF", "", v("EG"), xsum(eg$l), list("EG", NULL))
  if (!T0) for (cc in c) {
    if (pg(C$qg00, cc) == 0) next
    addeq(Y, "QGDEF", cc, v("QG", cc),
          (1 + pg(P$qggrwbar, cc, t) + xsf(c, function(cp) if (pg(P$qg01, cc, cp, t) != 0) pg(P$qg01, cc, cp, t) * v("QGGRW", cp))) * vl("QG", cc))
  }
  addeq(Y, "GSAVDEF", "", v("GSAV"), v("YG") - v("EG"))

  # ---------------- investment
  if (!T0) for (ff in C$fcapgovinf2)
    addeq(Y, "DKGOVDEF3", ff, xsf(insgov, function(g) v("DKINS", g, ff)),
          ssum(insgov, function(g) vl("DKINS", g, ff)) * (1 + pg(P$qfggrwbar, ff, t) + v("QFGGRW", ff)))
  for (ff in fcap) {
    ivs <- inv[vapply(inv, function(iv) thas(C$mfcapinv, ff, iv), TRUE)]
    if (!length(ivs)) next
    tt <- list()
    for (cc in c) for (iv in ivs) if (pg(P$capcomp, cc, ff, t) != 0) tt[[length(tt) + 1]] <- pg(P$capcomp, cc, ff, t) * pqd(cc)
    addeq(Y, "PKDEF", ff, v("PK", ff), xsum(tt), list("PK", ff))
  }
  gi <- list(); for (g in insgov) for (ff in fcap) gi[[length(gi) + 1]] <- v("PK", ff) * v("DKINS", g, ff)
  addeq(Y, "GOVINVFUND", "", xsum(gi),
        v("GSAV") - xsf(c, function(cc) if (pg(P$qdstg, cc, t) != 0) pqd(cc) * pg(P$qdstg, cc, t)) + v("NDFG") + v("NFFG") * EXR)
  nt <- c(lapply(insdng, function(x) v("INSSAV", x)), list(ngs("nffngov") * v("NFFDNG") * EXR, -v("DRF") * EXR, -v("NDFG")))
  for (cc in c) if (pg(P$qdstdng, cc, t) != 0) nt[[length(nt) + 1]] <- -ngs("dstkngov") * pqd(cc) * pg(P$qdstdng, cc, t)
  addeq(Y, "NGOVINVFUND", "", v("INVVALDNG"), xsum(nt), list("INVVALDNG", NULL))
  totsav <- xsf(insdng, function(x) v("INSSAV", x))
  for (x in insdng) if (pg(C$invval00, x) != 0)
    addeq(Y, "NGOVINVFUND2", x, v("INVVAL", x), v("INVVALDNG") * v("INSSAV", x) / totsav, list("INVVAL", x))
  for (i in C$insng) for (ff in fcap) {
    if (pg(P$gfcfshr, ff, i, t) == 0) next
    addeq(Y, "DKNGOVDEF", c(i, ff), v("PK", ff) * v("DKINS", i, ff),
          pg(P$gfcfshr, ff, i, t) * (v("INVVAL", i) + ngs("fdiz") * pg(P$fdi, i, t) * EXR))
  }
  for (cc in c) for (iv in inv) {
    fs <- fcap[vapply(fcap, function(ff) thas(C$mfcapinv, ff, iv) && pg(P$capcomp, cc, ff, t) != 0, TRUE)]
    if (!length(fs)) next
    addeq(Y, "INVDEMTOT", c(cc, iv), v("QINV", cc, iv),
          xsf(fs, function(ff) pg(P$capcomp, cc, ff, t) * xsf(ins, function(i) v("DKINS", i, ff))), list("QINV", c(cc, iv)))
  }

  # ---------------- system constraints
  lhs <- tl()
  for (cc in cm) tpush(lhs, v("PWM", cc) * v("QM", cc))
  for (r in insrow) {
    for (ff in f) if (shif0(r, ff) != 0) tpush(lhs, v("YIF", r, ff) / EXR)
    for (x in insdng) if (shii(r, x) != 0) tpush(lhs, v("TRII", r, x) / EXR)
    for (g in insgov) { tr <- v("TRNSFR", r, g); if (.nz0(tr)) tpush(lhs, gss("trrowgov") * tr) }
  }
  rhs <- tl()
  for (cc in ce) tpush(rhs, v("PWE", cc) * v("QE", cc))
  for (r in insrow) {
    for (g in insgov) if (L0("TRNSFR", g, r) != 0) tpush(rhs, v("TRNSFR", g, r))
    for (x in hh) { tpc <- v("TRNSFRPC", x, r); if (.nz0(tpc)) tpush(rhs, ngs("trngovrow") * tpc * v("POP", x)) }
    for (ff in f) { tr <- v("TRNSFR", ff, r); if (.nz0(tr)) tpush(rhs, ngs("trfacrow") * tr) }
  }
  tpush(rhs, v("FSAV")); tpush(rhs, v("WALRAS"))
  addeq(Y, "CURACCBAL", "", xsum(lhs$l), xsum(rhs$l))
  addeq(Y, "CAPACCBAL", "", v("FSAV"),
        ngs("nffngov") * v("NFFDNG") + v("NFFG") + ngs("fdiz") * ssum(insrow, function(r) pg(P$fdi, r, t)) - v("DRF"), list("FSAV", NULL))
  for (cc in c) {
    tm <- tl()
    for (aa in a) if (pg(P$ica, cc, aa, t) != 0) tpush(tm, v("QINT", cc, aa))
    for (x in h) if (pg(C$beta_m00, cc, x) != 0) tpush(tm, v("QH", cc, x))
    tpush(tm, v("QG", cc))
    for (iv in inv) if (M$invc(cc, iv)) tpush(tm, v("QINV", cc, iv))
    if (cc %in% C$ct) tpush(tm, v("QT", cc))
    tpush(tm, pg(P$qdstg, cc, t))
    if (pg(P$qdstdng, cc, t) != 0) tpush(tm, ngs("dstkngov") * pg(P$qdstdng, cc, t))
    addeq(Y, "COMEQUIL", cc, v("QQ", cc), xsum(tm$l))
  }
  for (ff in C$fvafn) {
    addeq(Y, "FACEQUIL", ff,
          xsf(a, function(aa) if (thas(C$mfa, ff, aa) || sany(f, function(fp) thas(C$mfa2, ff, fp, aa))) v("QF", ff, aa)),
          (1 - v("UERAT", ff)) * xsf(ins, function(i) v("QFINS", i, ff)))
    if (isTRUE(R$fuendog[[ff]])) {
      phi <- function(x) pg(P$phi_wf, ff, x)
      addeq(Y, "WFRESDEF", ff, v("WFRES", ff),
            pg(C$wf00, ff) * pw(v("QHPC") / C$qhpc00, phi("qhpc")) * pw(v("PVAAVG") / C$pvaavg00, phi("pva")) *
              pw((1 - v("UERAT", ff)) / (1 - pg(C$uerat00, ff)), phi("erat")) * pw(v("UERAT", ff) / pg(C$uerat00, ff), phi("uerat")) *
              pw(CPI, phi("cpi")), list("WFRES", ff))
      addeq(Y, "WFCONST", ff, v("WF", ff), v("WFRES", ff), list("UERAT", ff), typ = "G")
    }
  }
  addeq(Y, "PVAAVGDEF", "", v("PVAAVG"), xsf(a, function(aa) v("PVA", aa) * v("QVA", aa)) / xsf(a, function(aa) v("QVA", aa)), list("PVAAVG", NULL))
  fl <- tmat(C$fcapprvlowlim)
  if (nrow(fl)) for (k in seq_len(nrow(fl))) {
    ff <- fl[k, 1]; aa <- fl[k, 2]
    if (!T0) addeq(Y, "QFCAPLOWLIM", c(ff, aa), (1 - pg(P$depr, ff, tp)) * vl("QF", ff, aa), v("QF", ff, aa), list("WFDISTCAP", c(ff, aa)), typ = "L")
    addeq(Y, "WFDISTCAPDEF", c(ff, aa), v("WFDIST", ff, aa), v("WFDISTCAP", ff, aa))
  }
  build_equations3(Y)
  invisible(Y)
}
