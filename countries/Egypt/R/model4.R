# mod.gms equations, part 4: real GDP, trade shares, TFP, factor productivity; SDG and education block

build_equations4 <- function(Y) {
  R <- Y$R; C <- R$C; P <- R$P; S <- C$S
  t <- Y$t; tp <- Y$tp; T0 <- tp == ""
  M <- .mctx(Y); v <- M$v; vl <- M$vl; ngs <- M$ngs
  a <- C$a; c <- C$c; f <- C$f; h <- C$h; insgov <- C$insgov; inv <- C$inv; cm <- C$cm; ce <- C$ce
  l <- list(); ap <- function(x) l[[length(l) + 1L]] <<- x
  for (cc in c) for (x in h) if (pg(C$beta_m00, cc, x) != 0) ap(pg(C$pq00, cc) * v("QH", cc, x))
  for (cc in c) for (g in insgov) if (sv(S, cc, g) != 0) ap(pg(C$pq00, cc) * v("QG", cc))
  for (cc in c) for (iv in inv) if (M$invc(cc, iv)) ap(pg(C$pq00, cc) * v("QINV", cc, iv))
  for (cc in c) if (pg(P$qdstg, cc, t) != 0) ap(pg(C$pq00, cc) * pg(P$qdstg, cc, t))
  for (cc in c) if (pg(P$qdstdng, cc, t) != 0) ap(ngs("dstkngov") * pg(C$pq00, cc) * pg(P$qdstdng, cc, t))
  for (cc in ce) ap(C$exr00 * pg(C$pwe00, cc) * v("QE", cc))
  for (cc in cm) ap(-C$exr00 * pg(C$pwm00, cc) * v("QM", cc))
  addeq(Y, "GDPREALDEF", "", v("GDPREAL"), xsum(l), list("GDPREAL", NULL))
  addeq(Y, "TRDGDPDEF", "", v("TRDGDP") * v("GDPREAL"),
        xsum(c(lapply(ce, function(cc) C$exr00 * pg(C$pwe00, cc) * v("QE", cc)), lapply(cm, function(cc) C$exr00 * pg(C$pwm00, cc) * v("QM", cc)))),
        list("TRDGDP", NULL))
  for (aa in a) {
    if (pg(C$trdgdpa00, aa) == 0) next
    th <- function(cc) pg(P$theta, aa, cc) != 0
    addeq(Y, "TRDGDPADEF", aa, v("TRDGDPA", aa) * pg(C$pva00, aa) * v("QVA", aa),
          xsum(c(lapply(ce[vapply(ce, th, TRUE)], function(cc) C$exr00 * pg(C$pwe00, cc) * v("QE", cc)),
                 lapply(cm[vapply(cm, th, TRUE)], function(cc) C$exr00 * pg(C$pwm00, cc) * v("QM", cc)))), list("TRDGDPA", aa))
  }
  if (!T0) {
    tw <- function(t1, t2) pg(P$tfptrdwt, t1, t2)
    tn <- C$t[vapply(C$t, function(x) tw(t, x) != 0, TRUE)]
    tl_ <- C$t[vapply(C$t, function(x) tw(tp, x) != 0, TRUE)]
    wnow <- xsf(tn, function(t2) tw(t, t2) * VT(Y, "TRDGDP", t2))
    wlag <- ssum(tl_, function(t2) tw(tp, t2) * laglev(R, "TRDGDP", NULL, t2))
    for (aa in a) {
      el <- pg(P$tfpelas, aa, "trdgdp", t); el2 <- pg(P$tfpelas, aa, "trdgdpa", t)
      ex <- vl("ALPHAVA", aa) * (v("ALPHAVA2", aa) / vl("ALPHAVA2", aa)) * pw(wnow / wlag, el)
      if (el2 != 0) {
        wa <- xsf(tn, function(t2) tw(t, t2) * VT(Y, "TRDGDPA", t2, aa))
        wal <- ssum(tl_, function(t2) tw(tp, t2) * laglev(R, "TRDGDPA", aa, t2))
        ex <- ex * pw(wa / wal, el2)
      }
      addeq(Y, "ALPHAVADEF", aa, v("ALPHAVA", aa), ex, list("ALPHAVA", aa))
      addeq(Y, "ALPHAVA2DEF", aa, v("ALPHAVA2", aa),
            vl("ALPHAVA2", aa) * (1 + v("CALTFPGT") * v("TFP01", aa) + pg(P$alphavag, aa, t)), list("ALPHAVA2", aa))
    }
  }
  for (ff in f) for (aa in a) {
    if (!(pg(C$delta_va, ff, aa) != 0 || sany(f, function(fp) pg(C$delta_va2, ff, fp, aa) != 0))) next
    fe <- R$fpelasfa[[pk(ff, aa)]]
    if (is.null(fe)) next
    ex <- list(pg(P$fprdbar, ff, aa, t))
    for (k in seq_len(nrow(fe))) {
      s <- fe$s[k]
      if (!(s %in% C$sdg && pg(C$sdgval00, s) != 0 && pg(P$fpelas, ff, aa, s, t) != 0)) next
      ex[[length(ex) + 1]] <- pw(v("SDGVAL", s) / pg(C$sdgval00, s), pg(P$fpelas, ff, aa, s, t))
    }
    addeq(Y, "FPRDDEF", c(ff, aa), v("FPRD", ff, aa), xprod(ex), list("FPRD", c(ff, aa)))
  }
  addeq(Y, "GDPREALFCDEF", "", v("GDPREALFC"), xsf(a, function(aa) pg(C$pva00, aa) * v("QVA", aa)))
  if (isTRUE(C$sdgmodel)) build_sdg_equations(Y)
  invisible(Y)
}

build_sdg_equations <- function(Y) {
  R <- Y$R; C <- R$C; P <- R$P; S <- C$S
  t <- Y$t; tp <- Y$tp; T0 <- tp == ""
  v <- function(n, ...) V(Y, n, ...); vl <- function(n, ...) VL(Y, n, ...)
  c <- C$c; cedu <- C$cedu; grd <- C$grd; ins <- C$ins
  mch <- tmat(C$mchdins)
  if (nrow(mch)) for (k in seq_len(nrow(mch))) {
    x <- mch[k, 1]; g <- mch[k, 2]
    cs <- c[vapply(c, function(cc) thas(C$mchdc, x, cc), TRUE)]
    rhs <- if (g == "govagg") xsf(cs, function(cc) v("QG", cc)) else xsf(cs, function(cc) v("QQ", cc) - v("QG", cc))
    addeq(Y, "QHDDEF", c(x, g), v("QHD", x, g), rhs, list("QHD", c(x, g)))
  }
  for (x in C$chd)
    addeq(Y, "QHDAGGDEF", x, v("QHDAGG", x), xsf(c("govagg", "ngovagg"), function(g) if (thas(C$mchdins, x, g)) v("QHD", x, g)), list("QHDAGG", x))
  popt <- v("POP", "total")
  if (!T0 && tlen(C$mflabc) > 0) for (cc in cedu)
    addeq(Y, "EDUQUALDEF", cc, v("EDUQUAL", cc),
          (v("QHDAGG", cc) / pg(C$qhdagg00, cc)) / (xsf(grd, function(g) if (thas(C$mcedugrd, cc, g)) v("QENR", cc, g)) / pg(C$qenr00, cc)))
  invc <- function(cc, iv) sany(C$fcap, function(ff) thas(C$mfcapinv, ff, iv) && pg(P$capcomp, cc, ff, t) != 0)
  l <- list(); ap <- function(x) l[[length(l) + 1L]] <<- x
  for (cc in c) for (x in C$hh) if (pg(C$beta_m00, cc, x) != 0) ap(pg(C$pq00, cc) * v("QH", cc, x))
  addeq(Y, "QHPCDEF", "", v("QHPC"), xsum(l) / popt, list("QHPC", NULL))
  l <- list()
  for (cc in c) for (x in C$h) if (pg(C$beta_m00, cc, x) != 0) ap(pg(C$pq00, cc) * v("QH", cc, x))
  for (cc in c) for (g in C$insgov) if (sv(S, cc, g) != 0) ap(pg(C$pq00, cc) * v("QG", cc))
  for (cc in c) for (iv in C$inv) if (invc(cc, iv)) ap(pg(C$pq00, cc) * v("QINV", cc, iv))
  for (cc in c) if (pg(P$qdstg, cc, t) != 0) ap(pg(C$pq00, cc) * pg(P$qdstg, cc, t))
  for (cc in c) if (pg(P$qdstdng, cc, t) != 0) ap(v("NGOVPAYSCAL", "dstkngov") * pg(C$pq00, cc) * pg(P$qdstdng, cc, t))
  addeq(Y, "GNEPCDEF", "", v("GNEPC"), xsum(l) / popt, list("GNEPC", NULL))
  ageg1 <- v("POP", "ageg1")
  mg <- tmat(C$mcedugrd)
  gmaxf <- function(cp) grd[vapply(grd, function(gp) thas(C$mcedugrdmax, cp, gp), TRUE)]
  if (!T0 && nrow(mg)) for (k in seq_len(nrow(mg))) {
    cc <- mg[k, 1]; g <- mg[k, 2]
    tm <- list(); ad <- function(x) tm[[length(tm) + 1L]] <<- x
    ismin <- thas(C$mcedugrdmin, cc, g); p1 <- cc %in% C$cedup1
    if (ismin && p1) ad(v("SHREDU", "neting1", cc) * ageg1)
    if (ismin) for (cp in cedu) {
      if (pg(P$grdcont01, cc, cp) == 0) next
      ad(vl("SHREDU", "grdcont", cc) * pg(P$grdcont01, cc, cp) * vl("SHREDU", "prom", cp) * ssum(gmaxf(cp), function(gp) vl("QENR", cp, gp)))
    }
    if (ismin && p1 && pg(P$shrneting1lag, tp) != 0)
      ad(pg(P$shrneting1lag, tp) * (v("SHREDU", "neting1", cc) / laglev(R, "SHREDU", c("neting1", cc), C$tmin)) *
           (1 - vl("SHREDU", "neting1", cc)) * vl("POP", "ageg1"))
    ad(pg(P$qenrnewoth, cc, g, t))
    if (ismin && p1 && pg(P$shrgrsing1, cc, g, t) != 0) ad((pg(P$shrgrsing1, cc, g, t) - v("SHREDU", "neting1", cc)) * ageg1)
    ad(vl("SHREDU", "rep", cc) * vl("QENR", cc, g))
    for (gp in grd) if (thas(C$mgrdgrd2, g, gp)) ad(vl("SHREDU", "prom", cc) * vl("QENR", cc, gp))
    addeq(Y, "QENRDEF", c(cc, g), v("QENR", cc, g), xsum(tm))
  }
  qfratio <- function(ff) pw(xsf(ins, function(i) v("QFINS", i, ff)) / ssum(ins, function(i) pg(C$qfins00, i, ff)), 1)
  mw <- tmat(C$mwageprem)
  for (b in C$behavlog) for (cc in cedu) {
    if (pg(P$shredu0lev, b, cc, t) == 0) next
    addeq(Y, "EDUCLOGIST", c(b, cc), v("SHREDU", b, cc),
          pg(C$ext_edu, b, cc) + pg(C$alpha_edu, b, cc) / (1 + exp(pg(C$gamma_edu, b, cc) + pg(C$beta_edu, b, cc) * v("ZEDU", b, cc))))
    fac <- list(pg(C$alpha_educe, b, cc)); af <- function(x) fac[[length(fac) + 1L]] <<- x
    ph <- function(x) pg(P$phi_edu, b, cc, x)
    if (ph("edu-qual") != 0) af(pw(v("EDUQUAL", cc), ph("edu-qual")))
    if (ph("wage-prem") != 0 && nrow(mw)) for (k in seq_len(nrow(mw))) {
      if (mw[k, 1] != cc) next
      af(pw((v("WF", mw[k, 2]) / pg(C$wf00, mw[k, 2])) / (v("WF", mw[k, 3]) / pg(C$wf00, mw[k, 3])), ph("wage-prem")))
    }
    for (s in C$sdg) if (ph(s) != 0) af(pw(v("SDGVAL", s) / pg(C$sdgval00, s), ph(s)))
    for (ff in C$fcapgovinf2) if (ph(ff) != 0) af(pw(qfratio(ff), ph(ff)))
    if (ph("qhpc") != 0) af(pw(v("QHPC") / C$qhpc00, ph("qhpc")))
    if (ph("gnepc") != 0) af(pw(v("GNEPC") / C$gnepc00, ph("gnepc")))
    addeq(Y, "EDUCCE", c(b, cc), v("ZEDU", b, cc), xprod(fac), list("ZEDU", c(b, cc)))
  }
  mr <- tmat(C$mbehavresc)
  if (nrow(mr)) for (k in seq_len(nrow(mr))) {
    b <- mr[k, 1]; cc <- mr[k, 2]
    logs <- C$behavlog[vapply(C$behavlog, function(lg) thas(C$mbehavres, b, lg), TRUE)]
    den <- ssum(C$behav, function(bp) if (thas(C$mbehavres2, b, bp)) pg(P$shredu0lev, bp, cc, t) else 0)
    addeq(Y, "EDUCRESID", c(b, cc), v("SHREDU", b, cc), (1 - xsf(logs, function(lg) v("SHREDU", lg, cc))) * pg(P$shredu0lev, b, cc, t) / den)
  }
  build_sdg_equations2(Y)
  invisible(Y)
}
