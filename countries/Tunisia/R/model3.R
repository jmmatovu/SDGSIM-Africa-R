# mod.gms equations, part 3: nominal aggregates, payments, government items, stocks, TFP

build_equations3 <- function(Y) {
  R <- Y$R; C <- R$C; P <- R$P; S <- C$S
  t <- Y$t; tp <- Y$tp; T0 <- tp == ""
  M <- .mctx(Y); v <- M$v; vl <- M$vl; GRS <- M$GRS; ngs <- M$ngs; gss <- M$gss; pqd <- M$pqd; td01 <- M$td01
  a <- C$a; c <- C$c; f <- C$f; ins <- C$ins; h <- C$h; hh <- C$hh; flab <- C$flab
  insgov <- C$insgov; insrow <- C$insrow; insdng <- C$insdng; fcap <- C$fcap; inv <- C$inv
  taximp <- C$taximp; taxexp <- C$taxexp; taxcom <- C$taxcom; taxact <- C$taxact; taxdir <- C$taxdir
  cm <- C$cm; ce <- C$ce
  EXR <- v("EXR"); CPI <- v("CPI"); TDS <- v("TDOMSCAL")
  L <- function() list()
  ap <- function(l, x) { l[[length(l) + 1L]] <- x; l }
  # nominal aggregates
  hc <- L(); for (cc in c) for (x in h) if (pg(C$beta_m00, cc, x) != 0) hc <- ap(hc, pqd(cc) * v("QH", cc, x))
  gc <- L(); for (cc in c) for (g in insgov) if (sv(S, cc, g) != 0) gc <- ap(gc, pqd(cc) * v("QG", cc))
  iv_ <- L(); for (cc in c) for (iv in inv) if (M$invc(cc, iv)) iv_ <- ap(iv_, pqd(cc) * v("QINV", cc, iv))
  hcons <- xsum(hc); gcons <- xsum(gc); invv <- xsum(iv_)
  dstg <- xsf(c, function(cc) if (pg(P$qdstg, cc, t) != 0) pqd(cc) * pg(P$qdstg, cc, t))
  dstn <- xsf(c, function(cc) if (pg(P$qdstdng, cc, t) != 0) ngs("dstkngov") * pqd(cc) * pg(P$qdstdng, cc, t))
  absn <- xsum(list(hcons, gcons, invv, dstg, dstn))
  addeq(Y, "GDPNOMDEF", "", v("GDPNOM"),
        xsum(c(list(absn), lapply(ce, function(cc) EXR * v("PWE", cc) * v("QE", cc)), lapply(cm, function(cc) -EXR * v("PWM", cc) * v("QM", cc)))),
        list("GDPNOM", NULL))
  addeq(Y, "ABSNOMDEF", "", v("ABSNOM"), absn, list("ABSNOM", NULL))
  dkval <- function(i, insset = i) {
    l <- L()
    for (ff in fcap) for (cc in c) if (pg(P$capcomp, cc, ff, t) != 0 && M$capinv(ff))
      l <- ap(l, pqd(cc) * pg(P$capcomp, cc, ff, t) * xsf(insset, function(ii) v("DKINS", ii, ff)))
    xsum(l)
  }
  for (x in C$acngovpay) {
    if (pg(C$ngovpay00, x) == 0) next
    e <- switch(x,
      trngovrow = { l <- L(); for (y in hh) for (r in insrow) l <- ap(l, v("TRNSFRPC", y, r) * v("POP", y)); ngs("trngovrow") * EXR * xsum(l) },
      trrowngov = { l <- L(); for (r in insrow) for (y in insdng) if (pg(P$shii, r, y, t) != 0) l <- ap(l, v("TRII", r, y)); xsum(l) },
      trfacrow = { l <- L(); for (ff in f) for (r in insrow) l <- ap(l, v("TRNSFR", ff, r)); ngs("trfacrow") * EXR * xsum(l) },
      nffngov = ngs("nffngov") * EXR * v("NFFDNG"),
      fdiz = ngs("fdiz") * EXR * ssum(insrow, function(r) pg(P$fdi, r, t)),
      dkngov = xsum(lapply(insdng, function(i) dkval(i))),
      dstkngov = dstn,
      stop("NGOVPAY item ", x))
    addeq(Y, "NGOVPAYDEF", x, v("NGOVPAY", x), e)
    addeq(Y, "NGOVPAYGDPDEF", x, v("NGOVPAYGDP", x) * v("GDPNOM"), v("NGOVPAY", x))
    addeq(Y, "NGOVPAYABSDEF", x, v("NGOVPAYABS", x) * v("ABSNOM"), v("NGOVPAY", x))
  }
  if (!T0) for (ff in fcap) {
    if (pg(C$dknggdp00, ff) == 0) next
    val <- xsf(c, function(cc) if (pg(P$capcomp, cc, ff, t) != 0) pqd(cc) * pg(P$capcomp, cc, ff, t) * xsf(C$insng, function(i) v("DKINS", i, ff)))
    addeq(Y, "DKNGGDPDEF", ff, v("DKNGGDP", ff) * v("GDPNOM"), val)
    addeq(Y, "DKNGABSDEF", ff, v("DKNGABS", ff) * v("ABSNOM"), val)
  }
  govinvval <- function(ff) {
    l <- L()
    for (g in insgov) for (cc in c) if (pg(P$capcomp, cc, ff, t) != 0 && M$capinv(ff)) l <- ap(l, pqd(cc) * pg(P$capcomp, cc, ff, t) * v("DKINS", g, ff))
    xsum(l)
  }
  for (x in C$acgovspnd) {
    if (pg(C$govspnd00, x) == 0) next
    tm <- L()
    if (thas(C$macgovdem, x, x) && x %in% c) tm <- ap(tm, pqd(x) * v("QG", x))
    if (thas(C$macgovdem, x, x) && x %in% fcap) tm <- ap(tm, govinvval(x))
    if (x == "trngovgov") {
      l1 <- L(); for (y in C$insdnh) for (g in insgov) l1 <- ap(l1, v("TRNSFR", y, g))
      l2 <- L(); for (y in hh) for (g in insgov) l2 <- ap(l2, v("TRNSFRPC", y, g) * v("POP", y))
      tm <- ap(tm, gss("trngovgov") * (xsum(l1) * CPI + xsum(l2) * CPI))
    } else if (x == "trrowgov") {
      l1 <- L(); for (r in insrow) for (g in insgov) l1 <- ap(l1, v("TRNSFR", r, g))
      tm <- ap(tm, gss("trrowgov") * xsum(l1) * EXR)
    } else if (x == "qgz") tm <- ap(tm, gcons)
    else if (x == "dkgovz") tm <- ap(tm, xsum(lapply(fcap, govinvval)))
    addeq(Y, "GOVSPNDDEF", x, v("GOVSPND", x), xsum(tm))
    if (!T0) {
      addeq(Y, "GOVSPNDGDPDEF", x, v("GOVSPNDGDP", x) * v("GDPNOM"), v("GOVSPND", x))
      addeq(Y, "GOVSPNDABSDEF", x, v("GOVSPNDABS", x) * v("ABSNOM"), v("GOVSPND", x))
    }
  }
  # government receipts
  taxdirinc <- xsf(insdng, function(x) v("TINS", x) * v("YI", x))
  for (x in C$acgovrec) {
    if (pg(C$govrec00, x) == 0) next
    tm <- L()
    if (x == "trgovrow") { l <- L(); for (g in insgov) for (r in insrow) l <- ap(l, v("TRNSFR", g, r) * EXR); tm <- ap(tm, xsum(l)) }
    else if (x == "trgovngov") { l <- L(); for (g in insgov) for (y in insdng) if (pg(P$shii, g, y, t) != 0) l <- ap(l, v("TRII", g, y)); tm <- ap(tm, xsum(l)) }
    else if (x == "ndfgov") tm <- ap(tm, v("NDFG") * CPI)
    else if (x == "nffgov") tm <- ap(tm, v("NFFG") * EXR)
    isdir <- x %in% taxdir; isdom <- x == "tax-dom"
    if (isdir || isdom) tm <- ap(tm, taxdirinc)
    if (isdir) tm <- ap(tm, xsf(f, function(ff) if (pg(P$tf, ff, t) != 0) pg(P$tf, ff, t) * v("YF", ff)))
    if (x %in% taximp) {
      l <- L(); for (tx in taximp) for (cc in c) if (pg(P$tm, cc, t) != 0 && pg(P$tmscal, cc, t) != 0)
        l <- ap(l, GRS(tx) * pg(P$tm, cc, t) * pg(P$tmscal, cc, t) * v("PWM", cc) * v("QM", cc) * EXR)
      tm <- ap(tm, xsum(l))
    }
    if (x %in% taxexp) {
      l <- L(); for (tx in taxexp) for (cc in c) if (pg(P$te, cc, t) != 0) l <- ap(l, GRS(tx) * pg(P$te, cc, t) * v("PWE", cc) * v("QE", cc) * EXR)
      tm <- ap(tm, xsum(l))
    }
    if (x %in% taxact || isdom) {
      l <- L(); for (tx in taxact) for (aa in a) if (pg(P$ta, aa, t) != 0)
        l <- ap(l, (1 + td01(tx, aa) * TDS) * GRS(tx) * pg(P$ta, aa, t) * v("PA", aa) * v("QA", aa))
      tm <- ap(tm, xsum(l))
    }
    if (x %in% taxcom || isdom) {
      l <- L(); for (tx in taxcom) for (cc in c) { tq <- v("TQ", cc); if (.nz0(tq))
        l <- ap(l, (1 + td01(tx, cc) * TDS) * GRS(tx) * tq * v("PQ", cc) * v("QQ", cc)) }
      tm <- ap(tm, xsum(l))
    }
    addeq(Y, "GOVRECDEF", x, v("GOVREC", x), xsum(tm))
    if (pg(P$govrecgdp0lev, x, t) != 0) addeq(Y, "GOVRECGDPDEF", x, v("GOVRECGDP", x) * v("GDPNOM"), v("GOVREC", x))
    if (pg(P$govrecabs0lev, x, t) != 0) addeq(Y, "GOVRECABSDEF", x, v("GOVRECABS", x) * v("ABSNOM"), v("GOVREC", x))
  }
  if (!T0) {
    den <- xsf(a, function(x) v("PVA", x) * v("QVA", x))
    for (aa in a) addeq(Y, "GDPNOMASHRDEF", aa, v("GDPNOMASHR", aa), v("PVA", aa) * v("QVA", aa) / den)
  }
  # ---------------- stocks
  if (!T0) {
    for (x in hh)
      addeq(Y, "POPDEF", x, v("POP", x),
            v("POPSCAL") * vl("POP", x) * xsf(flab, function(ff) v("QFINS", x, ff)) / ssum(flab, function(ff) vl("QFINS", x, ff)))
    addeq(Y, "POPCONST", "", v("POP", "total"), xsf(hh, function(x) v("POP", x)))
    for (x in hh) for (ff in C$fexog) {
      if (ff %in% flab || pg(P$qfpc, x, ff, t) == 0) next
      addeq(Y, "QFEXOGDEF", c(x, ff), v("QFINS", x, ff), v("QFSCAL", ff) * v("POP", x) * pg(P$qfpc, x, ff, t))
    }
  }
  for (ff in C$fexog) {
    if (ff %in% flab) next
    addeq(Y, "QFEXOGCONST", ff, pg(P$qfhhtot, ff, t), xsf(hh, function(x) v("QFINS", x, ff)))
  }
  if (!T0) {
    for (i in ins) for (ff in fcap) {
      if (pg(P$qfins0lev, i, ff, t) == 0) next
      addeq(Y, "QFCAPDEF", c(i, ff), v("QFINS", i, ff), vl("QFCAPRED", i, ff) + vl("DKINS", i, ff) + pg(P$qfinsadj, i, ff, tp))
      if (i %in% C$insnh) addeq(Y, "QFCAPREDDEF", c(i, ff), v("QFCAPRED", i, ff), (1 - pg(P$depr, ff, t)) * v("QFINS", i, ff))
      else addeq(Y, "QFCAPREDDEF", c(i, ff), v("QFCAPRED", i, ff),
                 v("QFSCAL", ff) * (1 - pg(P$depr, ff, t)) * v("QFINS", i, ff) * v("POP", i) / vl("POP", i))
    }
    for (ff in fcap) {
      if (!sany(hh, function(x) pg(P$qfins0lev, x, ff, t) != 0)) next
      addeq(Y, "QFCAPCONST", ff, xsf(hh, function(x) v("QFCAPRED", x, ff)), (1 - pg(P$depr, ff, t)) * xsf(hh, function(x) v("QFINS", x, ff)))
    }
  }
  build_equations4(Y)
  invisible(Y)
}
