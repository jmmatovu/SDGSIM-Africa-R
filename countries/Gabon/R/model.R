# The SDGSIM model of one year (mod.gms equation definitions and MODEL SDGSIM statement). Year-by-year solution:
# lagged variables are constants from the previous year. Matched equation-variable pairs follow the MODEL statement;
# a pair is dropped when its variable is fixed; unmatched equations are paired with the remaining free variables.

new_year_model <- function(R, t) {
  C <- R$C
  Y <- new.env()
  Y$R <- R; Y$t <- t; Y$tp <- if (t == C$tmin) "" else C$prev[[t]]
  Y$fix <- new.env(hash = TRUE, parent = emptyenv())       # "n#K" -> fixed value or NA (endogenous)
  Y$vars <- new.env(hash = TRUE, parent = emptyenv())      # "n#K" -> variable index
  Y$vnodes <- new.env(hash = TRUE, parent = emptyenv())
  # variable store
  vn <- character(0); vk <- character(0); vnode <- integer(0); nv <- 0L
  Y$vstore <- list(
    add = function(n, K, node) { nv <<- nv + 1L; vn[nv] <<- n; vk[nv] <<- K; vnode[nv] <<- node; nv },
    get = function() list(n = vn[seq_len(nv)], K = vk[seq_len(nv)], node = vnode[seq_len(nv)]))
  # equation store
  en <- character(0); ei <- character(0); ef <- list(); emv <- character(0); et <- character(0); ne <- 0L
  Y$estore <- list(
    add = function(name, idx, f, mv, typ) {
      ne <<- ne + 1L; en[ne] <<- name; ei[ne] <<- idx; ef[[ne]] <<- f; emv[ne] <<- mv; et[ne] <<- typ },
    get = function() list(name = en[seq_len(ne)], idx = ei[seq_len(ne)], f = ef[seq_len(ne)], mv = emv[seq_len(ne)], typ = et[seq_len(ne)]))
  Y
}

#' fixed value of variable n(K) in year t of the model (cached); NA if endogenous
.fixc <- function(Y, n, k, key) {
  v <- Y$fix[[key]]
  if (is.null(v)) {
    fx <- fixval(Y$R, n, k, Y$t)
    v <- if (is.null(fx)) NA_real_ else fx
    assign(key, v, envir = Y$fix)
  }
  v
}

#' current-year variable (expression) or its fixed value
V <- function(Y, n, ...) {
  k <- c(...)
  K <- paste(k, collapse = "|")
  key <- paste(n, K, sep = "#")
  fx <- .fixc(Y, n, k, key)
  if (!is.na(fx)) return(fx)
  id <- Y$vars[[key]]
  if (!is.null(id)) return(Y$vnodes[[key]])
  node <- .EXT$T$node(1L, 0L, 0L, 0)
  i <- Y$vstore$add(n, K, unclass(node))
  assign(key, i, envir = Y$vars)
  assign(key, node, envir = Y$vnodes)
  node
}
#' lagged variable (level of the previous year)
VL <- function(Y, n, ...) laglev(Y$R, n, c(...), Y$tp)
#' level of any year (current year: variable)
VT <- function(Y, n, tt, ...) if (tt == Y$t) V(Y, n, ...) else laglev(Y$R, n, c(...), tt)

addeq <- function(Y, name, idx, lhs, rhs, mvar = NULL, typ = "E") {
  f <- if (is.ex(lhs) || is.ex(rhs)) xsum(list(lhs, ex_scale(rhs, -1))) else lhs - rhs
  mv <- if (is.null(mvar)) "" else paste(mvar[[1]], paste(mvar[[2]], collapse = "|"), sep = "#")
  Y$estore$add(name, paste(idx, collapse = "|"), f, mv, typ)
}
#' sum over an iterator of terms; f may return NULL to skip
xsf <- function(it, f) { out <- vector("list", length(it)); i <- 0L; for (x in it) { v <- f(x); if (!is.null(v)) { i <- i + 1L; out[[i]] <- v } }; xsum(out[seq_len(i)]) }
#' term list collector
tl <- function() { e <- new.env(); e$l <- list(); e }
tpush <- function(e, x) e$l[[length(e$l) + 1L]] <- x

build_equations <- function(Y) {
  R <- Y$R; C <- R$C; P <- R$P
  t <- Y$t; tp <- Y$tp; T0 <- tp == ""
  S <- C$S
  a <- C$a; c <- C$c; f <- C$f; ins <- C$ins; h <- C$h; hh <- C$hh
  insgov <- C$insgov; insrow <- C$insrow; insdng <- C$insdng; flab <- C$flab; fcap <- C$fcap
  taximp <- C$taximp; taxexp <- C$taxexp; taxcom <- C$taxcom; taxact <- C$taxact; taxdir <- C$taxdir
  cd <- C$cd; ce <- C$ce; cm <- C$cm; ct <- C$ct; inv <- C$inv
  v <- function(n, ...) V(Y, n, ...)
  vl <- function(n, ...) VL(Y, n, ...)
  GRS <- function(tx) v("GOVRECSCAL", tx)
  TDS <- v("TDOMSCAL")
  EXR <- v("EXR"); CPI <- v("CPI")
  td01 <- function(x, y) pg(P$td01, x, y, t)
  pqd <- function(cc) v("PQ", cc)
  ngs <- function(x) v("NGOVPAYSCAL", x)
  gss <- function(x) v("GOVSPNDSCAL", x)
  sGRS <- function(set) xsf(set, GRS)
  P_tm <- function(cc) pg(P$tm, cc, t); P_te <- function(cc) pg(P$te, cc, t)
  P_ica <- function(cc, aa) pg(P$ica, cc, aa, t)
  P_icm <- function(x, cc) pg(P$icm, x, cc, t); P_ice <- function(x, cc) pg(P$ice, x, cc, t); P_icd <- function(x, cc) pg(P$icd, x, cc, t)
  P_theta <- function(aa, cc) pg(P$theta, aa, cc)
  P_capcomp <- function(cc, ff) pg(P$capcomp, cc, ff, t)
  mfcapinv <- C$mfcapinv
  invok <- function(cc, iv) sany(fcap, function(ff) thas(mfcapinv, ff, iv) && P_capcomp(cc, ff) != 0)

  # ---------------- price block
  for (cc in cm) {
    tmscal <- pg(P$tmscal, cc, t)
    tmf <- if (P_tm(cc) * tmscal == 0) 1 else 1 + sGRS(taximp) * P_tm(cc) * tmscal
    addeq(Y, "PMDEF", cc, v("PM", cc),
          xsum(c(list(v("PWM", cc) * tmf * EXR), lapply(ct[vapply(ct, function(x) P_icm(x, cc) != 0, TRUE)], function(x) pqd(x) * P_icm(x, cc)))))
  }
  for (cc in ce) {
    tef <- if (P_te(cc) == 0) 1 else 1 - sGRS(taxexp) * P_te(cc)
    addeq(Y, "PEDEF", cc, v("PE", cc),
          xsum(c(list(v("PWE", cc) * tef * EXR), lapply(ct[vapply(ct, function(x) P_ice(x, cc) != 0, TRUE)], function(x) -pqd(x) * P_ice(x, cc)))),
          list("PE", cc))
  }
  for (cc in cd)
    addeq(Y, "PDDDEF", cc, v("PDD", cc),
          xsum(c(list(v("PDS", cc)), lapply(ct[vapply(ct, function(x) P_icd(x, cc) != 0, TRUE)], function(x) pqd(x) * P_icd(x, cc)))),
          list("PDD", cc))
  for (cc in c) {
    if (!(cc %in% cd || cc %in% cm)) next
    tdc <- xsf(taxcom, function(tx) td01(tx, cc))
    tqv <- v("TQ", cc)
    fac <- if (is0(tqv)) 1 else (1 - (1 + tdc * TDS) * sGRS(taxcom) * tqv)
    addeq(Y, "PQDEF", cc, v("PQ", cc) * fac * v("QQ", cc), v("PDD", cc) * v("QD", cc) + v("PM", cc) * v("QM", cc))
  }
  for (cc in c) {
    if (!(cc %in% cd || cc %in% ce)) next
    addeq(Y, "PXDEF", cc, v("PX", cc) * v("QX", cc), v("PDS", cc) * v("QD", cc) + v("PE", cc) * v("QE", cc), list("PX", cc))
  }
  for (aa in a) {
    addeq(Y, "PADEF", aa, v("PA", aa), xsf(c, function(cc) if (P_theta(aa, cc) != 0) v("PXAC", aa, cc) * P_theta(aa, cc)))
    icas <- c[vapply(c, function(cc) P_ica(cc, aa) != 0, TRUE)]
    if (length(icas)) addeq(Y, "PINTADEF", aa, v("PINTA", aa), xsf(icas, function(cc) pqd(cc) * P_ica(cc, aa)), list("PINTA", aa))
    taf <- if (pg(P$ta, aa, t) == 0) 1 else (1 - xsf(taxact, function(tx) (1 + td01(tx, aa) * TDS) * GRS(tx)) * pg(P$ta, aa, t))
    addeq(Y, "PVADEF", aa, v("PA", aa) * taf * v("QA", aa), v("PVA", aa) * v("QVA", aa) + v("PINTA", aa) * v("QINTA", aa), list("PVA", aa))
  }
  cwk <- precs(C$cwts)
  addeq(Y, "CPIDEF", "", CPI, xsum(lapply(seq_along(cwk$v), function(i) cwk$v[i] * pqd(cwk$k[i, 1]))) / C$cpiind)
  addeq(Y, "DPIDEF", "", v("DPI"), xsf(cd, function(cc) pg(C$dwts, cc) * v("PDS", cc)))

  # ---------------- production and trade
  for (aa in a) {
    addeq(Y, "LEOAGGVA", aa, v("QVA", aa), pg(P$iva, aa, t) * v("QA", aa), list("QA", aa))
    if (pg(C$inta0, aa, C$tmin) != 0) addeq(Y, "LEOAGGINT", aa, v("QINTA", aa), pg(P$inta, aa, t) * v("QA", aa), list("QINTA", aa))
    fs <- f[vapply(f, function(ff) pg(C$delta_va, ff, aa) != 0, TRUE)]
    rho <- pg(C$rho_va, aa)
    if (length(fs)) {
      inner <- xsf(fs, function(ff) pg(C$delta_va, ff, aa) * pw(v("FPRD", ff, aa) * v("QF", ff, aa), -rho))
      addeq(Y, "CESVAPRD1", aa, v("QVA1", aa), v("ALPHAVA", aa) * pw(inner, -1 / rho), list("QVA1", aa))
      shr <- 1 - xsf(f, function(fp) if (fp %in% C$fvanotvafn) v("SHROPSURP", fp, aa))
      for (ff in fs)
        addeq(Y, "CESVAFOC", c(ff, aa), v("WF", ff) * v("WFDIST", ff, aa),
              shr * v("PVA", aa) * v("QVA", aa) * pw(inner, -1) * pg(C$delta_va, ff, aa) * pw(v("FPRD", ff, aa), -rho) *
                pw(v("QF", ff, aa), -rho - 1), list("QF", c(ff, aa)))
    } else addeq(Y, "CESVAPRD1", aa, v("QVA1", aa), 0, list("QVA1", aa))
    adj <- list()
    for (ff in fcap) {
      if (!(pg(P$mpcapgov, ff) != 0 && pg(P$mtfp, aa, ff) != 0)) next
      adj[[length(adj) + 1]] <- (xsf(ins, function(i) v("QFINS", i, ff)) - ssum(ins, function(i) pg(P$qfins0base, i, ff, t))) *
        pg(P$mpk, aa, ff, t) * (v("QVA1", aa) / pg(P$qva10, aa, t))
    }
    addeq(Y, "QVADEF", aa, v("QVA", aa), xsum(c(list(v("QVA1", aa)), adj)), list("QVA", aa))
    for (ff in f) if (thas(C$mfa, ff, aa) && ff %in% C$faggtop)
      addeq(Y, "QFAGGTOPDEF", c(ff, aa), v("QFAGGTOP", ff, aa), v("QF", ff, aa), list("QFAGGTOP", c(ff, aa)))
  }
  for (aa in a) for (ff in f) {
    fps <- f[vapply(f, function(fp) thas(C$mfa2, fp, ff, aa), TRUE)]
    if (!length(fps)) next
    r2 <- pg(C$rho_va2, ff, aa)
    inner <- xsf(fps, function(fp) pg(C$delta_va2, fp, ff, aa) * pw(v("FPRD", fp, aa) * v("QF", fp, aa), -r2))
    addeq(Y, "CESVAPRD2", c(ff, aa), v("QF", ff, aa), pg(C$alpha_va200, ff, aa) * pw(inner, -1 / r2))
    for (fp in fps)
      addeq(Y, "CESVAFOC2", c(fp, ff, aa), v("WF", fp) * v("WFDIST", fp, aa),
            v("WF", ff) * v("WFDIST", ff, aa) * v("QF", ff, aa) * pw(inner, -1) * pg(C$delta_va2, fp, ff, aa) *
              pw(v("FPRD", fp, aa), -r2) * pw(v("QF", fp, aa), -r2 - 1))
  }
  for (cc in c) for (aa in a) if (P_ica(cc, aa) != 0)
    addeq(Y, "INTDEM", c(cc, aa), v("QINT", cc, aa), P_ica(cc, aa) * v("QINTA", aa), list("QINT", c(cc, aa)))
  for (aa in a) for (cc in c) if (P_theta(aa, cc) != 0)
    addeq(Y, "COMPRDFN", c(aa, cc), v("QXAC", aa, cc), P_theta(aa, cc) * v("QA", aa))
  for (cc in c) {
    if (!(cc %in% cd || cc %in% ce)) next
    as_ <- a[vapply(a, function(aa) pg(C$delta_ac, aa, cc) != 0, TRUE)]
    rho <- pg(C$rho_ac, cc)
    inner <- xsf(as_, function(aa) pg(C$delta_ac, aa, cc) * pw(v("QXAC", aa, cc), -rho))
    addeq(Y, "OUTAGGFN", cc, v("QX", cc), pg(C$alpha_ac, cc) * pw(inner, -1 / rho), list("QX", cc))
    for (aa in as_)
      addeq(Y, "OUTAGGFOC", c(aa, cc), v("PXAC", aa, cc),
            v("PX", cc) * v("QX", cc) * pw(inner, -1) * pg(C$delta_ac, aa, cc) * pw(v("QXAC", aa, cc), -rho - 1), list("QXAC", c(aa, cc)))
  }
  for (cc in c) {
    if (cc %in% C$cecet && cc %in% cd) {
      rt <- pg(P$rho_t, cc, t); dt <- pg(P$delta_t, cc, t)
      addeq(Y, "CET", cc, v("QX", cc), pg(P$alpha_t, cc, t) * pw(dt * pw(v("QE", cc), rt) + (1 - dt) * pw(v("QD", cc), rt), 1 / rt))
      addeq(Y, "ESUPPLY", cc, v("QE", cc), v("QD", cc) * pw((v("PE", cc) / v("PDS", cc)) * ((1 - dt) / dt), 1 / (rt - 1)), list("QE", cc))
    }
    if ((cc %in% cd && !(cc %in% ce)) || (cc %in% ce && !(cc %in% cd)) || (cc %in% cd && cc %in% ce && !(cc %in% C$cecet)))
      addeq(Y, "CET2", cc, v("QX", cc), v("QD", cc) + v("QE", cc))
    if (cc %in% cm && cc %in% cd) {
      rq <- pg(C$rho_q, cc); dq <- pg(P$delta_q, cc, t)
      addeq(Y, "ARMINGTON", cc, v("QQ", cc), pg(P$alpha_q, cc, t) * pw(dq * pw(v("QM", cc), -rq) + (1 - dq) * pw(v("QD", cc), -rq), -1 / rq))
      addeq(Y, "COSTMIN", cc, v("QM", cc), v("QD", cc) * pw((v("PDD", cc) / v("PM", cc)) * (dq / (1 - dq)), 1 / (1 + rq)), list("QM", cc))
    }
    if ((cc %in% cd && !(cc %in% cm)) || (cc %in% cm && !(cc %in% cd)))
      addeq(Y, "ARMINGTON2", cc, v("QQ", cc), v("QD", cc) + v("QM", cc))
  }
  for (x in ct)
    addeq(Y, "QTDEM", x, v("QT", x),
          xsf(c, function(cp) if (P_icm(x, cp) != 0 || P_ice(x, cp) != 0 || P_icd(x, cp) != 0)
            P_icm(x, cp) * v("QM", cp) + P_ice(x, cp) * v("QE", cp) + P_icd(x, cp) * v("QD", cp)), list("QT", x))

  # ---------------- institutions
  for (ff in f) {
    if (srow(S, ff) == 0) next
    terms <- tl()
    if (ff %in% C$fvafn || ff %in% C$fvanotvafn) for (aa in a) {
      if (!(sv(S, ff, aa) != 0 || thas(C$mfa, ff, aa))) next
      tpush(terms, v("WF", ff) * v("WFDIST", ff, aa) * v("QF", ff, aa))
    }
    for (r in insrow) { x <- v("TRNSFR", ff, r); if (is0(x)) next; tpush(terms, ngs("trfacrow") * x * EXR) }
    addeq(Y, "YFDEF", ff, v("YF", ff), xsum(terms$l), list("YF", ff))
  }
  shif0 <- P$shif0
  sh0 <- function(i, ff) pg(shif0, i, ff, t)
  for (ff in f) for (i in ins) {
    if (sh0(i, ff) == 0) next
    if (ff %in% C$fvafn)
      addeq(Y, "SHIFDEF", c(i, ff), v("SHIF", i, ff) * (1 + v("SHIFADJ", i, ff)),
            v("QFINS", i, ff) / xsf(ins, function(ip) if (sh0(ip, ff) != 0) v("QFINS", ip, ff)), list("SHIF", c(i, ff)))
    addeq(Y, "YIFDEF", c(i, ff),
          v("YIF", i, ff) * xsf(ins, function(ip) if (sh0(ip, ff) != 0) v("SHIF", ip, ff) * (1 + v("SHIFADJ", i, ff))),
          v("SHIF", i, ff) * (1 + v("SHIFADJ", i, ff)) * (1 - pg(P$tf, ff, t)) * v("YF", ff))
  }
  disp <- function(x) (1 - v("TINS", x)) * v("YI", x) - v("INSSAV", x)
  shii <- function(i, x) pg(P$shii, i, x, t)
  shiiterm <- function(i, x) if (i %in% insgov) shii(i, x) * GRS("trgovngov") else if (i %in% insrow) shii(i, x) * ngs("trrowngov") else shii(i, x)
  for (i in ins) for (x in insdng) {
    if (shii(i, x) == 0) next
    addeq(Y, "TRIIDEF", c(i, x), v("TRII", i, x), shiiterm(i, x) * disp(x), list("TRII", c(i, x)))
  }
  govtr <- function(x) xsf(insgov, function(g) (1 + pg(P$govtrnsfr01, x, t) * v("GOVTRNSFRADJ")) *
                             (v("TRNSFRPC", x, g) + pg(P$govtrnsfr01, x, t) * v("GOVTRNSFRADJ2")))
  for (x in insdng) {
    terms <- tl()
    for (ff in f) if (sh0(x, ff) != 0) tpush(terms, v("YIF", x, ff))
    for (xp in insdng) if (shii(x, xp) != 0) tpush(terms, v("TRII", x, xp))
    for (g in insgov) { tr <- v("TRNSFR", x, g); if (!is0(tr)) tpush(terms, gss("trngovgov") * tr * CPI) }
    if (x %in% hh) { gt <- govtr(x); if (!is0(gt)) tpush(terms, gss("trngovgov") * gt * v("POP", x) * CPI) }
    for (r in insrow) {
      tr <- v("TRNSFR", x, r); if (!is0(tr)) tpush(terms, ngs("trngovrow") * tr * EXR)
      tpc <- v("TRNSFRPC", x, r)
      if (x %in% hh && !is0(tpc)) tpush(terms, ngs("trngovrow") * tpc * v("POP", x) * EXR)
    }
    addeq(Y, "YIDEF", x, v("YI", x), xsum(terms$l), list("YI", x))
    if (pg(P$tinsbar, x, t) != 0)
      addeq(Y, "TINSDEF", x, v("TINS", x),
            (1 + xsf(taxdir, function(tx) td01(tx, x)) * TDS) * (pg(P$tinsbar, x, t) * (1 + v("TINSADJ") * pg(P$tins01, x)) + v("DTINS") * pg(P$tins01, x)),
            list("TINS", x))
    if (pg(P$mps0lev, x, t) != 0) {
      addeq(Y, "MPSDEF", x, v("MPS", x),
            pg(P$mpsbar, x, t) * pw((1 - v("TINS", x)) * v("YI", x) / v("POP", x), pg(P$rho_sav, x)) * (1 + v("MPSADJ") * pg(P$mps01, x)) +
              v("DMPS") * pg(P$mps01, x), list("MPS", x))
      addeq(Y, "INSSAVDEF", x, v("INSSAV", x),
            pg(P$alpha_sav, x, t) * v("POP", x) * CPI + v("MPS", x) * (1 - v("TINS", x)) * v("YI", x), list("INSSAV", x))
    }
  }
  for (x in h) {
    sh <- xsf(ins, function(i) if (shii(i, x) != 0) shiiterm(i, x))
    addeq(Y, "EHDEF", x, v("EH", x), (1 - sh) * disp(x), list("EH", x))
  }
  for (x in h) {
    cs <- c[vapply(c, function(cc) pg(C$beta_m00, cc, x) != 0, TRUE)]
    supern <- v("EH", x) / v("POP", x) - xsf(c, function(cp) if (pg(C$gamma_m, cp, x) != 0) pqd(cp) * pg(C$gamma_m, cp, x))
    for (cc in cs)
      addeq(Y, "HMDEM", c(cc, x), pqd(cc) * v("QH", cc, x),
            v("POP", x) * (pqd(cc) * pg(C$gamma_m, cc, x) + pg(P$beta_m, cc, x, t) * supern), list("QH", c(cc, x)))
  }
  build_equations2(Y)
  invisible(Y)
}
