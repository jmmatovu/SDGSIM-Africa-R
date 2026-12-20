# mod.gms equations, part 5: labour force (LABPARTRATDEF, QFLABDEF) and SDG logistic functions

build_sdg_equations2 <- function(Y) {
  R <- Y$R; C <- R$C; P <- R$P
  t <- Y$t; tp <- Y$tp; T0 <- tp == ""
  v <- function(n, ...) V(Y, n, ...); vl <- function(n, ...) VL(Y, n, ...)
  c <- C$c; cedu <- C$cedu; grd <- C$grd; ins <- C$ins; flab <- C$flab
  qenrsum <- function(m) { mm <- tmat(m); if (!nrow(mm)) return(0); xsum(lapply(seq_len(nrow(mm)), function(k) v("QENR", mm[k, 1], mm[k, 2]))) }
  if (!T0) {
    agelab <- v("POP", "agelab")
    l <- list(); for (i in ins) for (ff in flab) if (pg(P$shif0, i, ff, t) != 0) l[[length(l) + 1]] <- v("QFINS", i, ff)
    addeq(Y, "LABPARTRATDEF", "", v("LABPARTRAT") * (agelab - qenrsum(C$mcedugrdlab)), xsum(l))
    agelabent <- v("POP", "agelabent")
    for (ff in flab) for (i in ins) {
      if (!(pg(P$shif0, i, ff, t) != 0 && !(ff %in% C$fexog) && tlen(C$mflabc) > 0)) next
      tot <- ssum(ins, function(ip) pg(P$shif0, ip, ff, t))
      stk <- (1 - pg(P$depr, ff, tp) * v("QFLABADJ")) * ssum(ins, function(ip) if (pg(P$shif0, ip, ff, tp) != 0) vl("QFINS", ip, ff) else 0)
      tm <- list(stk); ad <- function(x) tm[[length(tm) + 1L]] <<- x
      for (cc in c) {
        if (!thas(C$mflabc, ff, cc)) next
        gmax <- grd[vapply(grd, function(g) thas(C$mcedugrdmax, cc, g), TRUE)]
        flow <- ssum(gmax, function(g) vl("SHREDU", "prom", cc) * vl("QENR", cc, g))
        if (!(cc %in% C$cedut)) {
          for (cp in cedu) { if (pg(P$demot01, cc, cp) == 0) next
            ad(pg(P$demot01, cc, cp) * pg(P$shrlabent, cc, t) * vl("SHREDU", "grdexit", cp) * flow) }
        } else ad(pg(P$shrlabent, cc, t) * flow)
        for (cp in cedu) {
          if (pg(P$demot01, cc, cp) == 0) next
          glab <- grd[vapply(grd, function(g) thas(C$mcedugrdlab, cp, g), TRUE)]
          ad(pg(P$demot01, cc, cp) * pg(P$shrlabent, cp, t) * ssum(glab, function(g) vl("SHREDU", "dropout", cp) * vl("QENR", cp, g)))
        }
      }
      if (pg(P$shrlabent2, ff, t) != 0) ad(pg(P$shrlabent2, ff, t) * (agelabent - qenrsum(C$mcedugrdlabent)))
      addeq(Y, "QFLABDEF", c(i, ff), v("QFINS", i, ff) * tot, pg(P$shif0, i, ff, t) * xsum(tm))
    }
  }
  for (s in C$sdgstd) {
    addeq(Y, "SDGSTDLOGIST", s, v("SDGVAL", s),
          pg(C$ext_sdg, s) + pg(C$alpha_sdg, s) / (1 + exp(pg(C$gamma_sdg, s) + pg(C$beta_sdg, s) * v("ZSDG", s))))
    fac <- list(pg(C$alpha_sdgce, s)); af <- function(x) fac[[length(fac) + 1L]] <<- x
    ph <- function(x) pg(P$phi_sdg, s, x)
    cond <- sany(C$csdg, function(cs) ph(cs) != 0 && sany(c, function(cc) thas(C$mchdc, cs, cc)))
    for (cs in C$csdg) {
      if (ph(cs) == 0 || !cond) next
      cs2 <- c[vapply(c, function(cc) thas(C$mchdc, cs, cc), TRUE)]
      num <- xsf(cs2, function(cc) if (cc %in% C$chd) v("QHDAGG", cc)) / v("POP", "total")
      den <- ssum(cs2, function(cc) pg(C$qhdagg00, cc) / (pg(C$pop00, "total") * (1 + pg(P$popadj, cc, t))))
      af(pw(num / den, ph(cs)))
    }
    for (ff in C$fcapgovinf2) if (ph(ff) != 0)
      af(pw(xsf(ins, function(i) v("QFINS", i, ff)) / ssum(ins, function(i) pg(C$qfins00, i, ff)), ph(ff)))
    for (sp in C$sdg) if (ph(sp) != 0) af(pw(v("SDGVAL", sp) / pg(C$sdgval00, sp), ph(sp)))
    if (ph("qhpc") != 0) af(pw(v("QHPC") / C$qhpc00, ph("qhpc")))
    if (ph("gnepc") != 0) af(pw(v("GNEPC") / C$gnepc00, ph("gnepc")))
    addeq(Y, "SDGSTDCE", s, v("ZSDG", s), xprod(fac), list("ZSDG", s))
  }
  invisible(Y)
}
