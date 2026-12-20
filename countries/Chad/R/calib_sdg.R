# SDG and education module calibration (mod.gms ~9300-10640): enrolment base data, labour-force entry, logistic
# functions calibrated to the goals (LOGCALIBSDG, LOGCALIBEDU with logcalibclos = 2: the constant elasticities phi
# are fixed and the logistic parameters alpha, beta, gamma solve the target conditions).

calibrate_sdg <- function(C) {
  t <- C$t; tmin <- C$tmin; c <- C$c; cedu <- C$cedu; grd <- C$grd
  ordgrd <- C$ordgrd; pop00 <- C$pop00
  QENR0 <- Par()
  for (cc in cedu) for (g in grd) for (tt in t) pset(QENR0, pg(C$qenr00, cc) * pg(C$shrenr00, cc, g), cc, g, tt)
  C$qenr0 <- QENR0
  SHREDU0 <- Par()
  r <- precs(C$shredu0)
  if (!is.null(r)) for (i in seq_along(r$v)) if (r$k[i, 3] == tmin) for (tt in t) pset(SHREDU0, r$v[i], r$k[i, 1], r$k[i, 2], tt)
  C$shredu0t <- SHREDU0
  SHREDU00 <- Par()
  r <- precs(SHREDU0)
  if (!is.null(r)) for (i in seq_along(r$v)) if (r$k[i, 3] == tmin) pset(SHREDU00, r$v[i], r$k[i, 1], r$k[i, 2])
  C$shredu00 <- SHREDU00
  ceduord <- setNames(seq_along(cedu), cedu)
  ent <- tmat(C$mcedugrdlabent)
  mcedugrdlab <- TSet()
  if (nrow(ent)) {
    oc <- ceduord[[ent[1, 1]]]; og <- ordgrd[[ent[1, 2]]]
    for (cc in cedu) for (g in grd) {
      if (ceduord[[cc]] == oc && ordgrd[[g]] >= og && ordgrd[[g]] <= pg(C$yrcyc, cc)) tadd(mcedugrdlab, cc, g)
      else if (ceduord[[cc]] > oc && ordgrd[[g]] <= pg(C$yrcyc, cc)) tadd(mcedugrdlab, cc, g)
    }
  }
  C$mcedugrdlab <- mcedugrdlab
  flab <- C$flab
  qfl <- ssum(C$ins, function(i) ssum(flab, function(ff) if (pg(C$shif00, i, ff) != 0) pg(C$qfins00, i, ff) else 0))
  ml <- tmat(mcedugrdlab)
  if (C$sdgmodel) {
    C$labpartrat00 <- qfl / (pg(pop00, "agelab") - (if (nrow(ml)) sum(vapply(seq_len(nrow(ml)), function(k) pg(QENR0, ml[k, 1], ml[k, 2], tmin), 0)) else 0))
  } else C$labpartrat00 <- qfl / pg(pop00, "agelab")
  LABPARTRAT0 <- Par()
  for (tt in t) {
    v <- pg(C$labpartrat0, tt)
    pset(LABPARTRAT0, if (v == 0) C$labpartrat00 else C$labpartrat00 * v / pg(C$labpartrat0, tmin), tt)
  }
  C$labpartrat0t <- LABPARTRAT0
  if (is.null(C$shrlabent0)) C$shrlabent0 <- Par()
  if (is.null(C$shrlabent20)) C$shrlabent20 <- Par()
  for (z in list(list(C$shrlabent0, c), list(C$shrlabent20, C$f)))
    for (x in z[[2]]) for (tt in t) if (pg(z[[1]], x, tt) == 0) pset(z[[1]], pg(z[[1]], x, tmin), x, tt)
  EDUQUAL0 <- Par()
  for (cc in cedu) {
    v <- 1; pset(EDUQUAL0, v, cc, tmin)
    for (tt in C$tnotmin) { v <- v * (1 + pg(C$eduqualgrw, cc, tt)); pset(EDUQUAL0, v, cc, tt) }
  }
  C$eduqual0 <- EDUQUAL0

  # ---------------- logistic functions
  behavlog <- C$behavlog; sdgscen <- C$sdgscen; sdgelas <- C$sdgelas
  alpha_educe <- Par(); phi_edu0 <- Par()
  for (b in behavlog) for (cc in c) if (pg(SHREDU00, b, cc) != 0) pset(alpha_educe, 1, b, cc)
  r <- precs(sdgelas)
  if (!is.null(r)) for (i in seq_along(r$v)) if (r$k[i, 1] %in% C$behav) psetk(phi_edu0, r$keys[i], r$v[i])
  C$alpha_educe <- alpha_educe
  sdgkeyindic <- C$sdgkeyindic
  SDGVAL00 <- Par()
  for (s in C$sdg) if (pg(sdgkeyindic, s, "baseyr") != 0) pset(SDGVAL00, pg(sdgkeyindic, s, "baseyr"), s)
  for (s in C$sdg) if (C$sdgmodel && !(s %in% C$p0) && pg(SDGVAL00, s) == 0) data_error(sprintf("missing base-year value (sdgkeyindic) for SDG %s", s))
  C$sdgval00 <- SDGVAL00
  alpha_sdgce <- Par(); phi_sdg0 <- Par()
  for (s in C$sdgstd) pset(alpha_sdgce, 1, s)
  ext_sdg <- if (is.null(C$ext_sdg0)) Par() else pcopy(C$ext_sdg0)
  for (s in C$watar) pset(ext_sdg, 100, s)
  for (s in C$sanar) pset(ext_sdg, 100, s)
  if (!is.null(r)) for (i in seq_along(r$v)) if (r$k[i, 1] %in% C$sdgstd && r$k[i, 2] == "dummy") pset(phi_sdg0, r$v[i], r$k[i, 1], r$k[i, 3])
  ext_edu <- Par()
  for (cc in cedu) { pset(ext_edu, 1, "prom", cc); pset(ext_edu, 1, "grdcont", cc) }
  for (cc in C$cedup1) { pset(ext_edu, 1, "neting1", cc); pset(ext_edu, 0, "grdcont", cc) }
  trgyr <- list()
  tm <- tmat(C$trgyrsdg)
  if (nrow(tm)) for (k in seq_len(nrow(tm))) trgyr[[pk(tm[k, 1], tm[k, 2])]] <- tm[k, 3]
  rs <- precs(sdgscen)
  if (!is.null(rs)) for (i in seq_along(rs$v)) if (is.null(trgyr[[pk(rs$k[i, 1], rs$k[i, 2])]]))
    data_error(sprintf("missing target year (trgyrsdg) for %s, %s", rs$k[i, 1], rs$k[i, 2]))
  inflpt_edu <- Par(); inflpt_sdg <- Par()
  for (b in behavlog) for (cc in c) if (pg(SHREDU00, b, cc) != 0) pset(inflpt_edu, 0.9, b, cc)
  for (s in C$sdg) if (!is.null(rs) && any(rs$k[, 1] == s)) pset(inflpt_sdg, 1, s)
  for (s in C$u5mr) pset(inflpt_sdg, 1.1, s)
  for (s in C$matmr) pset(inflpt_sdg, 1.1, s)
  for (s in C$watar) pset(inflpt_sdg, 0.95, s)
  for (s in C$sanar) pset(inflpt_sdg, 0.95, s)
  alpha_sdg <- Par(); beta_sdg <- Par(); gamma_sdg <- Par()
  rp <- precs(phi_sdg0)
  for (s in C$sdgstd) {
    trg <- pg(sdgscen, s, "dummy", "goal")
    if (trg == 0) data_error(sprintf("missing goal (sdgscen) for SDG %s", s))
    ty <- trgyr[[pk(s, "dummy")]] %||% ""
    if (!(ty %in% C$t)) data_error(sprintf("target year %s for %s outside the simulation years", ty, s))
    acs <- if (is.null(rp)) character(0) else unique(rp$k[rp$k[, 1] == s, 2])
    ztrg <- pg(alpha_sdgce, s) * sprod(acs, function(ac) if (pg(phi_sdg0, s, ac) != 0) pg(sdgscen, s, "dummy", ac)^pg(phi_sdg0, s, ac) else 1)
    z <- .logist_calib(pg(SDGVAL00, s), pg(ext_sdg, s), trg, pg(inflpt_sdg, s), 1, ztrg)
    pset(alpha_sdg, z[1], s); pset(beta_sdg, z[2], s); pset(gamma_sdg, z[3], s)
  }
  alpha_edu <- Par(); beta_edu <- Par(); gamma_edu <- Par()
  re <- precs(phi_edu0)
  for (b in behavlog) for (cc in cedu) {
    if (pg(SHREDU00, b, cc) == 0) next
    trg <- pg(sdgscen, b, cc, "goal")
    if (trg == 0) data_error(sprintf("missing goal (sdgscen) for education %s, %s", b, cc))
    acs <- if (is.null(re)) character(0) else unique(re$k[re$k[, 1] == b & re$k[, 2] == cc, 3])
    ztrg <- pg(alpha_educe, b, cc) * sprod(acs, function(ac) if (pg(phi_edu0, b, cc, ac) != 0) pg(sdgscen, b, cc, ac)^pg(phi_edu0, b, cc, ac) else 1)
    z <- .logist_calib(pg(SHREDU00, b, cc), pg(ext_edu, b, cc), trg, pg(inflpt_edu, b, cc), 1, ztrg)
    pset(alpha_edu, z[1], b, cc); pset(beta_edu, z[2], b, cc); pset(gamma_edu, z[3], b, cc)
  }
  C$alpha_sdg <- alpha_sdg; C$beta_sdg <- beta_sdg; C$gamma_sdg <- gamma_sdg
  C$alpha_edu <- alpha_edu; C$beta_edu <- beta_edu; C$gamma_edu <- gamma_edu
  C$phi_sdg0 <- phi_sdg0; C$phi_edu0 <- phi_edu0; C$alpha_sdgce <- alpha_sdgce
  C$ext_sdg <- ext_sdg; C$ext_edu <- ext_edu
  C$inflpt_edu <- inflpt_edu; C$inflpt_sdg <- inflpt_sdg
  signadj <- Par()
  for (s in C$u5mr) pset(signadj, -1, s)
  for (s in C$matmr) pset(signadj, -1, s)
  for (s in C$watar) pset(signadj, 1, s)
  for (s in C$sanar) pset(signadj, 1, s)
  C$signadj <- signadj
  invisible(C)
}

#' Logistic v = ext + alpha/(1+exp(gamma + beta z)) through (z00, v00) and (ztrg, trg), gamma = -beta p z00;
#' beta from the start value 1 (damped Newton, as PATH from BETA.L = 1). Returns c(alpha, beta, gamma).
.logist_calib <- function(v00, ext, trg, p, z00, ztrg) {
  A <- function(b) (v00 - ext) * (1 + exp(b * z00 * (1 - p)))
  g <- function(b) ext + A(b) / (1 + exp(b * (ztrg - p * z00))) - trg
  b <- 1
  for (it in 1:200) {
    hh <- 1e-7 * max(1, abs(b))
    gv <- g(b)
    if (abs(gv) < 1e-12 * max(1, abs(trg))) break
    d <- (g(b + hh) - g(b - hh)) / (2 * hh)
    step <- -gv / d
    lam <- 1
    while (lam > 1e-8) {
      bn <- b + lam * step
      gn <- g(bn)
      if (is.finite(gn) && abs(gn) < abs(gv)) { b <- bn; break }
      lam <- lam / 2
    }
    if (lam <= 1e-8) stop(sprintf("logistic calibration did not converge (v00=%g, trg=%g)", v00, trg))
  }
  if (abs(g(b)) > 1e-8 * max(1, abs(trg))) stop(sprintf("logistic calibration did not converge (v00=%g, trg=%g)", v00, trg))
  c(A(b), b, -b * p * z00)
}
