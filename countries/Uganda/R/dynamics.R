# Year-by-year solution (the "multi-pass" solves of mod.gms), the calibration sequence (1-multi-fixgdp: TFP
# calibrated to the GDP growth targets; 3-multi-fixtfp / ref0 with fixed TFP), and the redefinitions after ref0 that
# give the base of the simulations (par-redefn-0.inc and the end of mod.gms). The model is recursive, so year-by-year
# solution reproduces the single-pass solves.

.splitK <- function(K) if (K == "") NULL else strsplit(K, "|", fixed = TRUE)[[1]]

#' Build, pair and solve the model of year t; levels stored in R$L. Returns a one-row data.frame of solve info.
solve_year <- function(R, t, verbose = FALSE, tol = 1e-8, maxit = 200) {
  t0 <- proc.time()[["elapsed"]]
  .EXT$T <- new_tape()
  Tp <- .EXT$T
  Y <- new_year_model(R, t)
  build_equations(Y)
  E <- Y$estore$get()
  ne <- length(E$name)
  matched <- new.env(hash = TRUE, parent = emptyenv())
  pe <- integer(0); pv <- character(0); un <- integer(0)
  outnode <- function(f) if (is.ex(f)) unclass(f) else unclass(Tp$lin(integer(0), numeric(0), f))
  for (i in seq_len(ne)) {
    mv <- E$mv[i]
    if (mv != "") {
      n <- sub("#.*$", "", mv); K <- sub("^[^#]*#", "", mv)
      fx <- .fixc(Y, n, .splitK(K), mv)
      if (!is.na(fx)) next                       # matched variable fixed: equation dropped
      V(Y, n, .splitK(K))
      if (!is.null(matched[[mv]])) stop(sprintf("variable %s matched twice", mv))
      assign(mv, TRUE, envir = matched)
      pe <- c(pe, i); pv <- c(pv, mv)
    } else {
      if (!is.ex(E$f[[i]])) next                 # constant equation dropped
      un <- c(un, i)
    }
  }
  VS <- Y$vstore$get()
  vkey <- paste(VS$n, VS$K, sep = "#")
  free <- which(!(vkey %in% pv))
  free <- free[order(VS$n[free], VS$K[free], method = "radix")]
  if (length(free) != length(un)) {
    eqb <- table(E$name[un]); vb <- table(VS$n[free])
    stop(sprintf("model of %s is not square: %d unmatched equations (%s), %d free variables (%s)", t, length(un),
                 paste(names(eqb), eqb, sep = ":", collapse = " "), length(free), paste(names(vb), vb, sep = ":", collapse = " ")))
  }
  vidx <- c(match(pv, vkey), free)
  eidx <- c(pe, un)
  outs <- vapply(eidx, function(i) outnode(E$f[[i]]), 0L)
  vnodes <- VS$node[vidx]
  K <- compile_tape(Tp, outs, vnodes)
  nv <- length(vidx)
  lo <- rep(-Inf, nv); up <- rep(Inf, nv); x0 <- numeric(nv)
  for (j in seq_len(nv)) {
    n <- VS$n[vidx[j]]; Kj <- VS$K[vidx[j]]
    b <- var_bounds(R, n, Kj, t); lo[j] <- b[1]; up[j] <- b[2]
    x0[j] <- startval(R, n, Kj, t)
  }
  isE <- E$typ[eidx] == "E"
  fun <- function(z) { v <- tape_eval(K, z); list(F = v[K$outs], v = v) }
  jac <- function(st) tape_jac(K, st$v)
  st0 <- fun(x0)
  res0 <- max(abs(st0$F[isE]))
  s <- mcp_solve(x0, fun, jac, lo, up, tol = tol, maxit = maxit, verbose = verbose)
  # retry of a failed year from the linear extrapolation of the two previous solutions (2 x[t-1] - x[t-2]; the
  # previous value where the extrapolation changes sign)
  tp <- if (t == R$C$tmin) "" else R$C$prev[[t]]
  tpp <- if (tp == "" || tp == R$C$tmin) "" else R$C$prev[[tp]]
  if (s$status != "Optimal" && tpp != "" && !isTRUE(R$sim$start_L0)) {
    xe <- x0
    for (j in seq_len(nv)) {
      v1 <- levn(R$L, VS$n[vidx[j]], lk(VS$K[vidx[j]], tp)); v2 <- levn(R$L, VS$n[vidx[j]], lk(VS$K[vidx[j]], tpp))
      if (!is.null(v1) && !is.null(v2)) { e <- 2 * v1 - v2; xe[j] <- if (e * v1 > 0) e else v1 }
    }
    s2 <- mcp_solve(xe, fun, jac, lo, up, tol = tol, maxit = maxit, verbose = verbose)
    s2$iterations <- s$iterations + s2$iterations
    if (s2$status == "Optimal" || (is.finite(s2$residual) && s2$residual < s$residual)) s <- s2
  }
  res <- if (s$status == "EVAL_ERROR") NaN else max(abs(s$F[isE]))
  if (s$status != "EVAL_ERROR") for (j in seq_len(nv)) setlev(R$L, VS$n[vidx[j]], lk(VS$K[vidx[j]], t), s$x[j])
  for (key in ls(Y$fix, all.names = TRUE, sorted = FALSE)) {
    fx <- Y$fix[[key]]
    if (!is.na(fx)) setlev(R$L, sub("#.*$", "", key), lk(sub("^[^#]*#", "", key), t), fx)
  }
  if (isTRUE(R$keep_models)) R$yearmodels[[t]] <- list(E = E, VS = VS, eidx = eidx, vidx = vidx, F = s$F)
  data.frame(year = t, status = s$status, iterations = s$iterations, residual = res, residual0 = res0,
             seconds = proc.time()[["elapsed"]] - t0, nvars = nv, stringsAsFactors = FALSE)
}

#' Solve years of a run in sequence
solve_run <- function(R, years, progress = function(msg, frac) NULL, label = "", stop_on_fail = TRUE, verbose = FALSE) {
  infos <- list()
  for (i in seq_along(years)) {
    tt <- years[i]
    info <- solve_year(R, tt, verbose = verbose)
    infos[[i]] <- info
    progress(sprintf("%s %s: %s (residual %.1e, %.1f s)", label, tt, info$status, info$residual, info$seconds), i / length(years))
    if (info$status != "Optimal" && stop_on_fail) stop(sprintf("%s: solve of year %s failed: %s", label, tt, info$status))
  }
  do.call(rbind, infos)
}

#' par-redefn-0.inc: level parameters X0 = levels of the run; growth parameters of government demand updated
par_redefn <- function(R) {
  C <- R$C; P <- R$P
  L0 <- copylev(R$L0)
  for (n in ls(R$L, all.names = TRUE)) {
    d <- R$L[[n]]; dd <- L0[[n]]
    if (is.null(dd)) { dd <- new.env(hash = TRUE, parent = emptyenv()); assign(n, dd, envir = L0) }
    ks <- ls(d, all.names = TRUE, sorted = FALSE)
    if (length(ks)) list2env(mget(ks, envir = d), envir = dd)
  }
  for (cc in C$c) for (tt in C$tnotmin) {
    if (!sany(C$insgov, function(g) sv(C$S, cc, g) != 0)) next
    pset(P$qggrwbar, pg(P$qggrwbar, cc, tt) + ssum(C$c, function(cp) pg(P$qg01, cc, cp, tt) * lev(R$L, "QGGRW", pk(cp, tt))), cc, tt)
    setlev(L0, "QGGRW", pk(cc, tt), 0)
  }
  for (ff in C$fcapgovinf2) for (tt in C$tnotmin) {
    pset(P$qfggrwbar, pg(P$qfggrwbar, ff, tt) + lev(R$L, "QFGGRW", pk(ff, tt)), ff, tt)
    setlev(L0, "QFGGRW", pk(ff, tt), 0)
  }
  for (tt in C$t) setlev(L0, "QFLABADJ2", tt, 1)
  upd <- function(p, n) for (k in pkeys(p)) psetk(p, k, lev(L0, n, k))
  upd(P$shif0, "SHIF"); upd(P$mps0lev, "MPS"); upd(P$shredu0lev, "SHREDU")
  upd(P$govrecgdp0lev, "GOVRECGDP"); upd(P$govrecabs0lev, "GOVRECABS")
  upd(P$qfins0lev, "QFINS"); upd(P$qfins0base, "QFINS")
  for (aa in C$a) for (tt in C$t) pset(P$qva10, lev(L0, "QVA1", pk(aa, tt)), aa, tt)
  L0
}

#' Calibration sequence of mod.gms. Returns list(ref = ref0 run, cal = calibration run, info)
calibrate_model <- function(C, years = C$t, progress = function(msg, frac) NULL, verbose = FALSE) {
  rules <- base_rules(C)
  P <- base_params(C)
  for (ff in C$fcap) if (pg(P$mpcapgov, ff) != 0) pset(P$mpcapgov, 1e-13, ff)
  for (k in pkeys(P$mtfp)) psetk(P$mtfp, k, 1e-13)
  L0 <- init_levels(C)
  R1 <- new_run(C, P, L0, rules, gdpfix = TRUE)
  i1 <- solve_run(R1, years, progress = function(m, f) progress(paste("TFP calibration:", m), 0.5 * f), label = "fixgdp", verbose = verbose)
  L02 <- par_redefn(R1)
  P2 <- copyns(R1$P)
  C$ref_L0_fixgdp <- L02
  for (aa in C$a) for (tt in years) {
    if (tt == C$tmin) next
    tp <- C$prev[[tt]]
    pset(P2$alphavag, laglev(R1, "ALPHAVA2", aa, tt) / laglev(R1, "ALPHAVA2", aa, tp) - 1, aa, tt)
  }
  if (isTRUE(C$sdgmodel)) {
    nxt <- setNames(names(C$prev), unname(C$prev))
    for (ff in C$flab) for (tt in C$t) {
      nx <- if (tt %in% names(nxt)) nxt[[tt]] else NA
      q <- if (is.na(nx)) 0 else if (!(nx %in% years)) 1 else lev(R1$L, "QFLABADJ", nx)
      pset(P2$depr, pg(P2$depr, ff, tt) * q, ff, tt)
    }
    for (tt in C$t) setlev(L02, "QFLABADJ", tt, 1)
  }
  sim <- new_sim(start_L0 = TRUE)
  R2 <- new_run(C, P2, L02, rules, gdpfix = FALSE, sim = sim)
  i2 <- solve_run(R2, years, progress = function(m, f) progress(paste("Reference path ref0:", m), 0.5 + 0.5 * f), label = "ref0", verbose = verbose)
  i1$stage <- "fixgdp"; i2$stage <- "ref0"
  list(ref = R2, cal = R1, info = rbind(i1, i2))
}

#' Redefinitions at the end of mod.gms after ref0 and par-redefn-0.inc: base of the simulations. Returns list(P, L0)
base_from_ref0 <- function(Rref) {
  C <- Rref$C
  P <- copyns(Rref$P)
  L <- Rref$L
  l <- function(n, ...) lev(L, n, pk(...))
  t <- C$t
  for (x in C$insdng) for (tt in t) if (pg(P$tinsbar, x, tt) != 0) pset(P$tinsbar, l("TINS", x, tt), x, tt)
  for (cc in C$c) for (tt in t) {
    pset(P$te, ssum(C$taxexp, function(tx) l("GOVRECSCAL", tx, tt)) * pg(P$te, cc, tt), cc, tt)
    pset(P$tm, ssum(C$taximp, function(tx) l("GOVRECSCAL", tx, tt)) * pg(P$tm, cc, tt) * pg(P$tmscal, cc, tt), cc, tt)
    pset(P$tq, ssum(C$taxcom, function(tx) (1 + pg(C$td010, tx, cc, tt) * l("TDOMSCAL", tt)) * l("GOVRECSCAL", tx, tt)) * pg(P$tq, cc, tt), cc, tt)
  }
  for (aa in C$a) for (tt in t)
    pset(P$ta, ssum(C$taxact, function(tx) (1 + pg(C$td010, tx, aa, tt) * l("TDOMSCAL", tt)) * l("GOVRECSCAL", tx, tt)) * pg(P$ta, aa, tt), aa, tt)
  L2 <- copylev(L)
  d <- L2[["TRNSFR"]]
  if (!is.null(d)) for (k in ls(d, all.names = TRUE)) {
    s <- strsplit(k, "|", fixed = TRUE)[[1]]; i <- s[1]; j <- s[2]; tt <- s[length(s)]
    m <- if (i %in% C$insdng && !(i %in% C$hh) && j %in% C$insrow) l("NGOVPAYSCAL", "trngovrow", tt)
         else if (i %in% C$insdnh && j %in% C$insgov) l("GOVSPNDSCAL", "trngovgov", tt)
         else if (i %in% C$insrow && j %in% C$insgov) l("GOVSPNDSCAL", "trrowgov", tt)
         else if (i %in% C$f && j %in% C$insrow) l("NGOVPAYSCAL", "trfacrow", tt) else 1
    assign(k, d[[k]] * m, envir = d)
  }
  d <- L2[["TRNSFRPC"]]
  if (!is.null(d)) for (k in ls(d, all.names = TRUE)) {
    s <- strsplit(k, "|", fixed = TRUE)[[1]]; tt <- s[length(s)]
    m <- if (s[2] %in% C$insrow) l("NGOVPAYSCAL", "trngovrow", tt) else if (s[2] %in% C$insgov) l("GOVSPNDSCAL", "trngovgov", tt) else 1
    assign(k, d[[k]] * m, envir = d)
  }
  for (k in pkeys(P$shii)) {
    s <- strsplit(k, "|", fixed = TRUE)[[1]]
    if (s[1] %in% C$insgov) psetk(P$shii, k, P$shii[[k]] * l("GOVRECSCAL", "trgovngov", s[3]))
  }
  for (tt in t) {
    for (cc in C$c) pset(P$qdstdng, l("NGOVPAYSCAL", "dstkngov", tt) * pg(P$qdstdng, cc, tt), cc, tt)
    for (r in C$insrow) pset(P$fdi, l("NGOVPAYSCAL", "fdiz", tt) * pg(P$fdi, r, tt), r, tt)
    setlev(L2, "NFFDNG", tt, l("NGOVPAYSCAL", "nffngov", tt) * l("NFFDNG", tt))
    setlev(L2, "TINSADJ", tt, 0); setlev(L2, "DTINS", tt, 0); setlev(L2, "TDOMSCAL", tt, 0)
    for (tx in C$acgovrecscal) setlev(L2, "GOVRECSCAL", pk(tx, tt), 1)
    for (x in C$acgovspndscal) setlev(L2, "GOVSPNDSCAL", pk(x, tt), 1)
    for (x in C$acngovpayscal) if (!is.null(levn(L2, "NGOVPAYSCAL", pk(x, tt)))) setlev(L2, "NGOVPAYSCAL", pk(x, tt), 1)
  }
  Rtmp <- new_run(C, P, Rref$L0, Rref$rules)
  Rtmp$L <- L2
  L0 <- par_redefn(Rtmp)
  list(P = P, L0 = L0)
}
