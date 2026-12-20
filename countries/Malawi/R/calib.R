# Calibration, part 1: data1.gms (defaults), data2.gms + the dataset include files (<iso>-general-data2.inc,
# <iso>-sdg-data2.inc: identical template for all datasets) and the SAM treatment at the start of mod.gms
# (netting of capital-account payments, scaling, balancing with sambal.inc).
# Naming: GAMS parameter names in lower case (C$qfins0 = QFINS0); C is an environment (name space).

# SAM: environment of cells "i|j" with cached row / column totals
SAMData <- function() { s <- new.env(); s$d <- Par(); s$acc <- character(0); s$row <- numeric(0); s$col <- numeric(0); s }
sv <- function(S, i, j) { v <- S$d[[paste(i, j, sep = "|")]]; if (is.null(v)) 0 else v }
settotals <- function(S) {
  r <- precs(S$d)
  if (is.null(r)) { S$row <- numeric(0); S$col <- numeric(0); return(invisible(S)) }
  S$row <- tapply(r$v, r$k[, 1], sum); S$col <- tapply(r$v, r$k[, 2], sum)
  invisible(S)
}
srow <- function(S, i) { v <- S$row[i]; if (is.na(v)) 0 else unname(v) }
scol <- function(S, j) { v <- S$col[j]; if (is.na(v)) 0 else unname(v) }
setsam <- function(S, i, j, v) pset(S$d, v, i, j)

data_error <- function(msg) stop(structure(class = c("sdgsim_data_error", "error", "condition"),
                                           list(message = paste("SDGSIM data error:", msg), call = NULL)))
unsupported <- function(msg) stop(paste("SDGSIM: unsupported dataset feature:", msg))

.SETS1 <- c("t11", "t1", "t2", "tminrep", "tmaxrep", "tpovdata", "a", "aprv", "aagr", "aind", "aindmin", "aindman",
  "asernongov", "c", "cagr", "cind", "cindmin", "cindman", "csernongov", "f", "flab", "fcap", "fcapgov", "fcapgovinf2",
  "ins", "h", "hrur", "insgov", "insngov", "insrow", "tacd", "tax", "taximp", "taxcom", "taxact", "taxexp", "capins",
  "ced", "cencet", "ghg", "insngo", "intdomrow", "tace", "tacm", "taxva", "taxvac", "subcom", "capfin", "fcapgovinf",
  "hpovcpi", "inv", "dstk", "sdg", "p0", "u5mr", "matmr", "watar", "sanar", "cedu", "cedup1", "cedus", "cedut", "grd",
  "prmngr", "aces")

check_supported <- function(D) {
  for (s in c("taxva", "taxvac", "subcom", "insngo", "intdomrow", "capfin", "ced", "cencet", "ghg", "fcapgovinf"))
    if (length(getset(D, s))) unsupported(sprintf("set %s is not empty (not used by the GTAP datasets, not ported)", s))
  m <- tmat(getmset(D, "mapaggreg"))
  if (nrow(m) && any(m[, 1] != m[, 2])) unsupported("SAM aggregation (mapaggreg) is not ported")
  invisible(NULL)
}

#' prepare(D) -> C: sets and data after data1/data2 and the SAM treatment of mod.gms.
prepare <- function(D) {
  check_supported(D)
  C <- new.env()
  C$D <- D
  for (s in .SETS1) assign(s, getset(D, s), envir = C)
  for (k in names(D$msets)) assign(k, tcopy(D$msets[[k]]), envir = C)
  for (k in names(D$pars)) if (k != "sam") assign(k, pcopy(D$pars[[k]]), envir = C)
  for (s in c("mfcapinv", "mactinv", "mfacnest", "mapaggreg", "mhpov", "trgyrsdg", "mchdc", "mflabc", "mwageprem", "mcedugrdlabent"))
    if (is.null(C[[s]])) assign(s, TSet(), envir = C)
  C$sdgmodel <- !is.null(D$pars[["sdgkeyindic"]]) || length(getset(D, "sdg")) > 0
  C$hh <- C$h
  if (is.null(D$pars[["sam"]])) data_error("no SAM in the general-data workbook")
  S <- SAMData()
  r <- precs(D$pars[["sam"]])
  keep <- r$v != 0
  list2env(setNames(as.list(r$v[keep]), r$keys[keep]), envir = S$d)
  accs <- unique(c(r$k[keep, 1], r$k[keep, 2]))
  S$acc <- c(D$uel[D$uel %in% accs], accs[!(accs %in% D$uel)])
  # data checks (diagnostics-data.inc): negative cells only where GAMS accepts them
  for (i in seq_along(r$v)) if (r$v[i] < 0 && !.neg_ok(C, r$k[i, 1], r$k[i, 2]))
    data_error(sprintf("negative SAM cell sam(%s,%s) = %g", r$k[i, 1], r$k[i, 2], r$v[i]))
  # ---------------- netting of capital-account payments (mod.gms, "Data Aggregation")
  capins <- C$capins; insgov <- C$insgov; insrow <- C$insrow; h <- C$h
  for (ci in capins) setsam(S, ci, ci, 0)
  for (grp in list(insrow, h)) {
    old <- pcopy(S$d)
    os <- function(i, j) pg(old, i, j)
    for (ci in capins) for (cj in capins)
      if (sany(insgov, function(g) os(ci, g) != 0) && sany(grp, function(rr) os(cj, rr) != 0)) setsam(S, ci, cj, os(ci, cj) - os(cj, ci))
    for (ci in capins) for (cj in capins)
      if (sany(insgov, function(g) sv(S, cj, g) != 0) && sany(grp, function(rr) sv(S, ci, rr) != 0)) setsam(S, ci, cj, 0)
  }
  # ---------------- scaling (mod.gms "Data Scaling")
  sc <- C$scaling0
  if (is.null(sc)) { sc <- Par(); C$scaling0 <- sc }
  for (f in C$f) if (pg(sc, f) == 0 && !(f %in% C$fcap)) pset(sc, 1, f)
  if (pg(sc, "qlab") == 0) pset(sc, 1, "qlab")
  if (pg(sc, "sam") == 0) pset(sc, 1, "sam")
  ssam <- pg(sc, "sam"); slab <- pg(sc, "qlab")
  scalep <- function(P, s) { if (is.null(P)) return(invisible()); for (k in pkeys(P)) assign(k, P[[k]] * s, envir = P) }
  scalep(S$d, ssam)
  for (p in c("drf0", "govinv0", "govcapstk00", "fdi0", "dkins0")) scalep(C[[p]], ssam)
  qfb <- Par()
  r <- precs(C$qfbase0)
  if (!is.null(r)) for (i in seq_along(r$v)) {
    f <- r$k[i, 1]
    v <- if (f %in% C$flab) r$v[i] * slab else if (pg(sc, f) != 0) r$v[i] * pg(sc, f) else r$v[i]
    psetk(qfb, r$keys[i], v)
  }
  C$qfbase <- qfb
  for (p in c("pop0", "qenr00", "qenrnewoth0")) scalep(C[[p]], slab)
  C$govinv <- if (is.null(C$govinv0)) Par() else pcopy(C$govinv0)
  # tax accounts with zero net receipts carry no revenue
  r <- precs(S$d)
  for (tx in C$tax) {
    sel <- r$k[, 1] == tx
    if (!any(sel)) next
    tot <- sum(r$v[sel])
    if (abs(tot) < 1e-9 * max(1, sum(abs(r$v[sel])))) {
      rm(list = r$keys[sel], envir = S$d)
      ks2 <- r$keys[r$k[, 2] == tx]
      ks2 <- ks2[vapply(ks2, function(k) exists(k, envir = S$d, inherits = FALSE), TRUE)]
      if (length(ks2)) rm(list = ks2, envir = S$d)
      r <- precs(S$d)
    }
  }
  # ---------------- SAM balancing (sambal.inc)
  r <- precs(S$d)
  small <- abs(r$v) < 1e-8
  if (any(small)) rm(list = r$keys[small], envir = S$d)
  settotals(S)
  sumabsdef <- sum(vapply(S$acc, function(a) abs(srow(S, a) - scol(S, a)), 0))
  C$sumabsdef <- sumabsdef
  if (sumabsdef > 1e-6) {
    tot <- sum(vapply(S$acc, function(a) srow(S, a), 0))
    if (sumabsdef > 0.01 * tot) {
      dd <- vapply(S$acc, function(a) abs(srow(S, a) - scol(S, a)), 0)
      w <- which.max(dd)
      data_error(sprintf("SAM is not balanced: sum of absolute row-column imbalances = %.4g (largest: account %s, %.4g)",
                         sumabsdef / ssam, S$acc[w], dd[w] / ssam))
    }
    sam_balance(S, C)
    settotals(S)
  }
  C$S <- S
  C
}

#' Negative SAM cells that GAMS accepts (samlegalneg in diagnostics-data.inc).
.neg_ok <- function(C, i, j) {
  S <- C$D$pars[["sam"]]
  mcap <- function(ci, x) pg(S, ci, x) != 0
  if (i %in% C$taxva && j %in% C$a) return(TRUE)
  if (i %in% C$taxact && j %in% C$a) return(TRUE)
  if ((i %in% C$taxexp || i %in% C$taximp || i %in% C$taxcom) && j %in% C$c) return(TRUE)
  if (i %in% C$capins && j %in% C$ins && mcap(i, j)) return(TRUE)
  if (i %in% C$insgov && j %in% C$tax) return(TRUE)
  if (i %in% C$capins && j %in% C$capins) return(TRUE)
  if (i %in% C$capfin || j %in% C$capfin) return(TRUE)
  if (i %in% C$inv && j %in% C$capins) return(TRUE)
  if (i %in% C$dstk && j %in% C$capins) return(TRUE)
  if (i %in% C$c && j %in% C$dstk) return(TRUE)
  FALSE
}

#' SAM balancing of sambal.inc: cross-entropy (minimise sum x (log(x + delta) - log(x0 + delta))) subject to
#' row = column totals, sum of coefficients = 1 and, for households, savings share = capital-income share.
#' Solved through its KKT conditions as an MCP (one balance and one savings equation are redundant and dropped).
sam_balance <- function(S, C) {
  acc <- S$acc
  settotals(S)
  irow <- acc
  for (a in acc) if (srow(S, a) <= 0) {
    irow <- setdiff(irow, a)
    rr <- srow(S, a); cc <- scol(S, a)
    for (b in acc) { v <- sv(S, b, a); if (v != 0 && rr != 0) setsam(S, b, a, v * cc / rr) }
  }
  r <- precs(S$d)
  totw <- sum(r$v)
  dl <- 1e-5; dl2 <- 1e-8 / totw
  free <- r$v > 0 & r$k[, 1] %in% irow & r$k[, 2] %in% irow
  ckeys <- r$keys[free]; c0 <- r$v[free] / totw
  ck <- r$k[free, , drop = FALSE]
  fixedv <- setNames(r$v[!free] / totw, r$keys[!free])
  n <- length(ckeys)
  rows <- acc[acc %in% irow]
  bal <- head(rows, -1)
  hcap <- function(hh) any(vapply(C$capins, function(ci) sv(S, ci, hh) != 0, TRUE))
  hfac <- function(hh) any(vapply(C$fcap, function(f) sv(S, hh, f) != 0, TRUE))
  hh <- C$h[vapply(C$h, function(x) hcap(x) && hfac(x), TRUE)]
  shh <- head(hh, -1)
  # variables: x (n), lam (bal), mu, nu (shh)
  nb <- length(bal); ns <- length(shh)
  nv <- n + nb + 1 + ns
  .EXT$T <- new_tape(8192L)
  T <- .EXT$T
  X <- lapply(seq_len(nv), function(i) T$node(1L, i, 0L, 0))
  xi <- function(i) X[[i]]
  lam <- function(a) X[[n + match(a, bal)]]
  mu <- X[[n + nb + 1]]
  nu <- function(hx) X[[n + nb + 1 + match(hx, shh)]]
  idx <- setNames(seq_len(n), ckeys)
  cval <- function(k) { i <- idx[k]; if (!is.na(i)) X[[i]] else { v <- fixedv[k]; if (is.na(v)) 0 else unname(v) } }
  hhcap <- character(0); hhfac <- character(0)
  for (x in C$h) for (ci in C$capins) if (sv(S, ci, x) != 0) hhcap <- c(hhcap, pk(ci, x))
  for (x in C$h) for (f in C$fcap) if (sv(S, x, f) != 0) hhfac <- c(hhfac, pk(x, f))
  hcapm <- if (length(hhcap)) ksplit(hhcap) else matrix("", 0, 2)
  hfacm <- if (length(hhfac)) ksplit(hhfac) else matrix("", 0, 2)
  sav <- function(x) xsum(lapply(hhcap[hcapm[, 2] == x], cval))
  kin <- function(x) xsum(lapply(hhfac[hfacm[, 1] == x], cval))
  Ssum <- xsum(lapply(hhcap, cval)); Ksum <- xsum(lapply(hhfac, cval))
  dsav <- function(x, k, k1, k2) {
    e <- list()
    if (k2 == x && k %in% hhcap) e[[length(e) + 1]] <- Ksum
    if (k %in% hhfac) e[[length(e) + 1]] <- sav(x)
    if (k1 == x && k %in% hhfac) e[[length(e) + 1]] <- -Ssum
    if (k %in% hhcap) e[[length(e) + 1]] <- -kin(x)
    xsum(e)
  }
  outs <- integer(0); addo <- function(e) outs <<- c(outs, unclass(e))
  for (i in seq_len(n)) {
    k <- ckeys[i]; k1 <- ck[i, 1]; k2 <- ck[i, 2]
    ex <- log(xi(i) + dl) - log(c0[i] + dl) + xi(i) / (xi(i) + dl) - mu
    if (k2 %in% bal) ex <- ex - lam(k2)
    if (k1 %in% bal) ex <- ex + lam(k1)
    for (x in shh) { d <- dsav(x, k, k1, k2); if (!is0(d)) ex <- ex - nu(x) * d }
    addo(ex)
  }
  for (a in bal) addo(xsum(lapply(acc, function(b) cval(pk(b, a)))) - xsum(lapply(acc, function(b) cval(pk(a, b)))))
  addo(xsum(c(X[seq_len(n)], list(sum(fixedv) - 1))))
  for (x in shh) addo(sav(x) * Ksum - kin(x) * Ssum)
  vn <- vapply(X, unclass, 0L)
  K <- compile_tape(T, outs, vn)
  fun <- function(z) { v <- tape_eval(K, z); list(F = v[K$outs], v = v) }
  jac <- function(st) tape_jac(K, st$v)
  lo <- c(rep(dl2, n), rep(-Inf, nb + 1 + ns)); up <- rep(Inf, nv)
  s <- mcp_solve(c(c0, rep(0, nb), 1, rep(0, ns)), fun, jac, lo, up, tol = 1e-11, maxit = 1000, dom_lo = c(rep(-dl, n), rep(-Inf, nb + 1 + ns)))
  if (s$status != "Optimal") data_error(sprintf("SAM balancing (cross-entropy, sambal.inc) failed: %s", s$status))
  for (i in seq_len(n)) assign(ckeys[i], s$x[i] * totw, envir = S$d)
  invisible(S)
}
