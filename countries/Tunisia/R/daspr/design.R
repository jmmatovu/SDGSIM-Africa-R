## -----------------------------------------------------------------------
## design.R -- survey design object and the Taylor-linearization variance
## engine that underlies every daspr estimator.
##
## This reproduces the behaviour of Stata's
##     svyset psu [pw=weight], strata(strata) fpc(fpc)
##     svy, vce(linearized): ...
## as used throughout DASP.  A single-stage design with `svyset _n`
## (the DASP default) is obtained by leaving `psu` and `strata` unset:
## every observation is then its own PSU inside one stratum.
## -----------------------------------------------------------------------

#' Create a DASP survey design
#'
#' @param data     A data.frame holding the analysis variables (optional; if
#'                 supplied, the other arguments may be given as column names).
#' @param weight   Sampling weights (a numeric vector or a column name). If
#'                 `NULL`, all weights are 1.
#' @param strata   Stratum identifiers (vector or column name). If `NULL`, a
#'                 single stratum is assumed.
#' @param psu      Primary sampling unit identifiers (vector or column name).
#'                 If `NULL`, each observation is treated as its own PSU
#'                 (single-stage design, the DASP default).
#' @param fpc      Optional finite population correction: either the population
#'                 size per stratum or the sampling fraction, following the same
#'                 convention as Stata's `fpc()`.
#' @return An object of class `dasp_design`.
#' @export
dasp_design <- function(data = NULL, weight = NULL, strata = NULL,
                        psu = NULL, fpc = NULL) {
  getcol <- function(x, nm) {
    if (is.null(x)) return(NULL)
    if (is.character(x) && length(x) == 1L && !is.null(data) && x %in% names(data))
      return(data[[x]])
    x
  }
  weight <- getcol(weight, "weight")
  strata <- getcol(strata, "strata")
  psu    <- getcol(psu, "psu")
  fpc    <- getcol(fpc, "fpc")

  n <- if (!is.null(data)) nrow(data)
       else max(length(weight), length(strata), length(psu), 1L)

  if (is.null(weight)) weight <- rep(1, n)
  if (length(weight) == 1L) weight <- rep(weight, n)
  if (is.null(strata)) strata <- rep(1L, n)
  if (length(strata) == 1L) strata <- rep(strata, n)
  if (is.null(psu)) psu <- seq_len(n)

  stopifnot(length(weight) == n, length(strata) == n, length(psu) == n)

  structure(
    list(n = n, weight = as.numeric(weight),
         strata = strata, psu = psu, fpc = fpc,
         data = data),
    class = "dasp_design")
}

#' @export
print.dasp_design <- function(x, ...) {
  nstr <- length(unique(x$strata))
  npsu <- length(unique(paste(x$strata, x$psu)))
  cat("DASP survey design\n")
  cat(sprintf("  Observations : %d\n", x$n))
  cat(sprintf("  Strata       : %d\n", nstr))
  cat(sprintf("  PSUs         : %d\n", npsu))
  cat(sprintf("  Weights      : %s\n",
              if (all(x$weight == 1)) "none (all 1)" else "supplied"))
  invisible(x)
}

is_dasp_design <- function(x) inherits(x, "dasp_design")

## Coerce whatever the user passed (a design, a weight vector, or NULL) into a
## dasp_design of length n.  Estimator functions call this so a user can pass
## either `design = d` or the convenience `weight =` argument.
.resolve_design <- function(design, weight, n) {
  if (is_dasp_design(design)) {
    if (design$n != n)
      stop("design has ", design$n, " rows but data has ", n)
    return(design)
  }
  dasp_design(weight = if (is.null(weight)) rep(1, n) else weight)
}

## -----------------------------------------------------------------------
## Variance of a weighted total  S = sum_i w_i z_i  under a stratified,
## single/multi-stage design.  PSU totals are formed first, then the
## between-PSU variance is accumulated within strata with the (n_h/(n_h-1))
## finite-sample factor -- exactly Stata's linearized total variance.
## -----------------------------------------------------------------------
.svytotal_var <- function(design, z) {
  w <- design$weight
  contrib <- w * z
  contrib[!is.finite(contrib)] <- 0

  st <- design$strata
  psu <- design$psu
  V <- 0

  for (h in unique(st)) {
    ih <- st == h
    ph <- psu[ih]
    # total per PSU inside this stratum
    tot <- tapply(contrib[ih], ph, sum)
    nh <- length(tot)
    if (nh < 2L) next            # a lone PSU contributes zero variance (Stata)
    mh <- mean(tot)
    fpc_factor <- 1
    if (!is.null(design$fpc)) {
      fh <- design$fpc[ih][1]
      if (!is.na(fh)) {
        # interpret fpc>1 as population size, in (0,1] as sampling fraction
        frac <- if (fh > 1) nh / fh else fh
        fpc_factor <- 1 - frac
      }
    }
    V <- V + fpc_factor * (nh / (nh - 1)) * sum((tot - mh)^2)
  }
  V
}

## Residual degrees of freedom = (# PSUs) - (# strata), as in DASP
## (`svydes`: r(N_units) - r(N_strata)).
.svy_df <- function(design) {
  nstr <- length(unique(design$strata))
  npsu <- length(unique(paste(design$strata, design$psu)))
  max(npsu - nstr, 1L)
}

## -----------------------------------------------------------------------
## Linearized standard error of an estimator whose value equals the ratio
## of two weighted totals,  R = T(a) / T(b).  This is the workhorse used by
## the inequality indices (Gini, Atkinson, entropy, ...): the estimator
## builds per-observation linearization variables `a` and `b`, and the SE is
## the design SE of that ratio (DASP's `svy: ratio a/b`).
##
## The per-unit influence value is u_i = (a_i - R b_i) / T(b); Var(R) is the
## design variance of the weighted total of u.
## -----------------------------------------------------------------------
.svyratio_se <- function(design, a, b) {
  w <- design$weight
  Ta <- sum(w * a)
  Tb <- sum(w * b)
  R <- Ta / Tb
  u <- (a - R * b) / Tb
  V <- .svytotal_var(design, u)
  list(ratio = R, se = sqrt(V), var = V)
}

## Design covariance matrix of several weighted totals S_k = sum_i w_i U_{ik}.
## `U` is an n x K matrix of per-unit contributions (weight applied inside).
## Returns a K x K covariance, accumulated within strata over PSU totals.
.svytotal_cov <- function(design, U) {
  U <- as.matrix(U)
  w <- design$weight
  contrib <- U * w
  contrib[!is.finite(contrib)] <- 0
  K <- ncol(U)
  st <- design$strata; psu <- design$psu
  V <- matrix(0, K, K)
  for (h in unique(st)) {
    ih <- which(st == h)
    ph <- psu[ih]
    ch <- contrib[ih, , drop = FALSE]
    # PSU totals: sum contributions within each PSU
    tot <- rowsum(ch, ph)             # (nh x K)
    nh <- nrow(tot)
    if (nh < 2L) next
    mh <- colMeans(tot)
    fpc_factor <- 1
    if (!is.null(design$fpc)) {
      fh <- design$fpc[ih][1]
      if (!is.na(fh)) {
        frac <- if (fh > 1) nh / fh else fh
        fpc_factor <- 1 - frac
      }
    }
    dev <- sweep(tot, 2, mh)
    V <- V + fpc_factor * (nh / (nh - 1)) * crossprod(dev)
  }
  V
}

## Survey means of several variables plus their design covariance matrix.
## `Z` is an n x K matrix; each mean_k = sum(w Z_k)/sum(w) (weight = design's
## sampling weight).  Mirrors Stata `svy: mean z1 z2 z3` -> e(b), e(V).
.svymean_multi <- function(design, Z) {
  Z <- as.matrix(Z)
  w <- design$weight
  W <- sum(w)
  m <- colSums(w * Z) / W
  U <- sweep(Z, 2, m) / W           # per-unit influence of each mean
  V <- .svytotal_cov(design, U)
  list(mean = m, vcov = V)
}

## Delta method: given g(m), its gradient (K-vector) and the covariance of m,
## return the variance of the estimate.
.delta_var <- function(grad, vcov) as.numeric(t(grad) %*% vcov %*% grad)

## Delta method for a smooth function g() of several survey means.  `Z` is the
## n x K matrix of the variables being averaged; g maps the K-vector of means
## to a scalar.  Returns the estimate g(m) and its linearized SE, using a
## numeric gradient.  This is the R analogue of Stata's `svy: mean ...` then
## `nlcom (expression of _b[...])`, used e.g. for FGT with an estimated line.
.svyfun_se <- function(design, Z, g) {
  mm <- .svymean_multi(design, Z)
  m <- mm$mean; V <- mm$vcov
  est <- g(m)
  eps <- pmax(abs(m) * 1e-6, 1e-8)
  K <- length(m); grad <- numeric(K)
  for (k in seq_len(K)) {
    mp <- m; mn <- m
    mp[k] <- m[k] + eps[k]; mn[k] <- m[k] - eps[k]
    grad[k] <- (g(mp) - g(mn)) / (2 * eps[k])
  }
  list(est = est, se = sqrt(.delta_var(grad, V)), mean = m)
}

## Linearized SE of a weighted mean of an already-linearized influence
## variable z (i.e. the estimator IS mean(z), or z is its influence
## function).  mean = T(w z)/T(w); influence u_i = (z_i - mean)/sum(w).
.svymean_se <- function(design, z) {
  w <- design$weight
  W <- sum(w)
  m <- sum(w * z) / W
  u <- (z - m) / W
  V <- .svytotal_var(design, u)
  list(mean = m, se = sqrt(V), var = V)
}

## Given a point estimate and the design SE of its influence function,
## assemble the (lb, ub) confidence bounds using a t critical value.
## `conf` is "ts" (two-sided), "lb" (lower one-sided) or "ub" (upper).
.ci_bounds <- function(est, se, design, level = 95, conf = "ts") {
  df <- .svy_df(design)
  alpha <- (100 - level) / 100
  if (conf == "ts") alpha <- alpha / 2
  tt <- stats::qt(1 - alpha, df)
  lb <- est - tt * se
  ub <- est + tt * se
  if (conf == "lb") ub <- NA_real_
  if (conf == "ub") lb <- NA_real_
  c(lb = lb, ub = ub)
}
