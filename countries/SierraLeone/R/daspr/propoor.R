## -----------------------------------------------------------------------
## propoor.R -- pro-poor growth, poverty-reduction targeting and FGT
## poverty-elasticity modules of DASP (Araar & Duclos), ported to daspr.
##
## Ports of the DASP Stata commands:
##   Pro-poor  : gicur, ipropoor, cpropoorp / cpropoord
##   Targeting : itargetg, ogtpr
##   Elasticity: efgtg / efgtgr / efgtineq / efgtine / efgtc
##
## Everything below builds on the engine in design.R / utils.R / poverty.R
## (`.svyratio_se`, `.svymean_multi`, `.svytotal_cov`, `.delta_var`,
## `.wtd_quantile`, `.dens_at`, `.ci_bounds`, `new_dasp_result`, ...).
##
## EXPORTS: gicur, ipropoor, cpropoor, itargetg, ogtpr,
##          efgt_growth, efgt_gini, efgt_ineq, efgt_comp
## S3METHODS: print.dasp_gic
##
## Naming note (important): DASP's file names for the two "growth-vs-
## inequality" elasticities are, per their own .sthlp help, the opposite of
## the tentative mapping in the porting spec.  We follow the *semantics*
## (and the mandatory validation, which scales incomes and checks
## d ln FGT / d ln mean): `efgt_growth()` is the growth elasticity
## (formula of DASP `efgtgr`), and the inequality/Gini elasticity is
## `efgt_gini()` / `efgt_ineq()` (formulas of DASP `efgtineq` / `efgtine`).
## -----------------------------------------------------------------------


## ========================================================================
## Shared helpers
## ========================================================================

## Silverman rule-of-thumb bandwidth on min(IQR/1.34, sd), as used
## throughout DASP's kernel routines (ipropidens / ppddens / den).
.pp_bw <- function(y, fw) {
  n <- length(y)
  W <- sum(fw)
  xbar <- sum(fw * y) / W
  wn <- fw * n / W
  sdv <- sqrt(sum(wn * (y - xbar)^2) / (n - 1))
  q <- .wtd_quantile(y, fw, c(0.25, 0.75))
  iqr <- (q[2] - q[1]) / 1.34
  tmp <- min(iqr, sdv)
  0.9 * tmp * n^(-1 / 5)
}

## Per-observation Gaussian kernel evaluated at a single point xval,
## normalised so that sum(fw * k)/(sum fw) == .dens_at(y, fw, xval).
## Returns the vector k_i = exp(-.5 ((xval - y_i)/h)^2) / (h sqrt(2pi)).
.pp_kernel <- function(y, h, xval) {
  exp(-0.5 * ((xval - y) / h)^2) / (h * sqrt(2 * pi))
}

## FGT point value at a line, matching poverty.R's .fgt_point convention.
.pp_fgt <- function(y, fw, pl, alpha, type = "nor") {
  ga <- if (alpha == 0) as.numeric(pl > y)
        else ifelse(pl > y, (pl - y)^alpha, 0)
  val <- sum(fw * ga) / sum(fw)
  if (type == "nor" && alpha != 0) val <- val / pl^alpha
  val
}

## Absolute-Gini per-observation influence variable (the DASP linearization
## used by igini / efgtineq).  Returns a vector aligned to the *input*
## order of y.  `hst` is the (per-capita) household-size weight, `sw` the
## sampling weight; fw = hst * sw.
.pp_gini_infl <- function(y, hst, sw) {
  o <- order(y)
  y2 <- y[o]; hs2 <- hst[o]; sw2 <- sw[o]
  fw <- hs2 * sw2
  W <- sum(fw)
  smw <- cumsum(fw); smwy <- cumsum(y2 * fw)
  mu <- smwy[length(smwy)] / W
  l1 <- c(0, smwy[-length(smwy)])
  ca <- mu + y2 * ((1 / W) * (2 * smw - fw) - 1) - (1 / W) * (2 * l1 + fw * y2)
  xi <- sum(fw * ca) / W
  n <- length(y2)
  sv1 <- cumsum(fw * y2); sv2 <- cumsum(fw)
  v1 <- numeric(n); v2 <- numeric(n)
  v1[1] <- sv1[n]; v2[1] <- sv2[n]
  if (n >= 2) { v1[2:n] <- sv1[n] - sv1[1:(n - 1)]; v2[2:n] <- sv2[n] - sv2[1:(n - 1)] }
  theta <- (v1 - v2 * y2) * (2 / W)
  vec <- hs2 * (ca + (y2 - mu) + theta - xi)
  out <- numeric(n)
  out[o] <- vec
  out
}

## Resolve a two-distribution ("anonymous", same-file) input: two income
## vectors sharing one survey design and one sampling weight, with
## optional per-period household sizes.  Drops non-finite rows.
.pp_prep2 <- function(x1, x2, weight, hsize1, hsize2, design) {
  n <- length(x1)
  if (length(x2) != n) stop("x1 and x2 must have the same length.")
  if (is.null(weight)) weight <- rep(1, n)
  if (length(weight) == 1L) weight <- rep(weight, n)
  if (is.null(hsize1)) hsize1 <- rep(1, n)
  if (length(hsize1) == 1L) hsize1 <- rep(hsize1, n)
  if (is.null(hsize2)) hsize2 <- rep(1, n)
  if (length(hsize2) == 1L) hsize2 <- rep(hsize2, n)
  design <- .resolve_design(design, weight, n)
  keep <- is.finite(x1) & is.finite(x2) & is.finite(weight) &
          is.finite(hsize1) & is.finite(hsize2)
  list(x1 = x1[keep], x2 = x2[keep], hs1 = hsize1[keep], hs2 = hsize2[keep],
       design = .subset_design(design, keep), keep = keep)
}


## ========================================================================
## gicur -- Growth Incidence Curve  (port of gicur.ado / cpropoordi crv=2)
## ========================================================================

#' Growth Incidence Curve (GIC)
#'
#' At each percentile `p`, the GIC reports the rate of growth between two
#' distributions' quantiles, `Q2(p)/Q1(p) - 1` (Ravallion & Chen, 2003).
#' The (anonymous) comparison is of two income vectors sharing one survey
#' design.  Standard errors reproduce DASP's linearized `svy: total`
#' variance of the underlying quantile ordinates.
#'
#' @param x1,x2  Numeric income/consumption vectors for periods 1 and 2
#'   (same length, same survey rows).
#' @param weight Sampling weights (vector) or `NULL`.
#' @param hsize1,hsize2 Optional per-period household sizes (per-capita
#'   weighting).
#' @param pline  Optional poverty line; if supplied, the mean growth rate of
#'   the poor (average GIC over `p` up to the period-1 headcount) is added.
#' @param design Optional [dasp_design]; overrides `weight`.
#' @param min,max Percentile range (default 0.05 to 0.95).
#' @param n      Number of interior grid points (default 100).
#' @param level,conf Confidence level and side (`"ts"`,`"lb"`,`"ub"`).
#' @return A `dasp_gic` object (a `dasp_curve` with `$data` holding
#'   `p`, `growth`, `LB`, `UB`; plus `$mean_growth` and, if `pline` given,
#'   `$poor_growth`).
#' @export
gicur <- function(x1, x2, weight = NULL, hsize1 = NULL, hsize2 = NULL,
                  pline = NULL, design = NULL, min = 0.05, max = 0.95,
                  n = 100, level = 95, conf = "ts") {
  conf <- .match_conf(conf)
  d <- .pp_prep2(x1, x2, weight, hsize1, hsize2, design)
  sw <- d$design$weight
  fw1 <- sw * d$hs1; fw2 <- sw * d$hs2
  S1 <- sum(fw1); S2 <- sum(fw2)
  mu1 <- sum(fw1 * d$x1) / S1; mu2 <- sum(fw2 * d$x2) / S2
  p <- seq(min, max, length.out = n + 1)

  gic <- se <- numeric(length(p))
  for (i in seq_along(p)) {
    pp <- p[i]
    qp1 <- .wtd_quantile(d$x1, fw1, pp)
    qp2 <- .wtd_quantile(d$x2, fw2, pp)
    fq1 <- .dens_at(d$x1, fw1, qp1)
    fq2 <- .dens_at(d$x2, fw2, qp2)
    b1 <- d$hs1 * qp1 - d$hs1 * ((qp1 > d$x1) - pp) / fq1
    b2 <- d$hs2 * qp2 - d$hs2 * ((qp2 > d$x2) - pp) / fq2
    U <- cbind(d$hs1 * d$x1, d$hs1, b1, d$hs2 * d$x2, d$hs2, b2)
    V <- .svytotal_cov(d$design, U)
    es1 <- S1; eb1 <- qp1 * S1
    es2 <- S2; eb2 <- qp2 * S2
    g <- c(0, eb2 / (eb1 * es2), -eb2 * es1 / (es2 * eb1^2),
           0, -(eb2 * es1) / (eb1 * es2^2), es1 / (es2 * eb1))
    gic[i] <- qp2 / qp1 - 1
    se[i] <- sqrt(.delta_var(g, V))
  }
  tt <- stats::qt(1 - (100 - level) / 100 / (if (conf == "ts") 2 else 1),
                  .svy_df(d$design))
  lb <- if (conf == "ub") NA_real_ else gic - tt * se
  ub <- if (conf == "lb") NA_real_ else gic + tt * se

  mean_growth <- mu2 / mu1 - 1
  poor_growth <- NULL
  if (!is.null(pline)) {
    H1 <- .pp_fgt(d$x1, fw1, pline, 0)
    sel <- p <= H1
    poor_growth <- if (any(sel)) mean(gic[sel]) else NA_real_
  }
  structure(list(
    data = data.frame(p = p, growth = gic, LB = lb, UB = ub,
                      check.names = FALSE),
    xlab = "Percentiles (p)", ylab = "Growth rate  Q2(p)/Q1(p) - 1",
    title = "Growth incidence curve", ref45 = FALSE, kind = "gic",
    mean_growth = mean_growth, poor_growth = poor_growth,
    se = se, level = level),
    class = c("dasp_gic", "dasp_curve"))
}

#' @export
print.dasp_gic <- function(x, ...) {
  cat(x$title, "\n")
  cat(sprintf("  Growth rate in the mean : %.6f\n", x$mean_growth))
  if (!is.null(x$poor_growth))
    cat(sprintf("  Mean growth of the poor : %.6f\n", x$poor_growth))
  cat(sprintf("  %d grid points; columns: p, growth, LB, UB\n", nrow(x$data)))
  cat("  (use plot() to draw, or $data for the ordinates)\n")
  invisible(x)
}


## ========================================================================
## ipropoor -- pro-poor growth indices  (port of ipropoor.ado, ipropi2d:
## the anonymous / same-file path).  Returns six indices with linearized SE.
## ========================================================================

.est_ipropoor2d <- function(y1, y2, hs1, hs2, design, pl, al, type) {
  if (al == 0) type <- "not"
  n <- length(y1)
  sw <- design$weight
  fw1 <- sw * hs1; fw2 <- sw * hs2
  mu1 <- sum(fw1 * y1) / sum(fw1)
  mu2 <- sum(fw2 * y2) / sum(fw2)
  cons <- mu1 / mu2; cpl <- cons * pl

  ## derivative of the mean-scaled line wrt the two means (pprmu1, pprmu2)
  if (al == 0) {
    den <- .dens_at(y1, rep(1, n), cpl)        # DASP uses unweighted here
    pprmu1 <- pl / mu2 * den
    pprmu2 <- -pl * mu1 / mu2^2 * den
  } else if (type != "nor") {
    ng <- ifelse(cpl > y1, (cpl - y1)^(al - 1), 0)
    suma1 <- mean(ng)
    pprmu1 <- al * pl / mu2 * suma1
    pprmu2 <- -al * pl * mu1 / mu2^2 * suma1
  } else {
    tryv <- (y1 / pl) * (mu2 / mu1)
    ng <- ifelse(1 > tryv, (1 - tryv)^(al - 1) * y1 / pl, 0)
    suma1 <- mean(ng)
    pprmu1 <- al * mu2 / mu1^2 * suma1
    pprmu2 <- -al / mu1 * suma1
  }

  hsy1 <- hs1 * y1; hsy2 <- hs2 * y2
  fnum1 <- hs1 * (pl > y1)
  wnum1 <- ifelse(pl > y1, -hs1, 0)
  wnum2 <- ifelse(pl > y1, -hs2 * (y2 / y1), 0)

  fgtnum <- function(hs, y, line, ln2) {
    if (al == 0) hs * (line > y)
    else if (type != "nor") ifelse(line > y, hs * (line - y)^al, 0)
    else ifelse(line > y & line != 0, hs * ((line - y) / ln2)^al, 0)
  }
  num1 <- fgtnum(hs1, y1, pl, pl)
  pla <- pl * mu1 / mu2
  num12 <- fgtnum(hs1, y1, pla, pla) +
           pprmu1 * hs1 * (y1 - mu1) + pprmu2 * hs2 * (y2 - mu2)
  num2 <- fgtnum(hs2, y2, pl, pl)

  ## ---- Block A : Ravallion & Chen index (est0) and RC - g (est00) -------
  ZA <- cbind(wnum1, hs1, fnum1, hsy1, wnum2, hs2, hsy2)
  mmA <- .svymean_multi(design, ZA)
  w <- mmA$mean; VA <- mmA$vcov
  ws1 <- w[1]; ws2 <- w[2]; ws3 <- w[3]; ws4 <- w[4]
  ws5 <- w[5]; ws6 <- w[6]; ws7 <- w[7]
  A <- ws1 / ws2 - ws5 / ws6; B <- ws3 / ws2
  est0 <- A / B
  g0 <- c(1 / ws3, -ws5 / (ws3 * ws6),
          -ws1 / ws3^2 + (ws2 * ws5) / (ws3^2 * ws6), 0,
          -ws2 / (ws3 * ws6), (ws2 * ws5) / (ws3 * ws6^2), 0)
  std0 <- sqrt(.delta_var(g0, VA))
  est00 <- est0 - ((ws2 * ws7) / (ws6 * ws4) - 1)
  g00 <- c(1 / ws3, -ws5 / (ws3 * ws6) - ws7 / (ws4 * ws6),
           -ws1 / ws3^2 + (ws2 * ws5) / (ws3^2 * ws6),
           (ws2 * ws7) / (ws4^2 * ws6), -ws2 / (ws3 * ws6),
           (ws2 * ws5) / (ws3 * ws6^2) + (ws2 * ws7) / (ws4 * ws6^2),
           -ws2 / (ws4 * ws6))
  std00 <- sqrt(.delta_var(g00, VA))

  ## ---- Block B : Kakwani-Pernia (est1), growth g (estg), PEGR (est2/est3)
  ZB <- cbind(num1, hs1, hsy1, num12, num2, hs2, hsy2)
  mmB <- .svymean_multi(design, ZB)
  m <- mmB$mean; VB <- mmB$vcov
  s1 <- m[1]; s2 <- m[2]; s5 <- m[3]; s7 <- m[4]
  s3 <- m[5]; s4 <- m[6]; s6 <- m[7]
  A <- s4 * s1 - s3 * s2; Bd <- (s1 - s7) * s4
  C <- s6 * s2 - s5 * s4; D <- s5 * s4
  E <- A / Bd; F <- C / D
  est1 <- A / Bd; estg <- F; est2 <- F * E

  g1 <- c((s4 * Bd - A) / Bd^2, -s3 / Bd, 0, s4 * A / Bd^2, -s2 / Bd,
          (s1 * Bd - (s1 - s7) * A) / Bd^2, 0)
  std1 <- sqrt(.delta_var(g1, VB))
  g2 <- c(F * ((s4 * Bd - A) / Bd^2), E * (s6 / D) - F * (s3 / Bd),
          -E * ((s4 * (D + C)) / D^2), F * (s4 * A / Bd^2), -F * (s2 / Bd),
          -E * (s5 * (D + C) / D^2) + F * ((s1 * Bd - (s1 - s7) * A) / Bd^2),
          E * s2 / D)
  std2 <- sqrt(.delta_var(g2, VB))
  gg <- c(0, s6 / D, -((s4 * (D + C)) / D^2), 0, 0,
          -(s5 * (D + C) / D^2), s2 / D)
  stdg <- sqrt(.delta_var(gg, VB))

  A3 <- s4 * s7 - s3 * s2; E3 <- A3 / Bd
  est3 <- F * E3
  g3 <- c(F * ((-s4 * A3) / Bd^2), E3 * (s6 / D) - F * (s3 / Bd),
          -E3 * ((s4 * (D + C)) / D^2), F * (s4 * (Bd + A3) / Bd^2),
          -F * (s2 / Bd),
          -E3 * (s5 * (D + C) / D^2) + F * ((s7 * Bd - (s1 - s7) * A3) / Bd^2),
          E3 * s2 / D)
  std3 <- sqrt(.delta_var(g3, VB))

  data.frame(
    label = c("Growth rate (g)", "Ravallion-Chen (2003)",
              "Ravallion-Chen - g", "Kakwani-Pernia (2000)",
              "PEGR", "PEGR - g"),
    est = c(estg, est0, est00, est1, est2, est3),
    se  = c(stdg, std0, std00, std1, std2, std3),
    stringsAsFactors = FALSE)
}

#' Pro-poor growth indices (anonymous, two distributions)
#'
#' Ports DASP `ipropoor` (same-file path): the growth rate in the mean, the
#' Ravallion & Chen (2003) index (and its net-of-growth variant), the
#' Kakwani & Pernia (2000) index, and the Poverty-Equivalent Growth Rate
#' (PEGR and its net-of-growth variant), each with a linearized SE.
#'
#' @param x1,x2  Period-1 / period-2 income vectors (same survey rows).
#' @param pline  Poverty line.
#' @param alpha  FGT parameter (default 0).
#' @param type   `"nor"` normalized gaps (default; ignored for `alpha=0`).
#' @param weight,hsize1,hsize2,design,level,conf See [gicur].
#' @return A `dasp_result` (one row per index).
#' @export
ipropoor <- function(x1, x2, pline, alpha = 0, type = c("nor", "abs"),
                     weight = NULL, hsize1 = NULL, hsize2 = NULL,
                     design = NULL, level = 95, conf = "ts") {
  type <- match.arg(type); conf <- .match_conf(conf)
  d <- .pp_prep2(x1, x2, weight, hsize1, hsize2, design)
  r <- .est_ipropoor2d(d$x1, d$x2, d$hs1, d$hs2, d$design, pline, alpha, type)
  bnd <- t(mapply(function(e, s) .ci_bounds(e, s, d$design, level, conf),
                  r$est, r$se))
  new_dasp_result(
    .result_df(r$label, r$est, r$se, bnd[, "lb"], bnd[, "ub"]),
    index = "Pro-poor indices",
    meta = list("Poverty line" = format(pline),
                "Parameter (alpha)" = alpha))
}


## ========================================================================
## cpropoor -- pro-poor curves  (ports of cpropoorp / cpropoord)
##   primal (dominance over poverty lines z) and dual (over percentiles p).
## ========================================================================

## primal absolute FGT-difference at one line (port of ifgtaprop2d): the
## difference FGT2(z + cons) - FGT1(z) with joint linearized SE.
.cpropoor_primal_pt <- function(y1, y2, hs1, hs2, design, pl, pl2, al, type) {
  if (al == 0) type <- "not"
  fgtnum <- function(hs, y, line) {
    if (al == 0) hs * (line > y)
    else if (type != "nor") ifelse(line > y, hs * (line - y)^al, 0)
    else ifelse(line > y & line != 0, hs * ((line - y) / line)^al, 0)
  }
  num1 <- fgtnum(hs1, y1, pl)
  num2 <- fgtnum(hs2, y2, pl2)
  Z <- cbind(num1, hs1, num2, hs2)
  mm <- .svymean_multi(design, Z)
  m <- mm$mean
  est <- m[3] / m[4] - m[1] / m[2]
  g <- c(-1 / m[2], m[1] / m[2]^2, 1 / m[4], -m[3] / m[4]^2)
  se <- sqrt(.delta_var(g, mm$vcov))
  c(est = as.numeric(est), se = as.numeric(se))
}

## dual quantile/GL difference at one percentile (port of cpropoordi):
## crv 1 = Q2-Q1, 2 = Q2/Q1-1, 3 = Q2/Q1 - mu2/mu1.
.cpropoor_dual_pt <- function(y1, y2, hs1, hs2, design, pp, crv) {
  sw <- design$weight
  fw1 <- sw * hs1; fw2 <- sw * hs2
  S1 <- sum(fw1); S2 <- sum(fw2)
  qp1 <- .wtd_quantile(y1, fw1, pp); qp2 <- .wtd_quantile(y2, fw2, pp)
  fq1 <- .dens_at(y1, fw1, qp1); fq2 <- .dens_at(y2, fw2, qp2)
  b1 <- hs1 * qp1 - hs1 * ((qp1 > y1) - pp) / fq1
  b2 <- hs2 * qp2 - hs2 * ((qp2 > y2) - pp) / fq2
  U <- cbind(hs1 * y1, hs1, b1, hs2 * y2, hs2, b2)
  V <- .svytotal_cov(design, U)
  es1 <- S1; em1 <- sum(fw1 * y1); eb1 <- qp1 * S1
  es2 <- S2; em2 <- sum(fw2 * y2); eb2 <- qp2 * S2
  mu1 <- em1 / es1; mu2 <- em2 / es2
  if (crv == 1) {
    g <- c(0, eb1 / es1^2, -1 / es1, 0, -eb2 / es2^2, 1 / es2)
    est <- qp2 - qp1
  } else if (crv == 2) {
    g <- c(0, eb2 / (eb1 * es2), -eb2 * es1 / (es2 * eb1^2),
           0, -(eb2 * es1) / (eb1 * es2^2), es1 / (es2 * eb1))
    est <- qp2 / qp1 - 1
  } else {
    g <- c(em2 * es1 / (es2 * em1^2),
           eb2 / (eb1 * es2) - em2 / (em1 * es2),
           -eb2 * es1 / (es2 * eb1^2), -es1 / (es2 * em1),
           -(eb2 * es1) / (eb1 * es2^2) + (em2 * es1) / (em1 * es2^2),
           es1 / (es2 * eb1))
    est <- qp2 / qp1 - mu2 / mu1
  }
  c(est = as.numeric(est), se = as.numeric(sqrt(.delta_var(g, V))))
}

#' Pro-poor dominance curves (primal and dual)
#'
#' `primal = TRUE` (port of `cpropoorp`) draws the difference of FGT curves
#' over a grid of poverty lines `z`; `primal = FALSE` (port of `cpropoord`)
#' draws the difference of quantile/generalized-Lorenz ordinates over a grid
#' of percentiles `p`.  Both are anonymous, same-file two-distribution
#' comparisons, and both carry linearized confidence bounds.
#'
#' @param x1,x2 Period-1 / period-2 income vectors.
#' @param primal Logical; `TRUE` for the primal (poverty-line) curve.
#' @param alpha  FGT parameter for the primal curve (order `s = alpha + 1`).
#' @param app    `"abs"` absolute (default) or `"rel"` relative primal curve.
#' @param type   FGT normalization for the primal curve: `"nor"` normalized
#'   (default) or `"abs"` un-normalized.
#' @param crv    Dual curve type: 1 = `Q2-Q1`, 2 = `Q2/Q1-1` (GIC),
#'   3 = `Q2/Q1 - mu2/mu1`.
#' @param cons   Absolute shift added to the period-2 line (primal, default 0).
#' @param min,max Grid range (poverty lines for primal, percentiles for dual).
#' @param n      Number of grid points.
#' @param weight,hsize1,hsize2,design,level,conf See [gicur].
#' @return A `dasp_curve` object with `$data` = `z`/`p`, `dif`, `LB`, `UB`.
#' @export
cpropoor <- function(x1, x2, primal = TRUE, alpha = 0, app = c("abs", "rel"),
                     crv = 1, cons = 0, min = NULL, max = NULL, n = 100,
                     type = c("nor", "abs"), weight = NULL, hsize1 = NULL,
                     hsize2 = NULL, design = NULL, level = 95, conf = "ts") {
  app <- match.arg(app); type <- match.arg(type); conf <- .match_conf(conf)
  d <- .pp_prep2(x1, x2, weight, hsize1, hsize2, design)
  tt <- stats::qt(1 - (100 - level) / 100 / (if (conf == "ts") 2 else 1),
                  .svy_df(d$design))
  ty <- if (app == "rel") "nor" else "not"
  if (primal && alpha == 0) ty <- "not"

  if (primal) {
    sw <- d$design$weight
    if (is.null(min)) min <- min(d$x1, d$x2)
    if (is.null(max)) max <- max(stats::quantile(d$x1, 0.99), stats::quantile(d$x2, 0.99))
    z <- seq(min, max, length.out = n + 1)
    est <- se <- numeric(length(z))
    ## relative approach scales the period-2 line by mu2/mu1
    mu1 <- sum(sw * d$hs1 * d$x1) / sum(sw * d$hs1)
    mu2 <- sum(sw * d$hs2 * d$x2) / sum(sw * d$hs2)
    for (i in seq_along(z)) {
      pl <- z[i]
      pl2 <- if (app == "rel") (mu2 / mu1) * pl else pl + cons
      r <- .cpropoor_primal_pt(d$x1, d$x2, d$hs1, d$hs2, d$design,
                               pl, pl2, alpha, ty)
      est[i] <- r["est"]; se[i] <- r["se"]
    }
    xv <- z; xlab <- "Poverty line (z)"
    ttl <- sprintf("%s pro-poor curve (order s=%d)",
                   if (app == "rel") "Relative" else "Absolute", alpha + 1)
  } else {
    if (is.null(min)) min <- 0.05
    if (is.null(max)) max <- 0.95
    pgrid <- seq(min, max, length.out = n + 1)
    est <- se <- numeric(length(pgrid))
    for (i in seq_along(pgrid)) {
      r <- .cpropoor_dual_pt(d$x1, d$x2, d$hs1, d$hs2, d$design, pgrid[i], crv)
      est[i] <- r["est"]; se[i] <- r["se"]
    }
    xv <- pgrid; xlab <- "Percentiles (p)"
    ttl <- sprintf("Dual pro-poor curve (crv=%d)", crv)
  }

  lb <- if (conf == "ub") rep(NA_real_, length(est)) else est - tt * se
  ub <- if (conf == "lb") rep(NA_real_, length(est)) else est + tt * se
  dat <- data.frame(x = xv, dif = est, LB = lb, UB = ub, check.names = FALSE)
  names(dat)[1] <- if (primal) "z" else "p"
  structure(list(data = dat, xlab = xlab, ylab = "Difference (2 - 1)",
                 title = ttl, ref45 = FALSE, kind = "cpropoor"),
            class = "dasp_curve")
}


## ========================================================================
## itargetg -- poverty-reduction targeting by groups (port of itargetg.ado)
## ========================================================================

## Per-group marginal impact of a uniform marginal transfer of `pline`-based
## budget.  cnor = "no": impacts computed over full population / over group.
.itargetg_one <- function(y, hst, sw, mask, design, alpha, pline,
                          type, cnor, ampl) {
  hs  <- hst * mask                # group-masked size weight
  hsr <- hst                       # full population size weight
  al1 <- alpha - 1
  if (alpha == 0) {
    num <- hs * (pline > y)
    fw  <- sw * hs
    h   <- .pp_bw(y[hs > 0], fw[hs > 0])
    numi <- -hs * .pp_kernel(y, h, pline)
    if (type == "prop") numi <- numi * pline
  } else {
    num <- ifelse(pline > y & pline != 0, hs * ((pline - y) / pline)^alpha, 0)
    numi <- if (al1 == 0) -alpha / pline * hs * (pline > y)
            else ifelse(pline > y, -alpha / pline * hs *
                        ((pline - y) / pline)^al1, 0)
    if (type == "prop") numi <- alpha * num + pline * numi
  }
  ## population share of the group and its FGT
  pop <- .svyratio_se(design, hs, hsr)
  fgt <- .svyratio_se(design, num, hs)
  ## marginal impact on population poverty (impp) and on group poverty (impg)
  impp <- .svyratio_se(design, numi, hsr)
  impg <- .svyratio_se(design, numi, hs)
  list(pop = pop$ratio, pop_se = pop$se,
       fgt = fgt$ratio, fgt_se = fgt$se,
       impp = impp$ratio * ampl, impp_se = impp$se * ampl,
       impg = impg$ratio * ampl, impg_se = impg$se * ampl)
}

#' Poverty-reduction targeting by groups
#'
#' Ports DASP `itargetg`: for each group, the population share, the FGT
#' index, the marginal impact of a small uniform transfer on the group's own
#' poverty and on aggregate (population) poverty, each with a linearized SE.
#' Comparing per-group population impacts ranks groups by targeting
#' effectiveness for poverty reduction.
#'
#' @param x      Income/consumption vector.
#' @param group  Grouping variable (one row per group + a Population row).
#' @param pline  Poverty line.
#' @param alpha  FGT parameter (default 0).
#' @param type   `"lump"` constant transfer (default) or `"prop"`
#'   proportional to income.
#' @param constam Amplitude of a lump-sum transfer (default 1).
#' @param prop    Percentage transfer for `type = "prop"` (default 1).
#' @param weight,hsize,design See [igini].
#' @return A `dasp_result` whose table has one row per group (plus
#'   Population) with population share, FGT, and impacts (and their SEs).
#' @export
itargetg <- function(x, group = NULL, pline, alpha = 0,
                     type = c("lump", "prop"), constam = 1, prop = 1,
                     weight = NULL, hsize = NULL, design = NULL) {
  type <- match.arg(type)
  ampl <- if (type == "prop") prop / 100 else constam
  ty <- if (type == "prop") "prop" else "lump"
  p <- .prep(x, weight, hsize, design, group)
  sw <- p$design$weight
  n <- length(p$y)
  mk <- function(mask, lab) {
    r <- .itargetg_one(p$y, p$hsize, sw, mask, p$design, alpha, pline,
                       ty, "no", ampl)
    data.frame(Group = lab, `Pop.share` = r$pop, `Pop.share.SE` = r$pop_se,
               FGT = r$fgt, FGT.SE = r$fgt_se,
               `Impact.group` = r$impg, `Impact.group.SE` = r$impg_se,
               `Impact.pop` = r$impp, `Impact.pop.SE` = r$impp_se,
               check.names = FALSE, stringsAsFactors = FALSE)
  }
  if (is.null(p$group)) {
    df <- mk(rep(1, n), "Population")
  } else {
    gs <- sort(unique(p$group))
    parts <- lapply(gs, function(g) mk(as.numeric(p$group == g), as.character(g)))
    df <- do.call(rbind, c(parts, list(mk(rep(1, n), "Population"))))
  }
  tab <- df[, -1, drop = FALSE]
  rownames(tab) <- df$Group
  new_dasp_result(tab, index = "Targeting (poverty reduction)",
                  meta = list("Poverty line" = format(pline),
                              "Parameter (alpha)" = alpha,
                              "Scheme" = if (type == "prop") "Proportional"
                                         else "Lump-sum"))
}


## ========================================================================
## ogtpr -- optimal group targeting / poverty-reduction ordering
##          (port of ogtpr.ado: the greedy sequential allocation)
## ========================================================================

## Best group + per-capita transfer that maximises the average
## poverty-reduction-per-unit-transfer, over a per-capita budget `budget`
## (port of tgpr22).  `ytr` is the (already partly transferred) income.
.ogtpr_best <- function(ytr, fw, group, gs, alpha, pline, budget, part) {
  Sall <- sum(fw)
  best_dcp <- -Inf; best_g <- gs[1]; best_trans <- 0
  for (g in gs) {
    sel <- group == g
    phig <- sum(fw[sel]) / Sall
    yy <- ytr[sel]; ww <- fw[sel]
    gap <- ifelse(pline > yy, pline - yy, 0)
    mgap <- max(gap)
    if (mgap <= 0) next
    mx <- min(budget / phig, mgap)
    if (mx <= 0) next
    ra <- seq(0, mx, length.out = part + 1)[-1]
    ftg <- numeric(length(ra))
    for (j in seq_along(ra)) {
      r <- ra[j]
      if (alpha == 0) {
        rp <- (pline > yy) * ((yy + r / phig) > pline)
      } else if (alpha == 1) {
        rp <- ifelse(pline > yy, pmin(r / phig, pline - yy) / pline, 0)
      } else {
        rp <- ifelse(pline > yy,
                     ((pline - yy) / pline)^alpha -
                     ((pline - pmin(yy + r / phig, pline)) / pline)^alpha, 0)
      }
      ftg[j] <- phig * sum(ww * rp) / sum(ww) / r
    }
    k <- which.max(ftg)
    if (ftg[k] > best_dcp) {
      best_dcp <- ftg[k]; best_g <- g; best_trans <- ra[k]
    }
  }
  list(gtrans = best_trans, ogr = best_g, dcp = best_dcp)
}

#' Optimal group targeting for poverty reduction
#'
#' Ports DASP `ogtpr`: given a total per-capita budget, greedily allocates
#' it across groups so as to maximise the reduction in the FGT index,
#' following the marginal poverty-reduction-per-transfer ranking.  Returns
#' the FGT index, population share, and optimal per-capita / total transfer
#' for each group (point estimates; DASP reports no SE here).
#'
#' @param x      Income/consumption vector.
#' @param group  Grouping variable.
#' @param pline  Poverty line.
#' @param alpha  FGT parameter (0 or >=1 supported cleanly; default 0).
#' @param trans  Total per-capita budget to allocate.
#' @param part   Grid resolution for the internal transfer search (default 200).
#' @param weight,hsize,design See [igini].
#' @return A `dasp_result` (one row per group) with columns FGT, Pop.share,
#'   Opt.transfer.pc (within-group per-capita) and Opt.transfer (contribution).
#' @export
ogtpr <- function(x, group, pline, alpha = 0, trans, part = 200,
                  weight = NULL, hsize = NULL, design = NULL) {
  p <- .prep(x, weight, hsize, design, group)
  if (is.null(p$group)) stop("`group` is required for ogtpr().")
  fw <- p$design$weight * p$hsize
  gs <- sort(unique(p$group))
  Sall <- sum(fw)
  phi <- vapply(gs, function(g) sum(fw[p$group == g]) / Sall, numeric(1))
  fgt <- vapply(gs, function(g) .pp_fgt(p$y[p$group == g],
                fw[p$group == g], pline, alpha), numeric(1))

  cost <- stats::setNames(numeric(length(gs)), as.character(gs))
  dcost <- trans
  ## first allocation
  r <- .ogtpr_best(p$y, fw, p$group, gs, alpha, pline, trans, part)
  mv <- as.character(r$ogr)
  cost[mv] <- min(r$gtrans, dcost)
  dcost <- trans - sum(cost)
  loop <- 1L; guard <- 0L
  while (dcost > trans / 1e4 && loop == 1L && guard < 1000L) {
    guard <- guard + 1L
    ytr <- p$y
    for (g in gs) ytr[p$group == g] <- ytr[p$group == g] +
      cost[as.character(g)] / phi[match(g, gs)]
    npart <- if (alpha != 0) max(2L, as.integer((dcost / trans) * part)) else part
    r <- .ogtpr_best(ytr, fw, p$group, gs, alpha, pline, dcost, npart)
    if (r$gtrans == 0) { loop <- 0L; break }
    mv <- as.character(r$ogr)
    cost[mv] <- cost[mv] + min(r$gtrans, dcost)
    dcost <- trans - sum(cost)
    if (dcost <= trans / 1e4) { cost[mv] <- cost[mv] + dcost; dcost <- 0 }
  }
  optpc <- cost / phi
  tab <- data.frame("FGT" = fgt, "Pop.share" = phi * 100,
                    "Opt.transfer.pc" = as.numeric(optpc),
                    "Opt.transfer" = as.numeric(cost),
                    check.names = FALSE)
  rownames(tab) <- as.character(gs)
  new_dasp_result(tab, index = "Optimal group targeting",
                  meta = list("Poverty line" = format(pline),
                              "Parameter (alpha)" = alpha,
                              "Per-capita budget" = format(trans),
                              "Used budget" = format(trans - dcost)))
}


## ========================================================================
## Poverty elasticities  (efgtg / efgtgr / efgtineq / efgtine / efgtc)
## ========================================================================

## ---- efgt_growth : growth elasticity of FGT (port of efgtgr2) -----------
.est_efgt_growth <- function(y, hs, hst, design, pline, alpha) {
  al1 <- alpha - 1
  if (alpha == 0) {
    fw <- design$weight * hs
    sel <- hs > 0
    h <- .pp_bw(y[sel], fw[sel])
    num <- -hs * pline * .pp_kernel(y, h, pline)
    denum <- hst * (pline > y)
    Z <- cbind(num, hs, denum, hst)
    mm <- .svymean_multi(design, Z)
    w <- mm$mean
    est <- (w[1] * w[4]) / (w[2] * w[3])
    g <- c(w[4] / (w[2] * w[3]), -(w[1] * w[4]) / (w[2]^2 * w[3]),
           -(w[1] * w[4]) / (w[3]^2 * w[2]), w[1] / (w[2] * w[3]))
    se <- sqrt(.delta_var(g, mm$vcov))
  } else {
    cnum <- if (al1 == 0) hs * (pline > y)
            else ifelse(pline > y, hs * (1 - y / pline)^al1, 0)
    num <- ifelse(pline > y, hs * (1 - y / pline)^alpha, 0) - cnum
    num <- alpha * num
    denum <- ifelse(pline > y, hst * (1 - y / pline)^alpha, 0)
    Z <- cbind(num, hs, denum, hst)
    mm <- .svymean_multi(design, Z)
    w <- mm$mean
    est <- (w[1] * w[4]) / (w[2] * w[3])
    g <- c(w[4] / (w[2] * w[3]), -(w[1] * w[4]) / (w[2]^2 * w[3]),
           -(w[1] * w[4]) / (w[3]^2 * w[2]), w[1] / (w[2] * w[3]))
    se <- sqrt(.delta_var(g, mm$vcov))
  }
  list(est = est, se = se)
}

#' Growth elasticity of the FGT index
#'
#' Ports DASP `efgtgr`: the elasticity of the FGT poverty index with respect
#' to a distribution-neutral (proportional) growth in average income,
#' `d ln FGT / d ln mu`.  For the headcount this is `-z f(z) / P0`; for
#' `alpha > 0` it is `alpha (P_alpha - P_(alpha-1)) / P_alpha`.  Reported per
#' group (plus Population) when `group` is supplied, each with a linearized
#' SE.
#'
#' @param x      Income/consumption vector.
#' @param pline  Poverty line.
#' @param alpha  FGT parameter (default 0).
#' @param group  Optional grouping variable.
#' @param weight,hsize,design,level,conf See [igini].
#' @return A `dasp_result` with Estimate / STE / LB / UB.
#' @export
efgt_growth <- function(x, pline, alpha = 0, group = NULL, weight = NULL,
                        hsize = NULL, design = NULL, level = 95, conf = "ts") {
  conf <- .match_conf(conf)
  p <- .prep(x, weight, hsize, design, group)
  core <- function(mask) .est_efgt_growth(p$y, p$hsize * mask, p$hsize,
                                          p$design, pline, alpha)
  .elas_grouped(p, core, "FGT growth elasticity", pline, alpha, conf, level)
}

## ---- efgt_gini : inequality (Gini) elasticity of FGT (port of efgtineq2)
## Population-level only (the DASP within/between-group decomposition is not
## reproduced; see the documentation note).
.est_efgt_gini <- function(y, hst, design, pline, alpha) {
  sw <- design$weight
  veca <- .pp_gini_infl(y, hst, sw)          # Gini absolute influence
  al1 <- alpha - 1
  if (alpha == 0) {
    fw <- sw * hst
    h <- .pp_bw(y, fw)
    num1 <- hst * .pp_kernel(y, h, pline)
    num3 <- hst * (pline > y)
    num4 <- hst * (y - pline)
    num5 <- hst
    Z <- cbind(veca, veca, num1, num3, num4, num5)
    mm <- .svymean_multi(design, Z)
    w <- mm$mean
    est <- (w[1] / w[2]) * (w[3] / w[4]) * (w[5] / w[6])
    g <- c((1 / w[2]) * (w[3] / w[4]) * (w[5] / w[6]),
           -(w[1] / w[2]^2) * (w[3] / w[4]) * (w[5] / w[6]),
           (w[1] / w[2]) * (1 / w[4]) * (w[5] / w[6]),
           -(w[1] / w[2]) * (w[3] / w[4]^2) * (w[5] / w[6]),
           (w[1] / w[2]) * (w[3] / w[4]) * (1 / w[6]),
           -(w[1] / w[2]) * (w[3] / w[4]) * (w[5] / w[6]^2))
    se <- sqrt(.delta_var(g, mm$vcov))
  } else {
    num1 <- ifelse(pline > y, hst * (1 - y / pline)^alpha, 0)
    num2 <- if (al1 == 0) hst * (pline > y)
            else ifelse(pline > y, hst * (1 - y / pline)^al1, 0)
    num3 <- num1
    num4 <- hst * (y - pline)
    num5 <- hst * pline
    Z <- cbind(veca, veca, num1, num2, num3, num4, num5)
    mm <- .svymean_multi(design, Z)
    w <- mm$mean
    est <- alpha * (w[1] / w[2]) * (w[3] / w[5] + (w[4] / w[5]) * (w[6] / w[7]))
    g <- c((1 / w[2]) * (w[3] / w[5] + (w[4] / w[5]) * (w[6] / w[7])),
           -(w[1] / w[2]^2) * (w[3] / w[5] + (w[4] / w[5]) * (w[6] / w[7])),
           (w[1] / w[2]) * (1 / w[5]),
           (w[1] / w[2]) * ((1 / w[5]) * (w[6] / w[7])),
           -(w[1] / w[2]) * (w[3] / w[5]^2 + (w[4] / w[5]^2) * (w[6] / w[7])),
           (w[1] / w[2]) * ((w[4] / w[5]) * (1 / w[7])),
           -(w[1] / w[2]) * ((w[4] / w[5]) * (w[6] / w[7]^2)))
    se <- alpha * sqrt(.delta_var(g, mm$vcov))
  }
  list(est = est, se = se)
}

#' Inequality (Gini) elasticity of the FGT index
#'
#' Ports DASP `efgtineq`: the elasticity of aggregate FGT poverty with
#' respect to a marginal proportional change in inequality (the Gini),
#' with a linearized SE.  For the headcount this equals
#' `f(z) (mu - z) / P0` (positive when the mean exceeds the line).
#'
#' @param x      Income/consumption vector.
#' @param pline  Poverty line.
#' @param alpha  FGT parameter (default 0).
#' @param weight,hsize,design,level,conf See [igini].
#' @return A `dasp_result`.
#' @export
efgt_gini <- function(x, pline, alpha = 0, weight = NULL, hsize = NULL,
                      design = NULL, level = 95, conf = "ts") {
  conf <- .match_conf(conf)
  p <- .prep(x, weight, hsize, design, NULL)
  r <- .est_efgt_gini(p$y, p$hsize, p$design, pline, alpha)
  r$est <- as.numeric(r$est); r$se <- as.numeric(r$se)
  b <- .ci_bounds(r$est, r$se, p$design, level, conf)
  new_dasp_result(
    .result_df("FGT inequality elasticity", r$est, r$se, b[["lb"]], b[["ub"]]),
    index = "FGT inequality (Gini) elasticity",
    meta = list("Poverty line" = format(pline), "Parameter (alpha)" = alpha))
}

## ---- efgt_ineq : elasticity of FGT wrt an inequality change -------------
## Analytic and simulated approximations (port of efgtine / efgtin2).  DASP
## reports these without a standard error.
.est_efgt_ineq <- function(y, hst, sw, pline, alpha, perc) {
  fw <- sw * hst
  mu <- sum(fw * y) / sum(fw)
  ## normalising FGT (P_alpha)
  ptot <- if (alpha == 0) sum(fw * (pline > y)) / sum(fw)
          else sum(fw * ifelse(pline > y, (1 - y / pline)^alpha, 0)) / sum(fw)
  ## ---- analytic ----
  if (alpha == 0) {
    h <- .pp_bw(y, fw)
    num <- hst * (mu - pline) * .pp_kernel(y, h, pline)
    denum <- hst * (pline > y)
    m1 <- sum(sw * num) / sum(sw); m2 <- sum(sw * hst) / sum(sw)
    m3 <- sum(sw * denum) / sum(sw); m4 <- m2
    analytic <- (m1 * m4) / (m2 * m3)
  } else {
    al1 <- alpha - 1
    cnum <- if (al1 == 0) hst * (pline > y)
            else ifelse(pline > y, hst * (1 - y / pline)^al1, 0)
    num <- ifelse(pline > y, hst * (1 - y / pline)^alpha, 0) +
           (mu / pline - 1) * cnum
    num <- alpha * num
    denum <- ifelse(pline > y, hst * (1 - y / pline)^alpha, 0)
    m1 <- sum(sw * num) / sum(sw); m2 <- sum(sw * hst) / sum(sw)
    m3 <- sum(sw * denum) / sum(sw); m4 <- m2
    analytic <- (m1 * m4) / (m2 * m3)
  }
  ## ---- simulated : sy = y + (perc/100)(y - mu) ----
  sy <- y + (perc / 100) * (y - mu)
  if (alpha == 0) {
    m1 <- sum(fw * (pline > y)) / sum(fw); m2 <- sum(fw * (pline > sy)) / sum(fw)
  } else {
    m1 <- sum(fw * ifelse(pline > y, (1 - y / pline)^alpha, 0)) / sum(fw)
    m2 <- sum(fw * ifelse(pline > sy, (1 - sy / pline)^alpha, 0)) / sum(fw)
  }
  simulated <- (m2 - m1) / ptot / (perc / 100)
  list(analytic = analytic, simulated = simulated)
}

#' Elasticity of FGT with respect to an inequality change
#'
#' Ports DASP `efgtine`: analytic and simulated approximations of the
#' semi-elasticity of the FGT index with respect to a marginal proportional
#' change in inequality (a `perc`% inequality-increasing spread
#' `y -> y + (perc/100)(y - mu)`).  DASP does not attach a standard error to
#' these approximations, so none is returned.
#'
#' @param x      Income/consumption vector.
#' @param pline  Poverty line.
#' @param alpha  FGT parameter (default 0).
#' @param perc   Percentage inequality change used for the simulated
#'   estimate (default 1).
#' @param weight,hsize,design See [igini].
#' @return A `dasp_result` with the analytic and simulated elasticities
#'   (STE / LB / UB are `NA`).
#' @export
efgt_ineq <- function(x, pline, alpha = 0, perc = 1, weight = NULL,
                      hsize = NULL, design = NULL) {
  p <- .prep(x, weight, hsize, design, NULL)
  r <- .est_efgt_ineq(p$y, p$hsize, p$design$weight, pline, alpha, perc)
  est <- c(r$analytic, r$simulated)
  na <- rep(NA_real_, 2)
  new_dasp_result(
    .result_df(c("Analytic", "Simulated"), est, na, na, na),
    index = "FGT inequality elasticity (approximations)",
    meta = list("Poverty line" = format(pline), "Parameter (alpha)" = alpha))
}

## ---- efgt_comp : elasticity components across income sources -------------
## Point-estimate port of the "ntr" branch of DASP efgtc: marginal impact
## and elasticity of poverty with respect to within/between inequality in
## income components.  Standard errors are not computed (DASP efgtc reports
## none for these decompositions).
.npe <- function(fw, x, y, xval) {          # nonparametric E[y | x = xval]
  h <- .pp_bw(x, fw)
  k <- exp(-0.5 * ((xval - x) / h)^2)
  sum(fw * k * y) / sum(fw * k)
}
.agini <- function(y, fw, rank = NULL) {     # absolute-Gini via rank
  o <- if (is.null(rank)) order(-y) else order(-rank)
  y2 <- y[o]; w2 <- fw[o]
  vr <- cumsum(w2)^2
  pp <- vr - c(0, vr[-length(vr)]); pp[1] <- vr[1]; pp <- pp / vr[length(vr)]
  xi <- sum(pp * y2)
  mu <- sum(fw * y) / sum(fw)
  1 - xi / mu
}

#' FGT poverty-elasticity components across income sources
#'
#' Point-estimate port of DASP `efgtc` (the "ntr" natural approach):
#' decomposes the marginal impact of, and the elasticity of, FGT poverty
#' with respect to within- and between-source inequality, for a set of
#' income components summing to total income.  Standard errors are not
#' reproduced.
#'
#' @param sources A numeric matrix or list of income-component vectors.
#' @param total   Total income (defaults to the row sum of `sources`).
#' @param pline   Poverty line.
#' @param alpha   FGT parameter (default 0).
#' @param prc     Proportional inequality change, in percent (default 1).
#' @param weight,hsize,design See [igini].
#' @return A `dasp_result` (one row per source plus Within/Between) with
#'   columns Income.share, Impact.ineq, Impact.pov, Elasticity.
#' @export
efgt_comp <- function(sources, total = NULL, pline, alpha = 0, prc = 1,
                      weight = NULL, hsize = NULL, design = NULL) {
  S <- if (is.list(sources) && !is.data.frame(sources))
         do.call(cbind, sources) else as.matrix(sources)
  K <- ncol(S)
  if (is.null(total)) total <- rowSums(S)
  n <- length(total)
  fwl <- .full_weight(weight, hsize, n)
  design <- .resolve_design(design, fwl$weight, n)
  keep <- is.finite(total) & is.finite(fwl$fw) &
          apply(S, 1, function(r) all(is.finite(r)))
  S <- S[keep, , drop = FALSE]; total <- total[keep]
  fw <- fwl$fw[keep]
  prc <- prc / 100
  W <- sum(fw)
  mu <- sum(fw * total) / W
  P_y  <- .pp_fgt(total, fw, pline, alpha, if (alpha == 0) "not" else "nor")
  P_y1 <- if (alpha == 0) NA else .pp_fgt(total, fw, pline, alpha - 1, "nor")
  I_y  <- .agini(total, fw)
  h <- .pp_bw(total, fw); fz <- .dens_at(total, fw, pline)

  share <- impp <- impi <- elas <- numeric(K)
  cons <- 0; conssc <- 0
  wtots <- numeric(length(total)); btots <- numeric(length(total))
  for (i in seq_len(K)) {
    xi <- S[, i]
    muk <- sum(fw * xi) / W
    share[i] <- muk / mu
    wtots <- wtots + xi + prc * (xi - muk)
    btots <- btots + xi * (1 + prc * (1 - (mu / K) / muk))
    if (alpha == 0) {
      esk <- .npe(fw, total, xi, pline)
      cons <- cons - fz * esk * (1 - mu / (muk * K))
      timp <- fz * (muk - esk) * prc
    } else {
      ## iccd: concentration of source at line; ifgk marginal impact
      al1 <- alpha - 1
      icd <- {
        num <- ifelse(pline > total, (1 - total / pline)^al1 *
                      xi / muk, 0)
        sum(fw * num) / W
      }
      cons <- cons + icd
      ifgk <- {
        num <- ifelse(pline > total, (1 - total / pline)^al1 *
                      (muk - xi) / pline, 0)
        sum(fw * num) / W
      }
      timp <- ifgk * prc
    }
    gk <- .agini(xi, fw, rank = total)      # concentration coefficient
    conssc <- conssc + gk / K
    impi[i] <- share[i] * gk * prc
    impp[i] <- timp
    elas[i] <- (timp / P_y) / (impi[i] / I_y)
  }

  ## total (growth-neutral inequality) and between-source rows
  if (alpha == 0) timtot <- fz * (mu - pline) * prc
  else timtot <- alpha * (P_y + P_y1 * (mu - pline) / pline) * prc
  BS <- if (alpha == 0) cons * prc
        else alpha * (P_y - P_y1 + mu / pline * cons / K) * prc
  thimp <- (I_y - conssc) * prc

  labs <- c(paste0("Source ", seq_len(K)), "Within", "Between")
  Income.share <- c(share, NA, NA)
  Impact.ineq  <- c(impi, I_y * prc, thimp)
  Impact.pov   <- c(impp, timtot, BS)
  Elasticity   <- c(elas, (timtot / P_y) / (prc),
                    (BS / P_y) / (thimp / I_y))
  tab <- data.frame(Income.share = Income.share, Impact.ineq = Impact.ineq,
                    Impact.pov = Impact.pov, Elasticity = Elasticity,
                    check.names = FALSE)
  rownames(tab) <- labs
  new_dasp_result(tab, index = "FGT elasticity components (income sources)",
                  meta = list("Poverty line" = format(pline),
                              "Parameter (alpha)" = alpha,
                              "FGT" = format(P_y), "Gini" = format(I_y)))
}


## ---- shared grouped runner for the elasticity estimators ----------------
.elas_grouped <- function(p, core, index, pline, alpha, conf, level) {
  n <- length(p$y)
  mk <- function(mask, lab) {
    r <- core(mask)
    r$est <- as.numeric(r$est); r$se <- as.numeric(r$se)
    b <- .ci_bounds(r$est, r$se, p$design, level, conf)
    data.frame(label = lab, Estimate = r$est, STE = r$se,
               LB = b[["lb"]], UB = b[["ub"]], stringsAsFactors = FALSE)
  }
  if (is.null(p$group)) {
    df <- mk(rep(1, n), "Population")
  } else {
    gs <- sort(unique(p$group))
    parts <- lapply(gs, function(g) mk(as.numeric(p$group == g), as.character(g)))
    df <- do.call(rbind, c(parts, list(mk(rep(1, n), "Population"))))
  }
  new_dasp_result(.result_df(df$label, df$Estimate, df$STE, df$LB, df$UB),
                  index = index,
                  meta = list("Poverty line" = format(pline),
                              "Parameter (alpha)" = alpha))
}
