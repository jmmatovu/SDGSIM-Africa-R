## -----------------------------------------------------------------------
## dominance.R -- curve-difference and dominance tests.
##   dicfgt    difference between two FGT (poverty) curves + pointwise CI
##   dompov    poverty dominance test (order s = alpha + 1)
##   diclorenz difference between two Lorenz / concentration curves + CI
##   domineq   inequality (Lorenz) dominance test
##   dombdpov  bidimensional poverty dominance (difference surface)
## Ports of DASP's dicfgt / dompov / diclorenz / domineq / dombdpov
## (Araar & Duclos).
##
## Every pointwise standard error is built with the DASP linearization:
## an FGT ordinate FGT(z) is the survey ratio T(hs*g)/T(hs); its influence
## variable is u = (num - R*hs)/T(hs) and the design variance of the
## weighted total of u is the ordinate variance (`.svytotal_var`).  A Lorenz
## ordinate is the ratio T(num)/T(denum) with
##   num = hs*(p*Q(p) + (y - Q(p))*1(y < Q(p))),  denum = hs*y (rel) or hs (gen),
## exactly the linearization used by DASP's diclorenz.  For two independent
## samples Var(diff) = Var1 + Var2; for two groups drawn from the SAME sample
## the difference of influence variables is formed first and its design
## variance taken (covariance-aware), reproducing DASP's joint
## `svy: ratio (eq1)(eq2)` + `nlcom (_b[eq2]-_b[eq1])`.
## -----------------------------------------------------------------------

# EXPORTS: dicfgt, dompov, diclorenz, domineq, dombdpov
# S3METHODS: print.dasp_diffcurve, plot.dasp_diffcurve,
#            print.dasp_diffsurface, plot.dasp_diffsurface

## ---- shared helpers -----------------------------------------------------

## Split the two-distribution inputs into a common structure.
## Returns list(d1, d2, paired, lab1, lab2) where each dk is
## list(y, hs, design, rank) with design$weight = the sampling weight and
## `hs` the (possibly group-masked) household-size factor.
.two_dists <- function(x1, x2, weight1, hsize1, weight2, hsize2, group,
                       design1, design2, rank1 = NULL, rank2 = NULL) {
  if (!is.null(x2)) {
    p1 <- .prep(x1, weight1, hsize1, design1)
    p2 <- .prep(x2, weight2, hsize2, design2)
    r1 <- if (is.null(rank1)) NULL else rank1[p1$keep]
    r2 <- if (is.null(rank2)) NULL else rank2[p2$keep]
    d1 <- list(y = p1$y, hs = p1$hsize, design = p1$design, rank = r1)
    d2 <- list(y = p2$y, hs = p2$hsize, design = p2$design, rank = r2)
    return(list(d1 = d1, d2 = d2, paired = FALSE,
                lab1 = "Distribution 1", lab2 = "Distribution 2"))
  }
  if (!is.null(group)) {
    p <- .prep(x1, weight1, hsize1, design1, group)
    gs <- sort(unique(p$group))
    if (length(gs) != 2L)
      stop("`group` must have exactly two distinct values (found ",
           length(gs), ").")
    g1 <- gs[1]; g2 <- gs[2]
    hs1 <- p$hsize * (p$group == g1)
    hs2 <- p$hsize * (p$group == g2)
    r1 <- if (is.null(rank1)) NULL else rank1[p$keep]
    r2 <- if (is.null(rank1)) NULL else rank1[p$keep]  # shared ranking var
    d1 <- list(y = p$y, hs = hs1, design = p$design, rank = r1)
    d2 <- list(y = p$y, hs = hs2, design = p$design, rank = r2)
    return(list(d1 = d1, d2 = d2, paired = TRUE,
                lab1 = paste0("group ", g1), lab2 = paste0("group ", g2)))
  }
  stop("Supply either a second distribution `x2` or a two-level `group`.")
}

## FGT numerator hs*g(z, alpha) (port of cifgt2d's `num`).
.fgt_num <- function(y, hs, pl, alpha, type) {
  if (alpha == 0) {
    num <- hs * (pl > y)
  } else if (type == "nor") {
    num <- hs * ifelse(pl > y, ((pl - y) / pl)^alpha, 0)
  } else {
    num <- hs * ifelse(pl > y, (pl - y)^alpha, 0)
  }
  num[hs == 0] <- 0
  num
}

## t critical value CI from a point estimate, SE and residual df.
.diff_ci <- function(est, se, df, level, conf) {
  alpha <- (100 - level) / 100
  if (conf == "ts") alpha <- alpha / 2
  tt <- stats::qt(1 - alpha, df)
  lb <- est - tt * se
  ub <- est + tt * se
  if (conf == "lb") ub <- NA_real_
  if (conf == "ub") lb <- NA_real_
  c(lb = lb, ub = ub)
}

## Combined residual df: paired -> single design; independent -> sum.
.diff_df <- function(a) {
  if (a$paired) .svy_df(a$d1$design)
  else .svy_df(a$d1$design) + .svy_df(a$d2$design)
}

## Locate crossings of the difference curve and classify dominance.
## `dif = curve2 - curve1` on grid `xg`.
.dominance_verdict <- function(xg, dif, kind = c("pov", "ineq")) {
  kind <- match.arg(kind)
  fin <- is.finite(dif)
  xg <- xg[fin]; dif <- dif[fin]
  tol <- max(1e-9, 1e-7 * max(abs(dif)))
  pos <- any(dif > tol)
  neg <- any(dif < -tol)

  ## crossings (strict sign changes), with linear interpolation
  s <- sign(ifelse(abs(dif) <= tol, 0, dif))
  cross <- numeric(0)
  for (i in seq_len(length(dif) - 1L)) {
    a <- s[i]; b <- s[i + 1L]
    if (a != 0 && b != 0 && a != b) {
      x0 <- xg[i] - dif[i] * (xg[i + 1L] - xg[i]) / (dif[i + 1L] - dif[i])
      cross <- c(cross, x0)
    }
  }

  if (!pos && !neg) {
    concl <- if (kind == "pov")
      "Identical distributions: no dominance."
    else "Identical curves: no dominance."
  } else if (pos && !neg) {
    concl <- if (kind == "pov")
      "Distribution 1 dominates distribution 2 (lower poverty over the range)."
    else "Curve 2 lies above curve 1: distribution 2 dominates (Lorenz)."
  } else if (neg && !pos) {
    concl <- if (kind == "pov")
      "Distribution 2 dominates distribution 1 (lower poverty over the range)."
    else "Curve 1 lies above curve 2: distribution 1 dominates (Lorenz)."
  } else {
    concl <- "Curves cross: no dominance over the range."
  }
  list(conclusion = concl, intersections = cross)
}

.new_diffcurve <- function(data, xlab, ylab, title, verdict = NULL,
                           meta = list()) {
  structure(list(data = data, xlab = xlab, ylab = ylab, title = title,
                 conclusion = if (is.null(verdict)) NULL else verdict$conclusion,
                 intersections = if (is.null(verdict)) NULL else verdict$intersections,
                 meta = meta),
            class = "dasp_diffcurve")
}

## ---- FGT difference engine ---------------------------------------------

## Difference of two FGT curves on a grid of poverty lines, with SE.
.diffcurve_fgt <- function(a, alpha, type, zgrid) {
  d1 <- a$d1; d2 <- a$d2
  w1 <- d1$design$weight; w2 <- d2$design$weight
  Th1 <- sum(w1 * d1$hs); Th2 <- sum(w2 * d2$hs)
  m <- length(zgrid)
  est1 <- est2 <- dif <- se <- numeric(m)
  for (k in seq_len(m)) {
    z  <- zgrid[k]
    n1 <- .fgt_num(d1$y, d1$hs, z, alpha, type)
    n2 <- .fgt_num(d2$y, d2$hs, z, alpha, type)
    R1 <- sum(w1 * n1) / Th1
    R2 <- sum(w2 * n2) / Th2
    u1 <- (n1 - R1 * d1$hs) / Th1
    u2 <- (n2 - R2 * d2$hs) / Th2
    if (a$paired) {
      V <- .svytotal_var(d1$design, u2 - u1)
    } else {
      V <- .svytotal_var(d1$design, u1) + .svytotal_var(d2$design, u2)
    }
    est1[k] <- R1; est2[k] <- R2; dif[k] <- R2 - R1; se[k] <- sqrt(V)
  }
  list(est1 = est1, est2 = est2, dif = dif, se = se)
}

## Assemble a difference-curve result from the engine output.
.assemble_diffcurve <- function(a, xg, res, xlab, ylab, title, kind,
                                level, conf, extra_meta = list()) {
  df  <- .diff_df(a)
  tstat <- ifelse(res$se > 0, res$dif / res$se, 0)
  bnds  <- t(mapply(function(e, s) .diff_ci(e, s, df, level, conf),
                    res$dif, res$se))
  dat <- data.frame(x = xg, curve1 = res$est1, curve2 = res$est2,
                    dif = res$dif, se = res$se, t = tstat,
                    lb = bnds[, 1], ub = bnds[, 2])
  names(dat)[1] <- if (kind == "pov") "z" else "p"
  verdict <- .dominance_verdict(xg, res$dif,
                                if (kind == "pov") "pov" else "ineq")
  meta <- c(list("Distribution 1" = a$lab1, "Distribution 2" = a$lab2,
                 "Sampling" = if (a$paired) "paired (same sample)" else
                   "independent samples", "df" = df), extra_meta)
  .new_diffcurve(dat, xlab, ylab, title, verdict, meta)
}

## ---- Lorenz difference engine ------------------------------------------

## Weighted Nadaraya-Watson regression E[y | x = x0] (port of npe2l2d).
.kreg <- function(x, y, fw, x0) {
  n <- length(x); W <- sum(fw)
  xbar <- sum(fw * x) / W
  wn <- fw * n / W
  sdv <- sqrt(sum(wn * (x - xbar)^2) / (n - 1))
  q <- .wtd_quantile(x, fw, c(0.25, 0.75))
  iqr <- (q[2] - q[1]) / 1.34
  band <- 0.9 * min(iqr, sdv) * n^(-1 / 5)
  K <- exp(-0.5 * ((x0 - x) / band)^2)
  sum(fw * K * y) / sum(fw * K)
}

## Ratio-linearization influence of one Lorenz/concentration ordinate at p.
.lorenz_influence <- function(y, hs, w, p, type, rankvar) {
  fw <- w * hs
  if (is.null(rankvar)) {
    Q <- .wtd_quantile(y, fw, p)
    inner <- p * Q + (y - Q) * (y < Q)
  } else {
    Qr  <- .wtd_quantile(rankvar, fw, p)
    enp <- .kreg(rankvar, y, fw, Qr)
    inner <- p * enp + (y - enp) * (rankvar < Qr)
  }
  num   <- hs * inner
  denum <- if (type == "gen") hs else hs * y
  num[hs == 0] <- 0; denum[hs == 0] <- 0
  Tn <- sum(w * num); Td <- sum(w * denum)
  R  <- Tn / Td
  u  <- (num - R * denum) / Td
  list(R = R, u = u)
}

## Difference of two Lorenz / concentration curves on a percentile grid.
.diffcurve_lorenz <- function(a, type, pgrid) {
  d1 <- a$d1; d2 <- a$d2
  w1 <- d1$design$weight; w2 <- d2$design$weight
  fw1 <- w1 * d1$hs; fw2 <- w2 * d2$hs
  ct <- if (type == "gen") "gen" else "rel"
  ## point ordinates from the interpolated curve (as DASP reports them)
  L1 <- .lorenz_ord(d1$y, fw1, d1$rank, ct, pgrid)
  L2 <- .lorenz_ord(d2$y, fw2, d2$rank, ct, pgrid)
  m <- length(pgrid)
  se <- numeric(m)
  for (k in seq_len(m)) {
    p <- pgrid[k]
    if (p <= 0 || p >= 1) { se[k] <- 0; next }
    i1 <- .lorenz_influence(d1$y, d1$hs, w1, p, type, d1$rank)
    i2 <- .lorenz_influence(d2$y, d2$hs, w2, p, type, d2$rank)
    if (a$paired) {
      V <- .svytotal_var(d1$design, i2$u - i1$u)
    } else {
      V <- .svytotal_var(d1$design, i1$u) + .svytotal_var(d2$design, i2$u)
    }
    se[k] <- sqrt(V)
  }
  list(est1 = L1, est2 = L2, dif = L2 - L1, se = se)
}

## ===================== public API : FGT ==================================

#' Difference between two FGT (poverty) curves with pointwise CIs
#'
#' Port of DASP's `dicfgt`.  At a grid of poverty lines the FGT ordinate of
#' each distribution is estimated as a survey ratio and their difference
#' (`curve2 - curve1`) is returned with a linearized standard error and
#' confidence interval.  Two distributions can be supplied either as two
#' independent samples (`x2`) or as two groups of one sample (`group`).
#'
#' @param x1     Numeric vector (income/consumption) of distribution 1.
#' @param x2     Optional second sample. If `NULL`, use `group` instead.
#' @param alpha  FGT parameter (0 headcount, 1 gap, 2 severity).
#' @param weight1,hsize1 Sampling weight / household size for `x1`.
#' @param weight2,hsize2 Sampling weight / household size for `x2`.
#' @param group  Two-level grouping variable (used when `x2` is `NULL`).
#' @param design1,design2 Optional [dasp_design] objects.
#' @param type   `"nor"` normalized (default) or `"abs"`.
#' @param min,max Range of poverty lines (default: combined data range).
#' @param n      Number of grid intervals (default 100 -> 101 ordinates).
#' @param level  Confidence level (default 95).
#' @param conf   `"ts"` two-sided (default), `"lb"` or `"ub"` one-sided.
#' @return A `dasp_diffcurve` object.
#' @export
dicfgt <- function(x1, x2 = NULL, alpha = 0, weight1 = NULL, hsize1 = NULL,
                   weight2 = NULL, hsize2 = NULL, group = NULL,
                   design1 = NULL, design2 = NULL, type = c("nor", "abs"),
                   min = NULL, max = NULL, n = 100, level = 95, conf = "ts") {
  type <- match.arg(type); conf <- .match_conf(conf)
  a <- .two_dists(x1, x2, weight1, hsize1, weight2, hsize2, group,
                  design1, design2)
  allv <- c(a$d1$y, a$d2$y)
  if (is.null(min)) min <- min(allv)
  if (is.null(max)) max <- max(allv)
  zg  <- seq(min, max, length.out = n + 1)
  res <- .diffcurve_fgt(a, alpha, type, zg)
  .assemble_diffcurve(a, zg, res, "Poverty line (z)",
                      sprintf("FGT2 - FGT1  (alpha = %g)", alpha),
                      "Difference between FGT curves", "pov", level, conf,
                      list("Parameter (alpha)" = alpha))
}

#' Poverty dominance test between two distributions
#'
#' Port of DASP's `dompov`.  Tests stochastic dominance of order
#' `order` (`s`) by inspecting the difference of the FGT curves of parameter
#' `alpha = order - 1` over a grid of poverty lines: order 1 uses the
#' headcount/CDF curve, order 2 the poverty-gap curve, order 3 the FGT(2)
#' curve.  Reports whether one distribution dominates the other and lists any
#' intersection (critical poverty line).  Pointwise SEs and t-statistics of
#' the difference are attached (as in `dicfgt`).
#'
#' @inheritParams dicfgt
#' @param order Dominance order (1, 2 or 3). `alpha = order - 1`.
#' @return A `dasp_diffcurve` object carrying the dominance conclusion.
#' @export
dompov <- function(x1, x2 = NULL, order = 1, weight1 = NULL, hsize1 = NULL,
                   weight2 = NULL, hsize2 = NULL, group = NULL,
                   design1 = NULL, design2 = NULL, type = c("nor", "abs"),
                   min = NULL, max = NULL, n = 100, level = 95, conf = "ts") {
  type <- match.arg(type)
  if (!order %in% c(1, 2, 3))
    stop("`order` must be 1, 2 or 3.")
  out <- dicfgt(x1, x2, alpha = order - 1, weight1 = weight1, hsize1 = hsize1,
                weight2 = weight2, hsize2 = hsize2, group = group,
                design1 = design1, design2 = design2, type = type,
                min = min, max = max, n = n, level = level, conf = conf)
  out$title <- sprintf("Poverty dominance test (order s = %d)", order)
  out$meta[["Dominance order"]] <- order
  out$test <- TRUE
  out
}

## ===================== public API : Lorenz ===============================

#' Difference between two Lorenz / concentration curves with pointwise CIs
#'
#' Port of DASP's `diclorenz`.  Returns `curve2 - curve1` on a percentile
#' grid with the linearized SE of the difference.  Supply a ranking variable
#' (`rank1`/`rank2`) to obtain concentration curves instead of Lorenz curves.
#'
#' @inheritParams dicfgt
#' @param type  `"rel"` relative Lorenz (default) or `"gen"` generalized.
#' @param rank1,rank2 Optional ranking variables -> concentration curves.
#' @param min,max Percentile range (default 0 to 1).
#' @return A `dasp_diffcurve` object.
#' @export
diclorenz <- function(x1, x2 = NULL, weight1 = NULL, hsize1 = NULL,
                      weight2 = NULL, hsize2 = NULL, group = NULL,
                      rank1 = NULL, rank2 = NULL, design1 = NULL, design2 = NULL,
                      type = c("rel", "gen"), min = 0, max = 1, n = 100,
                      level = 95, conf = "ts") {
  type <- match.arg(type); conf <- .match_conf(conf)
  a <- .two_dists(x1, x2, weight1, hsize1, weight2, hsize2, group,
                  design1, design2, rank1, rank2)
  pg  <- seq(min, max, length.out = n + 1)
  res <- .diffcurve_lorenz(a, type, pg)
  ttl <- if (!is.null(a$d1$rank) || !is.null(a$d2$rank))
    "Difference between concentration curves" else
    "Difference between Lorenz curves"
  ylab <- if (type == "gen") "GL2 - GL1" else "L2 - L1"
  .assemble_diffcurve(a, pg, res, "Percentile (p)", ylab, ttl, "ineq",
                      level, conf, list("Curve type" = type))
}

#' Inequality (Lorenz) dominance test
#'
#' Port of DASP's `domineq`.  Inspects the difference of the two Lorenz
#' curves over a percentile grid and reports whether one curve lies wholly
#' above the other (Lorenz dominance) or the curves cross, listing the
#' critical percentiles.  Pointwise SEs of the difference are attached.
#'
#' @inheritParams diclorenz
#' @return A `dasp_diffcurve` object carrying the dominance conclusion.
#' @export
domineq <- function(x1, x2 = NULL, weight1 = NULL, hsize1 = NULL,
                    weight2 = NULL, hsize2 = NULL, group = NULL,
                    rank1 = NULL, rank2 = NULL, design1 = NULL, design2 = NULL,
                    type = c("rel", "gen"), min = 0, max = 1, n = 100,
                    level = 95, conf = "ts") {
  out <- diclorenz(x1, x2, weight1 = weight1, hsize1 = hsize1,
                   weight2 = weight2, hsize2 = hsize2, group = group,
                   rank1 = rank1, rank2 = rank2, design1 = design1,
                   design2 = design2, type = type, min = min, max = max,
                   n = n, level = level, conf = conf)
  out$title <- "Lorenz dominance test"
  out$test <- TRUE
  out
}

## ===================== public API : bidimensional ========================

## Bivariate FGT numerator (port of sdom2d / sdom2's `num`).
.bipov_num <- function(a, b, ha, z1, z2, alpha1, alpha2) {
  if (alpha1 == 0 && alpha2 == 0) {
    g <- (z1 > a) * (z2 > b)
  } else {
    g <- ifelse(z1 > a & z2 > b,
                ((z1 - a) / z1)^alpha1 * ((z2 - b) / z2)^alpha2, 0)
  }
  num <- ha * g
  num[ha == 0] <- 0
  num
}

#' Bidimensional poverty dominance (difference surface)
#'
#' Port of DASP's `dombdpov`.  Over a rectangular grid of poverty lines
#' `(z1, z2)` the bidimensional FGT ordinate
#' `E[hs * ((z1-a)/z1)^a1 * ((z2-b)/z2)^a2 * 1(a<z1,b<z2)] / E[hs]`
#' is estimated for each distribution and their difference
#' (`surface2 - surface1`) is returned with a linearized standard error at
#' every grid node.  The intersection-dominance conclusion reports whether
#' the difference keeps a single sign over the whole grid.
#'
#' Simplifications relative to the Stata command: the interactive gnuplot 3-D
#' surface export is not reproduced (the numeric grid, SEs and CIs are
#' returned as a data.frame, with a `plot()` method drawing the difference
#' surface via [graphics::image]/[graphics::contour]); only the core
#' intersection-dominance verdict is produced.
#'
#' @param a1,b1 The two dimensions of distribution 1.
#' @param a2,b2 The two dimensions of distribution 2 (independent sample).
#'   Leave `NULL` and pass `group` to compare two groups of one sample.
#' @param group Two-level grouping variable (used when `a2` is `NULL`).
#' @param alpha1,alpha2 FGT parameters for dimension 1 and dimension 2.
#' @param weight1,hsize1,weight2,hsize2,design1,design2 As in [dicfgt].
#' @param min1,max1,min2,max2 Poverty-line ranges per dimension
#'   (default: data ranges).
#' @param par1,par2 Number of grid intervals per dimension (default 20).
#' @param level,conf Confidence level / interval type.
#' @return A `dasp_diffsurface` object.
#' @export
dombdpov <- function(a1, b1, a2 = NULL, b2 = NULL, group = NULL,
                     alpha1 = 0, alpha2 = 0,
                     weight1 = NULL, hsize1 = NULL, weight2 = NULL, hsize2 = NULL,
                     design1 = NULL, design2 = NULL,
                     min1 = NULL, max1 = NULL, min2 = NULL, max2 = NULL,
                     par1 = 20, par2 = 20, level = 95, conf = "ts") {
  conf <- .match_conf(conf)

  ## Build the two distributions, each carrying two dimension vectors.
  if (!is.null(a2)) {
    keep1 <- is.finite(a1) & is.finite(b1)
    keep2 <- is.finite(a2) & is.finite(b2)
    fw1 <- .full_weight(weight1, hsize1, length(a1))
    fw2 <- .full_weight(weight2, hsize2, length(a2))
    des1 <- .subset_design(.resolve_design(design1, fw1$weight, length(a1)), keep1)
    des2 <- .subset_design(.resolve_design(design2, fw2$weight, length(a2)), keep2)
    d1 <- list(a = a1[keep1], b = b1[keep1], hs = fw1$hsize[keep1], design = des1)
    d2 <- list(a = a2[keep2], b = b2[keep2], hs = fw2$hsize[keep2], design = des2)
    paired <- FALSE; lab1 <- "Distribution 1"; lab2 <- "Distribution 2"
  } else if (!is.null(group)) {
    keep <- is.finite(a1) & is.finite(b1) & !is.na(group)
    fw <- .full_weight(weight1, hsize1, length(a1))
    des <- .subset_design(.resolve_design(design1, fw$weight, length(a1)), keep)
    g <- group[keep]; gs <- sort(unique(g))
    if (length(gs) != 2L) stop("`group` must have exactly two values.")
    aa <- a1[keep]; bb <- b1[keep]; hz <- fw$hsize[keep]
    d1 <- list(a = aa, b = bb, hs = hz * (g == gs[1]), design = des)
    d2 <- list(a = aa, b = bb, hs = hz * (g == gs[2]), design = des)
    paired <- TRUE; lab1 <- paste0("group ", gs[1]); lab2 <- paste0("group ", gs[2])
  } else {
    stop("Supply the second distribution `a2`,`b2` or a two-level `group`.")
  }

  if (is.null(min1)) min1 <- min(c(d1$a, d2$a))
  if (is.null(max1)) max1 <- max(c(d1$a, d2$a))
  if (is.null(min2)) min2 <- min(c(d1$b, d2$b))
  if (is.null(max2)) max2 <- max(c(d1$b, d2$b))
  z1g <- seq(min1, max1, length.out = par1 + 1)
  z2g <- seq(min2, max2, length.out = par2 + 1)

  w1 <- d1$design$weight; w2 <- d2$design$weight
  Th1 <- sum(w1 * d1$hs); Th2 <- sum(w2 * d2$hs)
  df <- if (paired) .svy_df(d1$design)
        else .svy_df(d1$design) + .svy_df(d2$design)

  grid <- expand.grid(z1 = z1g, z2 = z2g)
  m <- nrow(grid)
  dif <- se <- numeric(m)
  for (k in seq_len(m)) {
    z1 <- grid$z1[k]; z2 <- grid$z2[k]
    n1 <- .bipov_num(d1$a, d1$b, d1$hs, z1, z2, alpha1, alpha2)
    n2 <- .bipov_num(d2$a, d2$b, d2$hs, z1, z2, alpha1, alpha2)
    R1 <- sum(w1 * n1) / Th1; R2 <- sum(w2 * n2) / Th2
    u1 <- (n1 - R1 * d1$hs) / Th1; u2 <- (n2 - R2 * d2$hs) / Th2
    if (paired) V <- .svytotal_var(d1$design, u2 - u1)
    else        V <- .svytotal_var(d1$design, u1) + .svytotal_var(d2$design, u2)
    dif[k] <- R2 - R1; se[k] <- sqrt(V)
  }
  tstat <- ifelse(se > 0, dif / se, 0)
  bnds <- t(mapply(function(e, s) .diff_ci(e, s, df, level, conf), dif, se))
  gdat <- data.frame(z1 = grid$z1, z2 = grid$z2, dif = dif, se = se,
                     t = tstat, lb = bnds[, 1], ub = bnds[, 2])

  tol <- max(1e-9, 1e-7 * max(abs(dif)))
  pos <- any(dif > tol); neg <- any(dif < -tol)
  concl <- if (!pos && !neg)
    "Identical surfaces: no bidimensional dominance."
  else if (pos && !neg)
    "Distribution 1 dominates distribution 2 over the grid (lower bidim. poverty)."
  else if (neg && !pos)
    "Distribution 2 dominates distribution 1 over the grid (lower bidim. poverty)."
  else
    "Surfaces intersect: no bidimensional dominance over the grid."

  structure(list(grid = gdat, z1 = z1g, z2 = z2g, conclusion = concl,
                 meta = list("Distribution 1" = lab1, "Distribution 2" = lab2,
                             "Sampling" = if (paired) "paired (same sample)"
                               else "independent samples",
                             "alpha (dim1, dim2)" = paste(alpha1, alpha2),
                             "df" = df)),
            class = "dasp_diffsurface")
}

## ===================== print / plot methods ==============================

#' @export
print.dasp_diffcurve <- function(x, ...) {
  cat(x$title, "\n")
  for (nm in names(x$meta)) {
    v <- x$meta[[nm]]
    if (!is.null(v)) cat(sprintf("  %-16s: %s\n", nm, format(v)))
  }
  if (!is.null(x$conclusion)) {
    cat("\n  Dominance conclusion:\n    ", x$conclusion, "\n", sep = "")
    if (length(x$intersections)) {
      cat("  Intersection(s) at ",
          if (identical(x$xlab, "Percentile (p)")) "percentile" else "poverty line",
          ": ", paste(formatC(x$intersections, digits = 4, format = "g"),
                      collapse = ", "), "\n", sep = "")
    } else {
      cat("  No intersection found.\n")
    }
  }
  d <- x$data
  cat(sprintf("\n  %d grid points. Difference range [%.5g, %.5g], max |t| = %.3g\n",
              nrow(d), min(d$dif), max(d$dif),
              max(abs(d$t[is.finite(d$t)]), 0)))
  cat("  (use $data for ordinates + SE/CI, or plot() to draw)\n")
  invisible(x)
}

#' @export
plot.dasp_diffcurve <- function(x, ...) {
  d <- x$data; xv <- d[[1]]
  hasci <- all(c("lb", "ub") %in% names(d)) &&
    any(is.finite(d$lb) & is.finite(d$ub))
  yl <- range(c(d$dif, if (hasci) c(d$lb, d$ub)), na.rm = TRUE, finite = TRUE)
  plot(xv, d$dif, type = "n", ylim = yl, xlab = x$xlab, ylab = x$ylab,
       main = x$title, ...)
  if (hasci) {
    ok <- is.finite(d$lb) & is.finite(d$ub)
    graphics::polygon(c(xv[ok], rev(xv[ok])), c(d$lb[ok], rev(d$ub[ok])),
                      col = grDevices::adjustcolor("steelblue", 0.25),
                      border = NA)
  }
  graphics::abline(h = 0, lty = 2, col = "grey40")
  graphics::lines(xv, d$dif, lwd = 2, col = "black")
  graphics::legend("topright", bty = "n", cex = 0.8, lwd = c(2, 8),
                   col = c("black", grDevices::adjustcolor("steelblue", 0.25)),
                   legend = c("Difference", "Confidence interval"))
  invisible(x)
}

#' @export
print.dasp_diffsurface <- function(x, ...) {
  cat("Bidimensional poverty dominance (difference surface)\n")
  for (nm in names(x$meta)) {
    v <- x$meta[[nm]]
    if (!is.null(v)) cat(sprintf("  %-18s: %s\n", nm, format(v)))
  }
  g <- x$grid
  cat(sprintf("  Grid              : %d x %d nodes\n",
              length(x$z1), length(x$z2)))
  cat(sprintf("  Difference range  : [%.5g, %.5g], max |t| = %.3g\n",
              min(g$dif), max(g$dif), max(abs(g$t[is.finite(g$t)]), 0)))
  cat("\n  Dominance conclusion:\n    ", x$conclusion, "\n", sep = "")
  cat("  (use $grid for the full node table, or plot() to draw the surface)\n")
  invisible(x)
}

#' @export
plot.dasp_diffsurface <- function(x, ...) {
  z <- matrix(x$grid$dif, nrow = length(x$z1), ncol = length(x$z2))
  graphics::image(x$z1, x$z2, z, xlab = "Poverty line, dimension 1",
                  ylab = "Poverty line, dimension 2",
                  main = "Difference between bidimensional FGT surfaces",
                  col = grDevices::hcl.colors(24, "Blue-Red"), ...)
  graphics::contour(x$z1, x$z2, z, add = TRUE, levels = 0, lwd = 2)
  invisible(x)
}
