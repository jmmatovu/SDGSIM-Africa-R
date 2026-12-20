## -----------------------------------------------------------------------
## tools_progressivity.R -- progressivity indices, benefit-incidence
## analysis and general distributive tools.
##
## Ports of DASP (Araar & Duclos) commands:
##   iprog     tax/transfer progressivity indices (Kakwani, Reynolds-Smolensky)
##   cprog     progressivity curves (concentration vs Lorenz)
##   bian      benefit-incidence analysis (benefit shares by quantile groups)
##   imbi      marginal benefit incidence (Lanjouw-Ravallion regional method)
##   imean     weighted mean with design SE
##   iprop     weighted proportion / population share with design SE
##   quinsh    quantile-group (quartile/quintile/decile) income shares
##   cquantile quantile function / Pen's parade curve
##   cdensity  kernel density curve
##   ccdf      cumulative distribution function curve
##
## EXPORTS: iprog, cprog, bian, imbi, imean, iprop, quinsh, cquantile,
##          cdensity, ccdf
## S3METHODS: (none new; reuses print.dasp_result / print.dasp_curve /
##             plot.dasp_curve from utils.R and curves.R)
## -----------------------------------------------------------------------

## =========================================================================
## Shared internals
## =========================================================================

## Per-unit concentration linearization for a variable `v` whose observations
## are ALREADY sorted by the ranking variable.  `fw2` = hsize * sampling weight
## (with out-of-group observations carrying fw2 == 0 through hs2 == 0).  This
## reproduces the DASP `iprog2` / `igini2` construction: the ratio
## T(vec_a) / T(vec_b) equals the concentration coefficient of `v` (relative
## to the current ranking), and `conc` is that same coefficient computed in
## closed form.  Algebraically  T(vec_a)/T(vec_b) == xi/(2*mu) == conc.
.prog_vecs <- function(v, hs2, fw2, W) {
  n <- length(v)
  smw  <- cumsum(fw2)
  smwy <- cumsum(v * fw2)
  mu   <- smwy[n] / W
  l1smwy <- c(0, smwy[-n])
  ca <- mu + v * ((2 * smw - fw2) / W - 1) - (2 * l1smwy + fw2 * v) / W
  xi <- sum(fw2 * ca) / W

  sv1 <- cumsum(fw2 * v); sv2 <- cumsum(fw2)
  v1 <- numeric(n); v2 <- numeric(n)
  v1[1] <- sv1[n]; v2[1] <- sv2[n]
  if (n >= 2) {
    v1[2:n] <- sv1[n] - sv1[1:(n - 1)]
    v2[2:n] <- sv2[n] - sv2[1:(n - 1)]
  }
  theta <- (v1 - v2 * v) * (2 / W)

  vec_a <- hs2 * (ca + (v - mu) + theta - xi)
  vec_b <- 2 * hs2 * v
  vec_a[hs2 == 0] <- 0; vec_b[hs2 == 0] <- 0
  list(vec_a = vec_a, vec_b = vec_b, conc = xi / (2 * mu))
}

## Assign quantile-group membership (1..partition) so that each group holds an
## equal share of the population weight `fw`, ranked by `rankvar`
## (port of DASP `quinsh` / `quantind` grouping).
.quant_groups <- function(rankvar, fw, partition) {
  n <- length(rankvar)
  o <- order(rankvar)
  cw <- cumsum(fw[o]) / sum(fw)
  g  <- ceiling(cw * partition)
  g[g < 1] <- 1L; g[g > partition] <- partition
  grp <- integer(n); grp[o] <- g
  grp
}

.quant_label <- function(partition) {
  if (partition == 4)  return("Quartile")
  if (partition == 5)  return("Quintile")
  if (partition == 10) return("Decile")
  "Quant.group"
}

## Build a dasp_curve object with the standard shape used in curves.R.
.make_curve <- function(xv, xname, series, xlab, ylab, title,
                        ref45 = FALSE, kind = "tool") {
  dat <- data.frame(xv, series, check.names = FALSE)
  names(dat)[1] <- xname
  structure(list(data = dat, xlab = xlab, ylab = ylab, title = title,
                 ref45 = ref45, kind = kind),
            class = "dasp_curve")
}

## =========================================================================
## iprog -- tax/transfer progressivity indices
## =========================================================================

## Core: Kakwani or Reynolds-Smolensky index (difference of two concentration
## coefficients, both ranked by gross income) with a joint linearized SE.
.est_iprog <- function(x, ginc, hs, design, index, type) {
  if (index == "ka" && type == "t") {           # Kakwani, tax
    c1 <- x;            c2 <- ginc
  } else if (index == "ka" && type == "b") {     # Kakwani, transfer/benefit
    c1 <- ginc;         c2 <- x
  } else if (index == "rs" && type == "t") {     # Reynolds-Smolensky, tax
    c1 <- ginc;         c2 <- ginc - x
  } else {                                       # Reynolds-Smolensky, transfer
    c1 <- ginc;         c2 <- ginc + x
  }
  o   <- order(ginc)
  c1  <- c1[o]; c2 <- c2[o]; hs2 <- hs[o]
  d2  <- .subset_design(design, o)
  fw2 <- hs2 * d2$weight
  W   <- sum(fw2)
  p1  <- .prog_vecs(c1, hs2, fw2, W)
  p2  <- .prog_vecs(c2, hs2, fw2, W)
  Z   <- cbind(p1$vec_a, p1$vec_b, p2$vec_a, p2$vec_b)
  g   <- function(m) m[1] / m[2] - m[3] / m[4]
  fit <- .svyfun_se(d2, Z, g)
  list(est = fit$est, se = fit$se, conc1 = p1$conc, conc2 = p2$conc)
}

#' Tax / transfer progressivity indices
#'
#' Ports DASP's \code{iprog}.  Two indices are available: the Kakwani index
#' (concentration coefficient of the tax minus the Gini of gross income) and
#' the Reynolds-Smolensky redistributive effect (Gini of gross income minus
#' the concentration coefficient of net income).  Both are expressed as the
#' difference of two concentration coefficients ranked by gross income, and
#' the standard error is the joint linearized SE of that difference.
#'
#' @param x       Numeric vector: the tax (\code{type = "tax"}) or transfer /
#'                benefit (\code{type = "transfer"}) per unit.
#' @param ginc    Numeric vector: gross (pre-tax/transfer) income per unit.
#' @param index   \code{"kakwani"} (default) or \code{"reynolds"}.
#' @param type    \code{"tax"} (default) or \code{"transfer"}.
#' @param weight  Sampling weights or \code{NULL}.
#' @param hsize   Household size (for per-capita weighting) or \code{NULL}.
#' @param group   Optional grouping variable: one row per group plus a
#'                \code{"Population"} row.
#' @param design  Optional \code{\link{dasp_design}}; overrides \code{weight}.
#' @param level   Confidence level (default 95).
#' @param conf    \code{"ts"} (default), \code{"lb"} or \code{"ub"}.
#' @return A \code{dasp_result} with Estimate / STE / LB / UB.
#' @export
iprog <- function(x, ginc, index = c("kakwani", "reynolds"),
                  type = c("tax", "transfer"), weight = NULL, hsize = NULL,
                  group = NULL, design = NULL, level = 95, conf = "ts") {
  index <- match.arg(index); type <- match.arg(type)
  ic <- if (index == "kakwani") "ka" else "rs"
  tp <- if (type == "tax") "t" else "b"

  n    <- length(x)
  fwl  <- .full_weight(weight, hsize, n)
  design <- .resolve_design(design, fwl$weight, n)
  keep <- is.finite(x) & is.finite(ginc) &
          is.finite(fwl$weight) & is.finite(fwl$hsize)
  if (!is.null(group)) keep <- keep & !is.na(group)

  x    <- x[keep]; ginc <- ginc[keep]
  hs   <- fwl$hsize[keep]
  design <- .subset_design(design, keep)
  grp  <- if (is.null(group)) NULL else group[keep]

  core <- function(hsv) {
    r <- .est_iprog(x, ginc, hsv, design, ic, tp)
    list(est = r$est, se = r$se)
  }
  ilab <- if (ic == "ka") "Kakwani" else "Reynolds-Smolensky"
  meta <- list("Gross income" = "supplied",
               "Instrument"    = type)
  .grouped_index(x, hs, design, grp, core, ilab, meta, conf, level)
}

## =========================================================================
## cprog -- progressivity curves
## =========================================================================

#' Progressivity curves (concentration curve vs Lorenz curve)
#'
#' Ports DASP's \code{cprog}.  For a tax the curve is the vertical distance
#' between the Lorenz curve of gross income and the concentration curve of the
#' tax (TR approach), or between the concentration curve of net income and the
#' Lorenz curve (IR approach); positive ordinates indicate progressivity.  For
#' a transfer the roles are symmetric.
#'
#' @param x       Numeric vector: tax or transfer per unit.
#' @param rank    Numeric vector: gross income (the ranking variable).
#' @param weight,hsize See \code{\link{iprog}}.
#' @param group   Optional grouping variable; one curve per group.
#' @param type    \code{"tax"} (default) or \code{"transfer"}.
#' @param appr    \code{"tr"} tax-redistribution approach (default) or
#'                \code{"ir"} income-redistribution approach.
#' @param min,max Percentile range (default 0 to 1).
#' @param n       Number of grid steps (default 100 -> 101 ordinates).
#' @return A \code{dasp_curve} object.
#' @export
cprog <- function(x, rank, weight = NULL, hsize = NULL, group = NULL,
                  type = c("tax", "transfer"), appr = c("tr", "ir"),
                  min = 0, max = 1, n = 100) {
  type <- match.arg(type); appr <- match.arg(appr)
  fwl  <- .full_weight(weight, hsize, length(x))
  keep <- is.finite(x) & is.finite(rank) & is.finite(fwl$fw)
  x <- x[keep]; rank <- rank[keep]; fw <- fwl$fw[keep]
  gp <- if (is.null(group)) NULL else group[keep]
  p  <- seq(min, max, length.out = n + 1)

  one <- function(xx, rk, w) {
    if (type == "tax" && appr == "tr") {
      y1 <- rk;      y2 <- xx
    } else if (type == "transfer" && appr == "tr") {
      y1 <- xx;      y2 <- rk
    } else if (type == "tax" && appr == "ir") {
      y1 <- rk - xx; y2 <- rk
    } else {                       # transfer, ir
      y1 <- rk + xx; y2 <- rk
    }
    .lorenz_ord(y1, w, rk, "rel", p) - .lorenz_ord(y2, w, rk, "rel", p)
  }

  series <- list()
  if (is.null(gp)) {
    series[["curve"]] <- one(x, rank, fw)
  } else {
    for (g in sort(unique(gp))) {
      idx <- gp == g
      series[[as.character(g)]] <- one(x[idx], rank[idx], fw[idx])
    }
  }
  ylab <- if (type == "tax" && appr == "tr") "L_x(p) - C_t(p)"
          else if (type == "transfer" && appr == "tr") "C_b(p) - L_x(p)"
          else if (type == "tax" && appr == "ir") "C_{x-t}(p) - L_x(p)"
          else "C_{x+b}(p) - L_x(p)"
  .make_curve(p, "p", series, "Percentiles (p)", ylab,
              "Progressivity curve", ref45 = FALSE, kind = "prog")
}

## =========================================================================
## bian -- benefit-incidence analysis
## =========================================================================

#' Benefit-incidence analysis
#'
#' Ports the core of DASP's \code{bian}: individuals are ranked by a welfare
#' variable and partitioned into equal-population quantile groups; the share
#' of a public benefit accruing to each group is then reported (with a design
#' SE), together with the group's population share and mean benefit.  The
#' benefit shares are the ordinates of the benefit concentration curve at the
#' quantile cut-points.
#'
#' @param benefit  Numeric vector: the per-unit benefit (e.g. subsidy value or
#'                 participation frequency).
#' @param welfare  Numeric vector used to rank units into quantile groups.
#' @param weight,hsize See \code{\link{iprog}}.
#' @param partition Number of quantile groups (4, 5 or 10; default 5).
#' @param design,level,conf See \code{\link{iprog}}.
#' @return A \code{dasp_result}; rows are the quantile groups plus a
#'   \code{"Population"} row.  The estimate is the group's share of the total
#'   benefit.
#' @export
bian <- function(benefit, welfare, weight = NULL, hsize = NULL,
                 partition = 5, design = NULL, level = 95, conf = "ts") {
  conf <- .match_conf(conf)
  n    <- length(benefit)
  fwl  <- .full_weight(weight, hsize, n)
  design <- .resolve_design(design, fwl$weight, n)
  keep <- is.finite(benefit) & is.finite(welfare) &
          is.finite(fwl$weight) & is.finite(fwl$hsize)
  benefit <- benefit[keep]; welfare <- welfare[keep]
  hs <- fwl$hsize[keep]; fw <- fwl$fw[keep]
  design <- .subset_design(design, keep)

  grp <- .quant_groups(welfare, fw, partition)
  lab <- .quant_label(partition)
  Wtot <- sum(fw)
  Btot <- sum(fw * benefit)

  mk <- function(g) {
    ing <- if (is.null(g)) rep(TRUE, length(grp)) else (grp == g)
    a <- hs * benefit * ing; b <- hs * benefit
    a[hs == 0] <- 0; b[hs == 0] <- 0
    sr <- .svyratio_se(design, a, b)              # benefit share
    bnd <- .ci_bounds(sr$ratio, sr$se, design, level, conf)
    popsh <- sum(fw * ing) / Wtot
    meanb <- sum(fw * benefit * ing) / sum(fw * ing)
    data.frame(Estimate = sr$ratio, STE = sr$se,
               LB = bnd[["lb"]], UB = bnd[["ub"]],
               PopShare = popsh, MeanBenefit = meanb,
               stringsAsFactors = FALSE)
  }

  labs  <- sprintf("%s_%d", lab, seq_len(partition))
  parts <- lapply(seq_len(partition), mk)
  df    <- do.call(rbind, c(parts, list(mk(NULL))))
  labs  <- c(labs, "Population")

  tab <- .result_df(labs, df$Estimate, df$STE, df$LB, df$UB)
  tab[["Pop.share"]]    <- df$PopShare
  tab[["Mean.benefit"]] <- df$MeanBenefit
  new_dasp_result(tab, index = "Benefit share",
                  meta = list("Groups" = sprintf("%d (%ss)", partition, lab),
                              "Ranking variable" = "welfare"))
}

## =========================================================================
## imbi -- marginal benefit incidence
## =========================================================================

#' Marginal benefit incidence
#'
#' Estimates how the marginal unit of a public programme is distributed across
#' welfare quantile groups, using the Lanjouw-Ravallion regional-variation
#' method: within each region units are split into welfare quantiles; for each
#' quantile the group-average benefit is regressed (across regions, weighted by
#' region population) on the region-wide average benefit, and the slope is the
#' marginal benefit-incidence share for that quantile.
#'
#' This is a faithful port of the marginal-incidence idea underlying DASP's
#' \code{imbi}; the alternative Ajwad-Quentin constrained nonlinear estimator
#' (\code{appr("aq")}) is not reproduced (see package notes).
#'
#' @param benefit Numeric vector: per-unit programme benefit / participation.
#' @param welfare Numeric vector used to form within-region quantiles.
#' @param region  Region / geographic-unit identifier.
#' @param weight,hsize See \code{\link{iprog}}.
#' @param partition Number of quantile groups (default 5).
#' @param level,conf See \code{\link{iprog}}.
#' @return A \code{dasp_result} with one row per quantile group (the marginal
#'   benefit-incidence share and its regression SE).
#' @export
imbi <- function(benefit, welfare, region, weight = NULL, hsize = NULL,
                 partition = 5, level = 95, conf = "ts") {
  conf <- .match_conf(conf)
  n   <- length(benefit)
  fwl <- .full_weight(weight, hsize, n)
  keep <- is.finite(benefit) & is.finite(welfare) &
          is.finite(fwl$fw) & !is.na(region)
  benefit <- benefit[keep]; welfare <- welfare[keep]
  region <- region[keep]; fw <- fwl$fw[keep]

  regs <- sort(unique(region))
  # per-region quantile groups and cell / region averages
  cellY <- matrix(NA_real_, length(regs), partition)   # quantile avg benefit
  regX  <- numeric(length(regs))                        # region avg benefit
  regW  <- numeric(length(regs))                        # region population
  for (ri in seq_along(regs)) {
    ir <- region == regs[ri]
    fwr <- fw[ir]; br <- benefit[ir]; wr <- welfare[ir]
    regW[ri] <- sum(fwr)
    regX[ri] <- sum(fwr * br) / sum(fwr)
    gg <- .quant_groups(wr, fwr, partition)
    for (q in seq_len(partition)) {
      inq <- gg == q
      if (any(inq)) cellY[ri, q] <- sum(fwr[inq] * br[inq]) / sum(fwr[inq])
    }
  }

  est <- se <- numeric(partition)
  for (q in seq_len(partition)) {
    ok <- is.finite(cellY[, q]) & is.finite(regX)
    fit <- stats::lm(cellY[ok, q] ~ regX[ok], weights = regW[ok])
    sm  <- summary(fit)$coefficients
    est[q] <- sm[2, 1]
    se[q]  <- sm[2, 2]
  }
  dfree <- length(regs) - 2
  alpha <- (100 - level) / 100
  if (conf == "ts") alpha <- alpha / 2
  tt <- stats::qt(1 - alpha, max(dfree, 1L))
  lb <- est - tt * se; ub <- est + tt * se
  if (conf == "lb") ub <- NA_real_
  if (conf == "ub") lb <- NA_real_

  labs <- sprintf("%s_%d", .quant_label(partition), seq_len(partition))
  new_dasp_result(.result_df(labs, est, se, lb, ub),
                  index = "Marginal benefit incidence",
                  meta = list("Method" = "Lanjouw-Ravallion",
                              "Regions" = length(regs)))
}

## =========================================================================
## imean -- weighted mean with design SE
## =========================================================================

#' Weighted mean with design standard error
#'
#' Ports DASP's \code{imean}: the weighted mean \code{sum(fw*x)/sum(fw)} with
#' \code{fw = hsize * sampling weight}, and its linearized design SE.  With no
#' household-size weighting this is exactly \code{.svymean_se(design, x)}; the
#' ratio form used here (\code{sum(w*hs*x)/sum(w*hs)}) additionally carries the
#' household-size factor, matching \code{svy: ratio (hs*x)/(hs)}.
#'
#' @param x       Numeric vector to average.
#' @param weight,hsize,group,design,level,conf See \code{\link{iprog}}.
#' @return A \code{dasp_result} with Estimate / STE / LB / UB.
#' @export
imean <- function(x, weight = NULL, hsize = NULL, group = NULL,
                  design = NULL, level = 95, conf = "ts") {
  p <- .prep(x, weight, hsize, design, group)
  core <- function(hsv) {
    if (is.null(hsize) && all(hsv == 1)) {
      r <- .svymean_se(p$design, p$y)             # exact svymean path
      return(list(est = r$mean, se = r$se))
    }
    a <- hsv * p$y; b <- hsv
    a[hsv == 0] <- 0; b[hsv == 0] <- 0
    sr <- .svyratio_se(p$design, a, b)
    list(est = sr$ratio, se = sr$se)
  }
  .grouped_index(p$y, p$hsize, p$design, p$group, core, "Mean",
                 list(), conf, level)
}

## =========================================================================
## iprop -- weighted proportion / population share
## =========================================================================

#' Weighted proportion (population share) with design SE
#'
#' Ports DASP's \code{iprop}: the share of the (size-weighted) population
#' falling in each distinct value of \code{x}, or -- when \code{value} is
#' supplied -- the share satisfying \code{x == value}.  Each share is
#' \code{sum(fw * (x==v)) / sum(fw)} with a linearized design SE
#' (\code{svy: ratio}).
#'
#' @param x       Numeric / logical / factor categorical variable.
#' @param value   Optional single level: report only \code{P(x == value)}.
#' @param weight,hsize,design,level,conf See \code{\link{iprog}}.
#' @return A \code{dasp_result}; one row per reported category.
#' @export
iprop <- function(x, value = NULL, weight = NULL, hsize = NULL,
                  design = NULL, level = 95, conf = "ts") {
  conf <- .match_conf(conf)
  n   <- length(x)
  fwl <- .full_weight(weight, hsize, n)
  design <- .resolve_design(design, fwl$weight, n)
  keep <- !is.na(x) & is.finite(fwl$weight) & is.finite(fwl$hsize)
  x <- x[keep]; hs <- fwl$hsize[keep]
  design <- .subset_design(design, keep)

  vals <- if (!is.null(value)) value else sort(unique(x))
  mk <- function(v) {
    a <- hs * (x == v); b <- hs
    a[hs == 0] <- 0; b[hs == 0] <- 0
    sr <- .svyratio_se(design, a, b)
    bnd <- .ci_bounds(sr$ratio, sr$se, design, level, conf)
    data.frame(Estimate = sr$ratio, STE = sr$se,
               LB = bnd[["lb"]], UB = bnd[["ub"]], stringsAsFactors = FALSE)
  }
  parts <- lapply(vals, mk)
  df <- do.call(rbind, parts)
  labs <- as.character(vals)
  new_dasp_result(.result_df(labs, df$Estimate, df$STE, df$LB, df$UB),
                  index = "Proportion")
}

## =========================================================================
## quinsh -- quantile-group income shares
## =========================================================================

#' Quantile-group shares of income
#'
#' Ports DASP's \code{quinsh}: the population (size-weighted) is ranked by
#' \code{x} and split into equal-population quantile groups; each group's share
#' of total \code{x} is reported (with a design SE).  With \code{type = "cum"}
#' the cumulative share (Lorenz ordinate) is returned instead.
#'
#' @param x       Numeric vector (income / consumption).
#' @param weight,hsize,design,level,conf See \code{\link{iprog}}.
#' @param partition Number of quantile groups (4, 5 or 10; default 5).
#' @param type    \code{"share"} (default) or \code{"cum"} (cumulative).
#' @return A \code{dasp_result}; one row per quantile group.  For
#'   \code{type = "share"} the estimates sum to 1.
#' @export
quinsh <- function(x, weight = NULL, hsize = NULL, partition = 5,
                   type = c("share", "cum"), design = NULL,
                   level = 95, conf = "ts") {
  type <- match.arg(type); conf <- .match_conf(conf)
  n   <- length(x)
  fwl <- .full_weight(weight, hsize, n)
  design <- .resolve_design(design, fwl$weight, n)
  keep <- is.finite(x) & is.finite(fwl$weight) & is.finite(fwl$hsize)
  x <- x[keep]; hs <- fwl$hsize[keep]; fw <- fwl$fw[keep]
  design <- .subset_design(design, keep)

  grp <- .quant_groups(x, fw, partition)
  lab <- .quant_label(partition)

  mk <- function(i) {
    ing <- if (type == "cum") (grp <= i) else (grp == i)
    a <- hs * x * ing; b <- hs * x
    a[hs == 0] <- 0; b[hs == 0] <- 0
    sr <- .svyratio_se(design, a, b)
    bnd <- .ci_bounds(sr$ratio, sr$se, design, level, conf)
    data.frame(Estimate = sr$ratio, STE = sr$se,
               LB = bnd[["lb"]], UB = bnd[["ub"]], stringsAsFactors = FALSE)
  }
  parts <- lapply(seq_len(partition), mk)
  df <- do.call(rbind, parts)
  labs <- sprintf("%s_%d", lab, seq_len(partition))
  idx <- if (type == "cum") "Cumulative income share" else "Income share"
  new_dasp_result(.result_df(labs, df$Estimate, df$STE, df$LB, df$UB),
                  index = idx,
                  meta = list("Groups" = sprintf("%d (%ss)", partition, lab)))
}

## =========================================================================
## cquantile -- quantile function / Pen's parade curve
## =========================================================================

.quantile_ord <- function(x, fw, type, p) {
  o <- order(x); y <- x[o]; w <- fw[o]
  cw <- cumsum(w) / sum(w)
  mu <- sum(fw * x) / sum(fw)
  q  <- if (type == "nor") y / mu else if (type == "abs") y - mu else y
  stats::approx(cw, q, xout = p, rule = 2, ties = "ordered")$y
}

#' Quantile function (Pen's parade) curve
#'
#' Ports DASP's \code{c_quantile}: the quantile function \code{Q(p)} evaluated
#' on a grid of population percentiles, optionally normalized by the mean
#' (\code{"nor"}) or centred at the mean (\code{"abs"}).
#'
#' @param x       Numeric vector.
#' @param weight,hsize See \code{\link{iprog}}.
#' @param group   Optional grouping variable; one curve per group.
#' @param type    \code{"none"} (default), \code{"nor"} (Q(p)/mean) or
#'                \code{"abs"} (Q(p) - mean).
#' @param min,max Percentile range (default 0 to 1).
#' @param n       Number of grid steps (default 100).
#' @return A \code{dasp_curve} object.
#' @export
cquantile <- function(x, weight = NULL, hsize = NULL, group = NULL,
                      type = c("none", "nor", "abs"), min = 0, max = 1,
                      n = 100) {
  type <- match.arg(type)
  fwl  <- .full_weight(weight, hsize, length(x))
  keep <- is.finite(x) & is.finite(fwl$fw)
  x <- x[keep]; fw <- fwl$fw[keep]
  gp <- if (is.null(group)) NULL else group[keep]
  p  <- seq(min, max, length.out = n + 1)

  series <- list()
  if (is.null(gp)) {
    series[["curve"]] <- .quantile_ord(x, fw, type, p)
  } else {
    for (g in sort(unique(gp)))
      series[[as.character(g)]] <- .quantile_ord(x[gp == g], fw[gp == g], type, p)
  }
  ylab <- switch(type, none = "Q(p)", nor = "Q(p)/mean", abs = "Q(p) - mean")
  ttl  <- switch(type, none = "Quantile curve",
                 nor = "Normalised quantile curve",
                 abs = "Absolute quantile curve")
  .make_curve(p, "p", series, "Percentiles (p)", ylab, ttl,
              ref45 = FALSE, kind = "quantile")
}

## =========================================================================
## cdensity -- kernel density curve
## =========================================================================

#' Kernel density curve
#'
#' Ports DASP's \code{cdensity} (Gaussian kernel, Silverman rule-of-thumb
#' bandwidth), reusing the engine's \code{.dens_at} evaluation across a grid.
#'
#' @param x       Numeric vector.
#' @param weight,hsize See \code{\link{iprog}}.
#' @param group   Optional grouping variable; one curve per group.
#' @param min,max Range over which the density is drawn (default: range of
#'                \code{x}).
#' @param n       Number of grid steps (default 100).
#' @return A \code{dasp_curve} object.
#' @export
cdensity <- function(x, weight = NULL, hsize = NULL, group = NULL,
                     min = NULL, max = NULL, n = 100) {
  fwl  <- .full_weight(weight, hsize, length(x))
  keep <- is.finite(x) & is.finite(fwl$fw)
  x <- x[keep]; fw <- fwl$fw[keep]
  gp <- if (is.null(group)) NULL else group[keep]
  if (is.null(min)) min <- min(x)
  if (is.null(max)) max <- max(x)
  z <- seq(min, max, length.out = n + 1)

  ord <- function(xx, w) vapply(z, function(zz) .dens_at(xx, w, zz), numeric(1))
  series <- list()
  if (is.null(gp)) {
    series[["curve"]] <- ord(x, fw)
  } else {
    for (g in sort(unique(gp)))
      series[[as.character(g)]] <- ord(x[gp == g], fw[gp == g])
  }
  .make_curve(z, "y", series, "y", "f(y)", "Density curve",
              ref45 = FALSE, kind = "density")
}

## =========================================================================
## ccdf -- cumulative distribution function curve
## =========================================================================

.cdf_ord <- function(x, fw, z) {
  W <- sum(fw)
  vapply(z, function(zz) sum(fw * (zz > x)) / W, numeric(1))
}

#' Cumulative distribution function curve
#'
#' Ports DASP's \code{cdf} (with \code{alpha = 0}): the weighted CDF
#' \code{F(z) = P(x < z)} on a grid.
#'
#' @param x       Numeric vector.
#' @param weight,hsize See \code{\link{iprog}}.
#' @param group   Optional grouping variable; one curve per group.
#' @param min,max Range of \code{z} (default: range of \code{x}).
#' @param n       Number of grid steps (default 100).
#' @return A \code{dasp_curve} object.
#' @export
ccdf <- function(x, weight = NULL, hsize = NULL, group = NULL,
                 min = NULL, max = NULL, n = 100) {
  fwl  <- .full_weight(weight, hsize, length(x))
  keep <- is.finite(x) & is.finite(fwl$fw)
  x <- x[keep]; fw <- fwl$fw[keep]
  gp <- if (is.null(group)) NULL else group[keep]
  if (is.null(min)) min <- min(x)
  if (is.null(max)) max <- max(x)
  z <- seq(min, max, length.out = n + 1)

  series <- list()
  if (is.null(gp)) {
    series[["curve"]] <- .cdf_ord(x, fw, z)
  } else {
    for (g in sort(unique(gp)))
      series[[as.character(g)]] <- .cdf_ord(x[gp == g], fw[gp == g], z)
  }
  .make_curve(z, "y", series, "y", "F(y)", "CDF curve",
              ref45 = FALSE, kind = "cdf")
}
