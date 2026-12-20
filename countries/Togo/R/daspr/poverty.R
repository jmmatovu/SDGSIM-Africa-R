## -----------------------------------------------------------------------
## poverty.R -- poverty indices.
##   ifgt    Foster-Greer-Thorbecke (headcount, gap, severity, ...)
##   iwatts  Watts index
##   isst    Sen-Shorrocks-Thon index
##   ipov    dispatcher (mirrors DASP `ipov`)
## Ports of DASP's difgt/diwatts/disst estimators (Araar & Duclos).
##
## A distinctive feature preserved here: when the poverty line is *estimated*
## (a proportion of the mean, or of a quantile), the standard error includes
## the sampling variability of the line via a density / derivative term, and
## the delta method combines the pieces -- exactly as DASP does.
## -----------------------------------------------------------------------

## Weighted kernel density estimate at `xval` (port of ifgt_den):
## Gaussian kernel, Silverman rule-of-thumb bandwidth on min(IQR/1.34, sd).
.dens_at <- function(x, fw, xval) {
  n <- length(x)
  W <- sum(fw)
  xbar <- sum(fw * x) / W
  wn <- fw * n / W                       # Stata aweight normalisation
  sdv <- sqrt(sum(wn * (x - xbar)^2) / (n - 1))
  q <- .wtd_quantile(x, fw, c(0.25, 0.75))
  iqr <- (q[2] - q[1]) / 1.34
  tmp <- min(iqr, sdv)
  h <- 0.9 * tmp * n^(-1 / 5)
  sum(fw * exp(-0.5 * ((xval - x) / h)^2)) / (h * sqrt(2 * pi) * W)
}

## FGT point value at a given line (port of the `fgt` sub-program).
.fgt_point <- function(y, fw, pline, alpha, type) {
  ga <- if (alpha == 0) as.numeric(pline > y)
        else ifelse(pline > y, (pline - y)^alpha, 0)
  val <- sum(fw * ga) / sum(fw)
  if (type == "nor" && alpha != 0) val <- val / pline^alpha
  val
}

## Resolve the poverty line and, for estimated lines, the derivative term.
.resolve_pline <- function(y, fw, pline, alpha, opl, prop, perc) {
  opl <- match.arg(opl, c("none", "mean", "quantile", "median"))
  if (opl == "median") { opl <- "quantile"; perc <- 0.5 }
  if (opl == "none") {
    if (is.null(pline)) stop("A poverty line (`pline`) or `opl` must be supplied.")
    return(list(pl = pline, opl = "none"))
  }
  if (opl == "mean") {
    mu <- sum(fw * y) / sum(fw)
    pl <- prop * mu
    pprim <- if (alpha == 0) .dens_at(y, fw, pl)
             else alpha * .fgt_point(y, fw, pl, alpha - 1, "abs")
    return(list(pl = pl, opl = "mean", pprim = pprim, qnt = NA))
  }
  # quantile
  qnt <- .wtd_quantile(y, fw, perc)
  pl <- prop * qnt
  pprim <- if (alpha == 0) .dens_at(y, fw, pl)
           else alpha * .fgt_point(y, fw, pl, alpha - 1, "abs")
  fqp <- .dens_at(y, fw, qnt)
  list(pl = pl, opl = "quantile", pprim = pprim, qnt = qnt, fqp = fqp,
       perc = perc)
}

## ---- FGT core (port of difgt2 / ifgt2) ----------------------------------
.est_fgt <- function(y, hs, design, pline = NULL, alpha = 0, type = "nor",
                     opl = "none", prop = 0.5, perc = 0.4, index = "fgt") {
  sw <- design$weight
  fw <- hs * sw
  rl <- .resolve_pline(y, fw, pline, alpha, opl, prop, perc)
  pl <- rl$pl

  est <- .fgt_point(y, hs * sw, pl, alpha, type)

  if (rl$opl == "none") {
    num <- if (alpha == 0) hs * (pl > y)
           else ifelse(pl > y, hs * (pl - y)^alpha, 0)
    if (type == "nor" && alpha != 0) num <- num / pl^alpha
    num[hs == 0] <- 0
    sr <- .svyratio_se(design, num, hs)
    se <- sr$se
  } else {
    num <- if (alpha == 0) hs * (pl > y)
           else ifelse(pl > y, hs * (pl - y)^alpha, 0)
    if (rl$opl == "mean") {
      snum <- rl$pprim * hs * (prop * y - pl)
      hsy  <- prop * hs * y
    } else {
      ind <- ((rl$qnt > y) - perc)
      snum <- -rl$pprim * hs * prop * ind / rl$fqp
      hsy  <- -hs * prop * ind / rl$fqp + hs * pl
    }
    num[hs == 0] <- 0; snum[hs == 0] <- 0; hsy[hs == 0] <- 0
    Z <- cbind(num, snum, hsy, hs)
    if (type == "nor" && alpha != 0) {
      g <- function(m) (m[1] / m[4] + m[2] / m[4]) / ((m[3] / m[4])^alpha)
    } else {
      g <- function(m) (m[1] / m[4] + m[2] / m[4])
    }
    fit <- .svyfun_se(design, Z, g)
    se <- fit$se
  }

  if (index == "ede" && alpha != 0) {
    se <- (1 / alpha) * est^(1 / alpha - 1) * se
    est <- est^(1 / alpha)
  }
  list(est = est, se = se, pl = pl)
}

## ---- Watts core (port of diwatts2) --------------------------------------
.est_watts <- function(y, hs, design, pline) {
  num <- ifelse(pline > y, hs * (log(pline) - log(y)), 0)
  num[hs == 0] <- 0
  sr <- .svyratio_se(design, num, hs)
  list(est = sr$ratio, se = sr$se, pl = pline)
}

## ---- SST core (port of disst2): concentration of the poverty-gap ratio --
.est_sst <- function(y, hs, design, pline) {
  sw <- design$weight
  o <- order(y)
  y2 <- y[o]; hs2 <- hs[o]; sw2 <- sw[o]
  d2 <- .reorder_design(design, o)
  cg <- ifelse(pline > y2, 1 - y2 / pline, 0)

  fw <- hs2 * sw2
  W <- sum(fw)
  smw  <- cumsum(fw)
  smwy <- cumsum(cg * fw)
  mu <- smwy[length(smwy)] / W
  l1smwy <- c(0, smwy[-length(smwy)])
  ca <- mu + cg * ((2 * smw - fw) / W - 1) - (2 * l1smwy + fw * cg) / W
  xi <- sum(fw * ca) / W

  n <- length(y2)
  sv1 <- cumsum(fw * cg); sv2 <- cumsum(fw)
  v1 <- numeric(n); v2 <- numeric(n)
  v1[1] <- sv1[n]; v2[1] <- sv2[n]
  if (n >= 2) { v1[2:n] <- sv1[n] - sv1[1:(n - 1)]; v2[2:n] <- sv2[n] - sv2[1:(n - 1)] }
  theta <- (v1 - v2 * cg) * (2 / W)
  fx <- sum(fw * cg) / W

  vec_a <- hs2 * (ca + (0 - fx) + theta - xi - cg)
  vec_b <- 2 * hs2
  vec_a[hs2 == 0] <- 0; vec_b[hs2 == 0] <- 0
  sr <- .svyratio_se(d2, vec_a, vec_b)
  list(est = -sr$ratio, se = sr$se, pl = pline)
}

## ---- grouped runner for poverty (adds poverty line to the meta) ---------
.grouped_pov <- function(y, hs, design, group, core, index, meta, conf, level) {
  conf <- .match_conf(conf)
  mk <- function(hsv, lab) {
    r <- core(hsv)
    b <- .ci_bounds(r$est, r$se, design, level, conf)
    data.frame(label = lab, Estimate = r$est, STE = r$se,
               LB = b[["lb"]], UB = b[["ub"]], pl = r$pl,
               stringsAsFactors = FALSE)
  }
  if (is.null(group)) {
    df <- mk(hs, index)
  } else {
    gs <- sort(unique(group))
    parts <- lapply(gs, function(g) mk(hs * (group == g), as.character(g)))
    df <- do.call(rbind, c(parts, list(mk(hs, "Population"))))
  }
  meta[["Poverty line"]] <- if (length(unique(round(df$pl, 8))) == 1)
    format(df$pl[1]) else "group-specific"
  new_dasp_result(.result_df(df$label, df$Estimate, df$STE, df$LB, df$UB),
                  index = index, meta = meta)
}

## ===================== public API ========================================

#' Foster-Greer-Thorbecke (FGT) poverty indices
#'
#' @param x       Numeric vector (e.g. income / consumption).
#' @param pline   Poverty line (a scalar). Ignored if `opl` is set.
#' @param alpha   FGT parameter: 0 = headcount, 1 = poverty gap,
#'                2 = severity, etc.
#' @param weight,hsize,group,design,level,conf See [igini].
#' @param type    `"nor"` normalized (default; gap/severity divided by
#'                `pline^alpha`) or `"abs"` for the un-normalized average gap.
#' @param opl     Estimated poverty line: `"none"` (use `pline`), `"mean"`
#'                (`prop` x mean), `"quantile"` (`prop` x quantile at `perc`),
#'                or `"median"` (`prop` x median).
#' @param prop    Proportion for an estimated line (default 0.5).
#' @param perc    Quantile rank for `opl = "quantile"` (default 0.4).
#' @param index   `"fgt"` (default) or `"ede"` (Clark-Hemming-Ulph / FGT EDE
#'                poverty gap, `FGT^(1/alpha)`).
#' @return A `dasp_result`.
#' @export
ifgt <- function(x, pline = NULL, alpha = 0, weight = NULL, hsize = NULL,
                 group = NULL, type = c("nor", "abs"), opl = "none",
                 prop = 0.5, perc = 0.4, index = c("fgt", "ede"),
                 design = NULL, level = 95, conf = "ts") {
  type <- match.arg(type); index <- match.arg(index)
  p <- .prep(x, weight, hsize, design, group)
  core <- function(hsv) .est_fgt(p$y, hsv, p$design, pline = pline,
                                 alpha = alpha, type = type, opl = opl,
                                 prop = prop, perc = perc, index = index)
  lab <- sprintf("FGT(alpha=%g)", alpha)
  if (index == "ede") lab <- sprintf("FGT-EDE(alpha=%g)", alpha)
  .grouped_pov(p$y, p$hsize, p$design, p$group, core, lab,
               list("Parameter (alpha)" = alpha, "Normalization" = type),
               conf, level)
}

#' Watts poverty index
#' @inheritParams ifgt
#' @export
iwatts <- function(x, pline, weight = NULL, hsize = NULL, group = NULL,
                   design = NULL, level = 95, conf = "ts") {
  p <- .prep(.pos_only(x, "Watts"), weight, hsize, design, group)
  core <- function(hsv) .est_watts(p$y, hsv, p$design, pline)
  .grouped_pov(p$y, p$hsize, p$design, p$group, core, "Watts", list(),
               conf, level)
}

#' Sen-Shorrocks-Thon (SST) poverty index
#' @inheritParams ifgt
#' @export
isst <- function(x, pline, weight = NULL, hsize = NULL, group = NULL,
                 design = NULL, level = 95, conf = "ts") {
  p <- .prep(x, weight, hsize, design, group)
  core <- function(hsv) .est_sst(p$y, hsv, p$design, pline)
  .grouped_pov(p$y, p$hsize, p$design, p$group, core, "Sen-Shorrocks-Thon",
               list(), conf, level)
}

#' Poverty indices (dispatcher, mirrors DASP `ipov`)
#' @inheritParams ifgt
#' @param index_type One of `"fgt"`, `"watts"`, `"sst"`.
#' @param ... Passed to the specific estimator.
#' @export
ipov <- function(x, index_type = c("fgt", "watts", "sst"), ...) {
  index_type <- match.arg(index_type)
  switch(index_type,
         fgt   = ifgt(x, ...),
         watts = iwatts(x, ...),
         sst   = isst(x, ...))
}
