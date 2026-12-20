# EXPORTS: ipola, ipolfw, dipola
## -----------------------------------------------------------------------
## polarization.R -- polarization indices.
##   ipola   Duclos-Esteban-Ray (DER) polarization index (index = "der"),
##           dispatching to the Foster-Wolfson index (index = "fw").
##   ipolfw  Foster-Wolfson (1992) bipolarization index (median-normalized).
##   dipola  Decomposition of the DER index into its alienation,
##           identification and (alienation-identification) correlation
##           components.
## Ports of DASP's ipolder / ipolfw / dipolder estimators (Araar & Duclos).
##
## The DER index weights each individual's Gini-type "alienation" by a power
## alpha of the local income density f(y): P_alpha = INT f(y)^alpha a(y) dF(y)
## / (2 mu^(1-alpha)).  alpha (>=0) is the polarization-aversion (identification)
## parameter; at alpha = 0 the density weight is 1 and the index collapses to
## the Gini coefficient.  DASP estimates f(y) with a Gaussian kernel using its
## own "oph" bandwidth (skewness-adaptive), NOT the Silverman bandwidth used
## for the poverty-line density, so that routine is ported here explicitly.
## -----------------------------------------------------------------------

## ---- weighted summary detail (Stata `su [aw], detail`) -------------------
## Returns the moments DASP's bandwidth routines need: the count of non-zero
## weight observations, the aweight-normalised sd, the skewness, and weighted
## quartiles.  aweights are normalised to sum to n (the Stata convention),
## exactly as `.dens_at` does for the sd.
.wtd_detail <- function(y, fw) {
  keep <- fw != 0
  yy <- y[keep]; ww <- fw[keep]
  n <- length(yy)
  W <- sum(ww)
  m <- sum(ww * yy) / W
  wn <- ww * n / W
  d2 <- sum(wn * (yy - m)^2)
  sdv <- sqrt(d2 / (n - 1))
  m2 <- d2 / n
  m3 <- sum(wn * (yy - m)^3) / n
  skew <- if (m2 > 0) m3 / m2^1.5 else 0
  q <- .wtd_quantile(yy, ww, c(0.25, 0.5, 0.75))
  list(n = n, mean = m, sd = sdv, skew = skew,
       p25 = q[1], p50 = q[2], p75 = q[3])
}

## ---- DER density bandwidth (port of `oph`) -------------------------------
## Skewness-adaptive plug-in bandwidth for estimating f(y)^alpha.  m = 1 is the
## default; a highly skewed distribution (skewness > 6) switches to m = 2, the
## log-transform rule.
.oph_bw <- function(y, fw, alpha) {
  s <- .wtd_detail(y, fw)
  m <- if (s$skew > 6) 2L else 1L
  if (m == 1L) {
    h <- 4.7 * s$n^(-0.5) * s$sd * alpha^(0.1)
  } else {
    inter <- s$p75 - s$p25
    keep <- fw != 0
    ly <- log(y[keep]); lw <- fw[keep]
    lW <- sum(lw)
    lm <- sum(lw * ly) / lW
    ln <- length(ly)
    lwn <- lw * ln / lW
    ls <- sqrt(sum(lwn * (ly - lm)^2) / (ln - 1))
    h <- s$n^(-0.5) * inter * (3.76 + 14.7 * ls) /
      ((1 + 1.09e-4 * ls)^(7268 + 15323 * alpha))
  }
  h
}

## ---- f(y_i)^alpha at every sample point (port of `fkerv`) ----------------
## Gaussian-kernel density evaluated at each observed y_i using weights fw and
## the oph bandwidth, then raised to the power alpha.  At alpha = 0 the density
## weight is identically 1 (as in DASP).
.der_dens_alpha <- function(y, fw, alpha, band = NULL) {
  n <- length(y)
  if (alpha == 0) return(rep(1, n))
  h <- if (is.null(band)) .oph_bw(y, fw, alpha) else band
  W <- sum(fw)
  fden <- numeric(n)
  for (i in seq_len(n)) {
    fden[i] <- sum(fw * exp(-0.5 * ((y[i] - y) / h)^2))
  }
  fden <- fden / (h * sqrt(2 * pi) * W)
  fden^alpha
}

## ---- Gini-type linearization term `aa` (shared by DER and FW) ------------
## The per-observation "alienation" contribution a(y_i); its weighted mean is
## twice mu times the Gini.  y, fw must already be sorted by y.
.pol_gini_aa <- function(y, fw) {
  W <- sum(fw)
  smw  <- cumsum(fw)
  smwy <- cumsum(y * fw)
  l1smwy <- c(0, smwy[-length(smwy)])
  mu <- smwy[length(smwy)] / W
  mu + y * ((2 * smw - fw) / W - 1) - (2 * l1smwy + fw * y) / W
}

## Upper partial-sum "theta" term used in the SE linearizations.  Given per-unit
## quantities p1_i and p2_i, returns (S1_i - S2_i * y_i) * 2/W where S._i is the
## upper partial sum (from i to n) of p._.  y, fw sorted by y.
.pol_theta <- function(y, p1, p2, W) {
  n <- length(y)
  s1 <- cumsum(p1); s2 <- cumsum(p2)
  v1 <- numeric(n); v2 <- numeric(n)
  v1[1] <- s1[n]; v2[1] <- s2[n]
  if (n >= 2) {
    v1[2:n] <- s1[n] - s1[1:(n - 1)]
    v2[2:n] <- s2[n] - s2[1:(n - 1)]
  }
  (v1 - v2 * y) * (2 / W)
}

## ---- DER core (port of ipolder2 / dipolder2) -----------------------------
.est_der <- function(y, hs, design, alpha = 0.5, band = NULL) {
  sw <- design$weight
  o  <- order(y)
  y  <- y[o]; hs <- hs[o]; sw <- sw[o]
  d2 <- .reorder_design(design, o)

  fw <- hs * sw
  W  <- sum(fw)
  ## normalise income by its weighted mean (DASP: `replace y = y/r(mean)`)
  mubar <- sum(fw * y) / W
  y <- y / mubar

  aa <- .pol_gini_aa(y, fw)
  mu <- sum(fw * y) / W                       # = 1 after normalisation

  fker <- .der_dens_alpha(y, fw, alpha, band) # f(y_i)^alpha

  ## decomposition components
  alien <- (sum(fw * aa) / W) / (2 * mu)      # alienation == Gini
  ident <- mean(fker)                          # identification E[f^alpha]
  ca    <- fker * aa
  tempo <- sum(fw * ca) / W                     # weighted mean of f^alpha * aa
  polder <- tempo / (2 * mu^(1 - alpha))
  rho   <- polder / (alien * ident) - 1        # alienation-id correlation

  ## SE linearization (svy: mean of vec_a,vec_b,vec_c then delta method)
  theta <- .pol_theta(y, fw * fker * y, fw * fker, W)
  mfx <- sum(fw * fker) / W
  fx  <- sum(fw * y * fker) / W
  vec_a <- hs * ((1 + alpha) * ca + (y * mfx - fx) + theta - (1 + alpha) * tempo)
  vec_b <- hs * y
  vec_c <- hs
  vec_a[hs == 0] <- 0; vec_b[hs == 0] <- 0; vec_c[hs == 0] <- 0

  mm <- .svymean_multi(d2, cbind(vec_a, vec_b, vec_c))
  s1 <- mm$mean[1]; s2 <- mm$mean[2]; s3 <- mm$mean[3]
  g1 <- 1 / (s2^(1 - alpha) * s3^alpha)
  g2 <- s1 * (alpha - 1) / (s2^(2 - alpha) * s3^alpha)
  g3 <- -alpha * s1 / (s2^(1 - alpha) * s3^(alpha + 1))
  grad <- c(g1, g2, g3)
  se <- sqrt(.delta_var(grad, mm$vcov)) / 2

  list(est = polder, se = se, alien = alien, ident = ident, rho = rho)
}

## ---- Foster-Wolfson core (port of ipolfw2 / dipolfw2) --------------------
.est_fw <- function(y, hs, design, rank = NULL) {
  sw <- design$weight
  o  <- if (is.null(rank)) order(y) else order(rank)
  y  <- y[o]; hs <- hs[o]; sw <- sw[o]
  d2 <- .reorder_design(design, o)

  fw <- hs * sw
  W  <- sum(fw)
  q50  <- .wtd_quantile(y, fw, 0.5)
  fq50 <- .dens_at(y, fw, q50)

  aa <- .pol_gini_aa(y, fw)
  xi <- sum(fw * aa) / W
  mu <- sum(fw * y) / W

  theta <- .pol_theta(y, fw * y, fw, W)
  vec_a <- hs * (2 * y - aa - (y - mu) - theta + xi) -
    4 * hs * (0.5 * q50 + (y - q50) * (y < q50))
  vec_b <- hs * q50 - hs * ((q50 > y) - 0.5) / fq50
  vec_a[hs == 0] <- 0; vec_b[hs == 0] <- 0

  sr <- .svyratio_se(d2, vec_a, vec_b)
  list(est = sr$ratio, se = sr$se)
}

## ---- decomposition grouped runner (adds the DER components) --------------
.grouped_der_decomp <- function(y, hs, design, group, core, index, meta,
                                conf, level) {
  conf <- .match_conf(conf)
  mk <- function(hsv, lab) {
    r <- core(hsv)
    b <- .ci_bounds(r$est, r$se, design, level, conf)
    data.frame(label = lab, Estimate = r$est, STE = r$se,
               LB = b[["lb"]], UB = b[["ub"]],
               Alienation = r$alien, Identification = r$ident,
               Correlation = r$rho, stringsAsFactors = FALSE)
  }
  if (is.null(group)) {
    df <- mk(hs, index)
  } else {
    gs <- sort(unique(group))
    parts <- lapply(gs, function(g) mk(hs * (group == g), as.character(g)))
    df <- do.call(rbind, c(parts, list(mk(hs, "Population"))))
  }
  tab <- data.frame(
    Estimate = df$Estimate, STE = df$STE, LB = df$LB, UB = df$UB,
    Alienation = df$Alienation, Identification = df$Identification,
    Correlation = df$Correlation,
    row.names = df$label, check.names = FALSE, stringsAsFactors = FALSE
  )
  new_dasp_result(tab, index = index, meta = meta)
}

## ===================== public API ========================================

#' Duclos-Esteban-Ray (DER) polarization index
#'
#' Estimates the Duclos, Esteban and Ray (2004) index of polarization together
#' with its design-based standard error.  The index weights each individual's
#' Gini-type alienation by a power `alpha` of the local income density; at
#' `alpha = 0` it reduces to the Gini coefficient.  With `index = "fw"` the
#' Foster-Wolfson bipolarization index is returned instead (see [ipolfw]).
#'
#' @param x       Numeric vector (e.g. income / consumption).
#' @param alpha   Polarization-aversion (identification) parameter, `>= 0`
#'                (default 0.5). Typical values lie in `[0.25, 1]`.
#' @param index   `"der"` (default, Duclos-Esteban-Ray) or `"fw"`
#'                (Foster-Wolfson, dispatched to [ipolfw]).
#' @param weight  Sampling weights (vector) or `NULL`.
#' @param hsize   Household size (for per-capita weighting) or `NULL`.
#' @param group   Optional grouping variable: the index is reported per group
#'                plus for the whole population.
#' @param band    Optional fixed kernel bandwidth for the density `f(y)`. If
#'                `NULL` (default) DASP's skewness-adaptive `oph` bandwidth is
#'                used.
#' @param design  Optional [dasp_design] (weights/strata/PSU). Overrides
#'                `weight`.
#' @param level   Confidence level (default 95).
#' @param conf    `"ts"` two-sided (default), `"lb"` or `"ub"` one-sided.
#' @return A `dasp_result` with Estimate / STE / LB / UB.
#' @references Duclos, J.-Y., Esteban, J. and Ray, D. (2004). Polarization:
#'   Concepts, Measurement, Estimation. *Econometrica* 72(6), 1737-1772.
#' @export
ipola <- function(x, alpha = 0.5, index = c("der", "fw"), weight = NULL,
                  hsize = NULL, group = NULL, band = NULL, design = NULL,
                  level = 95, conf = "ts") {
  index <- match.arg(index)
  if (index == "fw")
    return(ipolfw(x, weight = weight, hsize = hsize, group = group,
                  design = design, level = level, conf = conf))
  p <- .prep(x, weight, hsize, design, group)
  core <- function(hsv) .est_der(p$y, hsv, p$design, alpha = alpha, band = band)
  .grouped_index(p$y, p$hsize, p$design, p$group, core,
                 "Duclos-Esteban-Ray polarization",
                 list("Parameter (alpha)" = alpha), conf, level)
}

#' Foster-Wolfson bipolarization index
#'
#' Estimates the Foster and Wolfson (1992) index of bipolarization (the
#' median-normalized measure of the "shrinking middle class") with its
#' design-based standard error.  When `rank` is supplied a concentration
#' variant is computed, ranking observations by `rank` instead of by `x`.
#'
#' @param x       Numeric vector (e.g. income / consumption).
#' @param rank    Optional ranking variable (yields a concentration variant).
#' @param weight,hsize,group,design,level,conf See [ipola].
#' @return A `dasp_result` with Estimate / STE / LB / UB.
#' @references Foster, J. E. and Wolfson, M. C. (1992, 2010). Polarization and
#'   the decline of the middle class. *Journal of Economic Inequality*.
#' @export
ipolfw <- function(x, rank = NULL, weight = NULL, hsize = NULL, group = NULL,
                   design = NULL, level = 95, conf = "ts") {
  p <- .prep(x, weight, hsize, design, group)
  rk <- if (is.null(rank)) NULL else rank[p$keep]
  core <- function(hsv) .est_fw(p$y, hsv, p$design, rank = rk)
  index <- if (is.null(rank)) "Foster-Wolfson polarization" else "Concentration"
  .grouped_index(p$y, p$hsize, p$design, p$group, core, index,
                 list("Ranking variable" =
                        if (!is.null(rank)) "supplied" else NULL), conf, level)
}

#' Decomposition of the DER polarization index
#'
#' Reports the Duclos-Esteban-Ray polarization index alongside its three
#' structural components: the *alienation* term (equal to the Gini
#' coefficient), the *identification* term (the average of `f(y)^alpha`, the
#' local density raised to the aversion parameter), and their *correlation*
#' `rho`, so that `P = alienation * identification * (1 + rho)`.  Mirrors the
#' "Main polarization components" table produced by DASP's `ipola`/`dipola`.
#'
#' @inheritParams ipola
#' @return A `dasp_result` whose table carries, in addition to the index
#'   Estimate/STE/LB/UB, the columns `Alienation`, `Identification` and
#'   `Correlation`.
#' @export
dipola <- function(x, alpha = 0.5, weight = NULL, hsize = NULL, group = NULL,
                   band = NULL, design = NULL, level = 95, conf = "ts") {
  p <- .prep(x, weight, hsize, design, group)
  core <- function(hsv) .est_der(p$y, hsv, p$design, alpha = alpha, band = band)
  .grouped_der_decomp(p$y, p$hsize, p$design, p$group, core,
                      "Duclos-Esteban-Ray polarization (decomposition)",
                      list("Parameter (alpha)" = alpha), conf, level)
}
