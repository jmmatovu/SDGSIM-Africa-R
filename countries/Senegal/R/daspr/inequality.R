## -----------------------------------------------------------------------
## inequality.R -- inequality and concentration indices.
##   igini      Gini / concentration coefficient (relative or absolute)
##   iatkinson  Atkinson index
##   ientropy   Generalized entropy index (incl. Theil, MLD)
##   icvar      Coefficient of variation
##   ineq       convenience wrapper dispatching on `index`
## Ports of DASP's igini/iatkinson/ientropy/icvar (Araar & Duclos).
## -----------------------------------------------------------------------

## Reorder a design by an index vector (stable-sort companion).
.reorder_design <- function(design, o) .subset_design(design, o)

## ---- Gini / concentration coefficient (port of igini2) ------------------
.est_gini <- function(y, hs, design, rank = NULL, type = "rel") {
  sw <- design$weight
  o  <- if (is.null(rank)) order(y) else order(rank)
  y2 <- y[o]; hs2 <- hs[o]; sw2 <- sw[o]
  d2 <- .reorder_design(design, o)

  fw <- hs2 * sw2
  W  <- sum(fw)
  smw  <- cumsum(fw)
  smwy <- cumsum(y2 * fw)
  mu   <- smwy[length(smwy)] / W
  l1smwy <- c(0, smwy[-length(smwy)])

  ca <- mu + y2 * ((1 / W) * (2 * smw - fw) - 1) - (1 / W) * (2 * l1smwy + fw * y2)
  xi <- sum(fw * ca) / W
  gini <- if (type == "abs") xi / 2 else xi / (2 * mu)

  ## second linearization term (theta) -- upper partial sums
  n  <- length(y2)
  sv1 <- cumsum(fw * y2); sv2 <- cumsum(fw)
  v1 <- numeric(n); v2 <- numeric(n)
  v1[1] <- sv1[n]; v2[1] <- sv2[n]
  if (n >= 2) {
    v1[2:n] <- sv1[n] - sv1[1:(n - 1)]
    v2[2:n] <- sv2[n] - sv2[1:(n - 1)]
  }
  theta <- (v1 - v2 * y2) * (2 / W)

  vec_a <- hs2 * (ca + (y2 - mu) + theta - xi)
  vec_b <- if (type == "abs") 2 * hs2 else 2 * hs2 * y2
  vec_a[hs2 == 0] <- 0; vec_b[hs2 == 0] <- 0

  sr <- .svyratio_se(d2, vec_a, vec_b)
  list(est = gini, se = sr$se)
}

## ---- Atkinson index (port of iatkinson2) --------------------------------
.est_atkinson <- function(y, hs, design, epsilon = 0.5) {
  if (epsilon != 1) {
    Z <- cbind(hs * y^(1 - epsilon), hs, hs * y)
    Z[hs == 0, ] <- 0
    mm <- .svymean_multi(design, Z)
    w1 <- mm$mean[1]; w2 <- mm$mean[2]; w3 <- mm$mean[3]
    est <- 1 - w1^(1 / (1 - epsilon)) * w2^(1 + 1 / (epsilon - 1)) / w3
    grad <- c(
      -(1 / (1 - epsilon)) * w1^(1 / (1 - epsilon) - 1) * w2^(1 + 1 / (epsilon - 1)) / w3,
      -(1 + 1 / (epsilon - 1)) * w1^(1 / (1 - epsilon)) * w2^(1 / (epsilon - 1)) / w3,
       w1^(1 / (1 - epsilon)) * w2^(1 + 1 / (epsilon - 1)) / w3^2
    )
  } else {
    Z <- cbind(hs * log(y), hs, hs * y)
    Z[hs == 0, ] <- 0
    mm <- .svymean_multi(design, Z)
    w1 <- mm$mean[1]; w2 <- mm$mean[2]; w3 <- mm$mean[3]
    est <- 1 - exp(w1 / w2) * (w2 / w3)
    grad <- c(
      -exp(w1 / w2) * (1 / w2) * (w2 / w3),
       exp(w1 / w2) * (w1 / w2^2) * (w2 / w3) - exp(w1 / w2) * (1 / w3),
       exp(w1 / w2) * (w2 / w3^2)
    )
  }
  list(est = est, se = sqrt(.delta_var(grad, mm$vcov)))
}

## ---- Generalized entropy index (port of ientropy2) ----------------------
.est_entropy <- function(y, hs, design, theta = 1) {
  if (theta == 0) {
    Z <- cbind(hs * log(y), hs, hs * y); Z[hs == 0, ] <- 0
    mm <- .svymean_multi(design, Z)
    w1 <- mm$mean[1]; w2 <- mm$mean[2]; w3 <- mm$mean[3]
    est  <- log(w3 / w2) - w1 / w2
    grad <- c(-1 / w2, (w1 - w2) / w2^2, 1 / w3)
  } else if (theta == 1) {
    Z <- cbind(hs * y * log(y), hs, hs * y); Z[hs == 0, ] <- 0
    mm <- .svymean_multi(design, Z)
    w1 <- mm$mean[1]; w2 <- mm$mean[2]; w3 <- mm$mean[3]
    est  <- (w1 / w3) - log(w3 / w2)
    grad <- c(1 / w3, 1 / w2, -(w1 + w3) / w3^2)
  } else {
    Z <- cbind(hs * y^theta, hs, hs * y); Z[hs == 0, ] <- 0
    mm <- .svymean_multi(design, Z)
    w1 <- mm$mean[1]; w2 <- mm$mean[2]; w3 <- mm$mean[3]
    est <- (1 / (theta * (theta - 1))) * ((w1 / w2) / ((w3 / w2)^theta) - 1)
    grad <- c(
      ((1 / (theta * (theta - 1))) * (w2^(theta - 1))) / (w3^theta),
      (1 / theta) * (w1) * (w2^(theta - 2)) / (w3^theta),
      (1 / (1 - theta)) * ((w1) * (w2^(theta - 1))) / (w3^(theta + 1))
    )
  }
  list(est = est, se = sqrt(.delta_var(grad, mm$vcov)))
}

## ---- Coefficient of variation (port of icvar2) --------------------------
.est_cvar <- function(y, hs, design) {
  Z <- cbind(hs * y^2, hs, hs * y); Z[hs == 0, ] <- 0
  mm <- .svymean_multi(design, Z)
  w1 <- mm$mean[1]; w2 <- mm$mean[2]; w3 <- mm$mean[3]
  inner <- w1 * w2 / w3^2 - 1
  est <- sqrt(inner)
  grad <- c(w2 / w3^2, w1 / w3^2, -2 * w1 * w2 / w3^3)
  temp <- 0.5 * inner^(-0.5)
  list(est = est, se = temp * sqrt(.delta_var(grad, mm$vcov)))
}

## ---- generic grouped runner ---------------------------------------------
.grouped_index <- function(y, hs, design, group, core, index, meta,
                           conf, level) {
  conf <- .match_conf(conf)
  mk <- function(hsv, lab) {
    r <- core(hsv)
    b <- .ci_bounds(r$est, r$se, design, level, conf)
    data.frame(label = lab, Estimate = r$est, STE = r$se,
               LB = b[["lb"]], UB = b[["ub"]], stringsAsFactors = FALSE)
  }
  if (is.null(group)) {
    df <- mk(hs, index)
  } else {
    gs <- sort(unique(group))
    labs <- .group_labels(group, gs)
    parts <- Map(function(g, l) mk(hs * (group == g), l), gs, labs)
    df <- do.call(rbind, c(parts, list(mk(hs, "Population"))))
  }
  new_dasp_result(.result_df(df$label, df$Estimate, df$STE, df$LB, df$UB),
                  index = index, meta = meta)
}

.group_labels <- function(group, gs) {
  if (is.factor(group)) return(as.character(gs))
  as.character(gs)
}

## ===================== public API ========================================

#' Gini and concentration coefficients
#'
#' @param x       Numeric vector of the variable of interest (e.g. income).
#' @param weight  Sampling weights (vector) or `NULL`.
#' @param hsize   Household size (for per-capita weighting) or `NULL`.
#' @param group   Optional grouping variable: the index is reported per group
#'                plus for the whole population.
#' @param rank    Optional ranking variable. If supplied, a *concentration*
#'                coefficient of `x` with respect to `rank` is computed instead
#'                of the Gini.
#' @param type    `"rel"` (relative, default) or `"abs"` (absolute Gini).
#' @param design  Optional [dasp_design] (weights/strata/PSU). Overrides
#'                `weight`.
#' @param level   Confidence level (default 95).
#' @param conf    `"ts"` two-sided (default), `"lb"` or `"ub"` one-sided.
#' @return A `dasp_result` with Estimate / STE / LB / UB.
#' @export
igini <- function(x, weight = NULL, hsize = NULL, group = NULL, rank = NULL,
                  type = c("rel", "abs"), design = NULL, level = 95,
                  conf = "ts") {
  type <- match.arg(type)
  p <- .prep(x, weight, hsize, design, group)
  rk <- if (is.null(rank)) NULL else rank[p$keep]
  core <- function(hsv) .est_gini(p$y, hsv, p$design, rank = rk, type = type)
  index <- if (!is.null(rank)) "Concentration" else "Gini"
  if (type == "abs") index <- paste0("Absolute ", index)
  meta <- list("Ranking variable" = if (!is.null(rank)) "supplied" else NULL)
  .grouped_index(p$y, p$hsize, p$design, p$group, core, index, meta, conf, level)
}

#' Atkinson inequality index
#' @inheritParams igini
#' @param epsilon Inequality-aversion parameter (default 0.5).
#' @export
iatkinson <- function(x, weight = NULL, hsize = NULL, group = NULL,
                      epsilon = 0.5, design = NULL, level = 95, conf = "ts") {
  p <- .prep(.pos_only(x, "Atkinson"), weight, hsize, design, group)
  core <- function(hsv) .est_atkinson(p$y, hsv, p$design, epsilon = epsilon)
  .grouped_index(p$y, p$hsize, p$design, p$group, core,
                 "Atkinson", list("Parameter (epsilon)" = epsilon), conf, level)
}

#' Generalized entropy inequality index
#' @inheritParams igini
#' @param theta Entropy parameter: 0 = mean log deviation (Theil-L),
#'   1 = Theil-T, 2 = half squared CV; any real value allowed.
#' @export
ientropy <- function(x, weight = NULL, hsize = NULL, group = NULL,
                     theta = 1, design = NULL, level = 95, conf = "ts") {
  p <- .prep(.pos_only(x, "entropy"), weight, hsize, design, group)
  core <- function(hsv) .est_entropy(p$y, hsv, p$design, theta = theta)
  .grouped_index(p$y, p$hsize, p$design, p$group, core,
                 "Generalized entropy", list("Parameter (theta)" = theta),
                 conf, level)
}

#' Coefficient of variation
#' @inheritParams igini
#' @export
icvar <- function(x, weight = NULL, hsize = NULL, group = NULL,
                  design = NULL, level = 95, conf = "ts") {
  p <- .prep(x, weight, hsize, design, group)
  core <- function(hsv) .est_cvar(p$y, hsv, p$design)
  .grouped_index(p$y, p$hsize, p$design, p$group, core,
                 "Coefficient of variation", list(), conf, level)
}

#' Inequality indices (dispatcher, mirrors DASP `ineq`)
#'
#' @inheritParams igini
#' @param index One of `"gini"`, `"atkinson"`, `"entropy"`, `"cvar"`.
#' @param ...   Passed to the specific estimator (e.g. `epsilon`, `theta`).
#' @export
ineq <- function(x, index = c("gini", "atkinson", "entropy", "cvar"), ...) {
  index <- match.arg(index)
  switch(index,
         gini     = igini(x, ...),
         atkinson = iatkinson(x, ...),
         entropy  = ientropy(x, ...),
         cvar     = icvar(x, ...))
}

## drop non-positive values (with a warning) for log/power-based indices
.pos_only <- function(x, what) {
  bad <- is.finite(x) & x <= 0
  if (any(bad)) {
    warning(sprintf("%s index requires positive values; dropping %d non-positive observation(s).",
                    what, sum(bad)))
    x[bad] <- NA_real_
  }
  x
}
