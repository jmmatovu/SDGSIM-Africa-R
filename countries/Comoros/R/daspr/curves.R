## -----------------------------------------------------------------------
## curves.R -- Lorenz / concentration / generalized / absolute curves and
## FGT (poverty) curves.  Ports of DASP's clorenz and cfgt.
##
## Curves are descriptive objects (a grid of ordinates); DASP draws them with
## `line`.  Here they are returned as a `dasp_curve` data object with a
## `plot()` method (and can be exported to a data.frame).
## -----------------------------------------------------------------------

## Lorenz-family ordinate on a grid p (port of lorenz2).
##   type "rel"  relative Lorenz     L(p)  = cum income share
##   type "gen"  generalized Lorenz  GL(p) = mean * L(p)
##   type "abs"  absolute Lorenz     AL(p) = GL(p) - p*mean
## When `rank` is supplied, a concentration curve of x wrt rank is produced.
.lorenz_ord <- function(x, fw, rank, type, p) {
  o <- if (is.null(rank)) order(x) else order(rank)
  y <- x[o]; w <- fw[o]
  W <- sum(w); mu <- sum(w * y) / W
  if (type == "abs") y <- y - mu
  cw   <- cumsum(w) / W
  cumy <- cumsum(w * y)
  ord <- if (type == "rel") cumy / cumy[length(cumy)] else cumy / W
  stats::approx(c(0, cw), c(0, ord), xout = p, rule = 2, ties = "ordered")$y
}

#' Lorenz, concentration, generalized and absolute curves
#'
#' @param x       Numeric vector (income/consumption).
#' @param weight,hsize See [igini].
#' @param group   Optional grouping variable; one curve per group.
#' @param rank    Optional ranking variable -> concentration curve of `x`.
#' @param type    `"rel"` (relative Lorenz, default), `"gen"` (generalized),
#'                or `"abs"` (absolute).
#' @param deficit If `TRUE`, plot the deficit-share curve `p - L(p)`.
#' @param min,max Percentile range (default 0 to 1).
#' @param n       Number of grid points (default 100 -> 101 ordinates).
#' @return A `dasp_curve` object (list with `$data`, a data.frame of `p` and
#'   one ordinate column per series).
#' @export
clorenz <- function(x, weight = NULL, hsize = NULL, group = NULL, rank = NULL,
                    type = c("rel", "gen", "abs"), deficit = FALSE,
                    min = 0, max = 1, n = 100) {
  type <- match.arg(type)
  fwl <- .full_weight(weight, hsize, length(x))
  keep <- is.finite(x) & is.finite(fwl$fw)
  x <- x[keep]; fw <- fwl$fw[keep]
  rk <- if (is.null(rank)) NULL else rank[keep]
  gp <- if (is.null(group)) NULL else group[keep]
  p <- seq(min, max, length.out = n + 1)

  series <- list()
  if (is.null(gp)) {
    series[["curve"]] <- .lorenz_ord(x, fw, rk, type, p)
  } else {
    for (g in sort(unique(gp))) {
      idx <- gp == g
      rki <- if (is.null(rk)) NULL else rk[idx]
      series[[as.character(g)]] <- .lorenz_ord(x[idx], fw[idx], rki, type, p)
    }
  }
  if (deficit) series <- lapply(series, function(v) p - v)

  dat <- data.frame(p = p, series, check.names = FALSE)
  ylab <- switch(type, rel = "L(p)", gen = "GL(p)", abs = "AL(p)")
  if (!is.null(rank)) ylab <- sub("L", "C", ylab)
  if (deficit) ylab <- paste0("p - ", ylab)
  ttl <- if (!is.null(rank)) "Concentration curve" else
    switch(type, rel = "Lorenz curve", gen = "Generalized Lorenz curve",
           abs = "Absolute Lorenz curve")
  structure(list(data = dat, xlab = "Percentiles (p)", ylab = ylab,
                 title = ttl, ref45 = (type == "rel" && !deficit),
                 kind = "lorenz"),
            class = "dasp_curve")
}

## FGT curve ordinate (port of fgt2): FGT(z, alpha) over poverty lines z.
.fgt_curve_ord <- function(x, fw, alpha, type, z) {
  vapply(z, function(zz) {
    ga <- if (alpha == 0) as.numeric(zz > x)
          else if (type == "nor") ifelse(zz > x, ((zz - x) / zz)^alpha, 0)
          else ifelse(zz > x, (zz - x)^alpha, 0)
    sum(fw * ga) / sum(fw)
  }, numeric(1))
}

#' FGT poverty curves (index as a function of the poverty line)
#'
#' @inheritParams clorenz
#' @param alpha FGT parameter (0 = headcount curve, 1 = gap curve, ...).
#' @param type  `"nor"` normalized (default) or `"abs"`.
#' @param min,max Range of poverty lines (default: min/max of `x`).
#' @return A `dasp_curve` object.
#' @export
cfgt <- function(x, alpha = 0, weight = NULL, hsize = NULL, group = NULL,
                 type = c("nor", "abs"), min = NULL, max = NULL, n = 100) {
  type <- match.arg(type)
  fwl <- .full_weight(weight, hsize, length(x))
  keep <- is.finite(x) & is.finite(fwl$fw)
  x <- x[keep]; fw <- fwl$fw[keep]
  gp <- if (is.null(group)) NULL else group[keep]
  if (is.null(min)) min <- min(x)
  if (is.null(max)) max <- max(x)
  z <- seq(min, max, length.out = n + 1)

  series <- list()
  if (is.null(gp)) {
    series[["curve"]] <- .fgt_curve_ord(x, fw, alpha, type, z)
  } else {
    for (g in sort(unique(gp)))
      series[[as.character(g)]] <-
        .fgt_curve_ord(x[gp == g], fw[gp == g], alpha, type, z)
  }
  dat <- data.frame(z = z, series, check.names = FALSE)
  structure(list(data = dat, xlab = "Poverty line (z)",
                 ylab = sprintf("FGT(z, alpha=%g)", alpha),
                 title = sprintf("FGT curve (alpha = %g)", alpha),
                 ref45 = FALSE, kind = "fgt"),
            class = "dasp_curve")
}

#' @export
print.dasp_curve <- function(x, ...) {
  cat(x$title, "\n")
  cat("  x:", x$xlab, " y:", x$ylab, "\n")
  cat("  ", nrow(x$data), "grid points,",
      ncol(x$data) - 1, "series:",
      paste(setdiff(names(x$data), c("p", "z")), collapse = ", "), "\n")
  cat("  (use plot() to draw, or $data for the ordinates)\n")
  invisible(x)
}

#' @export
plot.dasp_curve <- function(x, ...) {
  dat <- x$data
  xv <- dat[[1]]
  ys <- dat[-1]
  cols <- grDevices::hcl.colors(max(ncol(ys), 2), "Dark 3")
  graphics::matplot(xv, as.matrix(ys), type = "l", lty = 1, lwd = 2, col = cols,
          xlab = x$xlab, ylab = x$ylab, main = x$title, ...)
  if (isTRUE(x$ref45)) graphics::abline(0, 1, lty = 2, col = "grey50")
  graphics::legend("topleft", legend = names(ys), col = cols, lty = 1,
                   lwd = 2, bty = "n", cex = 0.8)
  invisible(x)
}
