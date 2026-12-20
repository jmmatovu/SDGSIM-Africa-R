## -----------------------------------------------------------------------
## utils.R -- shared helpers and the `dasp_result` container used by every
## estimator, together with its DASP-style print method.
## -----------------------------------------------------------------------

## Full weight = household size * sampling weight.  DASP multiplies the
## sampling weight by household size so that household-level records are
## expanded to the individual level (per-capita analysis).
.full_weight <- function(weight, hsize, n) {
  if (is.null(weight)) weight <- rep(1, n)
  if (length(weight) == 1L) weight <- rep(weight, n)
  if (is.null(hsize)) hsize <- rep(1, n)
  if (length(hsize) == 1L) hsize <- rep(hsize, n)
  list(weight = weight, hsize = hsize, fw = weight * hsize)
}

## Weighted quantile (type used by DASP: value of y at which the cumulative
## population share first reaches p).  `p` in [0,1].
.wtd_quantile <- function(y, w, p) {
  o <- order(y)
  y <- y[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  vapply(p, function(pp) y[which(cw >= pp)[1]], numeric(1))
}

## Weighted mean ignoring non-finite y.
.wtd_mean <- function(y, w) sum(w * y) / sum(w)

## Build a standard result data.frame from parallel vectors.
.result_df <- function(labels, est, se, lb, ub) {
  data.frame(
    Estimate = est, STE = se, LB = lb, UB = ub,
    row.names = labels, check.names = FALSE, stringsAsFactors = FALSE
  )
}

#' Construct a dasp_result object
#' @keywords internal
new_dasp_result <- function(table, index = NULL, meta = list(), extra = list()) {
  structure(
    c(list(table = table, index = index, meta = meta), extra),
    class = "dasp_result"
  )
}

#' @export
print.dasp_result <- function(x, digits = 6, ...) {
  if (!is.null(x$index))
    cat(sprintf("\nIndex            :  %s\n", x$index))
  for (nm in names(x$meta)) {
    val <- x$meta[[nm]]
    if (!is.null(val) && !identical(val, ""))
      cat(sprintf("%-17s:  %s\n", nm, format(val)))
  }
  cat("\n")
  tab <- x$table
  fmt <- tab
  num <- vapply(tab, is.numeric, logical(1))
  for (j in which(num))
    fmt[[j]] <- formatC(tab[[j]], format = "f", digits = digits, width = 12)
  print.data.frame(fmt, quote = FALSE, right = TRUE)
  cat("\n")
  invisible(x)
}

## Normalise a `conf` argument.
.match_conf <- function(conf) {
  if (is.null(conf) || !nzchar(conf)) return("ts")
  match.arg(conf, c("ts", "lb", "ub"))
}

## Drop rows with missing analysis variable / weights, keeping the design in
## sync.  Returns a list(y, fw, hsize, weight, design, keep).
.prep <- function(y, weight, hsize, design, group = NULL) {
  n <- length(y)
  fwl <- .full_weight(weight, hsize, n)
  design <- .resolve_design(design, fwl$weight, n)

  ## The design's weight is the authoritative sampling weight: when the caller
  ## passes `design=` instead of `weight=`, the raw `weight` arg is NULL (->1),
  ## so `fw` must be rebuilt from design$weight * hsize, not from the raw arg.
  sw <- design$weight
  fw <- sw * fwl$hsize

  keep <- is.finite(y) & is.finite(sw) & is.finite(fwl$hsize)
  if (!is.null(group)) keep <- keep & !is.na(group)

  list(
    y = y[keep],
    weight = sw[keep],
    hsize = fwl$hsize[keep],
    fw = fw[keep],
    group = if (is.null(group)) NULL else group[keep],
    design = .subset_design(design, keep),
    keep = keep
  )
}

## Subset a design to a logical/index vector.
.subset_design <- function(design, idx) {
  d <- design
  d$weight <- design$weight[idx]
  d$strata <- design$strata[idx]
  d$psu    <- design$psu[idx]
  if (!is.null(design$fpc)) d$fpc <- design$fpc[idx]
  d$n <- length(d$weight)
  d$data <- NULL
  d
}
