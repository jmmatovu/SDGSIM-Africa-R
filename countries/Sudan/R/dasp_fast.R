# Corrections and fast versions of functions of daspr 0.1.0 (R/daspr).  They are written into the environment that holds
# daspr, after its files have been sourced (dasp_load in dasp_report.R); sourcing this file alone only defines this function.
# The results equal those of the Python engine (sdgsim/dasp.py of SDGSIM-Africa-Python).  Licence GPL-3, as daspr.
.dasp_overrides <- function(env) evalq({

  ## ---- language helpers: the same grids and the same order of labels as in Python ---------------------------------
  # code-point order of group names, independent of the locale
  sort <- function(x, ...) if (is.character(x)) base::sort(x, method = "radix") else base::sort(x, ...)
  # numpy.linspace: from + i * step, last point = to
  seq <- function(from, to, length.out) {
    if (length.out < 2) return(from)
    v <- from + (0:(length.out - 1)) * ((to - from) / (length.out - 1))
    v[length.out] <- to
    v
  }

  ## ---- survey design: every record its own unit (simple), or unit numbers computed once ---------------------------
  .dasp_design0 <- dasp_design
  dasp_design <- function(data = NULL, weight = NULL, strata = NULL, psu = NULL, fpc = NULL) {
    d <- .dasp_design0(data, weight, strata, psu, fpc)
    st <- match(d$strata, unique(d$strata)); ps <- match(d$psu, unique(d$psu))
    key <- (st - 1) * length(unique(ps)) + ps
    d$gid <- match(key, unique(key)); d$sid <- st
    d$simple <- !anyDuplicated(d$gid) && max(st) == 1L
    d
  }
  .subset_design <- function(design, idx) {
    d <- design
    if (is.logical(idx) && length(idx) == design$n && all(idx)) { d$data <- NULL; return(d) }
    d$weight <- design$weight[idx]
    d$n <- length(d$weight)
    d$data <- NULL
    for (k in c("strata", "psu", "gid", "sid")) d[[k]] <- design[[k]][idx]
    if (!is.null(design$fpc)) d$fpc <- design$fpc[idx]
    d
  }
  .svy_df0 <- .svy_df
  .svy_df <- function(design) {
    if (is.null(design$gid)) return(.svy_df0(design))
    if (design$simple) return(max(design$n - 1L, 1L))
    max(length(unique(design$gid)) - length(unique(design$sid)), 1L)
  }
  .svytotal_cov0 <- .svytotal_cov
  .svytotal_cov <- function(design, U) {
    if (is.null(design$gid) || !is.null(design$fpc)) return(.svytotal_cov0(design, U))
    ct <- as.matrix(U) * design$weight
    ct[!is.finite(ct)] <- 0
    dimnames(ct) <- NULL
    one <- function(t) {
      nh <- nrow(t)
      if (nh < 2L) return(0)
      nh / (nh - 1) * crossprod(t - rep(colMeans(t), each = nh))
    }
    V <- matrix(0, ncol(ct), ncol(ct))
    if (design$simple) return(V + one(ct))
    tot <- rowsum(ct, design$gid, reorder = FALSE)
    s <- design$sid[!duplicated(design$gid)]
    for (h in unique(s)) V <- V + one(tot[s == h, , drop = FALSE])
    V
  }
  .svytotal_var0 <- .svytotal_var
  .svytotal_var <- function(design, z) {
    if (is.null(design$gid) || !is.null(design$fpc)) return(.svytotal_var0(design, z))
    ct <- design$weight * z
    ct[!is.finite(ct)] <- 0
    one <- function(t) { nh <- length(t); if (nh < 2L) 0 else nh / (nh - 1) * sum((t - mean(t))^2) }
    if (design$simple) return(one(ct))
    tot <- rowsum(ct, design$gid, reorder = FALSE)[, 1]
    s <- design$sid[!duplicated(design$gid)]
    V <- 0
    for (h in unique(s)) V <- V + one(tot[s == h])
    V
  }
  # ratio with an empty denominator: undefined
  .svyratio_se0 <- .svyratio_se
  .svyratio_se <- function(design, a, b) {
    if (isTRUE(sum(design$weight * b) == 0)) return(list(ratio = NA_real_, se = NA_real_, var = NA_real_))
    .svyratio_se0(design, a, b)
  }
  # rounding can make a zero variance slightly negative
  .delta_var <- function(grad, vcov) {
    v <- sum(grad * (vcov %*% grad))
    if (is.finite(v) && v < 0 && v > -1e-18) 0 else v
  }

  ## ---- weighted quantile and quantile groups -------------------------------------------------------------------------
  # If a cumulated share falls exactly on the percentile (equal weights of a synthetic distribution) the last bit of the sums
  # decides which of two neighbouring records is taken.  Only then the sums are computed as numpy does (double precision,
  # pairwise summation; R uses extended precision), so that R and Python take the same record.
  .np_sum <- function(x) {
    n <- length(x)
    if (n > 128) { m <- n %/% 2; m <- m - m %% 8; return(.np_sum(x[1:m]) + .np_sum(x[(m + 1):n])) }
    s <- 0; k <- 0
    if (n >= 8) {
      k <- n - n %% 8
      r <- x[1:8]
      if (k > 8) for (i in base::seq(9, k, 8)) r <- r + x[i:(i + 7)]
      s <- ((r[1] + r[2]) + (r[3] + r[4])) + ((r[5] + r[6]) + (r[7] + r[8]))
    }
    while (k < n) { k <- k + 1; s <- s + x[k] }
    s
  }
  .np_cumsum <- function(x) { s <- 0; for (i in seq_along(x)) { s <- s + x[i]; x[i] <- s }; x }
  .wtd_quantile <- function(y, w, p) {
    o <- order(y); n <- length(y)
    ww <- w[o]
    cw <- cumsum(ww) / sum(w)
    i <- findInterval(p, cw, left.open = TRUE)
    if (any(abs(cw[pmax(i, 1L)] - p) < 1e-12 | abs(cw[pmin(i + 1L, n)] - p) < 1e-12)) {
      cw <- .np_cumsum(ww) / .np_sum(w)
      i <- findInterval(p, cw, left.open = TRUE)
    }
    y[o[pmin(i + 1L, n)]]
  }
  .quant_groups <- function(rankvar, fw, partition) {
    o <- order(rankvar)
    q <- cumsum(fw[o]) / sum(fw) * partition
    if (any(abs(q - round(q)) < 1e-11 & q < partition - 0.5 & q > 0.5)) q <- .np_cumsum(fw[o]) / .np_sum(fw) * partition
    g <- integer(length(o))
    g[o] <- as.integer(pmin(pmax(ceiling(q), 1), partition))
    g
  }

  ## ---- best transfer: only the poor change the index -------------------------------------------------------------------
  .ogtpr_best <- function(ytr, fw, group, gs, alpha, pline, budget, part) {
    Sall <- sum(fw)
    best <- list(gtrans = 0, ogr = gs[1], dcp = -Inf)
    poor <- pline > ytr
    for (g in gs) {
      sel <- group == g
      sw <- sum(fw[sel]); phig <- sw / Sall
      sel <- which(sel & poor)
      if (!length(sel)) next
      gap <- pline - ytr[sel]; ww <- fw[sel]
      mx <- min(budget / phig, max(gap))
      if (mx <= 0) next
      ra <- seq(0, mx, length.out = part + 1)[-1]
      yy <- ytr[sel]; g0 <- (gap / pline)^alpha
      red <- vapply(ra / phig, function(t)
        if (alpha == 0) sum(ww[yy + t > pline]) else if (alpha == 1) sum(ww * pmin.int(t, gap)) / pline else
          sum(ww * (g0 - ((pline - pmin.int(yy + t, pline)) / pline)^alpha)), 0)
      ftg <- phig * red / sw / ra
      k <- which.max(ftg)
      if (ftg[k] > best$dcp) best <- list(gtrans = ra[k], ogr = g, dcp = ftg[k])
    }
    best
  }

  ## ---- density of the polarization index: kernel only within 9 bandwidths (< 3e-18 outside); y is sorted --------------
  .der_dens_alpha <- function(y, fw, alpha, band = NULL) {
    n <- length(y)
    if (alpha == 0) return(rep(1, n))
    h <- if (is.null(band)) .oph_bw(y, fw, alpha) else band
    u <- y / h
    lo <- findInterval(u - 9, u, left.open = TRUE) + 1L
    hi <- findInterval(u + 9, u)
    f <- numeric(n)
    for (i in seq_len(n)) {
      s <- lo[i]:hi[i]
      f[i] <- sum(fw[s] * exp(-0.5 * (u[i] - u[s])^2))
    }
    (f / (h * sqrt(2 * pi) * sum(fw)))^alpha
  }

  ## ---- correction: mean with the weight of the same record -----------------------------------------------------------
  .dsmdi <- function(xj, fw, rank = NULL, type = "rel") {
    o <- if (is.null(rank)) order(-xj) else order(-rank)
    vr <- cumsum(fw[o])^2
    pk <- (vr - c(0, vr[-length(vr)])) / vr[length(vr)]
    xi <- sum(pk * xj[o])
    mu <- sum(fw * xj) / sum(fw)
    list(est = if (type == "abs") mu - xi else 1 - xi / mu, mu = mu)
  }

  ## ---- correction: indices that divide by the change of poverty are undefined if growth does not change poverty --------
  .est_ipropoor2d0 <- .est_ipropoor2d
  .est_ipropoor2d <- function(y1, y2, hs1, hs2, design, pl, al, type) {
    r <- .est_ipropoor2d0(y1, y2, hs1, hs2, design, pl, al, type)
    ty <- if (al == 0) "not" else type
    w1 <- design$weight * hs1; w2 <- design$weight * hs2
    pla <- pl * (sum(w1 * y1) / sum(w1)) / (sum(w2 * y2) / sum(w2))
    s1 <- .pp_fgt(y1, w1, pl, al, ty); s7 <- .pp_fgt(y1, w1, pla, al, ty)
    if (isTRUE(abs(s1 - s7) <= 1e-9 * abs(s1))) r[4:6, c("est", "se")] <- NA_real_
    r
  }

  ## ---- marginal benefit incidence: closed form instead of lm (no failure with less than 3 or with equal regions) --------
  imbi <- function(benefit, welfare, region, weight = NULL, hsize = NULL, partition = 5, level = 95, conf = "ts") {
    fw <- .full_weight(weight, hsize, length(benefit))$fw
    k <- is.finite(benefit) & is.finite(welfare) & is.finite(fw) & !is.na(region)
    ix <- split(which(k), region[k])
    ix <- ix[sort(names(ix))]
    W <- vapply(ix, function(i) sum(fw[i]), 0)
    X <- vapply(ix, function(i) sum(fw[i] * benefit[i]), 0) / W
    Y <- matrix(NA_real_, length(ix), partition)
    for (r in seq_along(ix)) {
      i <- ix[[r]]
      g <- factor(.quant_groups(welfare[i], fw[i], partition), levels = seq_len(partition))
      Y[r, ] <- as.numeric(tapply(fw[i] * benefit[i], g, sum) / tapply(fw[i], g, sum))
    }
    fit <- function(y) {
      j <- is.finite(y); y <- y[j]; x <- X[j]; w <- W[j]
      x <- x - sum(w * x) / sum(w); y <- y - sum(w * y) / sum(w)
      sxx <- sum(w * x^2)
      if (!isTRUE(sxx > 0) || length(x) < 3) return(c(NA_real_, NA_real_))
      b <- sum(w * x * y) / sxx
      c(b, sqrt(sum(w * (y - b * x)^2) / (length(x) - 2) / sxx))
    }
    r <- apply(Y, 2, fit)
    b <- .diff_ci(r[1, ], r[2, ], max(length(ix) - 2, 1), level, .match_conf(conf))
    m <- matrix(b, ncol = 2)
    new_dasp_result(.result_df(sprintf("%s_%d", .quant_label(partition), seq_len(partition)), r[1, ], r[2, ], m[, 1], m[, 2]),
                    index = "Marginal benefit incidence", meta = list("Method" = "Lanjouw-Ravallion", "Regions" = length(ix)))
  }
  for (f in c(".der_dens_alpha", ".np_cumsum", ".np_sum")) assign(f, compiler::cmpfun(get(f)))
  invisible(NULL)
}, env)
