## -----------------------------------------------------------------------
## multidim.R -- multidimensional poverty / inequality and the ungroup
## utility.  Ports of DASP's imdpov / imoda / imdi / ungroup (Araar &
## Duclos).
##
##   imdpov()  Alkire-Foster (2011) dual-cutoff multidimensional poverty:
##             multidimensional headcount H, average deprivation share A,
##             adjusted headcount M0 = H*A, adjusted gap M1, adjusted
##             severity M2, plus per-dimension contributions to M0.  The
##             union and intersection headcounts are the k -> 0+ and
##             k = sum(weights) special cases.
##   imoda()   MODA-style multiple overlapping deprivation analysis:
##             per-dimension headcounts, the distribution of the number of
##             overlapping deprivations, and union / intersection shares.
##   imdi()    Araar (2009) multidimensional inequality index (the DASP
##             `imdi` aggregator).
##   ungroup() synthesise an individual-level income vector from grouped
##             cumulative population/income shares (DASP ungroup method:
##             a parametric first stage + the Shorrocks-Wan tangent
##             adjustment).
##
## Every standard error reuses the engine's design linearisation exactly
## as the univariate poverty/inequality modules do:
##   `svy: ratio num/hs`  ->  .svyratio_se(design, num, hs)
## with the design weight being the sampling weight and `num`/`hs`
## carrying the household-size factor.
## -----------------------------------------------------------------------

# EXPORTS: imdpov, imoda, imdi, ungroup

## ---- shared prep for a matrix of dimension achievements -----------------
## Drops rows with any non-finite achievement / weight / hsize (and missing
## group), keeping the design in sync.  Returns X (n x D), hsize, sampling
## design and the group vector.
.prep_multi <- function(X, weight, hsize, design, group = NULL) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  n <- nrow(X)
  fwl <- .full_weight(weight, hsize, n)
  design <- .resolve_design(design, fwl$weight, n)

  keep <- is.finite(fwl$weight) & is.finite(fwl$hsize) &
    apply(X, 1L, function(r) all(is.finite(r)))
  if (!is.null(group)) keep <- keep & !is.na(group)

  list(
    X = X[keep, , drop = FALSE],
    hsize = fwl$hsize[keep],
    weight = fwl$weight[keep],
    design = .subset_design(design, keep),
    group = if (is.null(group)) NULL else group[keep],
    keep = keep
  )
}

## ===================== Alkire-Foster multidimensional poverty ============

## Deprivation matrix and normalised deprivation gaps.
##   deprived_{ij} = 1 if x_{ij} < z_j              (DASP: pl_j > x_{ij})
##   gap_{ij}      = ((z_j - x_{ij}) / z_j)_+       (0 where not deprived)
.af_pieces <- function(X, cutoffs) {
  n <- nrow(X); D <- ncol(X)
  Z <- matrix(cutoffs, n, D, byrow = TRUE)
  dep <- (X < Z) * 1
  gap <- (Z - X) / Z
  gap[gap < 0] <- 0
  gap[!is.finite(gap)] <- 0
  list(dep = dep, gap = gap)
}

## Core AF estimator for a (possibly group-masked) household-size vector.
## Returns the point estimates and design SEs of H, A, M0, M1, M2 plus the
## per-dimension contributions to M0/M1/M2.  `poor`, `share` etc. are the
## AF quantities computed on the FULL sample; only `hs` is masked to a
## group, exactly as DASP's imdpov_af does.
.est_af <- function(pieces, dweight, k, hs, design) {
  dep <- pieces$dep; gap <- pieces$gap
  D <- ncol(dep)
  swat <- sum(dweight)
  wn <- dweight / swat                       # weights normalised to sum 1

  cshare  <- as.numeric(dep %*% wn)          # A_i : deprivation share in [0,1]
  cshare1 <- as.numeric(gap %*% wn)          # sum_j wn_j g_{ij}
  cshare2 <- as.numeric((gap^2) %*% wn)      # sum_j wn_j g_{ij}^2
  poor    <- as.numeric(cshare * swat >= k - 1e-12)

  num00 <- hs * poor                          # censored headcount identifier
  num0  <- hs * cshare  * poor                # M0 numerator
  num1  <- hs * cshare1 * poor                # M1 numerator
  num2  <- hs * cshare2 * poor                # M2 numerator
  num00[hs == 0] <- 0; num0[hs == 0] <- 0
  num1[hs == 0] <- 0;  num2[hs == 0] <- 0

  H  <- .svyratio_se(design, num00, hs)
  M0 <- .svyratio_se(design, num0,  hs)
  M1 <- .svyratio_se(design, num1,  hs)
  M2 <- .svyratio_se(design, num2,  hs)

  ## A = average deprivation share among the poor = M0 / H (svy: ratio M0/H)
  if (sum(design$weight * num00) > 0) {
    A <- .svyratio_se(design, num0, num00)
  } else {
    A <- list(ratio = NA_real_, se = NA_real_)
  }

  ## per-dimension contribution to M0 (share of dimension j in M0)
  cM0 <- numeric(D); cM0se <- numeric(D)
  denom0 <- sum(design$weight * num0)
  for (j in seq_len(D)) {
    pj <- hs * wn[j] * dep[, j] * poor
    pj[hs == 0] <- 0
    if (denom0 > 0) {
      r <- .svyratio_se(design, pj, num0)
      cM0[j] <- r$ratio; cM0se[j] <- r$se
    } else { cM0[j] <- NA_real_; cM0se[j] <- NA_real_ }
  }

  list(
    est = c(H = H$ratio, A = A$ratio, M0 = M0$ratio, M1 = M1$ratio, M2 = M2$ratio),
    se  = c(H = H$se,    A = A$se,    M0 = M0$se,    M1 = M1$se,    M2 = M2$se),
    contrib = cM0, contrib_se = cM0se
  )
}

#' Alkire-Foster multidimensional poverty (dual-cutoff)
#'
#' Port of DASP `imdpov, index(8)` (Alkire & Foster 2011).  Each dimension
#' has its own deprivation cutoff; a person is identified as poor when the
#' weighted count of their deprivations reaches the cross-dimensional cutoff
#' `k`.  The union (`k` at or below the smallest weight) and intersection
#' (`k = sum(weights)`) identifications are the two limiting cases.
#'
#' @param x        Numeric matrix / data.frame of dimension achievements
#'                 (one column per dimension, one row per household).
#' @param cutoffs  Numeric vector of deprivation cutoffs `z_j`, one per
#'                 column of `x`; a household is deprived in dimension `j`
#'                 when `x[,j] < cutoffs[j]`.
#' @param dweight  Dimension weights (default equal weights).  Internally
#'                 normalised to sum to one; the deprivation share `A_i` is
#'                 the normalised weighted count of a household's
#'                 deprivations.
#' @param k        Cross-dimensional cutoff on the (un-normalised) weighted
#'                 deprivation count.  With equal weights, `k = 1` gives the
#'                 union (deprived in at least one dimension) and
#'                 `k = ncol(x)` the intersection (deprived in all).
#'                 Default `0.5`.
#' @param weight   Sampling weights (vector) or `NULL`.
#' @param hsize    Household size (per-capita expansion) or `NULL`.
#' @param group    Optional grouping variable: results are reported per
#'                 group plus for the whole population.
#' @param design   Optional [dasp_design]; overrides `weight`.
#' @param level    Confidence level (default 95).
#' @param conf     `"ts"` (default), `"lb"` or `"ub"`.
#' @return A `dasp_result`.  The table holds H, A, M0, M1 and M2 (per group
#'   if `group` is supplied); `$contrib` holds the population-level
#'   per-dimension contributions to M0.
#' @export
imdpov <- function(x, cutoffs, dweight = NULL, k = 0.5, weight = NULL,
                   hsize = NULL, group = NULL, design = NULL,
                   level = 95, conf = "ts") {
  conf <- .match_conf(conf)
  X <- as.matrix(x)
  D <- ncol(X)
  if (length(cutoffs) != D)
    stop("`cutoffs` must have one value per column of `x` (", D, ").")
  if (is.null(dweight)) dweight <- rep(1, D)
  if (length(dweight) != D)
    stop("`dweight` must have one value per column of `x` (", D, ").")

  p <- .prep_multi(X, weight, hsize, design, group)
  pieces <- .af_pieces(p$X, cutoffs)

  measures <- c("H", "A", "M0", "M1", "M2")
  mklab <- c(H = "H (headcount)", A = "A (avg. deprivation share)",
             M0 = "M0 (adj. headcount)", M1 = "M1 (adj. gap)",
             M2 = "M2 (adj. severity)")

  mk_rows <- function(hs, prefix) {
    r <- .est_af(pieces, dweight, k, hs, p$design)
    est <- unname(r$est); se <- unname(r$se)
    lb <- ub <- numeric(length(est))
    for (i in seq_along(est)) {
      b <- .ci_bounds(est[i], se[i], p$design, level, conf)
      lb[i] <- b[["lb"]]; ub[i] <- b[["ub"]]
    }
    labs <- if (nzchar(prefix)) paste0(prefix, ": ", mklab[measures]) else mklab[measures]
    list(df = data.frame(label = labs, Estimate = est, STE = se,
                         LB = lb, UB = ub, stringsAsFactors = FALSE),
         contrib = r$contrib, contrib_se = r$contrib_se)
  }

  if (is.null(p$group)) {
    main <- mk_rows(p$hsize, "")
    df <- main$df
  } else {
    gs <- sort(unique(p$group))
    parts <- lapply(gs, function(g) mk_rows(p$hsize * (p$group == g),
                                            as.character(g))$df)
    main <- mk_rows(p$hsize, "Population")
    df <- do.call(rbind, c(parts, list(main$df)))
  }

  dimnames_x <- colnames(X)
  if (is.null(dimnames_x)) dimnames_x <- paste0("Dim", seq_len(D))
  contrib_tab <- .result_df(
    paste0("contrib(M0): ", dimnames_x),
    main$contrib * 100, main$contrib_se * 100, NA_real_, NA_real_)

  res <- new_dasp_result(
    .result_df(df$label, df$Estimate, df$STE, df$LB, df$UB),
    index = "Alkire-Foster MDP",
    meta = list("Method" = "Alkire-Foster (2011)",
                "Dimensions" = D,
                "Cross-dim cutoff (k)" = k),
    extra = list(contrib = contrib_tab, k = k, dimensions = D))
  res
}

## ===================== MODA overlapping deprivation analysis =============

#' Multiple Overlapping Deprivation Analysis (MODA)
#'
#' Port / generalisation of DASP `imoda`.  Reports, with design standard
#' errors, the per-dimension deprivation headcounts, the distribution of
#' the number of overlapping deprivations (share deprived in exactly `j`
#' and in at least `j` dimensions), and the union / intersection shares.
#'
#' @inheritParams imdpov
#' @return A `dasp_result` whose table gives the deprivation shares (in
#'   proportions, not percent) with standard errors.
#' @export
imoda <- function(x, cutoffs, weight = NULL, hsize = NULL, group = NULL,
                  design = NULL, level = 95, conf = "ts") {
  conf <- .match_conf(conf)
  X <- as.matrix(x)
  D <- ncol(X)
  if (length(cutoffs) != D)
    stop("`cutoffs` must have one value per column of `x` (", D, ").")

  p <- .prep_multi(X, weight, hsize, design, group)
  dep <- .af_pieces(p$X, cutoffs)$dep
  cnt <- rowSums(dep)                          # number of deprivations

  dnames <- colnames(X)
  if (is.null(dnames)) dnames <- paste0("Dim", seq_len(D))

  ## build the list of (label, indicator) pairs
  items <- list()
  for (j in seq_len(D))
    items[[length(items) + 1L]] <- list(lab = paste0("Deprived: ", dnames[j]),
                                        ind = dep[, j])
  for (jj in 0:D)
    items[[length(items) + 1L]] <- list(lab = sprintf("Exactly %d dim(s)", jj),
                                        ind = as.numeric(cnt == jj))
  for (jj in 1:D)
    items[[length(items) + 1L]] <- list(lab = sprintf("At least %d dim(s)", jj),
                                        ind = as.numeric(cnt >= jj))
  items[[length(items) + 1L]] <- list(lab = "Union (>= 1 dim)",
                                       ind = as.numeric(cnt >= 1))
  items[[length(items) + 1L]] <- list(lab = "Intersection (all dims)",
                                       ind = as.numeric(cnt >= D))

  mk_share <- function(hs, ind) {
    num <- hs * ind; num[hs == 0] <- 0
    r <- .svyratio_se(p$design, num, hs)
    b <- .ci_bounds(r$ratio, r$se, p$design, level, conf)
    c(est = r$ratio, se = r$se, lb = b[["lb"]], ub = b[["ub"]])
  }

  mk_block <- function(hs, prefix) {
    rows <- lapply(items, function(it) {
      v <- mk_share(hs, it$ind)
      data.frame(label = if (nzchar(prefix)) paste0(prefix, ": ", it$lab) else it$lab,
                 Estimate = v[["est"]], STE = v[["se"]],
                 LB = v[["lb"]], UB = v[["ub"]], stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
  }

  if (is.null(p$group)) {
    df <- mk_block(p$hsize, "")
  } else {
    gs <- sort(unique(p$group))
    parts <- lapply(gs, function(g) mk_block(p$hsize * (p$group == g),
                                             as.character(g)))
    df <- do.call(rbind, c(parts, list(mk_block(p$hsize, "Population"))))
  }

  new_dasp_result(.result_df(df$label, df$Estimate, df$STE, df$LB, df$UB),
                  index = "MODA overlapping deprivation",
                  meta = list("Dimensions" = D))
}

## ===================== Araar (2009) multidimensional inequality ==========

## Single-attribute S-Gini-type index with rho = 2 (port of dsmdi2):
## rank descending by `rank` (or by the attribute itself), form rank weights
## from squared cumulative population shares, and return 1 - xi/mu (relative)
## or mu - xi (absolute).
.dsmdi <- function(xj, fw, rank = NULL, type = "rel") {
  o <- if (is.null(rank)) order(-xj) else order(-rank)
  x <- xj[o]; w <- fw[o]
  vr <- cumsum(w)^2
  n <- length(x)
  pk <- numeric(n)
  pk[1] <- vr[1]
  if (n >= 2) pk[2:n] <- vr[2:n] - vr[1:(n - 1)]
  pk <- pk / vr[n]
  xi <- sum(pk * x)
  mu <- sum(w * xj) / sum(fw)
  est <- if (type == "abs") mu - xi else 1 - xi / mu
  list(est = est, mu = mu)
}

#' Multidimensional inequality index (Araar 2009)
#'
#' Port of DASP `imdi`.  For each dimension `j` the index combines the
#' inequality of the dimension ranked by itself (a single-attribute Gini)
#' and its concentration when ranked by the total of all dimensions:
#' `share_j * [lambda_j * G(x_j) + (1 - lambda_j) * C(x_j, total)]`, summed
#' over dimensions.  DASP does not attach a standard error to this index, so
#' the point estimate is reported (STE left as `NA`) together with the
#' per-dimension relative contributions.
#'
#' @inheritParams imdpov
#' @param x       Numeric matrix / data.frame of dimension achievements.
#' @param lambda  Weight on the own-rank component, either a scalar applied
#'                to every dimension (default 0.5) or a vector of length
#'                `ncol(x)`.
#' @param ishare  If `TRUE`, weight each dimension by its mean share of the
#'                total (income-share weights) instead of equal `1/D` shares.
#' @param type    `"rel"` (relative, default) or `"abs"` (absolute).
#' @return A `dasp_result`; `$contrib` holds the per-dimension relative
#'   contributions (in percent).
#' @export
imdi <- function(x, lambda = 0.5, ishare = FALSE, type = c("rel", "abs"),
                 weight = NULL, hsize = NULL, group = NULL, design = NULL,
                 level = 95, conf = "ts") {
  type <- match.arg(type)
  X <- as.matrix(x)
  D <- ncol(X)
  if (length(lambda) == 1L) lambda <- rep(lambda, D)
  if (length(lambda) != D) stop("`lambda` must be length 1 or ncol(x).")

  p <- .prep_multi(X, weight, hsize, design, group)
  Xm <- p$X
  fw_all <- p$weight * p$hsize
  total <- rowSums(Xm)

  core <- function(fw) {
    mut <- sum(fw * total) / sum(fw)
    est <- 0; contrib <- numeric(D)
    for (j in seq_len(D)) {
      ish <- if (ishare) (sum(fw * Xm[, j]) / sum(fw)) / mut else 1 / D
      e1 <- lambda[j]       * .dsmdi(Xm[, j], fw, rank = NULL,  type = type)$est
      e2 <- (1 - lambda[j]) * .dsmdi(Xm[, j], fw, rank = total, type = type)$est
      contrib[j] <- ish * (e1 + e2)
      est <- est + contrib[j]
    }
    list(est = est, contrib = contrib)
  }

  dnames <- colnames(X)
  if (is.null(dnames)) dnames <- paste0("Dim", seq_len(D))

  if (is.null(p$group)) {
    r <- core(fw_all)
    df <- data.frame(label = "MDI (population)", Estimate = r$est,
                     STE = NA_real_, LB = NA_real_, UB = NA_real_,
                     stringsAsFactors = FALSE)
    contrib <- r$contrib
  } else {
    gs <- sort(unique(p$group))
    rows <- list(); contrib <- NULL
    for (g in gs) {
      r <- core(fw_all * (p$group == g))
      rows[[length(rows) + 1L]] <- data.frame(
        label = as.character(g), Estimate = r$est,
        STE = NA_real_, LB = NA_real_, UB = NA_real_, stringsAsFactors = FALSE)
    }
    rp <- core(fw_all)
    rows[[length(rows) + 1L]] <- data.frame(
      label = "Population", Estimate = rp$est,
      STE = NA_real_, LB = NA_real_, UB = NA_real_, stringsAsFactors = FALSE)
    df <- do.call(rbind, rows)
    contrib <- rp$contrib
  }

  contrib_tab <- .result_df(paste0("contrib: ", dnames),
                            contrib / sum(contrib) * 100,
                            NA_real_, NA_real_, NA_real_)

  new_dasp_result(.result_df(df$label, df$Estimate, df$STE, df$LB, df$UB),
                  index = if (type == "abs") "MDI (absolute)" else "MDI",
                  meta = list("Dimensions" = D,
                              "Share weighting" = if (ishare) "income share" else "equal"),
                  extra = list(contrib = contrib_tab))
}

## ===================== ungroup ==========================================

## Cumulative-distribution grid (port of _cumdis) with optional bottom/top
## tails.  Returns per synthetic-observation cumulative population share
## (perc), midpoint percentile (Fmid) and weight (w).
.ungroup_grid <- function(nobs, pbot = 0, ptop = 0, bnobs = 0, tnobs = 0) {
  perc <- numeric(nobs); w <- numeric(nobs); Fmid <- numeric(nobs)
  mnobs <- nobs - bnobs - tnobs
  pathm <- (1 - pbot - ptop) / mnobs

  if (pbot != 0 && bnobs != 0) {
    trbobs <- pbot / (1 - pbot - ptop) * mnobs
    pathb <- pathm * (trbobs / bnobs)
    idx <- seq_len(bnobs)
    perc[idx] <- idx * pathb
    w[idx] <- pathb
    Fmid[idx] <- perc[idx] - 0.5 * pathb
  }
  bm <- bnobs + 1L; em <- bnobs + mnobs
  idx <- bm:em
  perc[idx] <- pbot + (seq_along(idx)) * pathm
  w[idx] <- pathm
  Fmid[idx] <- perc[idx] - 0.5 * pathm

  if (ptop != 0 && tnobs != 0) {
    trtobs <- ptop / (1 - pbot - ptop) * mnobs
    patht <- pathm * (trtobs / tnobs)
    bt <- nobs - tnobs + 1L; et <- nobs
    idx <- bt:et
    perc[idx] <- (1 - ptop) + (seq_along(idx)) * patht
    w[idx] <- patht
    Fmid[idx] <- perc[idx] - 0.5 * patht
  }
  list(perc = perc, Fmid = Fmid, w = w)
}

## Initial parametric income draws on the midpoint-percentile grid (port of
## _inidis).  `p`, `L` are the cumulative population / income shares.
.ungroup_initial <- function(p, L, Fmid, w, dist) {
  nclass <- length(p)
  n1 <- nclass - 1L
  if (dist == "lnorm") {
    sig <- mean(stats::qnorm(p[1:n1]) - stats::qnorm(L[1:n1]))
    y <- exp(stats::qnorm(Fmid) * sig)
  } else if (dist == "norm") {
    sig <- mean(stats::qnorm(p[1:n1]) - stats::qnorm(L[1:n1]))
    y <- stats::qnorm(Fmid) * sig
    y <- y + abs(min(y))
  } else if (dist == "unif") {
    y <- Fmid
  } else if (dist == "gqlc") {
    ## generalized quadratic Lorenz curve
    dep <- L * (1 - L)
    aa <- p^2 - L; bb <- L * (p - 1); cc <- p - L
    fit <- stats::lm.fit(cbind(aa, bb, cc), dep)
    cf <- fit$coefficients
    a <- cf[1]; b <- cf[2]; cq <- cf[3]
    e <- a + b + cq + 1
    m <- b^2 - 4 * a
    nn <- -2 * b * e - 4 * cq
    y <- -b / 2 - (2 * m * Fmid + nn) /
      (4 * (m * Fmid^2 + nn * Fmid + e^2)^0.5)
    if (any(!is.finite(y)))
      stop("gqlc distribution inconsistent with the aggregated data; try dist='lnorm'.")
  } else if (dist == "belc") {
    ## Beta Lorenz curve
    dep <- log(p - L); gg <- log(p); dd <- log(1 - p)
    ok <- is.finite(dep) & is.finite(gg) & is.finite(dd)
    fit <- stats::lm.fit(cbind(1, gg[ok], dd[ok]), dep[ok])
    cf <- fit$coefficients
    gam <- cf[2]; del <- cf[3]; tet <- exp(cf[1])
    y <- 1 - tet * Fmid^gam * (1 - Fmid)^del * (gam / Fmid - del / (1 - Fmid))
    if (any(!is.finite(y)))
      stop("belc distribution inconsistent with the aggregated data; try dist='lnorm'.")
  } else {
    stop("Unsupported `dist`: ", dist,
         " (supported: lnorm, norm, unif, gqlc, belc).")
  }
  y / (sum(w * y) / sum(w))                    # normalise to weighted mean 1
}

## Shorrocks-Wan two-step tangent adjustment (port of _expadj): rescale the
## parametric draws so each class mean matches the true class mean trueMu.
.ungroup_adjust <- function(y, group, tmuk, w) {
  nclass <- max(group); nclass_1 <- nclass - 1L
  ge_muk <- numeric(nclass); trueMu <- numeric(nclass)
  for (i in seq_len(nclass)) {
    gi <- group == i
    ge_muk[i] <- sum(w[gi] * y[gi]) / sum(w[gi])
    trueMu[i] <- sum(w[gi] * tmuk[gi]) / sum(w[gi])
  }

  ## first adjustment
  ya1 <- numeric(length(y))
  bot <- y < ge_muk[1]
  ya1[bot] <- (trueMu[1] / ge_muk[1]) * y[bot]
  for (i in seq_len(nclass_1)) {
    mid <- y >= ge_muk[i] & y < ge_muk[i + 1]
    tang <- (trueMu[i + 1] - trueMu[i]) / (ge_muk[i + 1] - ge_muk[i])
    ya1[mid] <- trueMu[i] + tang * (y[mid] - ge_muk[i])
  }
  top <- y >= ge_muk[nclass]
  ya1[top] <- (trueMu[nclass] / ge_muk[nclass]) * y[top]

  ## second adjustment
  ck <- numeric(nclass); ck[1] <- 0
  Ad1Mu <- numeric(nclass)
  for (i in seq_len(nclass)) {
    gi <- group == i
    Ad1Mu[i] <- sum(w[gi] * ya1[gi]) / sum(w[gi])
  }
  if (nclass >= 2) for (i in 2:nclass) {
    mx <- max(ya1[group == (i - 1)])
    mn <- min(ya1[group == i])
    ck[i] <- 0.5 * (mx + mn)
  }

  ya2 <- numeric(length(y))
  for (i in seq_len(nclass)) {
    gi <- group == i
    if (trueMu[i] > Ad1Mu[i] && i < nclass) {
      tang2 <- (ck[i + 1] - trueMu[i]) / (ck[i + 1] - Ad1Mu[i])
      ya2[gi] <- ck[i + 1] - tang2 * (ck[i + 1] - ya1[gi])
    } else {
      tang2 <- (trueMu[i] - ck[i]) / (Ad1Mu[i] - ck[i])
      ya2[gi] <- ck[i] + tang2 * (ya1[gi] - ck[i])
    }
  }
  ya2 / (sum(w * ya2) / sum(w))
}

#' Ungroup grouped income data into a synthetic individual-level vector
#'
#' Port of DASP `ungroup`.  From grouped data given as cumulative population
#' shares `p` and cumulative income shares `L` (e.g. from a distribution
#' table of quantile groups), synthesise an individual-level income vector
#' of `nobs` observations.  A parametric distribution is fitted to the
#' grouped Lorenz points (default log-normal) and, when `adjust = TRUE`, the
#' draws are rescaled with the Shorrocks-Wan tangent procedure so that every
#' class mean is reproduced exactly.  The returned income is normalised to a
#' mean of one (inequality measures such as [igini] are scale invariant).
#'
#' @param p       Cumulative population shares (strictly increasing, last
#'                value 1), one per group.  Values may be given in \[0,1\] or
#'                as percentages; percentages are detected and rescaled.
#' @param L       Cumulative income (or expenditure) shares, one per group,
#'                same length as `p`; rescaled so the last value is 1.
#' @param nobs    Number of synthetic observations to generate (default
#'                1000).
#' @param dist    Parametric first stage: `"lnorm"` (default), `"norm"`,
#'                `"unif"`, `"gqlc"` (generalised quadratic Lorenz curve) or
#'                `"belc"` (Beta Lorenz curve).
#' @param adjust  If `TRUE` (default) apply the Shorrocks-Wan class-mean
#'                adjustment.
#' @param pbot,ptop,bnobs,tnobs Optional bottom/top tail refinement (percent
#'   of population in the bottom/top tail and number of observations to place
#'   there), matching DASP's `pbot/ptop/bnobs/tnobs`.  Defaults place a
#'   uniform grid over the whole distribution.
#' @return A list with `y` (the synthetic income vector, mean 1) and
#'   `weight` (the corresponding sampling weights, summing to 1).
#' @export
ungroup <- function(p, L, nobs = 1000, dist = "lnorm", adjust = TRUE,
                    pbot = 0, ptop = 0, bnobs = 0, tnobs = 0) {
  p <- as.numeric(p); L <- as.numeric(L)
  ok <- is.finite(p) & is.finite(L) & p != 0 & L > 0
  p <- p[ok]; L <- L[ok]
  o <- order(p); p <- p[o]; L <- L[o]
  ## accept percentages
  if (max(p) > 1.5) p <- p / 100
  if (max(L) > 1.5) L <- L / 100
  L <- L / L[length(L)]
  nclass <- length(p)
  if (nclass < 2L) stop("Need at least two grouped points.")
  if (any(diff(L) < 0))
    stop("Income shares must increase with the cumulative population shares.")
  pbot <- pbot / 100; ptop <- ptop / 100

  grid <- .ungroup_grid(nobs, pbot, ptop, bnobs, tnobs)
  perc <- grid$perc; Fmid <- grid$Fmid; w <- grid$w

  ## true (relative) class means
  trueMu_k <- numeric(nclass)
  trueMu_k[1] <- L[1] / p[1]
  if (nclass >= 2)
    trueMu_k[2:nclass] <- (L[2:nclass] - L[1:(nclass - 1)]) /
      (p[2:nclass] - p[1:(nclass - 1)])

  ## assign each synthetic obs to its class (DASP's single-step increment)
  group <- integer(nobs); gr <- 1L
  for (i in seq_len(nobs)) {
    if (perc[i] > p[gr] && gr < nclass) gr <- gr + 1L
    group[i] <- gr
  }
  tmuk <- trueMu_k[group]

  y <- .ungroup_initial(p, L, Fmid, w, dist)
  if (adjust) y <- .ungroup_adjust(y, group, tmuk, w)

  list(y = as.numeric(y), weight = w / sum(w))
}
