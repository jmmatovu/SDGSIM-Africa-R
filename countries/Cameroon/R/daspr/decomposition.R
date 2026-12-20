## -----------------------------------------------------------------------
## decomposition.R -- distributive decompositions.
##   dfgt_group     FGT poverty decomposition by population subgroups
##   dentropy_group Generalized-entropy decomposition (within / between)
##   dgini_group    Gini decomposition by subgroups (within/between/overlap)
##   dgini_source   Gini decomposition by income sources (Rao / Lerman-Yitzhaki)
##   dtcpov         transient / chronic FGT poverty decomposition
##
## Ports of DASP's dfgtg / dentropyg / diginig / diginisr(+dsginis) / dtcpov
## (Araar & Duclos).  Point estimates follow the .ado formulas exactly; the
## standard errors reproduce DASP's linearized (delta-method / svy:ratio)
## variances through the daspr survey engine.
## -----------------------------------------------------------------------

# EXPORTS: dfgt_group, dentropy_group, dgini_group, dgini_source, dtcpov
# S3METHODS: print.dasp_decomp

## ---- decomposition result container + printer ---------------------------
## A decomposition table carries several metric columns (one row per group /
## component).  We reuse the dasp_result machinery for storage but give it a
## dedicated printer so the multi-column layout stays readable.
new_dasp_decomp <- function(table, index = NULL, meta = list()) {
  structure(list(table = table, index = index, meta = meta),
            class = c("dasp_decomp", "dasp_result"))
}

#' @export
print.dasp_decomp <- function(x, digits = 6, ...) {
  if (!is.null(x$index))
    cat(sprintf("\nDecomposition of :  %s\n", x$index))
  for (nm in names(x$meta)) {
    val <- x$meta[[nm]]
    if (!is.null(val) && !identical(val, ""))
      cat(sprintf("%-18s:  %s\n", nm, format(val)))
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

## Weighted group means of y (per-observation: the mean of the observation's
## own group).  weights = fw (= sampling weight * household size).
.group_means <- function(y, fw, group) {
  gs <- sort(unique(group))
  muk <- numeric(length(y))
  for (g in gs) {
    idx <- group == g
    muk[idx] <- sum(fw[idx] * y[idx]) / sum(fw[idx])
  }
  muk
}

## -----------------------------------------------------------------------
## Gini / concentration linearization (companion of inequality.R::.est_gini)
## Returns the point estimate, the linearized SE, and -- crucially -- the
## per-observation influence vectors (vec_a, vec_b) in the ranked order,
## together with the reordered design and the ordering, so the contribution
## terms (products of several such ratios) can be linearized jointly with the
## delta method, exactly as DASP's `svy: mean ... ; nlcom` does.
## -----------------------------------------------------------------------
.gini_vec <- function(y, hs, design, rank = NULL, type = "rel") {
  sw <- design$weight
  o  <- if (is.null(rank)) order(y) else order(rank)
  y2 <- y[o]; hs2 <- hs[o]; sw2 <- sw[o]
  d2 <- .subset_design(design, o)

  fw <- hs2 * sw2
  W  <- sum(fw)
  smw  <- cumsum(fw)
  smwy <- cumsum(y2 * fw)
  mu   <- smwy[length(smwy)] / W
  l1smwy <- c(0, smwy[-length(smwy)])

  ca <- mu + y2 * ((1 / W) * (2 * smw - fw) - 1) - (1 / W) * (2 * l1smwy + fw * y2)
  xi <- sum(fw * ca) / W
  gini <- if (type == "abs") xi / 2 else xi / (2 * mu)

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
  list(est = gini, se = sr$se, vec_a = vec_a, vec_b = vec_b,
       o = o, design = d2, mu = mu)
}

## ===================== FGT decomposition by groups =======================

#' FGT poverty decomposition by population subgroups
#'
#' Ports DASP's \code{dfgtg}.  For every subgroup the function reports the
#' group FGT index, the group population share, and its absolute and relative
#' (percentage) contributions to total poverty, each with a linearized SE.
#' The absolute contributions sum to the total FGT index; the relative
#' contributions sum to 100.
#'
#' @param x      Numeric vector (income / consumption).
#' @param group  Grouping variable (required).
#' @param pline  Poverty line (scalar).
#' @param alpha  FGT parameter: 0 = headcount, 1 = gap, 2 = severity, ...
#' @param weight Sampling weights or \code{NULL}.
#' @param hsize  Household size (per-capita weighting) or \code{NULL}.
#' @param type   \code{"nor"} normalized (default) or \code{"abs"}.
#' @param design Optional [dasp_design]; overrides \code{weight}.
#' @param level  Confidence level (default 95).
#' @param conf   \code{"ts"}, \code{"lb"} or \code{"ub"}.
#' @return A \code{dasp_decomp} object.
#' @export
dfgt_group <- function(x, group, pline, alpha = 0, weight = NULL, hsize = NULL,
                       type = c("nor", "abs"), design = NULL, level = 95,
                       conf = "ts") {
  type <- match.arg(type)
  if (missing(group) || is.null(group)) stop("`group` is required.")
  if (missing(pline) || is.null(pline)) stop("`pline` is required.")
  conf <- .match_conf(conf)
  p <- .prep(x, weight, hsize, design, group)
  y <- p$y; hs <- p$hsize; d <- p$design; grp <- p$group

  gapnorm <- function(yy) {
    if (alpha == 0) return(as.numeric(pline > yy))
    g <- ifelse(pline > yy, (pline - yy)^alpha, 0)
    if (type == "nor") g <- g / pline^alpha
    g
  }
  gv <- gapnorm(y)
  num_full <- hs * gv                       # normalized poverty gap mass (all)

  gs <- sort(unique(grp))
  labs <- as.character(gs)
  rows <- list()
  for (i in seq_along(gs)) {
    ind <- as.numeric(grp == gs[i])
    hs_k  <- hs * ind
    num_k <- num_full * ind

    r_fgt   <- .svyratio_se(d, num_k, hs_k)          # group FGT
    r_share <- .svyratio_se(d, hs_k, hs)             # population share
    r_abs   <- .svyratio_se(d, num_k, hs)            # absolute contribution
    r_rel   <- .svyratio_se(d, num_k, num_full)      # relative contribution
    rows[[i]] <- data.frame(
      label = labs[i],
      FGT = r_fgt$ratio, FGT_SE = r_fgt$se,
      Pop.Share = r_share$ratio, Share_SE = r_share$se,
      Abs.Contr = r_abs$ratio, Abs_SE = r_abs$se,
      `Rel.Contr%` = 100 * r_rel$ratio, Rel_SE = 100 * r_rel$se,
      check.names = FALSE, stringsAsFactors = FALSE)
  }
  r_tot <- .svyratio_se(d, num_full, hs)
  rows[[length(gs) + 1]] <- data.frame(
    label = "Population",
    FGT = r_tot$ratio, FGT_SE = r_tot$se,
    Pop.Share = 1, Share_SE = 0,
    Abs.Contr = r_tot$ratio, Abs_SE = r_tot$se,
    `Rel.Contr%` = 100, Rel_SE = 0,
    check.names = FALSE, stringsAsFactors = FALSE)

  df <- do.call(rbind, rows)
  rn <- df$label; df$label <- NULL
  rownames(df) <- rn
  idx <- sprintf("FGT(alpha=%g)", alpha)
  new_dasp_decomp(df, index = paste("FGT poverty by groups -", idx),
                  meta = list("Parameter (alpha)" = alpha,
                              "Normalization" = type,
                              "Poverty line" = format(pline)))
}

## ============== Generalized-entropy decomposition by groups ==============

## Within/between influence-variable SEs (port of entropybw).  Returns the
## linearized SEs of the within and between totals.  hs = household size,
## sw = sampling weight, mu = overall weighted mean, muk = per-obs group mean.
.entropy_bw_se <- function(y, muk, hs, design, theta) {
  fw <- hs * design$weight
  mu <- sum(fw * y) / sum(fw)
  wm <- function(v) sum(fw * v) / sum(fw)      # fw-weighted mean

  if (theta == 0) {
    a_in <- log(mu / muk) - (1 / muk) * (y - muk) + (1 / mu) * (y - mu)
    d_in <- log(mu / y)  + (1 / mu) * (y - mu)
    vec_a <- hs * a_in                # between
    vec_c <- hs * (d_in - a_in)       # within
    sbet <- .svyratio_se(design, vec_a, hs)$se
    swit <- .svyratio_se(design, vec_c, hs)$se
  } else if (theta == 1) {
    gra1 <- wm(-(1 / muk) * (y / mu))
    gra2 <- wm(-(y / mu^2) * log(y / muk))
    gra3 <- wm(-(y / mu^2) * log(y / mu) - (1 / mu) * (y / mu))
    a_in <- (y / mu) * log(y / muk) + gra1 * (y - muk) + gra2 * (y - mu)  # within
    c_in <- (y / mu) * log(y / mu)  + gra3 * (y - mu)                     # total
    vec_a <- hs * a_in
    vec_c <- hs * (c_in - a_in)       # between = total - within
    swit <- .svyratio_se(design, vec_a, hs)$se
    sbet <- .svyratio_se(design, vec_c, hs)$se
  } else {
    cf   <- 1 / (theta * (theta - 1))
    gra1 <- theta * muk^(theta - 1) / mu^theta
    gra2 <- wm(-theta * mu^(-theta - 1) * muk^theta)
    gra3 <- wm(-theta * mu^(-theta - 1) * y^theta)
    a_in <- cf * (muk^theta / mu^theta - 1 + gra1 * (y - muk) + gra2 * (y - mu)) # between
    c_in <- cf * (y^theta   / mu^theta - 1 + gra3 * (y - mu))                    # total
    vec_a <- hs * a_in
    vec_c <- hs * (c_in - a_in)       # within = total - between
    sbet <- .svyratio_se(design, vec_a, hs)$se
    swit <- .svyratio_se(design, vec_c, hs)$se
  }
  list(within_se = swit, between_se = sbet)
}

#' Generalized-entropy inequality decomposition by subgroups
#'
#' Ports DASP's \code{dentropyg}.  Decomposes the generalized-entropy index
#' \eqn{GE(\theta)} into a within-group component
#' \eqn{\sum_k \phi_k (\mu_k/\mu)^\theta GE_k} and a between-group component
#' \eqn{GE(\theta)} evaluated on the group means.  The two components add up to
#' the total index (to machine precision).  Per group the group index, its
#' population share \eqn{\phi_k}, the factor \eqn{(\mu_k/\mu)^\theta}, and the
#' absolute and relative (percentage) contributions to the within component are
#' reported, each with a linearized SE where DASP provides one.
#'
#' @param x      Numeric vector (positive incomes).
#' @param group  Grouping variable (required).
#' @param theta  Entropy parameter (default 0 = mean log deviation).
#' @param weight,hsize,design,level,conf See [dfgt_group].
#' @return A \code{dasp_decomp} object.
#' @export
dentropy_group <- function(x, group, theta = 0, weight = NULL, hsize = NULL,
                           design = NULL, level = 95, conf = "ts") {
  if (missing(group) || is.null(group)) stop("`group` is required.")
  conf <- .match_conf(conf)
  x <- .pos_only(x, "entropy")
  p <- .prep(x, weight, hsize, design, group)
  y <- p$y; hs <- p$hsize; d <- p$design; grp <- p$group; fw <- p$fw

  ## total index (population)
  tot <- .est_entropy(y, hs, d, theta = theta)
  ## build the 6 survey-mean influence columns (phs = full hsize, hs_k masked)
  cols_for <- function(hs_k) {
    if (theta == 0)      cbind(hs_k * y, hs_k, hs_k * log(y),
                               hs * y, hs, hs * log(y))
    else if (theta == 1) cbind(hs_k * y, hs_k, hs_k * y * log(y),
                               hs * y, hs, hs * y * log(y))
    else                 cbind(hs_k * y, hs_k, hs_k * y^theta,
                               hs * y, hs, hs * y^theta)
  }
  g_abs <- function(m) {           # absolute contribution phi_k*(mu_k/mu)^t*I_k
    muk <- m[1] / m[2]; mu <- m[4] / m[5]
    Ik <- if (theta == 0)      log(muk) - m[3] / m[2]
          else if (theta == 1) m[3] / m[1] - log(muk)
          else 1 / (theta * (theta - 1)) * ((m[3] / m[2]) * (m[2] / m[1])^theta - 1)
    phi <- m[2] / m[5]
    fac <- if (theta == 0) 1 else (muk / mu)^theta
    Ik * phi * fac
  }
  g_tot <- function(m) {           # total index from the full-pop means
    mu <- m[4] / m[5]
    if (theta == 0)      log(mu) - m[6] / m[5]
    else if (theta == 1) m[6] / m[4] - log(mu)
    else 1 / (theta * (theta - 1)) * ((m[6] / m[5]) * (m[5] / m[4])^theta - 1)
  }

  gs <- sort(unique(grp)); labs <- as.character(gs)
  rows <- list(); acon <- 0; rcon <- 0
  for (i in seq_along(gs)) {
    ind <- as.numeric(grp == gs[i]); hs_k <- hs * ind
    Ik    <- .est_entropy(y, hs_k, d, theta = theta)          # group index
    share <- .svyratio_se(d, hs_k, hs)                        # phi_k
    Z <- cols_for(hs_k); Z[hs_k == 0, 1:3] <- 0
    fac   <- .svyfun_se(d, Z, function(m) {
               mu <- m[4] / m[5]; muk <- m[1] / m[2]
               if (theta == 0) 1 else (muk / mu)^theta })     # (mu_k/mu)^theta
    absc  <- .svyfun_se(d, Z, g_abs)
    relc  <- .svyfun_se(d, Z, function(m) g_abs(m) / g_tot(m))
    acon <- acon + absc$est; rcon <- rcon + relc$est
    rows[[i]] <- data.frame(
      label = labs[i], Entropy = Ik$est, Ent_SE = Ik$se,
      Pop.Share = share$ratio, Share_SE = share$se,
      `(muk/mu)^t` = fac$est, Fac_SE = fac$se,
      Abs.Contr = absc$est, Abs_SE = absc$se,
      `Rel.Contr%` = 100 * relc$est, Rel_SE = 100 * relc$se,
      check.names = FALSE, stringsAsFactors = FALSE)
  }

  ## within / between / population summary rows
  muk_vec <- .group_means(y, fw, grp)
  betw <- .est_entropy(muk_vec, hs, d, theta = theta)
  bw   <- .entropy_bw_se(y, muk_vec, hs, d, theta)
  na6 <- function(lab, est, se, absc, abs_se, rel, rel_se)
    data.frame(label = lab, Entropy = est, Ent_SE = se,
               Pop.Share = NA_real_, Share_SE = NA_real_,
               `(muk/mu)^t` = NA_real_, Fac_SE = NA_real_,
               Abs.Contr = absc, Abs_SE = abs_se,
               `Rel.Contr%` = rel, Rel_SE = rel_se,
               check.names = FALSE, stringsAsFactors = FALSE)
  rows[[length(gs) + 1]] <- na6("Within",  NA, NA, acon, bw$within_se,
                                100 * rcon, NA)
  rows[[length(gs) + 2]] <- na6("Between", betw$est, betw$se, betw$est,
                                bw$between_se, 100 * betw$est / tot$est, NA)
  rows[[length(gs) + 3]] <- data.frame(
    label = "Population", Entropy = tot$est, Ent_SE = tot$se,
    Pop.Share = 1, Share_SE = 0, `(muk/mu)^t` = NA_real_, Fac_SE = NA_real_,
    Abs.Contr = tot$est, Abs_SE = tot$se, `Rel.Contr%` = 100, Rel_SE = 0,
    check.names = FALSE, stringsAsFactors = FALSE)

  df <- do.call(rbind, rows); rn <- df$label; df$label <- NULL
  rownames(df) <- rn
  new_dasp_decomp(df, index = "Generalized entropy by groups",
                  meta = list("Parameter (theta)" = theta,
                              "Within (sum)" = format(acon),
                              "Between" = format(betw$est),
                              "Total" = format(tot$est)))
}

## ===================== Gini decomposition by groups ======================

#' Gini decomposition by population subgroups
#'
#' Ports DASP's \code{diginig}.  Splits the Gini index into within-group,
#' between-group and overlap (residual) components.  For each subgroup the
#' group Gini, population share, income share, and absolute / relative
#' (percentage) contributions are reported.  The within component is the sum of
#' the group absolute contributions \eqn{G_k \phi_k s_k}; the between component
#' is the Gini of the group means; the overlap is the residual, so
#' within + between + overlap = total Gini by construction.
#'
#' @param x      Numeric vector (income).
#' @param group  Grouping variable (required).
#' @param type   \code{"rel"} (default) or \code{"abs"} (absolute Gini).
#' @param weight,hsize,design,level,conf See [dfgt_group].
#' @return A \code{dasp_decomp} object.
#' @export
dgini_group <- function(x, group, type = c("rel", "abs"), weight = NULL,
                        hsize = NULL, design = NULL, level = 95, conf = "ts") {
  type <- match.arg(type)
  if (missing(group) || is.null(group)) stop("`group` is required.")
  conf <- .match_conf(conf)
  p <- .prep(x, weight, hsize, design, group)
  y <- p$y; hs <- p$hsize; d <- p$design; grp <- p$group; fw <- p$fw

  Gtot <- .gini_vec(y, hs, d, type = type)      # total Gini + SE
  gs <- sort(unique(grp)); labs <- as.character(gs)
  rows <- list(); acon <- 0
  for (i in seq_along(gs)) {
    ind <- as.numeric(grp == gs[i]); hs_k <- hs * ind
    Gk    <- .gini_vec(y, hs_k, d, type = type)             # within-group Gini
    share <- .svyratio_se(d, hs_k, hs)                      # population share
    incsh <- .svyratio_se(d, hs_k * y, hs * y)              # income share
    ## absolute contribution G_k * phi_k * s_k, jointly linearized
    o <- Gk$o
    ## vec_a is group-masked (already zeroed where hs_k==0 inside .gini_vec);
    ## the population/income-share columns must stay full (DASP vec_aa, vec_bb).
    Z <- cbind(Gk$vec_a, hs_k[o], hs[o], (hs * y)[o])
    absc <- .svyfun_se(Gk$design, Z,
                       function(m) 0.5 * m[1] * m[2] / (m[3] * m[4]))
    acon <- acon + absc$est
    rel_pt <- absc$est / Gtot$est
    rows[[i]] <- data.frame(
      label = labs[i], Gini = Gk$est, Gini_SE = Gk$se,
      Pop.Share = share$ratio, Share_SE = share$se,
      Inc.Share = incsh$ratio, IncSh_SE = incsh$se,
      Abs.Contr = absc$est, Abs_SE = absc$se,
      `Rel.Contr%` = 100 * rel_pt, Rel_SE = 100 * absc$se / Gtot$est,
      check.names = FALSE, stringsAsFactors = FALSE)
  }
  muk_vec <- .group_means(y, fw, grp)
  betw <- .gini_vec(muk_vec, hs, d, type = type)            # between component
  overlap <- Gtot$est - betw$est - acon
  na_row <- function(lab, absc, rel)
    data.frame(label = lab, Gini = NA_real_, Gini_SE = NA_real_,
               Pop.Share = NA_real_, Share_SE = NA_real_,
               Inc.Share = NA_real_, IncSh_SE = NA_real_,
               Abs.Contr = absc, Abs_SE = NA_real_,
               `Rel.Contr%` = rel, Rel_SE = NA_real_,
               check.names = FALSE, stringsAsFactors = FALSE)
  rows[[length(gs) + 1]] <- na_row("Within",  acon,        100 * acon / Gtot$est)
  rows[[length(gs) + 2]] <- na_row("Between", betw$est,    100 * betw$est / Gtot$est)
  rows[[length(gs) + 3]] <- na_row("Overlap", overlap,     100 * overlap / Gtot$est)
  rows[[length(gs) + 4]] <- data.frame(
    label = "Population", Gini = Gtot$est, Gini_SE = Gtot$se,
    Pop.Share = 1, Share_SE = 0, Inc.Share = 1, IncSh_SE = 0,
    Abs.Contr = Gtot$est, Abs_SE = Gtot$se, `Rel.Contr%` = 100, Rel_SE = 0,
    check.names = FALSE, stringsAsFactors = FALSE)

  df <- do.call(rbind, rows); rn <- df$label; df$label <- NULL
  rownames(df) <- rn
  idx <- if (type == "abs") "Absolute Gini by groups" else "Gini by groups"
  new_dasp_decomp(df, index = idx,
                  meta = list("Within" = format(acon),
                              "Between" = format(betw$est),
                              "Overlap" = format(overlap),
                              "Total" = format(Gtot$est)))
}

## ================== Gini decomposition by income sources =================

#' Gini decomposition by income sources (Rao / Lerman-Yitzhaki)
#'
#' Ports DASP's \code{diginisr}.  Given several income sources that sum to
#' total income, decomposes the Gini of total income as
#' \eqn{G = \sum_k S_k C_k}, where \eqn{S_k} is the share of source \eqn{k} in
#' total income and \eqn{C_k} is the concentration coefficient of source
#' \eqn{k} with respect to the rank of total income.  Also reports each
#' source's own Gini \eqn{G_k} and Gini correlation \eqn{R_k = C_k/G_k}
#' (Lerman-Yitzhaki), and the absolute (\eqn{S_k C_k}) and relative
#' (percentage) contributions.  Absolute contributions sum to the total Gini.
#'
#' @param sources A numeric matrix / data.frame / list of the source columns
#'   (each of length n) that sum to total income.
#' @param weight,hsize,design,level,conf See [dfgt_group].
#' @param names  Optional source labels.
#' @return A \code{dasp_decomp} object.
#' @export
dgini_source <- function(sources, weight = NULL, hsize = NULL, design = NULL,
                         names = NULL, level = 95, conf = "ts") {
  conf <- .match_conf(conf)
  if (is.data.frame(sources)) { if (is.null(names)) names <- colnames(sources)
                                sources <- as.list(sources) }
  else if (is.matrix(sources)) { if (is.null(names)) names <- colnames(sources)
                                 sources <- lapply(seq_len(ncol(sources)),
                                                   function(j) sources[, j]) }
  else if (!is.list(sources)) stop("`sources` must be a matrix, data.frame or list.")
  K <- length(sources)
  if (is.null(names)) names <- paste0("Source", seq_len(K))
  n <- length(sources[[1]])
  total <- Reduce(`+`, sources)

  fwl <- .full_weight(weight, hsize, n)
  design <- .resolve_design(design, fwl$weight, n)
  keep <- is.finite(total) & is.finite(fwl$fw)
  for (s in sources) keep <- keep & is.finite(s)
  total <- total[keep]; hs <- fwl$hsize[keep]
  d <- .subset_design(design, keep)
  sources <- lapply(sources, function(s) s[keep])

  Gtot <- .gini_vec(total, hs, d, type = "rel")      # total Gini
  rows <- list()
  for (k in seq_len(K)) {
    yk <- sources[[k]]
    share <- .svyratio_se(d, hs * yk, hs * total)                # S_k
    Ck    <- .gini_vec(yk, hs, d, rank = total, type = "rel")    # concentration
    Gk    <- .gini_vec(yk, hs, d, type = "rel")                  # own Gini
    ## R_k = C_k / G_k, both linearizations sorted by total rank order
    o <- Ck$o
    Gk_a_ord <- Gk$vec_a[order(Gk$o)][o]; Gk_b_ord <- Gk$vec_b[order(Gk$o)][o]
    Rk <- .svyfun_se(Ck$design, cbind(Ck$vec_a, Ck$vec_b, Gk_a_ord, Gk_b_ord),
                     function(m) (m[1] / m[2]) / (m[3] / m[4]))
    ## absolute contribution S_k * C_k jointly linearized (DASP nlcom)
    vec_od <- (2 * hs * yk)[o]; vec_ob <- (2 * hs * total)[o]
    Za <- cbind(vec_od, vec_ob, Ck$vec_a, Ck$vec_b)
    absc <- .svyfun_se(Ck$design, Za,
                       function(m) (m[1] / m[2]) * (m[3] / m[4]))
    rel_pt <- absc$est / Gtot$est
    rows[[k]] <- data.frame(
      label = as.character(names[k]),
      Inc.Share = share$ratio, IncSh_SE = share$se,
      Own.Gini = Gk$est, OwnG_SE = Gk$se,
      Concentr = Ck$est, Conc_SE = Ck$se,
      Gini.Corr = Rk$est, Corr_SE = Rk$se,
      Abs.Contr = absc$est, Abs_SE = absc$se,
      `Rel.Contr%` = 100 * rel_pt, Rel_SE = 100 * absc$se / Gtot$est,
      check.names = FALSE, stringsAsFactors = FALSE)
  }
  rows[[K + 1]] <- data.frame(
    label = "Total", Inc.Share = 1, IncSh_SE = 0,
    Own.Gini = Gtot$est, OwnG_SE = Gtot$se,
    Concentr = Gtot$est, Conc_SE = Gtot$se,
    Gini.Corr = 1, Corr_SE = 0,
    Abs.Contr = Gtot$est, Abs_SE = Gtot$se, `Rel.Contr%` = 100, Rel_SE = 0,
    check.names = FALSE, stringsAsFactors = FALSE)

  df <- do.call(rbind, rows); rn <- df$label; df$label <- NULL
  rownames(df) <- rn
  new_dasp_decomp(df, index = "Gini by income sources (Rao / Lerman-Yitzhaki)",
                  meta = list("Total Gini" = format(Gtot$est),
                              "Sources" = K))
}

## ============ transient / chronic FGT poverty decomposition ==============

#' Transient and chronic FGT poverty decomposition
#'
#' Ports DASP's \code{dtcpov}.  Given household living standards observed over
#' several periods (panel), total FGT poverty is split into a chronic
#' component (poverty of the inter-temporal mean) and a transient component
#' (the remainder linked to fluctuations over time).  Two approaches are
#' available: Jalan & Ravallion (1998, \code{"jr"}) and Duclos, Araar & Giles
#' (2006, \code{"dag"}).
#'
#' Note: the DASP \code{dtcpov} command implements the transient/chronic
#' decomposition (not a Datt-Ravallion growth/redistribution split); this port
#' follows the \code{dtcpov.ado} source.
#'
#' @param x        Numeric matrix / data.frame / list of period columns.
#' @param pline    Poverty line (scalar, required).
#' @param alpha    FGT parameter (required; \code{"dag"} needs alpha > 0).
#' @param approach \code{"jr"} (default) or \code{"dag"}.
#' @param weight   Sampling weights or \code{NULL}.
#' @param hsize    Household size or \code{NULL}.
#' @param cens     If \code{TRUE}, censor each period at the poverty line.
#' @param design   Optional [dasp_design]; overrides \code{weight}.
#' @param level,conf See [dfgt_group].
#' @return A \code{dasp_result} object with the components and their SEs.
#' @export
dtcpov <- function(x, pline, alpha, approach = c("jr", "dag"), weight = NULL,
                   hsize = NULL, cens = FALSE, design = NULL, level = 95,
                   conf = "ts") {
  approach <- match.arg(approach)
  if (missing(pline)) stop("`pline` is required.")
  if (missing(alpha)) stop("`alpha` is required.")
  conf <- .match_conf(conf)
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.list(x)) x <- do.call(cbind, x)
  x <- as.matrix(x)
  np <- ncol(x); n <- nrow(x)
  if (np < 2) stop("Need at least two periods (columns).")
  if (cens) x <- pmin(x, pline)

  fwl <- .full_weight(weight, hsize, n)
  design <- .resolve_design(design, fwl$weight, n)
  si <- fwl$hsize                       # household size (per-capita weighting)
  keep <- is.finite(rowSums(x)) & is.finite(fwl$fw)
  x <- x[keep, , drop = FALSE]; si <- si[keep]
  d <- .subset_design(design, keep)

  msdl <- rowMeans(x)                   # inter-temporal mean living standard
  gapA <- function(v) {                 # normalized FGT integrand, exponent alpha
    if (alpha == 0) return(as.numeric(pline > v))
    ifelse(pline > v, ((pline - v) / pline)^alpha, 0)
  }
  gap1 <- function(v) ifelse(pline > v, (pline - v) / pline, 0)  # exponent 1

  ## poverty mass summed over periods (with hsize)
  tga <- rowSums(si * apply(x, 2, gapA))
  tg1 <- rowSums(si * apply(x, 2, gap1))
  nsi <- si * np

  if (approach == "jr") {
    r_tot <- .svyratio_se(d, tga, nsi)                    # total FGT
    cga   <- si * gapA(msdl)
    r_chr <- .svyratio_se(d, cga, si)                     # chronic
    r_tra <- .svyratio_se(d, tga - np * cga, nsi)         # transient
    tab <- .result_df(
      c("Transient", "Chronic", "Total"),
      c(r_tra$ratio, r_chr$ratio, r_tot$ratio),
      c(r_tra$se, r_chr$se, r_tot$se),
      NA, NA)
    ## confidence bounds
    for (j in 1:3) {
      b <- .ci_bounds(tab$Estimate[j], tab$STE[j], d, level, conf)
      tab$LB[j] <- b[["lb"]]; tab$UB[j] <- b[["ub"]]
    }
    meta <- list("Approach" = "Jalan & Ravallion (1998)",
                 "Poverty line" = format(pline), "Parameter (alpha)" = alpha,
                 "Periods" = np)
  } else {
    if (alpha <= 0) stop("The 'dag' approach requires alpha > 0.")
    ## total FGT (EDE form): (T(tga)/T(nsi))^(1/alpha)
    ft <- .svyratio_se(d, tga, nsi)
    tfgt <- ft$ratio^(1 / alpha)
    stfgt <- ft$se * (1 / alpha) * ft$ratio^(1 / alpha - 1)
    gam_i    <- (tga / (np * si))^(1 / alpha)
    gaanal_i <- tg1 / (np * si)
    theta_i  <- si * (gam_i - gaanal_i)
    sgaanal_i <- tg1 / np
    r_tra <- .svyratio_se(d, theta_i, si)                 # transient
    r_gan <- .svyratio_se(d, sgaanal_i, si)               # Gamma_1
    trfgt <- r_tra$ratio; gaanal <- r_gan$ratio
    cfgt  <- tfgt - trfgt
    calpha <- tfgt - trfgt - gaanal
    ## chronic SE via joint delta method (DASP: svy: mean + nlcom)
    Z <- cbind(tga, sgaanal_i, theta_i, nsi, si)
    Z[!is.finite(Z)] <- 0
    fit_c <- .svyfun_se(d, Z, function(m)
      (m[1] / m[4])^(1 / alpha) - (m[3] / m[5]))
    fit_ca <- .svyfun_se(d, Z, function(m)
      (m[1] / m[4])^(1 / alpha) - (m[3] / m[5]) - (m[2] / m[5]))
    tab <- .result_df(
      c("Gamma_1", "C_alpha", "Transient", "Chronic", "Total"),
      c(gaanal, calpha, trfgt, cfgt, tfgt),
      c(r_gan$se, fit_ca$se, r_tra$se, fit_c$se, stfgt),
      NA, NA)
    for (j in 1:5) {
      b <- .ci_bounds(tab$Estimate[j], tab$STE[j], d, level, conf)
      tab$LB[j] <- b[["lb"]]; tab$UB[j] <- b[["ub"]]
    }
    meta <- list("Approach" = "Duclos, Araar & Giles (2006)",
                 "Poverty line" = format(pline), "Parameter (alpha)" = alpha,
                 "Periods" = np)
  }
  new_dasp_result(tab, index = "Transient / chronic FGT poverty", meta = meta)
}
