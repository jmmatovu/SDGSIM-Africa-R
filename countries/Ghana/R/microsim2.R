# Microsimulation, part 2: micro model, CGE link, simulation of one scenario-year

micro_model <- function(mb, logv = character(0)) {
  H <- mb$H
  W <- as.matrix(H[, paste0("w_", MS_GROUPS)]); storage.mode(W) <- "double"
  rs <- rowSums(W)
  W[rs > 0, ] <- W[rs > 0, , drop = FALSE] / rs[rs > 0]; W[!(rs > 0), ] <- 1 / length(MS_GROUPS)
  M <- list(mb = mb, H = H, P = NULL, ph = integer(0), wa = integer(0), logp = matrix(0, 0, 4), sigma = 0, W = W,
            fpw = numeric(nrow(H)), spw = numeric(nrow(H)), labtypes = character(0), pseudo_r2 = NaN, log = logv)
  if (is.null(mb$P)) return(M)
  P <- mb$P
  hidx <- setNames(seq_len(nrow(H)), H$hhid)
  P <- P[P$hhid %in% names(hidx), , drop = FALSE]
  ph <- unname(hidx[P$hhid])
  nf <- as.numeric(H$n_farm); ns <- as.numeric(H$n_se)
  fpw <- ifelse(nf > 0, H$farm_inc / nf, NaN); spw <- ifelse(ns > 0, H$se_inc / ns, NaN)
  strat <- paste0(H$region, "_", H$area)
  impute <- function(v) {
    allv <- v[!is.nan(v) & !is.na(v)]; gm <- if (length(allv)) wmedian(allv) else 0
    med <- vapply(unique(strat), function(s) { x <- v[strat == s]; x <- x[!is.na(x)]; if (length(x)) wmedian(x) else gm }, 0)
    out <- v; i <- is.na(out); out[i] <- med[strat[i]]; out
  }
  fpw <- ifelse(nf > 0, fpw, impute(fpw)); spw <- ifelse(ns > 0, spw, impute(spw))
  nchild <- tabulate(ph[P$age < 15], nrow(H))
  wa <- which(P$working_age == 1)
  regs <- sort(unique(as.character(P$region))); if (length(regs) > 16) regs <- regs[1:16]
  Pw <- P[wa, , drop = FALSE]
  cols <- list(rep(1, length(wa)), as.numeric(Pw$age), as.numeric(Pw$age)^2 / 100, as.numeric(Pw$female), as.numeric(Pw$head),
               as.numeric(Pw$married), as.numeric(Pw$urban), as.numeric(nchild[ph[wa]]),
               as.numeric(Pw$educ == "p"), as.numeric(Pw$educ == "s"), as.numeric(Pw$educ == "t"))
  for (r in regs[-1]) cols[[length(cols) + 1]] <- as.numeric(as.character(Pw$region) == r)
  X <- do.call(cbind, cols)
  keepc <- vapply(seq_len(ncol(X)), function(j) j == 1 || length(unique(X[, j])) > 1, TRUE)
  X <- X[, keepc, drop = FALSE]
  y <- as.integer(Pw$occ)
  fit <- tryCatch(mlogit(X, y, 4), error = function(e) {
    logv <<- c(logv, paste0("multinomial logit failed (", conditionMessage(e), ") - occupation shares used"))
    list(B = matrix(0, ncol(X), 4), r2 = NaN) })
  logv <- c(logv, sprintf("multinomial logit (occupation): %d working-age persons, pseudo-R2 = %.3f", length(y), fit$r2))
  V <- X %*% fit$B
  V <- V - apply(V, 1, max)
  logp <- V - log(rowSums(exp(V)))
  M$P <- P; M$ph <- ph; M$wa <- wa; M$logp <- logp; M$sigma <- as.numeric(mb$meta$mincer_sigma %||% 0.9)
  M$fpw <- fpw; M$spw <- spw; M$labtypes <- sort(unique(as.character(P$labtype))); M$pseudo_r2 <- fit$r2; M$log <- logv
  M
}

#' CGE link data from microlink.csv
link_data <- function(df, C) {
  key <- paste(df$scenario, df$year, df$var, df$item, sep = "\r")
  list(d = setNames(df$value, key), years = sort(unique(df$year)), scenarios = unique(df$scenario),
       comgroup = setNames(vapply(C$c, function(cc) commodity_group(C, cc), ""), C$c))
}
.lv <- function(L, s, y, v, it = "") { x <- L$d[paste(s, y, v, it, sep = "\r")]; if (is.na(x)) NaN else unname(x) }
.has <- function(L, s, y, v, it = "") !is.na(L$d[paste(s, y, v, it, sep = "\r")])
.ratio <- function(a, b) if (is.nan(a) || is.nan(b) || b == 0) 1 else a / b

#' shock ratios (scenario s, year y) relative to year by of the same scenario
ms_shocks <- function(L, C, s, y, by) {
  r <- function(v, it = "") .ratio(.lv(L, s, y, v, it), .lv(L, s, by, v, it))
  hh <- C$h
  sh <- list()
  sh$pop <- vapply(hh, function(h) r("pop", h), 0)
  sh$cons <- vapply(hh, function(h) r("cons_pc", h), 0)
  sh$income_pc <- vapply(hh, function(h) .ratio(.lv(L, s, y, "yi", h) / .lv(L, s, y, "pop", h), .lv(L, s, by, "yi", h) / .lv(L, s, by, "pop", h)), 0)
  sh$other <- vapply(hh, function(h) .ratio((.lv(L, s, y, "yi", h) - .lv(L, s, y, "ylab", h)) / .lv(L, s, y, "pop", h),
                                            (.lv(L, s, by, "yi", h) - .lv(L, s, by, "ylab", h)) / .lv(L, s, by, "pop", h)), 0)
  labs <- C$flab[vapply(C$flab, function(ff) .has(L, s, by, "wage", ff), TRUE)]
  sh$wage <- vapply(labs, function(ff) r("wage", ff), 0)
  sh$emp_ag <- vapply(labs, function(ff) r("emp_ag", ff), 0)
  sh$emp_nag <- vapply(labs, function(ff) r("emp_nag", ff), 0)
  sh$farm <- r("va_farm"); sh$se <- r("va_se"); sh$cpi <- r("cpi")
  gp <- list()
  for (h in hh) {
    gp[[h]] <- vapply(MS_GROUPS, function(g) {
      num <- 0; den <- 0
      for (cc in C$c) {
        if (L$comgroup[[cc]] != g) next
        q <- .lv(L, s, by, "qh", paste(cc, h, sep = "|")); if (is.nan(q) || q == 0) next
        num <- num + .lv(L, s, y, "pq", cc) * q; den <- den + .lv(L, s, by, "pq", cc) * q
      }
      if (den > 0) num / den else sh$cpi
    }, 0)
  }
  sh$pgroup <- gp
  sh
}

shock_rows <- function(sh, s, y) {
  out <- list()
  for (k in c("pop", "cons", "income_pc", "other", "wage", "emp_ag", "emp_nag")) {
    v <- sh[[k]]; if (!length(v)) next
    o <- order(names(v))
    out[[length(out) + 1]] <- data.frame(scenario = s, year = y, shock = k, item = names(v)[o], ratio = unname(v[o]), stringsAsFactors = FALSE)
  }
  out[[length(out) + 1]] <- data.frame(scenario = s, year = y, shock = c("farm", "se", "cpi"), item = "", ratio = c(sh$farm, sh$se, sh$cpi), stringsAsFactors = FALSE)
  for (h in sort(names(sh$pgroup)))
    out[[length(out) + 1]] <- data.frame(scenario = s, year = y, shock = paste0("price_", MS_GROUPS), item = h, ratio = unname(sh$pgroup[[h]]), stringsAsFactors = FALSE)
  do.call(rbind, out)
}

.gumbel <- function(n, m) matrix(-log(-log(runif(n * m))), n, m)
.get1 <- function(v, k) { x <- v[k]; x[is.na(x)] <- 1; unname(x) }

#' one draw for one scenario-year: household weights, welfare, occupations, income components (uses the current RNG)
ms_simulate <- function(M, sh, opt) {
  H <- M$H; nh <- nrow(H)
  w_h <- H$wgt * .get1(sh$pop, H$cgehh)
  pidx <- if (isTRUE(opt$price_effects)) {
    lp <- t(vapply(H$cgehh, function(h) log(sh$pgroup[[h]]), numeric(length(MS_GROUPS))))
    exp(rowSums(M$W * lp))
  } else rep(1, nh)
  y0 <- as.numeric(H$income)
  if (is.null(M$P)) {
    ratio <- .get1(sh$income_pc, H$cgehh)
    welfare <- as.numeric(H$welfare) * ratio / pidx
    return(list(w_h = w_h, welfare = welfare, occ = integer(0),
                comp = list(wage = numeric(nh), farm = numeric(nh), se = numeric(nh), other = y0 * ratio, pidx = pidx)))
  }
  P <- M$P; np_ <- nrow(P); ph <- M$ph
  w_p <- w_h[ph]; wb_p <- as.numeric(H$wgt)[ph]
  occ0 <- as.integer(P$occ); occ <- occ0
  lab <- as.character(P$labtype)
  if (isTRUE(opt$occupational_choice) && length(M$wa)) {
    score <- M$logp + .gumbel(nrow(M$logp), ncol(M$logp))
    wapos <- integer(np_); wapos[M$wa] <- seq_along(M$wa)
    for (Lt in M$labtypes) {
      inL <- M$wa[lab[M$wa] == Lt]
      if (!length(inL)) next
      for (e in 1:3) {
        g <- if (e == 3) .get1(sh$emp_ag, Lt) else .get1(sh$emp_nag, Lt)
        base_n <- sum(wb_p[inL][occ0[inL] == e]); current <- sum(w_p[inL][occ[inL] == e])
        d <- base_n * g - current
        if (abs(d) < 1e-9) next
        if (d < 0) { cand <- inL[occ[inL] == e]; cand <- cand[order(score[cbind(wapos[cand], e)])] }
        else { cand <- inL[occ[inL] == 4]; cand <- cand[order(-score[cbind(wapos[cand], e)])] }
        if (!length(cand)) next
        cw <- cumsum(w_p[cand])
        k <- min(which(cw >= abs(d))[1] %||% length(cand), length(cand)); if (is.na(k)) k <- length(cand)
        occ[cand[seq_len(k)]] <- if (d < 0) 4L else e
      }
    }
  }
  wg <- .get1(sh$wage, lab)
  wage <- numeric(np_)
  for (p in which(occ == 1))
    wage[p] <- if (occ0[p] == 1) P$wage[p] * wg[p] else exp(P$lnw_hat[p] + M$sigma * rnorm(1)) * wg[p]
  if (isTRUE(opt$wage_recalibration)) for (Lt in M$labtypes) {
    m1 <- which(lab == Lt & occ == 1); m0 <- which(lab == Lt & occ0 == 1)
    if (!length(m1) || !length(m0)) next
    base_mean <- sum(P$wage[m0] * wb_p[m0]) / sum(wb_p[m0])
    sim_mean <- sum(wage[m1] * w_p[m1]) / sum(w_p[m1])
    if (sim_mean > 0) wage[m1] <- wage[m1] * base_mean * .get1(sh$wage, Lt) / sim_mean
  }
  wage_h <- as.numeric(tapply(c(wage, numeric(nh)), c(ph, seq_len(nh)), sum))
  n_farm <- tabulate(ph[occ == 3], nh); n_se <- tabulate(ph[occ == 2], nh)
  farm_h <- M$fpw * n_farm * sh$farm; se_h <- M$spw * n_se * sh$se
  oth <- H$other_inc * .get1(sh$other, H$cgehh)
  y1 <- wage_h + farm_h + se_h + oth
  ratio <- ifelse(y0 > 0, pmin(pmax(y1 / y0, 0.05), 20), 1)
  welfare <- as.numeric(H$welfare) * ratio / pidx
  list(w_h = w_h, welfare = welfare, occ = occ, comp = list(wage = wage_h, farm = farm_h, se = se_h, other = oth, pidx = pidx))
}

#' median welfare over iterations (+ macro consistency); occupations of the first draw; mean income components
ms_point <- function(M, sh, opt, n_iter, seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
  draws <- lapply(seq_len(if (is.null(M$P)) 1 else max(1, n_iter)), function(i) ms_simulate(M, sh, opt))
  w_h <- draws[[length(draws)]]$w_h
  welfare <- if (length(draws) == 1) draws[[1]]$welfare else apply(do.call(cbind, lapply(draws, `[[`, "welfare")), 1, wmedian)
  if (isTRUE(opt$macro_consistency)) {
    H <- M$H
    for (h in unique(H$cgehh)) {
      m <- H$cgehh == h
      pw0 <- H$wgt[m] * H$hsize[m]; pw1 <- w_h[m] * H$hsize[m]
      mean0 <- sum(H$welfare[m] * pw0) / sum(pw0); mean1 <- sum(welfare[m] * pw1) / sum(pw1)
      if (mean1 > 0) welfare[m] <- welfare[m] * mean0 * .get1(sh$cons, h) / mean1
    }
  }
  comp <- lapply(setNames(names(draws[[1]]$comp), names(draws[[1]]$comp)), function(k) Reduce(`+`, lapply(draws, function(d) d$comp[[k]])) / length(draws))
  list(w_h = w_h, welfare = welfare, occ = draws[[1]]$occ, comp = comp)
}
