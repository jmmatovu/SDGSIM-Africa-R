# Poverty and inequality: lognormal approach of reppov.gms (povmodule approach 2: povcalib.inc + lognorm.inc).
# For each household group the base-year per-capita welfare (household consumption) is lognormal with sigma from
# the Gini coefficient; the poverty line reproduces the base poverty rate; a synthetic survey of numobs observations
# (quantile means) is scaled by the simulated growth of per-capita welfare of the group.
# Phi / Phiinv: pnorm / qnorm (GAMS ERRORF and its inverse).

poverty_calib <- function(C, L) {
  pd <- C$povdata
  if (is.null(pd) || pempty(pd)) return(NULL)
  hpov <- C$hh[vapply(C$hh, function(x) pg(pd, x, "p0") != 0, TRUE)]
  if (!length(hpov)) return(NULL)
  tb <- C$tmin
  if (length(C$tpovdata)) tb <- C$tpovdata[1]
  if (!(tb %in% C$t)) tb <- C$tmin
  slab <- pg(C$scaling0, "qlab"); if (slab == 0) slab <- 1
  out <- list()
  for (h in hpov) {
    gini <- pg(pd, h, "gini"); s <- pg(pd, h, "stddev")
    if (gini != 0) s <- sqrt(2) * qnorm((gini + 1) / 2)
    if (s == 0) s <- 0.9
    wpc <- lev(L, "EH", pk(h, tb)) / lev(L, "POP", pk(h, tb))
    mu <- log(wpc) - 0.5 * s^2
    z <- exp(mu + s * qnorm(pg(pd, h, "p0")))
    N <- as.integer(if (pg(pd, h, "numobs") == 0) 1000 else pg(pd, h, "numobs"))
    lims <- qnorm(seq_len(N - 1) / N)
    up <- c(pnorm(lims - s), 1); lo <- c(0, pnorm(lims - s))
    wobs <- wpc * (up - lo) * N
    wobs <- wobs * wpc / (sum(wobs) / N)
    out[[h]] <- list(sigma = s, mu = mu, z = z, w = wobs, wpc0 = wpc, pop0 = lev(L, "POP", pk(h, tb)) / slab)
  }
  hpc <- if (length(C$hpovcpi)) C$hpovcpi[1] else C$hh[1]
  list(groups = out, tb = tb, hpovcpi = hpc, Lbase = L)
}

#' household CPI (reploop.inc cpihx) of household h in year t
cpih <- function(C, L, h, t) {
  den <- ssum(C$c, function(cp) sv(C$S, cp, h))
  ssum(C$c, function(cc) (sv(C$S, cc, h) / den) * lev(L, "PQ", pk(cc, t)))
}

#' poverty indicators of a run: data.frame(household, year, indicator, value)
poverty_indicators <- function(C, L, PC, years) {
  if (is.null(PC)) return(NULL)
  slab <- pg(C$scaling0, "qlab"); if (slab == 0) slab <- 1
  hh <- character(0); yy <- integer(0); ii <- character(0); vv <- numeric(0)
  add <- function(h, y, i, v) { hh <<- c(hh, h); yy <<- c(yy, y); ii <<- c(ii, i); vv <<- c(vv, v) }
  cpib <- cpih(C, PC$Lbase, PC$hpovcpi, PC$tb)
  for (t in years) {
    y <- as.integer(t)
    cpiratio <- cpih(C, L, PC$hpovcpi, t) / cpib
    allw <- numeric(0); allp <- numeric(0); p0tot <- 0; p1tot <- 0; poptot <- 0
    for (h in names(PC$groups)) {
      g <- PC$groups[[h]]
      wpc <- lev(L, "EH", pk(h, t)) / lev(L, "POP", pk(h, t))
      w <- g$w * (wpc / g$wpc0)
      popt <- lev(L, "POP", pk(h, t)) / slab
      pw_ <- rep(popt / length(w), length(w))
      z <- g$z * cpiratio
      poor <- w < z
      p0 <- sum(pw_[poor]) / popt
      p1 <- sum(pw_[poor] * (1 - w[poor] / z)) / popt
      add(h, y, "p0", 100 * p0); add(h, y, "p1", 100 * p1); add(h, y, "gini", .gini(w, pw_))
      add(h, y, "consumption_pc", wpc / cpiratio)
      allw <- c(allw, w); allp <- c(allp, pw_)
      p0tot <- p0tot + p0 * popt; p1tot <- p1tot + p1 * popt; poptot <- poptot + popt
    }
    add("total", y, "p0", 100 * p0tot / poptot); add("total", y, "p1", 100 * p1tot / poptot)
    add("total", y, "gini", .gini(allw, allp))
  }
  data.frame(household = hh, year = yy, indicator = ii, value = vv, stringsAsFactors = FALSE)
}

#' Gini coefficient of weighted observations (reppov.gms ginirep)
.gini <- function(w, p) {
  o <- order(w); w <- w[o]; p <- p[o]
  P <- sum(p); m <- sum(w * p) / P
  cp <- cumsum(p); cwp <- cumsum(w * p)
  below <- c(0, w[-1] * cp[-length(cp)] - cwp[-length(cwp)])
  2 * sum(p * below) / (2 * P^2 * m)
}
