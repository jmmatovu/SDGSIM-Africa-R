# Mixed complementarity solver (replaces PATH): semismooth Newton on the Fischer-Burmeister reformulation with an
# Armijo line search on psi = 0.5 ||Phi||^2 and a Levenberg-Marquardt / proximal fallback when the Newton system
# is singular or the Newton direction fails.
#
#   F(x) perp x in [lo, up]:  lo < x < up -> F = 0;  x = lo -> F >= 0;  x = up -> F <= 0
#
# Phi_i = F_i (free), phi(x - lo, F) (lower bound), -phi(up - x, -F) (upper bound), with
# phi(a, b) = sqrt(a^2 + b^2) - a - b. Equation i is paired with variable i.

fb_phi <- function(x, Fx, lo, up, lb, ub, eps = 0) {
  Phi <- Fx
  da <- numeric(length(x)); db <- rep(1, length(x))
  if (any(lb)) {
    a <- x[lb] - lo[lb]; b <- Fx[lb]
    r <- sqrt(a^2 + b^2 + 2 * eps^2)
    Phi[lb] <- r - a - b
    z <- r < 1e-300
    ra <- ifelse(z, 1 / sqrt(2), a / pmax(r, 1e-300)); rb <- ifelse(z, 1 / sqrt(2), b / pmax(r, 1e-300))
    da[lb] <- ra - 1; db[lb] <- rb - 1
  }
  if (any(ub)) {
    a <- up[ub] - x[ub]; b <- -Fx[ub]
    r <- sqrt(a^2 + b^2 + 2 * eps^2)
    Phi[ub] <- -(r - a - b)
    z <- r < 1e-300
    ra <- ifelse(z, 1 / sqrt(2), a / pmax(r, 1e-300)); rb <- ifelse(z, 1 / sqrt(2), b / pmax(r, 1e-300))
    # d/dx [-(phi(u - x, -F))] = (ra - 1) * 1 ... (chain: da/dx = -1, db/dx = -J)
    da[ub] <- ra - 1; db[ub] <- rb - 1
  }
  list(Phi = Phi, da = da, db = db)
}

#' Solve the MCP. fun(x) returns list(F = residuals, v = node values) or NULL; jac(state) returns the sparse
#' Jacobian. Returns list(x, F, status, iterations, residual).
mcp_core <- function(x0, fun, jac, lo, up, tol = 1e-8, maxit = 200, verbose = FALSE, dom_lo = NULL, eps = 0) {
  n <- length(x0)
  lb <- is.finite(lo) & !is.finite(up)
  ub <- is.finite(up) & !is.finite(lo)
  if (any(is.finite(lo) & is.finite(up))) stop("mcp_solve: two-sided bounds not supported")
  x <- x0
  # project onto the bounds
  x[lb] <- pmax(x[lb], lo[lb]); x[ub] <- pmin(x[ub], up[ub])
  st <- fun(x)
  if (is.null(st) || any(!is.finite(st$F))) return(list(x = x, F = st$F, status = "EVAL_ERROR", iterations = 0L, residual = NaN))
  ph <- fb_phi(x, st$F, lo, up, lb, ub, eps)
  psi <- 0.5 * sum(ph$Phi^2)
  it <- 0L
  mu <- 1e-8
  status <- "ITERATION_LIMIT"
  hist <- numeric(0); nproj <- 0L
  while (it < maxit) {
    res <- max(abs(ph$Phi))
    if (verbose) cat(sprintf("  it %3d  max|Phi| %.3e\n", it, res))
    if (res <= tol) { status <- "Optimal"; break }
    # stall recovery: when psi decreased by less than 1% over 5 iterations and bounded variables lie outside their
    # bounds (a local minimum of the merit function), project them onto the bounds and continue from there
    hist <- c(hist, psi); k <- length(hist)
    if (k > 5 && nproj < 10L && psi > 0.99 * hist[k - 5]) {
      out <- (lb & x < lo) | (ub & x > up)
      if (any(out)) {
        xp <- x; xp[lb] <- pmax(xp[lb], lo[lb]); xp[ub] <- pmin(xp[ub], up[ub])
        stp <- fun(xp)
        if (!is.null(stp) && all(is.finite(stp$F))) {
          nproj <- nproj + 1L; x <- xp; st <- stp; ph <- fb_phi(x, st$F, lo, up, lb, ub, eps); psi <- 0.5 * sum(ph$Phi^2); hist <- numeric(0)
          if (verbose) cat(sprintf("  projection onto the bounds (%d variables), max|Phi| %.3e\n", sum(out), max(abs(ph$Phi))))
          next
        }
      }
    }
    it <- it + 1L
    J <- jac(st)
    # semismooth Newton matrix: diag(da) + diag(db) J
    H <- Matrix::Diagonal(x = ph$db) %*% J + Matrix::Diagonal(x = ph$da)
    d <- tryCatch({
      dd <- as.vector(Matrix::solve(H, -ph$Phi))
      if (any(!is.finite(dd))) NULL else dd
    }, error = function(e) NULL, warning = function(w) NULL)
    g <- as.vector(Matrix::crossprod(H, ph$Phi))          # gradient of psi
    lmused <- FALSE
    if (is.null(d) || sum(g * d) > -1e-12 * sqrt(sum(g^2)) * sqrt(sum(d^2))) {
      # Levenberg-Marquardt step
      lmused <- TRUE
      HtH <- Matrix::crossprod(H)
      mu <- max(mu, 1e-6 * max(abs(Matrix::diag(HtH))))
      d <- tryCatch(as.vector(Matrix::solve(HtH + Matrix::Diagonal(n, mu), -g)), error = function(e) -g / max(1, sqrt(sum(g^2))))
    }
    # line search
    t <- 1; acc <- FALSE
    if (!is.null(dom_lo)) { neg <- d < 0 & is.finite(dom_lo); if (any(neg)) t <- min(1, 0.995 * min((x[neg] - dom_lo[neg]) / (-d[neg]))) }
    slope <- sum(g * d)
    for (ls in 1:40) {
      xn <- x + t * d
      stn <- fun(xn)
      if (!is.null(stn) && all(is.finite(stn$F))) {
        phn <- fb_phi(xn, stn$F, lo, up, lb, ub, eps)
        psin <- 0.5 * sum(phn$Phi^2)
        if (is.finite(psin) && (psin <= psi + 1e-4 * t * slope || psin < psi * (1 - 1e-4 * t))) { acc <- TRUE; break }
      }
      t <- t * 0.5
    }
    if (!acc) {
      if (!lmused) {        # retry with a proximal (LM) step from the same point
        HtH <- Matrix::crossprod(H)
        mu <- max(mu * 10, 1e-4 * max(abs(Matrix::diag(HtH))))
        d <- tryCatch(as.vector(Matrix::solve(HtH + Matrix::Diagonal(n, mu), -g)), error = function(e) NULL)
        if (!is.null(d)) {
          t <- 1
          for (ls in 1:40) {
            xn <- x + t * d; stn <- fun(xn)
            if (!is.null(stn) && all(is.finite(stn$F))) {
              phn <- fb_phi(xn, stn$F, lo, up, lb, ub, eps); psin <- 0.5 * sum(phn$Phi^2)
              if (is.finite(psin) && psin < psi) { acc <- TRUE; break }
            }
            t <- t * 0.5
          }
        }
      }
      if (!acc) { status <- "SLOW_PROGRESS"; break }
    } else if (!lmused) mu <- max(1e-8, mu / 10)
    x <- xn; st <- stn; ph <- phn; psi <- psin
  }
  list(x = x, F = st$F, state = st, status = status, iterations = it, residual = max(abs(ph$Phi)))
}

#' Solve the MCP. fun(x) returns list(F = residuals, v = node values) or NULL; jac(state) returns the sparse
#' Jacobian. Returns list(x, F, status, iterations, residual). If the semismooth Newton method fails, a smoothing
#' homotopy is tried: the smoothed FB function sqrt(a^2 + b^2 + 2 eps^2) - a - b is solved for decreasing eps
#' (1e-2 ... 1e-6), each from the previous solution, and finally the exact problem (eps = 0).
mcp_solve <- function(x0, fun, jac, lo, up, tol = 1e-8, maxit = 200, verbose = FALSE, dom_lo = NULL) {
  s <- mcp_core(x0, fun, jac, lo, up, tol, maxit, verbose, dom_lo)
  if (s$status %in% c("Optimal", "EVAL_ERROR") || !any(is.finite(lo) | is.finite(up))) return(s)
  x <- x0; its <- s$iterations
  for (e in c(1e-2, 1e-3, 1e-4, 1e-6)) {
    h <- mcp_core(x, fun, jac, lo, up, max(tol, 1e-3 * e), maxit, verbose, dom_lo, eps = e)
    its <- its + h$iterations
    if (h$status == "EVAL_ERROR") break
    x <- h$x
  }
  h <- mcp_core(x, fun, jac, lo, up, tol, maxit, verbose, dom_lo)
  h$iterations <- its + h$iterations
  if (h$status == "Optimal" || (is.finite(h$residual) && h$residual < s$residual)) h else s
}
