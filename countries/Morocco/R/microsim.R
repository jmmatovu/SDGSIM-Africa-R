# Microsimulation: top-down with behaviour (TDB), linked to the SDGSIM results of a run (port of the Julia / Python
# engine after the TDBmicrosim toolkit of Tiberti & Cicowiez).
# Micro database (countries/<c>/microsim/), one of three tiers:
#   persons     households + persons: reweighting, occupational choice (multinomial logit + job queuing), wages,
#               farm / non-farm self-employment / other income, prices, macro consistency
#   households  households only: reweighting, per-capita income of the CGE household type, prices, macro consistency
#   synthetic   no survey microdata: lognormal households of the poverty module (rural/urban)
# Random numbers: R's Mersenne-Twister (set.seed(seed + year), common random numbers across scenarios); results are
# statistically, not bitwise, equal to the Julia version (different generators).

MS_GROUPS <- c("food", "hlthedu", "housing", "durables", "other")
MS_GROUP_LABELS <- c(food = "Food", hlthedu = "Health and education", housing = "Housing and energy", durables = "Durables", other = "Other")
OCC_NAMES <- c("Wage employee", "Non-farm self-employed", "Farmer", "Not working")
MS_METRICS <- data.frame(metric = c("p0", "p1", "p2", "gini", "theil", "mean_welfare", "poor_mn", "pop_mn"),
                         label = c("Poverty headcount (FGT0)", "Poverty gap (FGT1)", "Poverty severity (FGT2)", "Gini coefficient (x100)",
                                   "Theil T (x100)", "Mean welfare", "Number of poor", "Population"),
                         unit = c("%", "%", "%", "x100", "x100", "survey units", "million", "million"), stringsAsFactors = FALSE)
MS_TABLES <- c("summary", "deciles", "gic", "labour", "income", "shocks")

microsim_dir <- function(c) file.path(country_dir(c), "microsim")

#' consumption group of a CGE commodity
commodity_group <- function(C, cc) {
  s <- sub("^c-", "", cc)
  if (startsWith(s, "edu") || startsWith(s, "heal")) return("hlthedu")
  if (s %in% c("real", "elec", "watr", "util", "fuel", "frst", "fore")) return("housing")
  if (s %in% c("mach", "furn", "metl", "omnf")) return("durables")
  if (cc %in% C$cagr || s %in% c("food", "hotl", "prfd", "prfi", "prgr", "meat", "bvtb", "feed", "oils")) return("food")
  "other"
}

.readcsv <- function(f, strcols) {
  d <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, na.strings = character(0),
                       colClasses = setNames(rep("character", length(strcols)), strcols))
  d
}

load_microbase_files <- function(c) {
  d <- microsim_dir(c)
  fh <- file.path(d, "households.csv")
  if (!file.exists(fh)) return(NULL)
  meta <- jsonlite::fromJSON(file.path(d, "meta.json"), simplifyVector = FALSE)
  H <- .readcsv(fh, c("hhid", "area", "cgehh", "region"))
  fp <- file.path(d, "persons.csv")
  P <- if (file.exists(fp)) .readcsv(fp, c("hhid", "educ", "labtype", "region")) else NULL
  list(tier = as.character(meta$tier), H = H, P = P, meta = meta)
}

synthetic_microbase <- function(c, N = 2000) {
  b <- get_base(c)
  C <- b$C; PC <- b$PC
  if (is.null(PC)) return(NULL)
  conv <- pg(C$scaling0, "qlab") / pg(C$scaling0, "sam") * 1e3
  rows <- list()
  for (h in sort(names(PC$groups))) {
    g <- PC$groups[[h]]
    tot <- ssum(C$c, function(cc) sv(C$S, cc, h))
    sh <- setNames(rep(0, length(MS_GROUPS)), MS_GROUPS)
    for (cc in C$c) { gg <- commodity_group(C, cc); sh[gg] <- sh[gg] + sv(C$S, cc, h) / tot }
    area <- if (h %in% C$hrur) "rural" else "urban"
    w <- exp(g$mu + g$sigma * qnorm((seq_len(N) - 0.5) / N)) * conv
    d <- data.frame(hhid = paste0(h, "-", seq_len(N)), area = area, cgehh = h, region = "", hsize = 1, wgt = g$pop0 * 1000 / N,
                    welfare = w, pline = g$z * conv, income = w, stringsAsFactors = FALSE)
    for (gg in MS_GROUPS) d[[paste0("w_", gg)]] <- sh[[gg]]
    rows[[h]] <- d
  }
  H <- do.call(rbind, rows); rownames(H) <- NULL
  meta <- list(tier = "synthetic", survey = "none (synthetic lognormal distribution)", survey_year = as.integer(PC$tb),
               welfare_unit = "base-year US$ per person per year",
               notes = list(sprintf("No household survey microdata for this country: %d synthetic households per household type, lognormal welfare with the Gini and poverty rate of the poverty module (sdg-data workbook).", N),
                            "Distribution-neutral within rural and urban households; only the CGE household budget shares differentiate price effects. Results are close to the lognormal poverty module of the model."))
  list(tier = "synthetic", H = H, P = NULL, meta = meta)
}

load_microbase <- function(c) { mb <- load_microbase_files(c); if (is.null(mb)) synthetic_microbase(c) else mb }

microsim_info <- function(c) {
  mb <- load_microbase_files(c)
  if (is.null(mb)) {
    D <- load_data(c)
    ok <- !is.null(D$pars$povdata) && !pempty(D$pars$povdata)
    return(list(available = ok, tier = "synthetic", survey = "none (synthetic lognormal distribution)", survey_year = NULL,
                households = if (ok) 4000L else 0L, persons = 0L, welfare_unit = "base-year US$ per person per year",
                notes = if (ok) list("No household survey microdata for this country: synthetic lognormal households (rural/urban) calibrated to the poverty data of the model; distribution-neutral within each household type.")
                        else list("No survey microdata and no poverty data: the microsimulation is not available.")))
  }
  m <- mb$meta
  list(available = TRUE, tier = mb$tier, survey = m$survey %||% "", survey_year = m$survey_year, households = nrow(mb$H),
       persons = if (is.null(mb$P)) 0L else nrow(mb$P), welfare_unit = m$welfare_unit %||% "", notes = m$notes %||% list())
}

# ------------------------------------------------------------------------------------------------ statistics
fgt <- function(y, z, w, a) { poor <- y < z; 100 * sum(w[poor] * (if (a == 0) 1 else ((z[poor] - y[poor]) / z[poor])^a)) / sum(w) }
ms_gini <- function(y, w) {
  o <- order(y); y <- y[o]; w <- w[o]
  cw <- cumsum(w); cy <- cumsum(y * w); W <- cw[length(cw)]; Y <- cy[length(cy)]
  if (Y <= 0) return(NaN)
  lx <- c(0, cw / W); ly <- c(0, cy / Y)
  100 * (1 - sum(diff(lx) * (ly[-1] + ly[-length(ly)])))
}
theil <- function(y, w) { y <- pmax(y, 1e-9); mu <- sum(y * w) / sum(w); 100 * sum(w * (y / mu) * log(y / mu)) / sum(w) }
quantile_means <- function(y, w, n = 10) {
  o <- order(y); y <- y[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  grp <- pmin(floor(cw * n - 1e-12), n - 1)
  vapply(0:(n - 1), function(g) { m <- grp == g; if (any(m)) sum(y[m] * w[m]) / sum(w[m]) else NaN }, 0)
}
ms_summary <- function(y, z, w) {
  c(p0 = fgt(y, z, w, 0), p1 = fgt(y, z, w, 1), p2 = fgt(y, z, w, 2), gini = ms_gini(y, w), theil = theil(y, w),
    mean_welfare = sum(y * w) / sum(w), poor_mn = sum(w[y < z]) / 1e6, pop_mn = sum(w) / 1e6)
}
wmedian <- function(v) { s <- sort(v); n <- length(s); if (n %% 2 == 1) s[(n + 1) / 2] else (s[n / 2] + s[n / 2 + 1]) / 2 }

#' multinomial logit by Newton-Raphson (base alternative 1); returns list(B, r2)
mlogit <- function(X, y, K, maxiter = 100, tol = 1e-7) {
  n <- nrow(X); p <- ncol(X)
  B <- matrix(0, p, K)
  cnt <- tabulate(y, K)
  free <- which(seq_len(K) > 1 & cnt > 0); m <- length(free)
  absent <- which(cnt == 0)
  Y <- matrix(0, n, K); Y[cbind(seq_len(n), y)] <- 1
  probs <- function(B) { V <- X %*% B; if (length(absent)) V[, absent] <- -1e6; V <- V - apply(V, 1, max); E <- exp(V); E / rowSums(E) }
  ll <- function(Pm) sum(log(pmax(Pm[cbind(seq_len(n), y)], 1e-300)))
  Pm <- probs(B); L0 <- ll(Pm)
  for (it in seq_len(maxiter)) {
    g <- numeric(p * m); Hs <- matrix(0, p * m, p * m)
    for (a in seq_len(m)) {
      j <- free[a]; ia <- ((a - 1) * p + 1):(a * p)
      g[ia] <- crossprod(X, Y[, j] - Pm[, j])
      for (b in seq_len(m)) {
        l <- free[b]; ib <- ((b - 1) * p + 1):(b * p)
        wv <- Pm[, j] * ((j == l) - Pm[, l])
        Hs[ia, ib] <- crossprod(X, X * wv)
      }
    }
    if (max(abs(g)) < tol * n) break
    D <- solve(Hs + diag(1e-8, p * m), g)
    step <- 1
    repeat {
      Bn <- B
      for (a in seq_len(m)) Bn[, free[a]] <- Bn[, free[a]] + step * D[((a - 1) * p + 1):(a * p)]
      Pn <- probs(Bn)
      if (ll(Pn) >= L0 - 1e-10 || step < 1e-4) { Pm <- Pn; break }
      step <- step / 2
    }
    Lnew <- ll(Pm); B <- Bn
    done <- abs(Lnew - L0) < 1e-10 * max(1, abs(L0)); L0 <- Lnew
    if (done) break
  }
  ks <- which(cnt > 0)
  llnull <- sum(cnt[ks] * log(cnt[ks] / n))
  list(B = B, r2 = 1 - L0 / llnull)
}
