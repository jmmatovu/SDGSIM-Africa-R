# Comparison of model levels with GAMS reference results (CSV extracts of rep1-disp-gdx.gdx: <VAR>X(..., sim, t1)).
# Relative difference: |R - GAMS| / max(|GAMS|, 1).

read_reference <- function(dir, sims = NULL) {
  out <- list()
  for (f in list.files(dir, pattern = "\\.csv$", full.names = TRUE)) {
    d <- utils::read.csv(f, colClasses = "character", check.names = FALSE)
    if (!nrow(d)) next
    if (!is.null(sims)) d <- d[d$sim %in% sims, , drop = FALSE]
    if (!nrow(d)) next
    nm <- sub("\\.csv$", "", basename(f))
    tcol <- if ("t1" %in% names(d)) "t1" else if ("t" %in% names(d)) "t" else names(d)[ncol(d) - 1]
    ic <- setdiff(names(d), c("sim", tcol, "Val"))
    K <- if (length(ic)) do.call(paste, c(unname(as.list(d[ic])), sep = "|")) else rep("", nrow(d))
    out[[nm]] <- data.frame(var = sub("X$", "", nm), K = K, sim = d$sim, t = d[[tcol]],
                            gams = suppressWarnings(as.numeric(d$Val)), stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

#' compare a level store L with the reference rows of one sim (data.frame from read_reference)
compare_levels <- function(R, ref, years = NULL) {
  L <- R$L
  if (!is.null(years)) ref <- ref[ref$t %in% years, , drop = FALSE]
  key <- ifelse(ref$K == "", ref$t, paste(ref$K, ref$t, sep = "|"))
  rv <- numeric(nrow(ref)); found <- logical(nrow(ref))
  for (i in seq_len(nrow(ref))) {
    v <- levn(L, ref$var[i], key[i])
    if (!is.null(v)) { rv[i] <- v; found[i] <- TRUE } else
      rv[i] <- tryCatch(laglev(R, ref$var[i], .splitK(ref$K[i]), ref$t[i]), error = function(e) NA_real_)
  }
  for (i in which(ref$var %in% c("NFFDNG", "TRNSFRPC", "TRNSFR"))) { if (!all(.splitK(ref$K[i]) %in% c(R$C$ins, R$C$f))) next; x <- report_x(R, ref$var[i], ref$K[i], ref$t[i]); if (!is.null(x)) { rv[i] <- x; found[i] <- TRUE } }
  ref$r <- rv; ref$found <- found
  g <- ref$gams; g[is.na(g)] <- 0
  ref$absdiff <- abs(rv - g)
  ref$reldiff <- ref$absdiff / pmax(abs(g), 1)
  ref
}

#' summary by variable: max relative difference
compare_summary <- function(cmp) {
  s <- do.call(rbind, lapply(split(cmp, cmp$var), function(d) {
    i <- which.max(d$reldiff)
    data.frame(var = d$var[1], n = nrow(d), missing = sum(!d$found), maxrel = d$reldiff[i],
               at = paste(d$K[i], d$t[i]), gams = d$gams[i], r = d$r[i], stringsAsFactors = FALSE)
  }))
  s[order(-s$maxrel), ]
}

#' value of a GAMS report parameter <VAR>X(K, t) from the run (reploop.inc conventions for the variables whose
#' report differs from the level; otherwise the level)
report_x <- function(R, var, K, t) {
  C <- R$C; P <- R$P
  L <- function(n, ...) laglev(R, n, c(...), t)
  k <- .splitK(K)
  switch(var,
    NFFDNG = L("NGOVPAYSCAL", "nffngov") * L("NFFDNG"),
    TRNSFRPC = if (k[2] %in% C$insrow) L("NGOVPAYSCAL", "trngovrow") * L("TRNSFRPC", k[1], k[2])
               else if (k[2] %in% C$insgov) { g01 <- pg(P$govtrnsfr01, k[1], t)
                 L("GOVSPNDSCAL", "trngovgov") * (1 + g01 * L("GOVTRNSFRADJ")) * (L("TRNSFRPC", k[1], k[2]) + g01 * L("GOVTRNSFRADJ2")) * L("POP", k[1]) * L("CPI") }
               else L("TRNSFRPC", k[1], k[2]),
    TRNSFR = if (k[2] %in% C$insrow && k[1] %in% C$insdng && !(k[1] %in% C$hh)) L("NGOVPAYSCAL", "trngovrow") * L("TRNSFR", k[1], k[2])
             else if (k[2] %in% C$insgov && k[1] %in% C$insdng) L("GOVSPNDSCAL", "trngovgov") * L("TRNSFR", k[1], k[2])
             else L("TRNSFR", k[1], k[2]),
    NULL)
}
