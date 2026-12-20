# Reading the SDGSIM Studio input workbooks (equivalent of gdxxrw + $LOADDC in data1.gms).
# Layout: sheet Index lists every symbol (A type, B name, C range, D rdim, E cdim); one-dimensional sets are columns
# of sheet Sets, other symbols have their own sheet. Labels are converted to lower case.

.ROOT <- new.env()
.ROOT$dir <- NULL

set_root <- function(p) { .ROOT$dir <- normalizePath(p, winslash = "/", mustWork = FALSE); invisible(NULL) }
root_dir <- function() .ROOT$dir

#' Folder of the single country (self-contained package) or NULL in the multi-country layout.
single_country_dir <- function() {
  e <- Sys.getenv("SDGSIM_COUNTRY_DIR", "")
  e <- sub("[\\\\/]+$", "", gsub('"', "", trimws(e)))
  if (nzchar(e)) return(normalizePath(e, winslash = "/", mustWork = FALSE))
  if (dir.exists(file.path(root_dir(), "datasets"))) return(sub("[\\\\/]+$", "", root_dir()))
  NULL
}

#' Country base folder (all path logic goes through this function).
country_dir <- function(c = "") {
  sc <- single_country_dir()
  if (!is.null(sc)) {
    if (!(c == "" || c == basename(sc))) stop(sprintf("single-country mode (%s): unknown country %s", basename(sc), c))
    return(sc)
  }
  if (c == "") stop("country name required")
  file.path(root_dir(), "countries", c)
}
datadir <- function(c) file.path(country_dir(c), "datasets")

workbook_paths <- function(c) {
  d <- datadir(c)
  if (!dir.exists(d)) stop(sprintf("no datasets folder for country %s (%s)", c, d))
  fs <- list.files(d)
  g <- fs[grepl("-general-data\\.xlsx$", tolower(fs)) & !startsWith(fs, "~")]
  s <- fs[grepl("-sdg-data\\.xlsx$", tolower(fs)) & !startsWith(fs, "~")]
  if (!length(g)) stop(sprintf("no <iso>-general-data.xlsx in %s", d))
  list(general = file.path(d, g[1]), sdg = if (length(s)) file.path(d, s[1]) else NULL,
       iso = tolower(strsplit(g[1], "-")[[1]][1]))
}

# ---------------------------------------------------------------- cell helpers
.fmtnum <- function(x) if (is.finite(x) && x == round(x) && abs(x) < 1e15) format(x, scientific = FALSE, trim = TRUE) else as.character(x)

#' sheet as label matrix L (lower-case text / formatted numbers, "" for blanks) and number matrix N (NA if not numeric)
read_sheet <- function(path, sheet) {
  tb <- suppressMessages(readxl::read_excel(path, sheet = sheet, col_names = FALSE, col_types = "list",
                                            range = cellranger::cell_limits(c(1, 1), c(NA, NA)), .name_repair = "minimal"))
  nr <- nrow(tb); nc <- ncol(tb)
  L <- matrix("", nr, nc); N <- matrix(NA_real_, nr, nc)
  for (j in seq_len(nc)) {
    col <- tb[[j]]
    for (i in seq_len(nr)) {
      x <- col[[i]]
      if (is.null(x) || length(x) == 0 || (length(x) == 1 && is.na(x))) next
      if (is.numeric(x)) { N[i, j] <- x; L[i, j] <- .fmtnum(x) }
      else if (is.logical(x)) { N[i, j] <- as.numeric(x); L[i, j] <- tolower(as.character(x)) }
      else L[i, j] <- tolower(trimws(as.character(x)))
    }
  }
  list(L = L, N = N)
}

.cellL <- function(M, r, c) if (r <= nrow(M$L) && c <= ncol(M$L)) M$L[r, c] else ""
.cellV <- function(M, r, c) {
  if (r > nrow(M$L) || c > ncol(M$L)) return(NULL)
  if (!is.na(M$N[r, c])) return(M$N[r, c])
  s <- M$L[r, c]
  if (s == "") return(NULL)
  if (s == "eps") return(EPS)
  if (s %in% c("inf", "+inf")) return(Inf)
  if (s == "-inf") return(-Inf)
  if (s %in% c("na", "undf")) return(NULL)
  v <- suppressWarnings(as.numeric(s))
  if (is.na(v)) stop(sprintf("non-numeric cell value '%s'", s))
  v
}

.parse_range <- function(rng) {
  p <- strsplit(rng, "!", fixed = TRUE)[[1]]
  m <- regmatches(toupper(p[2]), regexec("^([A-Z]+)([0-9]+)", toupper(p[2])))[[1]]
  col <- 0
  for (ch in strsplit(m[2], "")[[1]]) col <- col * 26 + (utf8ToInt(ch) - utf8ToInt("A") + 1)
  list(sheet = p[1], row = as.integer(m[3]), col = col)
}

#' Read one workbook into the data object D (environment with sets, msets, pars, order, uel).
read_workbook <- function(path, D) {
  # sheet names in the workbook keep their case; the Index ranges refer to them
  sheets <- readxl::excel_sheets(path)
  cache <- list()
  getm <- function(sh) {
    if (is.null(cache[[sh]])) {
      nm <- sheets[match(tolower(sh), tolower(sheets))]
      cache[[sh]] <<- read_sheet(path, nm)
    }
    cache[[sh]]
  }
  ix <- getm("Index")
  adduel <- function(x) for (y in x) if (y != "" && !exists(y, envir = D$uelset, inherits = FALSE)) {
    assign(y, TRUE, envir = D$uelset); D$uel[[length(D$uel) + 1L]] <- y }
  for (r in seq.int(2, nrow(ix$L))) {
    typ <- .cellL(ix, r, 1)
    if (!(typ %in% c("set", "par"))) next
    name <- .cellL(ix, r, 2)
    # the range keeps its original case (sheet names)
    rng <- .cellL(ix, r, 3)
    rdim <- as.integer(.cellV(ix, r, 4) %||% 0); cdim <- as.integer(.cellV(ix, r, 5) %||% 0)
    pr <- .parse_range(rng)
    M <- getm(pr$sheet)
    r0 <- pr$row; c0 <- pr$col
    D$order <- c(D$order, name)
    nr <- nrow(M$L)
    if (typ == "set") {
      if (rdim + cdim == 1) {
        els <- character(0)
        if (nr >= r0) for (i in r0:nr) { x <- .cellL(M, i, c0); if (x == "") next; els <- c(els, x); adduel(x) }
        D$sets[[name]] <- unique(els)
      } else {
        ks <- character(0)
        if (nr >= r0) for (i in r0:nr) {
          k <- vapply(0:(rdim - 1), function(j) .cellL(M, i, c0 + j), "")
          if (any(k == "")) next
          adduel(k); ks <- c(ks, paste(k, collapse = "|"))
        }
        D$msets[[name]] <- TSet(unique(ks))
      }
    } else {
      p <- Par()
      if (rdim == 0 && cdim == 0) {
        v <- .cellV(M, r0, c0)
        if (!is.null(v)) assign("_", v, envir = p)
      } else if (cdim == 0) {
        if (nr >= r0) for (i in r0:nr) {
          k <- vapply(0:(rdim - 1), function(j) .cellL(M, i, c0 + j), "")
          if (any(k == "")) next
          v <- .cellV(M, i, c0 + rdim)
          if (is.null(v) || v == 0) next
          adduel(k); assign(paste(k, collapse = "|"), v, envir = p)
        }
      } else {
        hdr <- list()
        nc <- ncol(M$L)
        if (nc >= c0 + rdim) for (j in (c0 + rdim):nc) { h <- .cellL(M, r0, j); if (h == "") next; hdr[[length(hdr) + 1]] <- list(j, h); adduel(h) }
        if (nr > r0) for (i in (r0 + 1):nr) {
          k <- vapply(0:(rdim - 1), function(j) .cellL(M, i, c0 + j), "")
          if (any(k == "")) next
          adduel(k)
          kk <- paste(k, collapse = "|")
          for (h in hdr) {
            v <- .cellV(M, i, h[[1]])
            if (is.null(v) || v == 0) next
            assign(paste(kk, h[[2]], sep = "|"), v, envir = p)
          }
        }
      }
      D$pars[[name]] <- p
    }
  }
  invisible(D)
}

.DATA_CACHE <- new.env()

#' load_data(c): reads the two input workbooks of country c (all symbols of the Index sheets).
load_data <- function(c) {
  p <- workbook_paths(c)
  st <- paste(file.mtime(c(p$general, p$sdg)), collapse = ";")
  hit <- .DATA_CACHE[[c]]
  if (!is.null(hit) && identical(hit$stamp, st) && identical(hit$path, p$general)) return(hit$D)
  D <- new.env()
  D$country <- c; D$iso <- p$iso; D$dir <- country_dir(c)
  D$sets <- list(); D$msets <- list(); D$pars <- list(); D$order <- character(0)
  D$uel <- list(); D$uelset <- new.env(hash = TRUE)
  read_workbook(p$general, D)
  if (!is.null(p$sdg)) read_workbook(p$sdg, D)
  D$uel <- unlist(D$uel, use.names = FALSE)
  assign(c, list(D = D, stamp = st, path = p$general), envir = .DATA_CACHE)
  D
}

getset <- function(D, n) D$sets[[n]] %||% character(0)
getmset <- function(D, n) D$msets[[n]] %||% TSet()
getpar <- function(D, n) if (is.null(D$pars[[n]])) Par() else pcopy(D$pars[[n]])

#' SAM of the country as a long data frame (row, col, value in US$ million).
sam <- function(c) {
  D <- load_data(c)
  r <- precs(D$pars[["sam"]])
  o <- order(r$keys)
  data.frame(row = r$k[o, 1], col = r$k[o, 2], value = r$v[o], stringsAsFactors = FALSE)
}
