# Excel input-workbook writer in the SDGSIM Studio layout (Contents, Index, Sources, Sets, one sheet per symbol).
# R port of builder/wbwriter.py (openxlsx instead of openpyxl). Values that are assumptions are written in RED.

BLOG <- new.env(); BLOG$lines <- character(0)
blog <- function(...) { s <- paste(...); BLOG$lines <- c(BLOG$lines, s); cat(s, "\n", sep = ""); flush.console() }

#' a symbol: set or parameter with ordered records (key = character vector of length dims, joined with "|")
new_sym <- function(name, typ, dims, desc = "", src = "", assumed = FALSE) {
  s <- new.env()
  s$name <- name; s$typ <- typ; s$dims <- dims; s$desc <- desc; s$src <- src; s$assumed <- assumed
  s$k <- character(0); s$v <- numeric(0); s$red <- logical(0); s$ix <- new.env(hash = TRUE)
  s$add <- function(key, v = NA_real_, red = FALSE) {
    kk <- paste(as.character(key), collapse = "|")
    i <- s$ix[[kk]]
    if (is.null(i)) { i <- length(s$k) + 1L; s$ix[[kk]] <- i; s$k[i] <- kk; s$red[i] <- FALSE }
    s$v[i] <- if (is.null(v)) NA_real_ else as.numeric(v)
    if (red) s$red[i] <- TRUE
    invisible(NULL)
  }
  s$has <- function(key) !is.null(s$ix[[paste(as.character(key), collapse = "|")]])
  s$get <- function(key) { i <- s$ix[[paste(as.character(key), collapse = "|")]]; if (is.null(i)) NULL else s$v[i] }
  s$keys <- function() strsplit(s$k, "|", fixed = TRUE)
  s$n <- function() length(s$k)
  s
}

new_wb <- function(title, country = "") {
  W <- new.env(); W$title <- title; W$country <- country; W$syms <- list()
  W$sym <- function(name, typ, dims, desc, src, assumed = FALSE) { s <- new_sym(name, typ, dims, desc, src, assumed); W$syms[[name]] <- s; s }
  W$write <- function(path) wb_write(W, path)
  W
}

.col_letter <- function(j) openxlsx::int2col(j)

wb_write <- function(W, path) {
  wb <- openxlsx::createWorkbook()
  RED <- openxlsx::createStyle(fontColour = "#C00000")
  BOLD <- openxlsx::createStyle(textDecoration = "bold")
  HDR <- openxlsx::createStyle(textDecoration = "bold", fontColour = "#FFFFFF", fgFill = "#1F3864")
  TXT <- openxlsx::createStyle(numFmt = "@")
  for (s in c("Contents", "Index", "Sources", "Sets")) openxlsx::addWorksheet(wb, s)
  wr <- function(sh, r, c, x) openxlsx::writeData(wb, sh, x, startRow = r, startCol = c, colNames = FALSE)
  wr("Index", 1, 1, t(c("", "", "", "rdim", "cdim", "values")))
  wr("Sets", 1, 1, "One-dimensional sets (one per column, elements from row 6)")
  wr("Sets", 2, 1, c("set", "description", "domain"))
  wr("Contents", 1, 2, sprintf("SDGSIM input data - %s (%s)", W$country, basename(path)))
  openxlsx::addStyle(wb, "Contents", openxlsx::createStyle(fontSize = 15, textDecoration = "bold", fontColour = "#1F3864"), 1, 2)
  wr("Contents", 2, 2, paste0("Edit the data sheets, save, then use SDGSIM Studio > Data > Compile Excel data.  Values in RED are ",
                              "ASSUMPTIONS / placeholders (template or illustrative values) to be replaced with country data."))
  openxlsx::addStyle(wb, "Contents", openxlsx::createStyle(textDecoration = "italic", fontColour = "#C00000"), 2, 2)
  wr("Contents", 4, 1, t(c("", "#", "Symbol", "Type", "Dim", "Description", "Records", "Source / status", "Sheet")))
  openxlsx::addStyle(wb, "Contents", HDR, 4, 1:9, gridExpand = TRUE)
  wr("Sources", 1, 1, t(c("Symbol", "Description", "Source", "Status")))
  openxlsx::addStyle(wb, "Sources", HDR, 1, 1:4, gridExpand = TRUE)
  used <- c("Contents", "Index", "Sources", "Sets")
  col <- 1; ixrow <- 1; conrow <- 4; sorow <- 1
  ixapp <- function(x) { ixrow <<- ixrow + 1; wr("Index", ixrow, 1, as.data.frame(t(x), stringsAsFactors = FALSE)) }
  for (i in seq_along(W$syms)) {
    s <- W$syms[[i]]; nm <- s$name; d <- length(s$dims)
    anyred <- any(s$red)
    status <- if (s$assumed) "ASSUMPTION - replace" else if (anyred) "partly assumed (red cells)" else "data"
    keys <- s$keys(); n <- s$n()
    if (s$typ == "set" && d == 1) {
      col <- col + 1; L <- .col_letter(col)
      wr("Sets", 2, col, nm); openxlsx::addStyle(wb, "Sets", BOLD, 2, col)
      wr("Sets", 3, col, s$desc); wr("Sets", 4, col, paste(s$dims, collapse = ","))
      if (n) {
        wr("Sets", 6, col, vapply(keys, `[`, "", 1))
        openxlsx::addStyle(wb, "Sets", TXT, 6:(5 + n), col, stack = TRUE)
        rr <- if (s$assumed) seq_len(n) else which(s$red)
        if (length(rr)) openxlsx::addStyle(wb, "Sets", RED, 5 + rr, col, stack = TRUE)
      }
      ixapp(list("set", nm, sprintf("Sets!%s6:%s%d", L, L, 6 + n + 100), 1, 0, "NoData"))
      sheet <- paste0("Sets!", L)
    } else {
      sh <- substr(nm, 1, 31)
      while (sh %in% used) sh <- paste0(substr(sh, 1, 29), "_", length(used))
      used <- c(used, sh)
      openxlsx::addWorksheet(wb, sh)
      wr(sh, 1, 1, if (d) sprintf("%s(%s)", nm, paste(s$dims, collapse = ",")) else nm)
      openxlsx::addStyle(wb, sh, openxlsx::createStyle(textDecoration = "bold", fontSize = 13, fontColour = "#1F3864"), 1, 1)
      wr(sh, 2, 1, s$desc)
      wr(sh, 3, 1, paste0("Source: ", s$src, if (s$assumed || anyred) "   (RED = assumption / placeholder)" else ""))
      openxlsx::addStyle(wb, sh, openxlsx::createStyle(fontSize = 8, fontColour = if (s$assumed || anyred) "#C00000" else "#595959"), 3, 1)
      redrows <- if (s$assumed) seq_len(n) else which(s$red)
      if (s$typ == "set") {
        wr(sh, 5, 1, t(s$dims)); openxlsx::addStyle(wb, sh, BOLD, 5, seq_len(d), gridExpand = TRUE)
        if (n) {
          m <- do.call(rbind, keys); wr(sh, 6, 1, as.data.frame(m, stringsAsFactors = FALSE))
          openxlsx::addStyle(wb, sh, TXT, 6:(5 + n), seq_len(d), gridExpand = TRUE, stack = TRUE)
          if (length(redrows)) openxlsx::addStyle(wb, sh, RED, 5 + redrows, seq_len(d), gridExpand = TRUE, stack = TRUE)
        }
        ixapp(list("set", nm, sprintf("%s!A6", sh), d, 0, "NoData"))
      } else if (d == 0) {
        v <- if (n) s$v[1] else NA
        if (!is.na(v)) wr(sh, 5, 1, v)
        if (s$assumed) openxlsx::addStyle(wb, sh, RED, 5, 1)
        ixapp(list("par", nm, sprintf("%s!A5", sh), 0, 0))
      } else if (d == 1) {
        wr(sh, 4, 1, t(c(s$dims[1], "value"))); openxlsx::addStyle(wb, sh, BOLD, 4, 1:2, gridExpand = TRUE)
        if (n) {
          wr(sh, 5, 1, vapply(keys, `[`, "", 1)); openxlsx::addStyle(wb, sh, TXT, 5:(4 + n), 1, stack = TRUE)
          v <- s$v; v[is.na(v)] <- NA; wr(sh, 5, 2, v)
          if (length(redrows)) openxlsx::addStyle(wb, sh, RED, 4 + redrows, 2, stack = TRUE)
        }
        ixapp(list("par", nm, sprintf("%s!A5", sh), 1, 0))
      } else {
        rk <- vapply(keys, function(k) paste(k[-d], collapse = "|"), ""); ck <- vapply(keys, function(k) k[d], "")
        rows <- unique(rk); cols <- unique(ck)
        if (d == 2 && s$dims[1] == s$dims[2]) { rows <- c(rows, cols[!cols %in% rows]); cols <- rows }
        wr(sh, 5, 1, t(s$dims[-d])); openxlsx::addStyle(wb, sh, BOLD, 5, seq_len(d - 1), gridExpand = TRUE)
        if (!n) { ixapp(list("par", nm, sprintf("%s!A5", sh), d - 1, 1)); sheet <- sh
          conrow <- conrow + 1; wr("Contents", conrow, 1, data.frame("", i, nm, s$typ, d, s$desc, n, status, sheet, stringsAsFactors = FALSE))
          sorow <- sorow + 1; wr("Sources", sorow, 1, data.frame(nm, s$desc, s$src, status, stringsAsFactors = FALSE)); next }
        wr(sh, 5, d, t(cols)); openxlsx::addStyle(wb, sh, openxlsx::createStyle(textDecoration = "bold", numFmt = "@"), 5, d - 1 + seq_along(cols), gridExpand = TRUE)
        rm <- do.call(rbind, strsplit(rows, "|", fixed = TRUE)); if (is.null(dim(rm))) rm <- matrix(rm, ncol = d - 1)
        wr(sh, 6, 1, as.data.frame(rm, stringsAsFactors = FALSE))
        openxlsx::addStyle(wb, sh, TXT, 5 + seq_along(rows), seq_len(d - 1), gridExpand = TRUE, stack = TRUE)
        M <- matrix(NA_real_, length(rows), length(cols)); ri <- match(rk, rows); ci <- match(ck, cols)
        M[cbind(ri, ci)] <- s$v
        openxlsx::writeData(wb, sh, as.data.frame(M), startRow = 6, startCol = d, colNames = FALSE, keepNA = FALSE)
        if (length(redrows)) openxlsx::addStyle(wb, sh, RED, 5 + ri[redrows], d - 1 + ci[redrows], gridExpand = FALSE, stack = TRUE)
        ixapp(list("par", nm, sprintf("%s!A5", sh), d - 1, 1))
      }
      sheet <- sh
    }
    conrow <- conrow + 1
    wr("Contents", conrow, 1, data.frame("", i, nm, s$typ, d, s$desc, n, status, sheet, stringsAsFactors = FALSE))
    if (s$assumed || anyred) openxlsx::addStyle(wb, "Contents", RED, conrow, 8)
    sorow <- sorow + 1
    wr("Sources", sorow, 1, data.frame(nm, s$desc, s$src, status, stringsAsFactors = FALSE))
    if (s$assumed || anyred) openxlsx::addStyle(wb, "Sources", RED, sorow, 4)
  }
  openxlsx::setColWidths(wb, "Contents", 1:9, c(2, 5, 18, 8, 5, 60, 9, 26, 14))
  openxlsx::setColWidths(wb, "Sources", 1:4, c(18, 60, 70, 26))
  openxlsx::setColWidths(wb, "Index", 3, 22)
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
  blog(sprintf("written %s (%d symbols)", path, length(W$syms)))
}
