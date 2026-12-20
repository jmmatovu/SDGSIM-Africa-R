# GAMS-like helpers: sparse parameters (missing = 0, assigning 0 deletes the record, EPS kept as a non-zero
# record), ordered one-dimensional sets (character vectors), tuple sets and a name space (environment).
# Keys of multi-dimensional records are the labels joined with "|".

EPS <- 5e-324                          # GAMS EPS: zero in arithmetic, non-zero in $-conditions

Par <- function() new.env(hash = TRUE, parent = emptyenv())
pk <- function(...) paste(..., sep = "|")
"%||%" <- function(a, b) if (is.null(a)) b else a

#' value of a record (0 if missing)
pg <- function(p, ...) {
  v <- p[[paste(..., sep = "|")]]
  if (is.null(v)) 0 else v
}
#' value by ready key
pgk <- function(p, k) { v <- p[[k]]; if (is.null(v)) 0 else v }
#' set a record (0 deletes)
pset <- function(p, v, ...) {
  k <- paste(..., sep = "|")
  if (v == 0) { if (exists(k, envir = p, inherits = FALSE)) rm(list = k, envir = p) } else assign(k, v, envir = p)
  invisible(v)
}
psetk <- function(p, k, v) {
  if (v == 0) { if (exists(k, envir = p, inherits = FALSE)) rm(list = k, envir = p) } else assign(k, v, envir = p)
  invisible(v)
}
phas <- function(p, ...) exists(paste(..., sep = "|"), envir = p, inherits = FALSE)
pkeys <- function(p) if (is.null(p)) character(0) else ls(p, all.names = TRUE, sorted = TRUE)
pvals <- function(p, keys = pkeys(p)) if (length(keys)) unlist(mget(keys, envir = p), use.names = FALSE) else numeric(0)
plen <- function(p) if (is.null(p)) 0L else length(ls(p, all.names = TRUE, sorted = FALSE))
pempty <- function(p) plen(p) == 0
ptotal <- function(p) sum(pvals(p))
#' split keys into a matrix of labels (one column per dimension)
ksplit <- function(keys) {
  if (!length(keys)) return(matrix(character(0), 0, 0))
  s <- strsplit(keys, "|", fixed = TRUE)
  do.call(rbind, s)
}
#' records as data frame: k1..kn, value
precs <- function(p) {
  ks <- pkeys(p)
  if (!length(ks)) return(NULL)
  m <- ksplit(ks)
  list(k = m, v = pvals(p, ks), keys = ks)
}
pcopy <- function(p) {
  if (is.null(p)) return(Par())
  q <- Par()
  ks <- ls(p, all.names = TRUE, sorted = FALSE)
  if (length(ks)) list2env(mget(ks, envir = p), envir = q)
  q
}
#' delete records whose key matches the pattern (NA = wildcard)
pclear <- function(p, ...) {
  pat <- c(...)
  ks <- pkeys(p)
  if (!length(ks)) return(invisible(p))
  m <- ksplit(ks)
  ok <- rep(TRUE, length(ks))
  for (i in seq_along(pat)) if (!is.na(pat[i])) ok <- ok & m[, i] == pat[i]
  if (any(ok)) rm(list = ks[ok], envir = p)
  invisible(p)
}
#' records matching a pattern: list(k = label matrix, v = values)
pmatch <- function(p, ...) {
  pat <- c(...)
  r <- precs(p)
  if (is.null(r)) return(list(k = matrix(character(0), 0, length(pat)), v = numeric(0)))
  ok <- rep(TRUE, length(r$v))
  for (i in seq_along(pat)) if (!is.na(pat[i])) ok <- ok & r$k[, i] == pat[i]
  list(k = r$k[ok, , drop = FALSE], v = r$v[ok])
}
#' parameter from a named vector (names = keys)
pfrom <- function(v) { p <- Par(); v <- v[v != 0]; if (length(v)) list2env(as.list(v), envir = p); p }

# ---------------------------------------------------------------- tuple sets ("a|b" keys)
TSet <- function(keys = character(0)) {
  e <- new.env(hash = TRUE, parent = emptyenv())
  if (length(keys)) list2env(setNames(as.list(rep(TRUE, length(keys))), keys), envir = e)
  e
}
tadd <- function(s, ...) assign(paste(..., sep = "|"), TRUE, envir = s)
thas <- function(s, ...) exists(paste(..., sep = "|"), envir = s, inherits = FALSE)
thask <- function(s, k) exists(k, envir = s, inherits = FALSE)
tkeys <- function(s) ls(s, all.names = TRUE, sorted = TRUE)
tlen <- function(s) length(ls(s, all.names = TRUE, sorted = FALSE))
#' tuples as a label matrix
tmat <- function(s) { k <- tkeys(s); if (!length(k)) matrix(character(0), 0, 0) else ksplit(k) }
tcopy <- function(s) TSet(tkeys(s))

# ---------------------------------------------------------------- sums over sets
ssum <- function(it, f) { s <- 0; for (x in it) s <- s + f(x); s }
sprod <- function(it, f) { s <- 1; for (x in it) s <- s * f(x); s }
smax <- function(it, f, d = -Inf) { s <- d; for (x in it) s <- max(s, f(x)); s }
sany <- function(it, f) { for (x in it) if (isTRUE(f(x))) return(TRUE); FALSE }
sub_set <- function(parent, f) { if (!length(parent)) return(character(0)); parent[vapply(parent, function(x) isTRUE(f(x)), TRUE)] }
union_set <- function(a, b) c(a, b[!(b %in% a)])
minus <- function(a, b) a[!(a %in% b)]
inter <- function(a, b) a[a %in% b]
ord <- function(s, x) { i <- match(x, s); if (is.na(i)) 0L else i }
nz <- function(x) x != 0
