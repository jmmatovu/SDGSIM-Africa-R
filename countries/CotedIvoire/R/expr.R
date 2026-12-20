# Expression tape with exact derivatives (the role of JuMP's nonlinear expressions in the Julia version and of the
# GAMS model generator). Expressions are built with ordinary R arithmetic on objects of class "ex"; every operation
# appends a node to the current tape. Node ids are created in topological order.
#
# Node types: 1 VAR (a1 = variable index), 2 LIN (constant cst + sum of coef * child), 3 MUL, 4 DIV, 5 POW (child^cst),
# 6 EXP, 7 LOG.
# Evaluation is vectorised by depth level; the Jacobian of the outputs uses the local partial derivatives L (node x
# node, strictly lower triangular): J = S' (I - L)^-1 E, computed by one sparse triangular solve.

.EXT <- new.env()          # holds the current tape (.EXT$T)

new_tape <- function(cap = 32768L) {
  n <- 0L
  op <- integer(cap); a1 <- integer(cap); a2 <- integer(cap); cst <- numeric(cap)
  lst <- integer(cap); lct <- integer(cap)
  lcap <- 2L * cap; nl <- 0L
  lch <- integer(lcap); lco <- numeric(lcap)
  grow <- function() {
    k <- length(op)
    op <<- c(op, integer(k)); a1 <<- c(a1, integer(k)); a2 <<- c(a2, integer(k)); cst <<- c(cst, numeric(k))
    lst <<- c(lst, integer(k)); lct <<- c(lct, integer(k))
  }
  growl <- function(need) {
    while (nl + need > length(lch)) {
      k <- length(lch)
      lch <<- c(lch, integer(k)); lco <<- c(lco, numeric(k))
    }
  }
  node <- function(o, x1, x2, cc) {
    n <<- n + 1L
    if (n > length(op)) grow()
    op[n] <<- o; a1[n] <<- x1; a2[n] <<- x2; cst[n] <<- cc
    structure(n, class = "ex")
  }
  lin <- function(ch, co, c0) {
    m <- length(ch)
    growl(m)
    n <<- n + 1L
    if (n > length(op)) grow()
    op[n] <<- 2L; cst[n] <<- c0; lst[n] <<- nl + 1L; lct[n] <<- m
    if (m) { idx <- nl + seq_len(m); lch[idx] <<- ch; lco[idx] <<- co; nl <<- nl + m }
    structure(n, class = "ex")
  }
  info <- function(i) list(op = op[i], cst = cst[i], start = lst[i], cnt = lct[i])
  terms <- function(i) { s <- lst[i]; m <- lct[i]; if (m == 0) list(ch = integer(0), co = numeric(0)) else
    list(ch = lch[s:(s + m - 1L)], co = lco[s:(s + m - 1L)]) }
  isop <- function(i) op[i]
  dump <- function() list(n = n, op = op[seq_len(n)], a1 = a1[seq_len(n)], a2 = a2[seq_len(n)], cst = cst[seq_len(n)],
                          lst = lst[seq_len(n)], lct = lct[seq_len(n)], lch = lch[seq_len(nl)], lco = lco[seq_len(nl)])
  list(node = node, lin = lin, terms = terms, isop = isop, info = info, dump = dump, size = function() n)
}

is.ex <- function(x) inherits(x, "ex")
#' TRUE if x is the number 0 (not an expression)
is0 <- function(x) !is.ex(x) && x == 0
.INL <- 24L                # LIN nodes with at most this many terms are inlined into sums

#' sum of a list of terms (numbers and expressions)
xsum <- function(terms) {
  if (!length(terms)) return(0)
  T <- .EXT$T
  c0 <- 0; ch <- integer(0); co <- numeric(0)
  nterm <- 0L
  chl <- vector("list", length(terms)); col <- vector("list", length(terms))
  for (i in seq_along(terms)) {
    x <- terms[[i]]
    if (is.ex(x)) {
      id <- unclass(x)
      if (T$isop(id) == 2L) {
        inf <- T$info(id)
        if (inf$cnt <= .INL) {
          tm <- T$terms(id); c0 <- c0 + inf$cst
          chl[[i]] <- tm$ch; col[[i]] <- tm$co
          next
        }
      }
      chl[[i]] <- id; col[[i]] <- 1
    } else {
      c0 <- c0 + x
    }
  }
  ch <- unlist(chl, use.names = FALSE); co <- unlist(col, use.names = FALSE)
  if (!length(ch)) return(c0)
  keep <- co != 0
  ch <- ch[keep]; co <- co[keep]
  if (!length(ch)) return(c0)
  if (length(ch) == 1L && co == 1 && c0 == 0) return(structure(ch, class = "ex"))
  T$lin(ch, co, c0)
}

ex_scale <- function(e, s) {
  if (!is.ex(e)) return(e * s)
  if (s == 0) return(0)
  if (s == 1) return(e)
  T <- .EXT$T
  id <- unclass(e)
  if (T$isop(id) == 2L) {
    inf <- T$info(id)
    if (inf$cnt <= .INL) { tm <- T$terms(id); return(T$lin(tm$ch, tm$co * s, inf$cst * s)) }
  }
  T$lin(id, s, 0)
}

ex_mul <- function(e1, e2) {
  if (!is.ex(e1)) return(ex_scale(e2, e1))
  if (!is.ex(e2)) return(ex_scale(e1, e2))
  i1 <- unclass(e1); i2 <- unclass(e2)
  if (i1 == i2) return(.EXT$T$node(5L, i1, 0L, 2))
  .EXT$T$node(3L, i1, i2, 0)
}
ex_div <- function(e1, e2) {
  if (!is.ex(e2)) return(ex_scale(e1, 1 / e2))
  if (!is.ex(e1)) { if (e1 == 0) return(0); return(ex_scale(.EXT$T$node(5L, unclass(e2), 0L, -1), e1)) }
  if (unclass(e1) == unclass(e2)) return(1)
  .EXT$T$node(4L, unclass(e1), unclass(e2), 0)
}
#' power with a constant exponent (keeps constants constant)
pw <- function(x, e) {
  if (is.ex(e)) stop("pw: variable exponent not supported")
  if (!is.ex(x)) return(x^e)
  if (e == 1) return(x)
  if (e == 0) return(1)
  .EXT$T$node(5L, unclass(x), 0L, e)
}

Ops.ex <- function(e1, e2) {
  g <- .Generic
  if (g == "+") {
    if (missing(e2)) return(e1)
    return(xsum(list(e1, e2)))
  }
  if (g == "-") {
    if (missing(e2)) return(ex_scale(e1, -1))
    return(xsum(list(e1, ex_scale(e2, -1))))
  }
  if (g == "*") return(ex_mul(e1, e2))
  if (g == "/") return(ex_div(e1, e2))
  if (g == "^") return(pw(e1, e2))
  stop("operator ", g, " not supported for model expressions")
}
Math.ex <- function(x, ...) {
  g <- .Generic
  if (g == "exp") return(.EXT$T$node(6L, unclass(x), 0L, 0))
  if (g == "log") return(.EXT$T$node(7L, unclass(x), 0L, 0))
  if (g == "sqrt") return(pw(x, 0.5))
  stop("function ", g, " not supported for model expressions")
}
#' product of a list of factors
xprod <- function(fs) { r <- 1; for (f in fs) r <- r * f; r }

# ------------------------------------------------------------------------------------------- compiled system
#' Compile the tape for the outputs `outs` (node ids) and the variable nodes `vnodes` (variable i <-> node vnodes[i]).
compile_tape <- function(T, outs, vnodes) {
  d <- T$dump()
  n <- d$n
  op <- d$op; a1 <- d$a1; a2 <- d$a2; cst <- d$cst
  # LIN terms: owner node of every term
  owner <- rep.int(seq_len(n), ifelse(op == 2L, d$lct, 0L))
  starts <- d$lst[op == 2L & d$lct > 0]
  # terms are stored contiguously in creation order; rebuild child/coef vectors in owner order
  tix <- unlist(lapply(which(op == 2L & d$lct > 0), function(i) d$lst[i]:(d$lst[i] + d$lct[i] - 1L)), use.names = FALSE)
  lch <- d$lch[tix]; lco <- d$lco[tix]
  # depth
  dep <- integer(n)
  linmax <- integer(n)
  # sequential pass (ids are topological)
  lowner <- owner
  # max child depth for LIN nodes, computed on the fly
  tstart <- integer(n); tcnt <- integer(n)
  if (length(lowner)) {
    rl <- rle(lowner)
    pos <- cumsum(c(1L, head(rl$lengths, -1)))
    tstart[rl$values] <- pos; tcnt[rl$values] <- rl$lengths
  }
  for (i in seq_len(n)) {
    o <- op[i]
    if (o == 1L) dep[i] <- 0L
    else if (o == 2L) { m <- tcnt[i]; dep[i] <- if (m) 1L + max(dep[lch[tstart[i]:(tstart[i] + m - 1L)]]) else 1L }
    else if (o == 3L || o == 4L) dep[i] <- 1L + max(dep[a1[i]], dep[a2[i]])
    else dep[i] <- 1L + dep[a1[i]]
  }
  maxd <- max(dep)
  levels <- vector("list", maxd)
  for (k in seq_len(maxd)) {
    ids <- which(dep == k)
    lv <- list()
    for (o in 3:7) { s <- ids[op[ids] == o]; if (length(s)) lv[[as.character(o)]] <- s }
    li <- ids[op[ids] == 2L]
    if (length(li)) {
      sel <- owner %in% li
      rows <- match(owner[sel], li)
      lv$lin <- li
      lv$A <- Matrix::sparseMatrix(i = rows, j = lch[sel], x = lco[sel], dims = c(length(li), n))
      lv$c0 <- cst[li]
    }
    levels[[k]] <- lv
  }
  # edges of the local derivative matrix (i <- j)
  linE <- list(i = owner, j = lch, x = lco)
  m3 <- which(op == 3L); m4 <- which(op == 4L); m5 <- which(op == 5L); m6 <- which(op == 6L); m7 <- which(op == 7L)
  ei <- c(owner, m3, m3, m4, m4, m5, m6, m7)
  ej <- c(lch, a1[m3], a2[m3], a1[m4], a2[m4], a1[m5], a1[m6], a1[m7])
  ne <- length(ei)
  # template of the transposed matrix U = (I - L)' (upper, unit diagonal): entry (j, i) = -L[i, j]
  key <- (as.numeric(ei) - 1) * n + ej          # column i of U (= row i of L), row j
  o <- order(key)
  uk <- unique(key[o])
  grp <- match(key[o], uk)
  ui <- ((uk - 1) %% n) + 1                      # row of U = j
  uj <- ((uk - 1) %/% n) + 1                     # col of U = i
  U <- Matrix::sparseMatrix(i = ui, j = uj, x = rep(1, length(uk)), dims = c(n, n), triangular = TRUE)
  # sparseMatrix sorts by column then row: our uk ordering is (col i, row j) -> same order
  U <- as(U, "triangularMatrix")
  U@diag <- "U"
  S <- Matrix::sparseMatrix(i = outs, j = seq_along(outs), x = 1, dims = c(n, length(outs)))
  list(n = n, op = op, a1 = a1, a2 = a2, cst = cst, levels = levels, vnodes = vnodes, outs = outs,
       lco = lco, m3 = m3, m4 = m4, m5 = m5, m6 = m6, m7 = m7, ord = o, grp = grp, ng = length(uk), U = U, S = S)
}

#' values of all nodes for variable values x
tape_eval <- function(K, x) {
  v <- numeric(K$n)
  v[K$vnodes] <- x
  a1 <- K$a1; a2 <- K$a2; cst <- K$cst
  for (lv in K$levels) {
    s <- lv[["3"]]; if (!is.null(s)) v[s] <- v[a1[s]] * v[a2[s]]
    s <- lv[["4"]]; if (!is.null(s)) v[s] <- v[a1[s]] / v[a2[s]]
    s <- lv[["5"]]; if (!is.null(s)) v[s] <- v[a1[s]]^cst[s]
    s <- lv[["6"]]; if (!is.null(s)) v[s] <- exp(v[a1[s]])
    s <- lv[["7"]]; if (!is.null(s)) v[s] <- suppressWarnings(log(v[a1[s]]))
    if (!is.null(lv$lin)) v[lv$lin] <- lv$c0 + as.vector(lv$A %*% v)
  }
  v
}

#' Jacobian of the outputs w.r.t. the variables (sparse, outputs x variables) from node values v
tape_jac <- function(K, v) {
  a1 <- K$a1; a2 <- K$a2; cst <- K$cst
  m3 <- K$m3; m4 <- K$m4; m5 <- K$m5; m6 <- K$m6; m7 <- K$m7
  vals <- c(K$lco, v[a2[m3]], v[a1[m3]], 1 / v[a2[m4]], -v[a1[m4]] / v[a2[m4]]^2,
            cst[m5] * v[a1[m5]]^(cst[m5] - 1), v[m6], 1 / v[a1[m7]])
  U <- K$U
  U@x <- -as.vector(rowsum(vals[K$ord], K$grp, reorder = FALSE))
  Z <- Matrix::solve(U, K$S)                       # (I - L)' Z = S
  Matrix::t(Z[K$vnodes, , drop = FALSE])
}
