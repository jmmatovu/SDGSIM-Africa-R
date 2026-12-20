# The closure: which variables are fixed in year t and at which value (net effect of the .FX/.LO/.UP statements
# of mod.gms, macclos.inc, facclos.inc, par-defn-sim.inc). Variable index k = character vector; K = "k1|k2".

lk <- function(K, t) if (K == "") t else paste(K, t, sep = "|")
.rule <- function(R, n, ...) pg(R$rules[[n]], ...)
L0v <- function(R, n, K, t) lev(R$L0, n, lk(K, t))

.FREE_ALWAYS <- c("PA", "QA", "PVA", "EH", "EG", "YG", "GSAV", "FSAV", "GDPNOM", "ABSNOM", "GDPREAL", "TRDGDP", "PVAAVG",
                  "QHPC", "GNEPC", "INVVALDNG", "WALRAS", "WFRES", "QFAGGTOP", "GOVREC", "NGOVPAY", "DKNGGDP", "DKNGABS",
                  "GDPNOMASHR", "ZEDU")

#' value at which variable n(k) is fixed in year t, or NULL if endogenous
fixval <- function(R, n, k, t) {
  C <- R$C; P <- R$P; S <- C$S
  T0 <- t == C$tmin
  K <- paste(k, collapse = "|")
  x0 <- function() L0v(R, n, K, t)
  sim <- R$sim
  fx <- sim$fix[[paste(n, K, t, sep = "#")]]
  if (!is.null(fx)) return(fx)
  if (n %in% .FREE_ALWAYS) return(NULL)
  k1 <- k[1]
  switch(n,
    PDD = , PDS = , QD = return(if (k1 %in% C$cd) NULL else 0),
    PE = , QE = return(if (k1 %in% C$ce) NULL else 0),
    PM = , QM = return(if (k1 %in% C$cm) NULL else 0),
    QQ = return(if (k1 %in% C$cd || k1 %in% C$cm) NULL else 0),
    PQ = return(NULL),
    PX = , QX = return(if (k1 %in% C$cd || k1 %in% C$ce) NULL else 0),
    PXAC = , QXAC = return(if (sv(S, k1, k[2]) != 0) NULL else 0),
    QT = return(if (k1 %in% C$ct) NULL else 0),
    PWM = { v <- sim$pwm[[pk(k1, t)]]; return(if (!is.null(v)) v else x0()) },
    PWE = { v <- sim$pwe[[pk(k1, t)]]; return(if (!is.null(v)) v else x0()) },
    TQ = return(pg(P$tq, k1, t)),
    PINTA = return(if (sany(C$c, function(cc) pg(P$ica, cc, k1, t) != 0)) NULL else 0),
    QINTA = return(if (sany(C$c, function(cc) sv(S, cc, k1) != 0)) NULL else 0),
    QINT = return(if (sv(S, k1, k[2]) != 0 && k[2] %in% C$a) NULL else 0),
    PK = {
      if (!(k1 %in% C$fcap)) return(0)
      if (k1 %in% C$fcapgov && !sany(C$insgov, function(g) pg(C$qfins0, g, k1, t) != 0)) return(0)
      return(NULL)
    },
    QINV = return(if (sany(C$fcap, function(ff) thas(C$mfcapinv, ff, k[2]) && pg(C$capcomp0, k1, ff, t) != 0)) NULL else 0),
    QH = return(if (sv(S, k1, k[2]) != 0) NULL else 0),
    QVA = , QVA1 = return(if (pg(C$alphava00, k1) != 0) NULL else 0),
    ALPHAVA = {
      if (!sany(C$f, function(ff) pg(C$delta_va, ff, k1) != 0)) return(0)
      if (T0) return(x0())
      return(NULL)
    },
    ALPHAVA2 = return(if (T0) x0() else NULL),
    CALTFPGT = {
      if (T0) return(0)
      if (R$gdpfix) return(NULL)
      v <- sim$caltfpgt[[t]]; return(if (is.null(v)) 0 else v)
    },
    TFP01 = return(x0()),
    GDPREALFC = return(if (!T0 && R$gdpfix) x0() else NULL),
    FPRD = {
      ff <- k1; aa <- k[2]
      if (!(pg(C$delta_va, ff, aa) != 0 || sany(C$f, function(fp) pg(C$delta_va2, ff, fp, aa) != 0))) return(0)
      if (ff %in% C$fagg && ff %in% C$flab) return(1)
      if (!is.null(R$fpelasfa[[pk(ff, aa)]])) return(NULL)
      return(pg(P$fprdbar, ff, aa, t))
    },
    QF = {
      ff <- k1; aa <- k[2]
      if (!(thas(C$mfa, ff, aa) || sany(C$f, function(fp) thas(C$mfa2, ff, fp, aa)) || (ff %in% C$fcapgov && sv(S, ff, aa) != 0))) return(0)
      return(NULL)
    },
    WF = {
      ff <- k1
      m2 <- C$.mfa2m
      if (is.null(m2)) { m2 <- tmat(C$mfa2); C$.mfa2m <- m2 }
      if (nrow(m2) && any(m2[, 2] == ff)) return(x0())
      if (ff %in% C$fvanotvafn) return(x0())
      if (srow(S, ff) == 0) return(0)
      return(NULL)
    },
    WFDIST = {
      ff <- k1; aa <- k[2]
      if (thas(C$fcapprvlowlim, ff, aa)) return(NULL)
      if (sany(C$f, function(fp) thas(C$mfa2, fp, ff, aa))) return(NULL)
      if ((ff %in% C$fvafn && sv(S, ff, aa) != 0) || ff %in% C$fvanotvafn) return(x0())
      return(NULL)
    },
    WFDISTCAP = return(if (T0) L0v(R, "WFDISTCAP", K, t) else NULL),
    SHROPSURP = return(x0()),
    UERAT = {
      fcl <- .rule(R, "facclos", k1, t)
      if (fcl == 2) return(NULL)
      if (fcl == 1) { v <- sim$uerat[[pk(k1, t)]]; return(if (!is.null(v)) v else x0()) }
      return(NULL)
    },
    YF = return(if (srow(S, k1) == 0) 0 else NULL),
    SHIF = {
      if (pg(P$shif0, k1, k[2], t) == 0) return(0)
      if (k[2] %in% C$fvanotvafn) return(x0())
      return(NULL)
    },
    SHIFADJ = return(0),
    YIF = return(if (pg(P$shif0, k1, k[2], t) == 0) 0 else NULL),
    YI = return(if (k1 %in% C$insd) NULL else 0),
    TRII = return(if (sv(S, k1, k[2]) == 0 || L0v(R, "TRNSFR", K, t) != 0) 0 else NULL),
    TINS = return(if (pg(P$tinsbar, k1, t) == 0) 0 else NULL),
    MPS = return(if (pg(P$mps0lev, k1, t) == 0) 0 else NULL),
    INSSAV = { if (!(k1 %in% C$insdng)) return(0); return(if (pg(C$inssav00, k1) == 0) 0 else NULL) },
    INVVAL = return(if (k1 %in% C$insdng && pg(C$invval00, k1) != 0) NULL else 0),
    QHA = return(0),
    QG = {
      if (!sany(C$insgov, function(g) sv(S, k1, g) != 0)) return(0)
      if (T0) return(x0())
      return(NULL)
    },
    QGGRW = {
      if (T0) return(0)
      if (.rule(R, "govspndrule", k1, t) == 1) { v <- sim$qggrw[[pk(k1, t)]]; return(if (!is.null(v)) v else x0()) }
      return(NULL)
    },
    QFGGRW = {
      if (T0) return(0)
      if (.rule(R, "govspndrule", k1, t) == 1) return(x0())
      return(NULL)
    },
    DKINS = {
      i <- k1; ff <- k[2]
      if (i %in% C$insgov) {
        if (ff %in% C$fcapgov) {
          if (T0) return(x0())
          if (.rule(R, "govspndrule", ff, t) == 6) return(x0())
          return(if (pg(C$dkins0, i, ff, t) != 0) NULL else 0)
        }
        return(x0())
      } else if (i %in% C$insrow) {
        if (pg(P$gfcfshr, ff, i, t) != 0) return(NULL)
        return(x0())
      }
      return(if (pg(C$dkins0, i, ff, t) != 0) NULL else 0)
    },
    DKGOV = return(x0()),
    QFINS = {
      i <- k1; ff <- k[2]
      if (T0) return(x0())
      if (pg(C$qfins0, i, ff, t) == 0 && !(i %in% C$insgov && ff %in% C$fcap)) return(0)
      if (i %in% C$insgov && ff %in% C$fcap && pg(C$qfins00, i, ff) == 0) return(0)
      if (ff %in% C$fexog && !(ff %in% C$flab) && i %in% C$insnh) return(x0())
      return(NULL)
    },
    QFCAPRED = {
      i <- k1; ff <- k[2]
      if (T0) return(x0())
      if (pg(C$qfcapred0, i, ff, t) == 0 && !(i %in% C$insgov && ff %in% C$fcap)) return(0)
      return(NULL)
    },
    QFSCAL = {
      if (k1 %in% C$fagg && k1 %in% C$flab) return(x0())
      if (T0) return(1)
      return(NULL)
    },
    POP = {
      v <- sim$pop[[pk(k1, t)]]; if (!is.null(v)) return(v)
      if (k1 %in% C$hh && !T0) return(NULL)
      return(x0())
    },
    POPSCAL = return(if (T0) 1 else NULL),
    QFLABADJ = , QFLABADJ2 = return(if (sany(C$flab, function(ff) !(ff %in% C$fexog))) NULL else 1),
    LABPARTRAT = {
      if (!sany(C$flab, function(ff) !(ff %in% C$fexog))) return(NULL)
      v <- sim$labpartrat[[t]]; if (!is.null(v)) return(v)
      return(x0())
    },
    QENR = { if (!thas(C$mcedugrd, k1, k[2])) return(0); return(if (T0) x0() else NULL) },
    SHREDU = return(NULL),
    EDUQUAL = {
      if (!(k1 %in% C$cedu)) return(0)
      if (T0) return(x0())
      if (.rule(R, "govspndrule", k1, t) == 4) return(x0())
      return(NULL)
    },
    SDGVAL = return(if (k1 %in% C$sdgstd || k1 %in% C$prmngr) NULL else 0),
    ZSDG = return(if (k1 %in% C$sdgstd) NULL else 0),
    QHD = return(if (thas(C$mchdins, k1, k[2])) NULL else 0),
    QHDAGG = return(if (pg(C$qhdagg0, k1, t) != 0) NULL else 0),
    TRDGDPA = return(if (pg(C$trdgdpa00, k1) != 0) NULL else 0),
    TRNSFRPC = { v <- sim$trnsfrpc[[pk(K, t)]]; return(if (!is.null(v)) v else x0()) },
    GOVTRNSFRADJ = return(if (.rule(R, "govclos", t) == 8) NULL else 0),
    GOVTRNSFRADJ2 = return(if (.rule(R, "govclos", t) == 9) NULL else 0),
    SIGMAF = return(0),
    MPSADJ = return(if (.rule(R, "siclos", t) %in% c(3, 5)) NULL else x0()),
    DMPS = return(if (.rule(R, "siclos", t) %in% c(2, 4)) NULL else x0()),
    CPI = return(if (.rule(R, "rowclos", t) == 1) x0() else NULL),
    DPI = return(if (.rule(R, "rowclos", t) %in% c(2, 4)) x0() else NULL),
    EXR = return(if (.rule(R, "rowclos", t) %in% c(1, 2)) NULL else x0()),
    DRF = return(if (.rule(R, "rowclos", t) == 4) NULL else x0()),
    return(govfix(R, n, k, K, t))
  )
}

#' government and non-government payment closures (macclos.inc)
govfix <- function(R, n, k, K, t) {
  C <- R$C
  T0 <- t == C$tmin
  gc <- .rule(R, "govclos", t); scl <- .rule(R, "siclos", t)
  grule <- function(x) .rule(R, "govrecrule", x, t)
  srule <- function(x) .rule(R, "govspndrule", x, t)
  nrule <- function(x) .rule(R, "ngovpayrule", x, t)
  x0 <- function() L0v(R, n, K, t)
  simv <- function() R$sim$gov[[paste(n, K, t, sep = "#")]]
  if (n == "TDOMSCAL") return(if (gc == 1) NULL else x0())
  if (n == "TINSADJ") {
    if (gc == 3) return(NULL)
    if (gc != 2 && sany(C$taxdir, function(tx) grule(tx) == 3)) return(NULL)
    return(x0())
  }
  if (n == "DTINS") {
    if (gc == 2) return(NULL)
    if (gc != 3 && sany(C$taxdir, function(tx) grule(tx) == 2)) return(NULL)
    return(x0())
  }
  if (n == "NDFG") {
    if (gc == 6) return(NULL)
    if (grule("ndfgov") %in% c(2, 3)) return(NULL)
    s <- simv(); if (!is.null(s)) return(s)
    return(x0())
  }
  if (n == "NFFG") {
    if (gc == 5) return(NULL)
    if (grule("nffgov") %in% c(2, 3)) return(NULL)
    return(x0())
  }
  if (n == "NFFDNG") return(x0())
  if (n == "TRNSFR") {
    a1 <- k[1]; a2 <- k[2]
    if (a1 %in% C$insgov && a2 %in% C$insrow) {
      if (gc == 4) return(NULL)
      if (grule("trgovrow") %in% c(2, 3)) return(NULL)
      s <- simv(); if (!is.null(s)) return(s)
      return(x0())
    } else if (a1 %in% C$insrow && a2 %in% C$insgov) {
      if (grule("trrowgov") %in% c(2, 3)) return(NULL)
      return(x0())
    }
    s <- simv(); if (!is.null(s)) return(s)
    return(x0())
  }
  if (n == "GOVRECSCAL") {
    x <- k[1]
    if (!(x %in% C$acgovrecscal)) return(NULL)
    if (x %in% C$tax) {
      s <- simv(); if (!is.null(s)) return(s)
      if ((x %in% C$taxact || x %in% C$taxcom) && gc != 1 && grule(x) %in% c(2, 3)) return(NULL)
      if ((x %in% C$taxexp || x %in% C$taximp) && grule(x) %in% c(2, 3)) return(NULL)
      if (gc == 10 && x %in% C$taximp) return(NULL)
      return(x0())
    }
    if (x == "trgovngov") { if (grule(x) %in% c(2, 3)) return(NULL); return(x0()) }
    return(x0())
  }
  if (n == "GOVRECGDP" || n == "GOVRECABS") {
    x <- k[1]
    isgdp <- n == "GOVRECGDP"
    free <- FALSE
    rr <- grule(x)
    std <- function() rr == 1 || (rr == 2 && !isgdp) || (rr == 3 && isgdp)
    if (x %in% C$tax || x == "tax-dom") {
      if (x %in% C$taxdir && gc %in% c(2, 3)) free <- TRUE
      else if (x %in% C$taxdir) free <- rr == 1 || (rr %in% c(2, 3) && !isgdp)
      if (x == "tax-dom") free <- TRUE
      if (x %in% C$taxact || x %in% C$taxcom) {
        if (rr == 1 || gc == 1) free <- TRUE
        else if (rr == 2) free <- !isgdp
        else if (rr == 3) free <- isgdp
      }
      if (x %in% C$taxexp || x %in% C$taximp) free <- std()
    } else if (x == "ndfgov") free <- gc == 6 || std()
    else if (x == "nffgov") free <- gc == 5 || std()
    else if (x == "trgovrow") free <- gc == 4 || std()
    else if (x == "trgovngov") free <- std()
    if (free) return(NULL)
    s <- simv(); if (!is.null(s)) return(s)
    return(x0())
  }
  if (n == "GOVSPNDSCAL") {
    x <- k[1]
    if (!(x %in% C$acgovspndscal)) return(NULL)
    if (srule(x) %in% c(2, 3, 7) && !T0) return(NULL)
    return(x0())
  }
  if (n %in% c("GOVSPNDGDP", "GOVSPNDABS", "GOVSPND")) {
    x <- k[1]; rr <- srule(x)
    ty <- if (n == "GOVSPNDGDP") 2 else if (n == "GOVSPNDABS") 3 else 7
    eligible <- x %in% C$c || x %in% C$fcapgovinf2 || x %in% C$acgovspndscal
    if (eligible && rr == ty) {
      if (n == "GOVSPND" && T0) return(NULL)
      s <- simv(); if (!is.null(s)) return(s)
      return(x0())
    }
    return(NULL)
  }
  if (n == "NGOVPAYSCAL") {
    x <- k[1]
    if (!(x %in% C$acngovpay)) return(NULL)
    if (pg(C$ngovpay00, x) == 0) return(x0())
    if (!(x %in% C$acngovpayscal)) return(x0())
    if (nrule(x) %in% c(2, 3, 4)) return(NULL)
    return(x0())
  }
  if (n == "NGOVPAYGDP" || n == "NGOVPAYABS") {
    x <- k[1]
    isgdp <- n == "NGOVPAYGDP"
    fixed <- FALSE
    if (x %in% c("dkngov", "dstkngov")) {
      fixed <- TRUE
      if (x == "dkngov") {
        if (scl == 1) fixed <- FALSE
        if (scl %in% c(2, 3) && isgdp) fixed <- FALSE
        if (scl %in% c(4, 5) && !isgdp) fixed <- FALSE
      }
    }
    if (x %in% C$acngovpayscal) {
      rr <- nrule(x)
      if (rr == 1) fixed <- FALSE
      if (rr == 2) fixed <- isgdp
      if (rr == 3) fixed <- !isgdp
      if (rr == 4) fixed <- FALSE
    }
    if (!fixed) return(NULL)
    s <- simv(); if (!is.null(s)) return(s)
    return(x0())
  }
  stop(sprintf("closure: variable %s not handled", n))
}

#' bounds of an endogenous variable (only bounds that can bind)
var_bounds <- function(R, n, K, t) {
  if (n == "UERAT") return(c(pg(R$C$ueratmin, K, t), Inf))
  if (n == "WFDISTCAP") return(c(-Inf, L0v(R, "WFDISTCAP", K, t)))
  c(-Inf, Inf)
}

#' initial value: X0 path (start_L0), previous-year solution (var-init-t2.inc) or base level
startval <- function(R, n, K, t) {
  C <- R$C
  tp <- if (t == C$tmin) "" else C$prev[[t]]
  if (isTRUE(R$sim$start_L0)) { v <- levn(R$L0, n, lk(K, t)); if (!is.null(v)) return(v) }
  if (tp != "") { v <- levn(R$L, n, lk(K, tp)); if (!is.null(v)) return(v) }
  v <- L0v(R, n, K, t)
  if (v == 0 && tp == "") v <- L0v(R, n, K, C$tmin)
  v
}

#' level of n(k) in year tt (solution of this run, else the fixed value / level parameter)
laglev <- function(R, n, k, tt) {
  K <- paste(k, collapse = "|")
  v <- levn(R$L, n, lk(K, tt)); if (!is.null(v)) return(v)
  fx <- fixval(R, n, k, tt); if (!is.null(fx)) return(fx)
  L0v(R, n, K, tt)
}
