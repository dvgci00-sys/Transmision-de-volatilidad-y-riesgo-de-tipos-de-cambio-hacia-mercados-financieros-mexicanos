# =============================================================================
# Contrastes y estimadores de implementación propia, más envoltorios de los
# procedimientos de paquetes que se aplican de la misma forma a varias series
# =============================================================================

# --- Cambio en la varianza incondicional --------------------------------------
# Inclán y Tiao (1994); correcciones de Sansó, Aragó y Carrion-i-Silvestre (2004)
est_IT <- function(a) {
  Tn <- length(a); a2 <- a^2; C <- cumsum(a2)
  Dk <- C / C[Tn] - (1:Tn) / Tn
  list(stat = sqrt(Tn / 2) * max(abs(Dk)), k = which.max(abs(Dk)))
}

est_k1 <- function(a) {
  Tn <- length(a); a2 <- a^2
  s2 <- mean(a2); eta4 <- mean(a2^2)
  den <- sqrt(Tn * max(eta4 - s2^2, .Machine$double.eps))
  Bk  <- (cumsum(a2) - (1:Tn) * s2) / den
  list(stat = max(abs(Bk)), k = which.max(abs(Bk)))
}

est_k2 <- function(a, m = NULL) {
  Tn <- length(a); a2 <- a^2; s2 <- mean(a2); e <- a2 - s2
  if (is.null(m)) m <- floor(4 * (Tn / 100)^(2 / 9))
  lam <- mean(e^2)
  if (m >= 1) for (l in 1:m) {
    gl  <- sum(e[(l + 1):Tn] * e[1:(Tn - l)]) / Tn
    lam <- lam + 2 * (1 - l / (m + 1)) * gl
  }
  if (!is.finite(lam) || lam <= 0) lam <- mean(e^2)
  Gk <- (cumsum(a2) - (1:Tn) * s2) / sqrt(Tn * lam)
  list(stat = max(abs(Gk)), k = which.max(abs(Gk)))
}

# Segmentación iterativa (lógica ICSS)
icss <- function(a, fn = est_k2, cv = 1.358, min_seg = 40) {
  puntos <- integer(0)
  buscar <- function(lo, hi) {
    if ((hi - lo + 1) < 2 * min_seg) return(invisible(NULL))
    res <- try(fn(a[lo:hi]), silent = TRUE)
    if (inherits(res, "try-error") || !is.finite(res$stat)) return(invisible(NULL))
    if (res$stat > cv) {
      k <- lo + res$k - 1
      if ((k - lo + 1) >= min_seg && (hi - k) >= min_seg) {
        buscar(lo, k)
        puntos <<- c(puntos, k)
        buscar(k + 1, hi)
      }
    }
    invisible(NULL)
  }
  buscar(1, length(a))
  sort(unique(puntos))
}

# --- Portmanteau robusto ante heterocedasticidad ------------------------------
# Lobato, Nankervis y Savin (2001)
lb_robusto <- function(x, lags = c(5, 10, 20)) {
  x <- as.numeric(stats::na.omit(x)); n <- length(x)
  e <- x - mean(x); s2 <- mean(e^2); den <- sum(e^2)
  do.call(rbind, lapply(lags, function(m) {
    Q <- 0
    for (j in 1:m) {
      rj  <- sum(e[(j + 1):n] * e[1:(n - j)]) / den
      tau <- mean(e[(j + 1):n]^2 * e[1:(n - j)]^2) / s2^2
      Q   <- Q + n * rj^2 / tau
    }
    data.frame(rezago = m, Q_robusto = Q,
               p_valor = stats::pchisq(Q, df = m, lower.tail = FALSE))
  }))
}

# --- Estadístico R/S modificado de Lo (1991) ----------------------------------
lo_rs <- function(x, q = NULL) {
  x <- as.numeric(stats::na.omit(x)); n <- length(x)
  e <- x - mean(x)
  R <- max(cumsum(e)) - min(cumsum(e))
  if (is.null(q)) {                       # ancho automático de Andrews (1991)
    rho <- stats::cor(x[-1], x[-n])
    q   <- floor((3 * n / 2)^(1 / 3) * (2 * rho / (1 - rho^2))^(2 / 3))
    q   <- max(0, min(q, floor(n / 10)))
  }
  s2 <- mean(e^2)
  if (q >= 1) for (j in 1:q)
    s2 <- s2 + 2 * (1 - j / (q + 1)) * sum(e[(j + 1):n] * e[1:(n - j)]) / n
  V <- R / (sqrt(n) * sqrt(s2))
  data.frame(V = V, q = q,
             decision = ifelse(V < 0.809 | V > 1.862,
                               "Rechaza memoria corta", "No rechaza"))
}

# --- Estimador de Hill (1975) -------------------------------------------------
hill_est <- function(x, k) {
  xs <- sort(x[x > 0], decreasing = TRUE)
  if (k + 1 > length(xs)) return(NA_real_)
  1 / mean(log(xs[1:k]) - log(xs[k + 1]))
}

hill_perfil <- function(x, cola = c("derecha", "izquierda"), kmax = NULL) {
  cola <- match.arg(cola)
  z <- if (cola == "derecha") x[x > 0] else -x[x < 0]
  n <- length(z); if (is.null(kmax)) kmax <- floor(0.20 * n)
  ks <- seq(20, kmax, by = 5)
  data.frame(k = ks, cola = cola,
             alpha = vapply(ks, function(k) hill_est(z, k), numeric(1)))
}

# --- Correlaciones de excedencia ----------------------------------------------
corr_excedencia <- function(x, y, umbrales = seq(0, 2, by = 0.25), nmin = 15) {
  zx <- as.numeric(scale(x)); zy <- as.numeric(scale(y))
  do.call(rbind, lapply(umbrales, function(th) {
    sup <- zx >  th & zy >  th
    inf <- zx < -th & zy < -th
    data.frame(umbral  = th,
               n_sup   = sum(sup),
               rho_sup = if (sum(sup) >= nmin) stats::cor(zx[sup], zy[sup]) else NA_real_,
               n_inf   = sum(inf),
               rho_inf = if (sum(inf) >= nmin) stats::cor(zx[inf], zy[inf]) else NA_real_)
  }))
}

# --- Coeficientes de dependencia de cola con intervalos bootstrap -------------
dep_cola <- function(x, y, u = 0.95, B = 500) {
  n <- length(x)
  f <- function(ix) {
    m  <- length(ix)
    Fx <- rank(x[ix]) / (m + 1); Fy <- rank(y[ix]) / (m + 1)
    c(sum(Fx >     u & Fy >     u) / (m * (1 - u)),
      sum(Fx < 1 - u & Fy < 1 - u) / (m * (1 - u)))
  }
  pt <- f(seq_len(n))
  bs <- replicate(B, f(sample.int(n, n, replace = TRUE)))
  data.frame(lambda_U = pt[1],
             U_inf = unname(stats::quantile(bs[1, ], .025)),
             U_sup = unname(stats::quantile(bs[1, ], .975)),
             lambda_L = pt[2],
             L_inf = unname(stats::quantile(bs[2, ], .025)),
             L_sup = unname(stats::quantile(bs[2, ], .975)))
}

# --- Racha máxima de rendimientos nulos ---------------------------------------
racha_ceros <- function(x) {
  z <- rle(x == 0)
  if (!any(z$values)) return(0L)
  as.integer(max(z$lengths[z$values]))
}

# --- Error estándar bootstrap -------------------------------------------------
ee_boot <- function(x, fn, B = 1000) {
  n <- length(x)
  stats::sd(replicate(B, fn(x[sample.int(n, n, replace = TRUE)])))
}

# --- Raíz unitaria: ADF, PP y KPSS --------------------------------------------
# Niveles con constante y tendencia; rendimientos con constante
prueba_ru <- function(x, tipo = c("nivel", "rendimiento")) {
  tipo <- match.arg(tipo)
  x <- as.numeric(stats::na.omit(x))
  adf <- urca::ur.df(x, type = if (tipo == "nivel") "trend" else "drift",
                     selectlags = "BIC")
  pp  <- urca::ur.pp(x, type = "Z-tau",
                     model = if (tipo == "nivel") "trend" else "constant",
                     lags = "short")
  kp  <- urca::ur.kpss(x, type = if (tipo == "nivel") "tau" else "mu",
                       lags = "short")
  data.frame(ADF = adf@teststat[1], ADF_5 = adf@cval[1, "5pct"],
             PP  = pp@teststat[1],  PP_5  = pp@cval[1, "5pct"],
             KPSS = kp@teststat[1], KPSS_5 = kp@cval[1, "5pct"],
             row.names = NULL)
}

# --- Dickey-Fuller aumentada con el quiebre modelado explícitamente -----------
adf_con_quiebre <- function(y, tb, p = 4) {
  y  <- as.numeric(y); n <- length(y); tt <- seq_len(n)
  DU <- as.numeric(tt > tb)
  DT <- DU * (tt - tb)
  dy <- diff(y)
  X  <- data.frame(dy = dy, y1 = y[-n], tt = tt[-n], DU = DU[-n], DT = DT[-n])
  for (j in 1:p) X[[paste0("l", j)]] <- c(rep(NA, j), utils::head(dy, -j))
  X <- stats::na.omit(X)
  m <- stats::lm(dy ~ ., data = X)
  s <- summary(m)$coefficients
  data.frame(`t de la raíz unitaria` = s["y1", "t value"],
             `t de DU` = s["DU", "t value"],
             `t de DT` = s["DT", "t value"], check.names = FALSE)
}

# --- Selección ARMA con diagnóstico de convergencia y de raíces ---------------
ajusta_arma <- function(x, p, q) {
  aviso <- character(0)
  m <- withCallingHandlers(
    try(stats::arima(x, order = c(p, 0, q), method = "CSS-ML",
                     transform.pars = TRUE, include.mean = TRUE,
                     optim.control = list(maxit = 2000, reltol = 1e-12)),
        silent = TRUE),
    warning = function(w) {
      aviso <<- c(aviso, conditionMessage(w)); invokeRestart("muffleWarning")
    })

  if (inherits(m, "try-error"))
    return(list(ok = FALSE, motivo = "Fallo de estimación", bic = NA_real_,
                p = p, q = q, conv = NA, minraiz = NA_real_, cancel = NA_real_))

  cf  <- stats::coef(m)
  ar  <- cf[grep("^ar[0-9]+$", names(cf))]
  ma  <- cf[grep("^ma[0-9]+$", names(cf))]
  rar <- if (length(ar)) polyroot(c(1, -ar)) else complex(0)
  rma <- if (length(ma)) polyroot(c(1,  ma)) else complex(0)

  minraiz <- suppressWarnings(min(c(Mod(rar), Mod(rma))))
  if (!is.finite(minraiz)) minraiz <- Inf
  cancel <- if (length(rar) && length(rma))
              min(Mod(outer(rar, rma, "-"))) else Inf

  conv <- if (!is.null(m$code)) m$code else 0L
  ok   <- (conv == 0) && (length(aviso) == 0) && (minraiz > 1.01) && (cancel > 0.10)
  motivo <- if (ok) "" else paste(c(
    if (conv != 0 || length(aviso) > 0) "No convergió",
    if (minraiz <= 1.01)                "Raíz en el círculo unitario",
    if (cancel  <= 0.10)                "Cancelación AR-MA"), collapse = "; ")

  list(ok = ok, motivo = motivo, bic = stats::BIC(m), p = p, q = q,
       conv = conv, minraiz = minraiz, cancel = cancel, ajuste = m)
}

# Rejilla completa con selección restringida a los ajustes válidos
sel_arma <- function(x, pmax = 2, qmax = 2) {
  grid <- expand.grid(p = 0:pmax, q = 0:qmax)
  res  <- lapply(seq_len(nrow(grid)),
                 function(i) ajusta_arma(x, grid$p[i], grid$q[i]))
  val  <- vapply(res, function(r) isTRUE(r$ok), logical(1))
  bics <- vapply(res, function(r) r$bic, numeric(1))
  bics[!val] <- NA_real_
  k <- if (all(is.na(bics))) which(grid$p == 0 & grid$q == 0) else which.min(bics)
  list(p = grid$p[k], q = grid$q[k], bic = res[[k]]$bic,
       n_val = sum(val), n_tot = nrow(grid),
       rejilla = data.frame(p = grid$p, q = grid$q,
                            BIC = vapply(res, function(r) r$bic, numeric(1)),
                            `Válido` = ifelse(val, "Sí", "No"),
                            Motivo = vapply(res, function(r) r$motivo, character(1)),
                            check.names = FALSE))
}

# --- Bai y Perron para el modelo de solo constante ----------------------------
# Programación dinámica exacta con sumas de cuadrados en forma cerrada. Recupera
# el mismo óptimo global que strucchange::breakpoints() a un costo de cómputo
# menor, porque el único regresor es la constante.
bp_constante <- function(y, h = 0.10, m_max = 5) {
  y <- as.numeric(y); n <- length(y)
  hmin <- max(2L, floor(h * n))
  if ((m_max + 1L) * hmin > n) m_max <- max(0L, floor(n / hmin) - 1L)

  cs1 <- c(0, cumsum(y)); cs2 <- c(0, cumsum(y^2))
  rss_seg <- function(i, j) {                      # RSS del segmento [i, j]
    L <- j - i + 1
    (cs2[j + 1] - cs2[i]) - (cs1[j + 1] - cs1[i])^2 / L
  }

  # Fm[[m+1]][j]: RSS mínima al partir y[1..j] en m+1 segmentos
  Fm  <- vector("list", m_max + 1L)
  POS <- vector("list", m_max + 1L)
  Fm[[1]] <- rep(NA_real_, n)
  idx <- hmin:n
  Fm[[1]][idx] <- rss_seg(1L, idx)

  if (m_max >= 1) for (mm in 1:m_max) {
    Fc <- rep(NA_real_, n); Pc <- rep(NA_integer_, n)
    for (j in ((mm + 1L) * hmin):n) {
      tlo <- mm * hmin; thi <- j - hmin
      if (thi < tlo) next
      tt   <- tlo:thi
      cand <- Fm[[mm]][tt] + rss_seg(tt + 1L, j)
      k <- which.min(cand)
      if (length(k)) { Fc[j] <- cand[k]; Pc[j] <- tt[k] }
    }
    Fm[[mm + 1L]] <- Fc; POS[[mm + 1L]] <- Pc
  }

  extraer <- function(mm) {                        # retroceso óptimo
    if (mm == 0L) return(integer(0))
    br <- integer(mm); j <- n
    for (i in mm:1) { t <- POS[[i + 1L]][j]; br[i] <- t; j <- t }
    br
  }

  rss <- vapply(0:m_max, function(mm) Fm[[mm + 1L]][n], numeric(1))
  kp  <- 2 * (0:m_max) + 1                         # medias + fechas de quiebre
  ll  <- -0.5 * n * (log(rss / n) + log(2 * pi) + 1)
  bic <- -2 * ll + log(n) * (kp + 1)
  lwz <- log(rss / (n - kp)) + kp * 0.299 * (log(n))^2.1 / n

  m_bic <- (0:m_max)[which.min(bic)]
  m_lwz <- (0:m_max)[which.min(lwz)]

  list(breakpoints = if (m_bic == 0) NA_integer_ else extraer(m_bic),
       m_bic = m_bic, m_lwz = m_lwz,
       brk_lwz = if (m_lwz == 0) integer(0) else extraer(m_lwz),
       criterios = data.frame(m = 0:m_max, RSS = rss, BIC = bic, LWZ = lwz),
       n = n, hmin = hmin)
}

# Intervalos de confianza asintóticos de Bai (1997)
ci_bai <- function(y, brks, nivel = 7.687) {
  y <- as.numeric(y); n <- length(y)
  if (length(brks) == 0 || all(is.na(brks))) return(NULL)
  seg <- c(0, brks, n)
  mu  <- vapply(seq_len(length(seg) - 1),
                function(i) mean(y[(seg[i] + 1):seg[i + 1]]), numeric(1))
  e   <- y - rep(mu, diff(seg))
  q   <- floor(4 * (n / 100)^(2 / 9))              # ancho de Newey-West
  lr  <- mean(e^2)
  if (q >= 1) for (l in 1:q)
    lr <- lr + 2 * (1 - l / (q + 1)) * sum(e[(l + 1):n] * e[1:(n - l)]) / n
  delta <- diff(mu)
  hw    <- nivel * lr / delta^2
  data.frame(est = brks,
             inf = pmax(1L, floor(brks - hw)),
             sup = pmin(n, ceiling(brks + hw)),
             delta = delta, semiamplitud = hw)
}

# Desviaciones estándar por segmento entre fechas de quiebre
de_por_segmento <- function(e, k) {
  seg <- c(0, k, length(e))
  vapply(seq_len(length(seg) - 1),
         function(i) stats::sd(e[(seg[i] + 1):seg[i + 1]]), numeric(1))
}

# Sustrae la media de cada régimen identificado por los quiebres
ajusta_regimen <- function(y, k) {
  if (length(k) == 0 || all(is.na(k))) return(y - mean(y))
  seg <- c(0, k, length(y)); z <- y
  for (i in seq_len(length(seg) - 1)) {
    idx <- (seg[i] + 1):seg[i + 1]
    z[idx] <- y[idx] - mean(y[idx])
  }
  z
}

# --- Memoria larga: Geweke y Porter-Hudak con tres anchos de banda ------------
gph_multi <- function(x) {
  n <- length(x)
  do.call(rbind, lapply(c(0.5, 0.6, 0.7), function(be) {
    g <- try(fracdiff::fdGPH(x, bandw.exp = be), silent = TRUE)
    if (inherits(g, "try-error")) return(NULL)
    tt <- g$d / g$sd.as
    data.frame(`Exponente` = be, m = floor(n^be), d = g$d,
               `E.E.` = g$sd.as, t = tt, p = 2 * stats::pnorm(-abs(tt)),
               check.names = FALSE, row.names = NULL)
  }))
}

# --- Distribuciones incondicionales candidatas --------------------------------
CAND_DISTRIBUCIONES <- list(
  "Normal" = list(
    dens = function(z, p) stats::dnorm(z, p[1], p[2]),
    par0 = c(mu = 0, sd = 1),
    low  = c(-5, 0.05),            up = c(5, 10)),
  "t de Student" = list(
    dens = function(z, p) fGarch::dstd(z, p[1], p[2], p[3]),
    par0 = c(mu = 0, sd = 1, nu = 6),
    low  = c(-5, 0.05, 2.05),      up = c(5, 10, 100)),
  "t sesgada" = list(
    dens = function(z, p) fGarch::dsstd(z, p[1], p[2], p[3], p[4]),
    par0 = c(mu = 0, sd = 1, nu = 6, xi = 1),
    low  = c(-5, 0.05, 2.05, 0.2), up = c(5, 10, 100, 5)),
  "GED" = list(
    dens = function(z, p) fGarch::dged(z, p[1], p[2], p[3]),
    par0 = c(mu = 0, sd = 1, nu = 1.5),
    low  = c(-5, 0.05, 0.30),      up = c(5, 10, 10)),
  "GED sesgada" = list(
    dens = function(z, p) fGarch::dsged(z, p[1], p[2], p[3], p[4]),
    par0 = c(mu = 0, sd = 1, nu = 1.5, xi = 1),
    low  = c(-5, 0.05, 0.30, 0.2), up = c(5, 10, 10, 5))
)

# Máxima verosimilitud con optimización acotada (respaldo con Nelder-Mead)
ajusta_una <- function(z, cand) {
  nll <- function(p) {
    v <- cand$dens(z, p)
    if (any(!is.finite(v)) || any(v <= 0)) return(1e10)
    -sum(log(v))
  }
  fit <- try(suppressWarnings(
    stats::optim(cand$par0, nll, method = "L-BFGS-B",
                 lower = cand$low, upper = cand$up,
                 control = list(maxit = 500))), silent = TRUE)
  if (inherits(fit, "try-error") || fit$value >= 1e9) {
    fit <- try(suppressWarnings(
      stats::optim(cand$par0, nll, method = "Nelder-Mead",
                   control = list(maxit = 5000, reltol = 1e-10))), silent = TRUE)
  }
  if (inherits(fit, "try-error") || fit$value >= 1e9) return(NULL)
  p <- fit$par
  list(ll = -fit$value, np = length(cand$par0), conv = fit$convergence,
       nu = if ("nu" %in% names(cand$par0)) unname(p["nu"]) else NA_real_,
       xi = if ("xi" %in% names(cand$par0)) unname(p["xi"]) else NA_real_)
}

ajusta_dist <- function(x, candidatas = CAND_DISTRIBUCIONES) {
  z <- as.numeric(scale(x)); n <- length(z)
  out <- do.call(rbind, lapply(names(candidatas), function(nm) {
    f <- ajusta_una(z, candidatas[[nm]])
    if (is.null(f)) return(NULL)
    data.frame(`Distribución` = nm, k = f$np,
               `Log-verosimilitud` = f$ll,
               AIC = -2 * f$ll + 2 * f$np,
               BIC = -2 * f$ll + f$np * log(n),
               `nu` = f$nu, `xi` = f$xi,
               Convergencia = ifelse(f$conv == 0, "Sí", "Revisar"),
               check.names = FALSE, row.names = NULL)
  }))
  out$`Delta BIC` <- out$BIC - min(out$BIC, na.rm = TRUE)
  out$Mejor <- ifelse(out$`Delta BIC` == 0, "*", "")
  out
}

# --- Correlación condicional constante (Engle y Sheppard, 2001) ---------------
# Etapa 1: filtrado GARCH(1,1)-t univariado de cada serie.
# Etapa 2: estandarización por la raíz de la matriz de correlación incondicional
#          de los residuos estandarizados.
# Etapa 3: regresión artificial de los productos cruzados sobre sus rezagos con
#          covarianzas de Newey-West; bajo la nula los rezagos son nulos de forma
#          conjunta y el estadístico se distribuye ji-cuadrada.
test_ccc <- function(R, s = 5) {
  R <- as.matrix(R); n <- nrow(R); k <- ncol(R)

  spec <- rugarch::ugarchspec(
    variance.model     = list(model = "sGARCH", garchOrder = c(1, 1)),
    mean.model         = list(armaOrder = c(0, 0), include.mean = TRUE),
    distribution.model = "std")

  Z <- matrix(NA_real_, n, k, dimnames = list(NULL, colnames(R)))
  for (j in seq_len(k)) {
    f <- try(rugarch::ugarchfit(spec, R[, j], solver = "hybrid"), silent = TRUE)
    if (inherits(f, "try-error") || f@fit$convergence != 0)
      return(list(ok = FALSE, motivo = paste("Fallo de convergencia en", colnames(R)[j])))
    Z[, j] <- as.numeric(rugarch::residuals(f, standardize = TRUE))
  }

  Rbar <- stats::cor(Z)
  ei   <- eigen(Rbar, symmetric = TRUE)
  if (min(ei$values) <= 0)
    return(list(ok = FALSE, motivo = "Matriz de correlación no definida positiva"))
  Rm12 <- ei$vectors %*% diag(1 / sqrt(ei$values)) %*% t(ei$vectors)
  U    <- Z %*% Rm12

  pares <- utils::combn(k, 2)
  Y <- vapply(seq_len(ncol(pares)),
              function(i) U[, pares[1, i]] * U[, pares[2, i]] - 1, numeric(n))
  y <- as.numeric(rowSums(Y))                      # agregación entre pares

  X <- stats::embed(y, s + 1)
  dep <- X[, 1]; reg <- X[, -1, drop = FALSE]
  m   <- stats::lm(dep ~ reg)

  vc  <- sandwich::NeweyWest(m, lag = s, prewhite = FALSE)
  w   <- try(lmtest::waldtest(m, vcov = vc, test = "Chisq"), silent = TRUE)
  if (inherits(w, "try-error")) return(list(ok = FALSE, motivo = "Fallo en la prueba de Wald"))

  list(ok = TRUE, estadistico = w$Chisq[2], gl = abs(w$Df[2]),
       p = w$`Pr(>Chisq)`[2], s = s, n = nrow(X))
}

# Número de condición de la matriz de correlaciones (valor propio máximo / mínimo)
numero_condicion <- function(x) {
  ev <- eigen(stats::cor(x), only.values = TRUE)$values
  max(ev) / min(ev)
}

# --- Filtro AR con orden elegido por BIC (mercados mexicanos) -----------------
filtra_ar_bic <- function(x, pmax = 5L) {
  x <- as.numeric(x[is.finite(x)])
  ajustes <- lapply(0:pmax, function(p) tryCatch(
    stats::arima(x, order = c(p, 0, 0), include.mean = TRUE, method = "ML"),
    error = function(e) NULL))
  bic <- vapply(ajustes, function(a)
    if (is.null(a)) Inf else stats::BIC(a), numeric(1))
  p <- which.min(bic) - 1L
  list(p = p, residuos = as.numeric(stats::na.omit(stats::residuals(ajustes[[p + 1L]]))))
}
