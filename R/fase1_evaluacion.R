# =============================================================================
# Fase 1. Protocolo de evaluación predictiva y de retrocontraste
#
# Pérdidas robustas al proxy ruidoso (Patton, 2011), contraste de Diebold y
# Mariano con corrección de Harvey, Leybourne y Newbold, conjunto de confianza
# de modelos (MCS) de Hansen, Lunde y Nason con estadístico de rango y bootstrap
# por bloques móviles, regresión de calibración de Mincer y Zarnowitz con
# covarianza de Newey y West, y retrocontrastes de valor en riesgo (Kupiec,
# Christoffersen, cuantil dinámico de Engle y Manganelli) y de déficit esperado
# (Acerbi y Székely).
# =============================================================================

# --- Funciones de pérdida ----------------------------------------------------
# QLIKE en su forma práctica, log(h) + proxy/h: ordena igual que la de Patton y
# sigue definida cuando el rendimiento es exactamente cero.
qlike <- function(h, proxy) {
  if (any(h <= 0, na.rm = TRUE)) stop("qlike: h debe ser estrictamente positiva.")
  log(h) + proxy / h
}
mse_vol <- function(h, proxy) (proxy - h)^2

# Pérdidas no robustas al proxy; solo se usan para mostrar que invierten el
# ordenamiento en la validación por simulación.
mae_vol <- function(h, proxy) abs(proxy - h)

# --- Varianza de largo plazo de Newey y West (núcleo de Bartlett) ------------
nw_lrv <- function(x, rezagos = NULL) {
  x <- as.numeric(x[is.finite(x)]); n <- length(x)
  if (n < 3) return(NA_real_)
  if (is.null(rezagos)) rezagos <- max(0, floor(4 * (n / 100)^(2 / 9)))
  e <- x - mean(x); g0 <- sum(e^2) / n; v <- g0
  if (rezagos >= 1) for (l in seq_len(rezagos)) {
    gl <- sum(e[(l + 1):n] * e[1:(n - l)]) / n
    v <- v + 2 * (1 - l / (rezagos + 1)) * gl
  }
  if (!is.finite(v) || v <= 0) v <- g0
  v
}

# --- Diebold y Mariano -------------------------------------------------------
# d = L1 - L2: una media negativa favorece al primer modelo.
dm_test <- function(L1, L2, horizonte = 1, rezagos = 20L,
                    alternativa = c("dos.colas", "menor", "mayor")) {
  alternativa <- match.arg(alternativa)
  ok <- is.finite(L1) & is.finite(L2)
  d <- L1[ok] - L2[ok]; n <- length(d)
  if (n < 10) stop("dm_test: muy pocas observaciones válidas.")
  est <- mean(d) / sqrt(nw_lrv(d, rezagos) / n)
  k <- sqrt((n + 1 - 2 * horizonte + horizonte * (horizonte - 1) / n) / n)
  est_hln <- est * k
  p <- switch(alternativa,
              dos.colas = 2 * stats::pt(-abs(est_hln), df = n - 1),
              menor = stats::pt(est_hln, df = n - 1),
              mayor = stats::pt(est_hln, df = n - 1, lower.tail = FALSE))
  data.frame(n = n, dif_media = mean(d), DM = est, DM_HLN = est_hln,
             rezagos = rezagos, p_valor = p)
}

# --- Conjunto de confianza de modelos ------------------------------------------
# Índices del bootstrap por bloques móviles (una columna por réplica)
indices_bloque <- function(n, long_bloque, B, semilla = NULL) {
  if (!is.null(semilla)) set.seed(semilla)
  n_bloques <- ceiling(n / long_bloque)
  out <- matrix(NA_integer_, nrow = n, ncol = B)
  for (b in seq_len(B)) {
    inicios <- sample.int(n - long_bloque + 1L, n_bloques, replace = TRUE)
    out[, b] <- as.vector(sapply(inicios, function(s) s:(s + long_bloque - 1L)))[1:n]
  }
  out
}

# MCS con estadístico de rango (máximo de los t por pares) y eliminación del
# modelo con el mayor estadístico relativo. Con alpha = 1 recorre la secuencia
# completa y el valor p MCS de cada modelo no depende del nivel de corte.
# 'varianza' fija el denominador de los t: "hac" (Newey y West con long_bloque
# rezagos, versión definitiva del protocolo) o "bootstrap" (varianza bootstrap
# de la diferencia, versión con la que se validó el protocolo en la Etapa 0).
mcs <- function(L, B = 5000L, long_bloque = 20L, semilla = 20260101L,
                varianza = c("hac", "bootstrap"), alpha = 1) {
  varianza <- match.arg(varianza)
  L <- as.matrix(L)
  L <- L[stats::complete.cases(L), , drop = FALSE]
  n <- nrow(L); m <- ncol(L)
  if (is.null(colnames(L))) colnames(L) <- paste0("M", seq_len(m))
  medias <- colMeans(L)
  if (m == 1L)
    return(data.frame(Modelo = colnames(L), Perdida_media = medias, p_MCS = 1,
                      Orden_eliminacion = NA_integer_, En_conjunto = TRUE))
  ix <- indices_bloque(n, long_bloque, B, semilla)
  boot <- vapply(seq_len(m), function(j) colMeans(matrix(L[, j][ix], nrow = n)) - medias[j],
                 numeric(B))
  den <- obs <- matrix(0, m, m)
  for (i in seq_len(m - 1L)) for (j in seq.int(i + 1L, m)) {
    se <- if (varianza == "hac") sqrt(nw_lrv(L[, i] - L[, j], long_bloque) / n)
          else sqrt(mean((boot[, i] - boot[, j])^2))
    if (!is.finite(se) || se <= 0) se <- if (varianza == "hac") 0 else sqrt(.Machine$double.eps)
    den[i, j] <- den[j, i] <- se
    v <- medias[i] - medias[j]
    obs[i, j] <- if (se > 0) v / se else if (abs(v) <= 1e-12) 0 else sign(v) * Inf
    obs[j, i] <- -obs[i, j]
  }
  activos <- seq_len(m); p <- rep(NA_real_, m); orden <- rep(NA_integer_, m)
  p_max <- 0; paso <- 0L
  while (length(activos) > 1L) {
    pares <- utils::combn(activos, 2L)
    t_obs <- max(abs(obs[activos, activos]))
    t_b <- numeric(B)
    if (is.finite(t_obs)) for (k in seq_len(ncol(pares))) {
      i <- pares[1, k]; j <- pares[2, k]
      if (den[i, j] > 0) t_b <- pmax(t_b, abs((boot[, i] - boot[, j]) / den[i, j]))
    }
    pp <- if (varianza == "hac") {
      if (is.infinite(t_obs)) 1 / (B + 1) else (1 + sum(t_b >= t_obs)) / (B + 1)
    } else mean(t_b > t_obs)
    p_max <- max(p_max, pp)
    if (varianza == "hac" && t_obs == 0) { p[activos] <- 1; break }
    if (pp > alpha) break
    puntaje <- apply(obs[activos, activos, drop = FALSE], 1, max)
    peor <- activos[which.max(puntaje)]
    paso <- paso + 1L; p[peor] <- p_max; orden[peor] <- paso
    activos <- setdiff(activos, peor)
  }
  sobrevive <- is.na(p)
  p[sobrevive] <- if (varianza == "hac") 1 else p_max
  data.frame(Modelo = colnames(L), Perdida_media = medias, p_MCS = p,
             Orden_eliminacion = orden, En_conjunto = sobrevive, row.names = NULL)
}

# --- Calibración: regresión de Mincer y Zarnowitz ---------------------------------
# v = a + b q + e, con covarianza de Newey y West y Wald conjunto de a = 0 y b = 1.
mincer_zarnowitz_hac <- function(v, q, rezagos = 20L) {
  ok <- is.finite(v) & is.finite(q)
  v <- v[ok]; q <- q[ok]; n <- length(v)
  if (n < 20) stop("Muestra insuficiente para la regresión de calibración.")
  X <- cbind(1, q)
  ajuste <- stats::lm.fit(X, v)
  b <- ajuste$coefficients; e <- ajuste$residuals
  XtX_inv <- solve(crossprod(X))
  u <- X * e
  S <- crossprod(u) / n
  for (l in seq_len(rezagos)) {
    G <- crossprod(u[(l + 1):n, , drop = FALSE], u[1:(n - l), , drop = FALSE]) / n
    S <- S + (1 - l / (rezagos + 1)) * (G + t(G))
  }
  V <- n * XtX_inv %*% S %*% XtX_inv
  ee <- sqrt(diag(V))
  r <- c(b[1] - 0, b[2] - 1)
  wald <- tryCatch(as.numeric(t(r) %*% solve(V, r)), error = function(e) NA_real_)
  list(coeficientes = data.frame(Parametro = c("a", "b"), Estimacion = unname(b),
                                 Error_HAC = unname(ee),
                                 p_valor = 2 * stats::pnorm(-abs(unname(b) / unname(ee)))),
       r_cuadrada = 1 - sum(e^2) / sum((v - mean(v))^2),
       wald_a0_b1 = wald,
       p_conjunta_a0_b1 = stats::pchisq(wald, df = 2, lower.tail = FALSE),
       n = n)
}

# Acota por arriba en el cuantil 'p' (sensibilidad del proxy a días extremos)
winsorizar_superior <- function(x, p = 0.99) {
  umbral <- unname(stats::quantile(x, p, na.rm = TRUE))
  list(valores = pmin(x, umbral), umbral = umbral)
}

# Media móvil alineada a la derecha con un mínimo de observaciones
media_movil_derecha <- function(x, ventana = 250L, minimo = ventana) {
  n <- length(x); out <- rep(NA_real_, n)
  for (t in seq_len(n)) {
    v <- x[max(1L, t - ventana + 1L):t]
    v <- v[is.finite(v)]
    if (length(v) >= minimo) out[t] <- mean(v)
  }
  out
}

# --- Retrocontrastes del valor en riesgo --------------------------------------
xlogy <- function(x, y) if (x == 0) 0 else x * log(y)

# Cobertura incondicional de Kupiec (1995)
kupiec <- function(viol, alpha) {
  viol <- as.integer(viol[is.finite(viol)])
  n <- length(viol); x <- sum(viol); pi_obs <- x / n
  if (x == 0 || x == n) { LR <- NA_real_; p <- NA_real_ } else {
    LR <- -2 * (log((1 - alpha)^(n - x) * alpha^x) - log((1 - pi_obs)^(n - x) * pi_obs^x))
    p <- stats::pchisq(LR, df = 1, lower.tail = FALSE)
  }
  data.frame(n = n, violaciones = x, tasa_obs = pi_obs, tasa_esp = alpha,
             LR_uc = LR, p_valor = p)
}

# Independencia de primer orden y cobertura condicional de Christoffersen (1998),
# con la convención 0 log 0 = 0 para cuando no hay violaciones consecutivas
christoffersen <- function(viol, alpha) {
  v <- as.integer(viol[is.finite(viol)]); n <- length(v)
  v0 <- v[-n]; v1 <- v[-1]
  n00 <- sum(v0 == 0 & v1 == 0); n01 <- sum(v0 == 0 & v1 == 1)
  n10 <- sum(v0 == 1 & v1 == 0); n11 <- sum(v0 == 1 & v1 == 1)
  p01 <- ifelse(n00 + n01 > 0, n01 / (n00 + n01), 0)
  p11 <- ifelse(n10 + n11 > 0, n11 / (n10 + n11), 0)
  pi_h <- (n01 + n11) / (n00 + n01 + n10 + n11)
  if (pi_h == 0 || pi_h == 1) LR_ind <- NA_real_ else {
    ll0 <- xlogy(n00 + n10, 1 - pi_h) + xlogy(n01 + n11, pi_h)
    ll1 <- xlogy(n00, 1 - p01) + xlogy(n01, p01) + xlogy(n10, 1 - p11) + xlogy(n11, p11)
    LR_ind <- -2 * (ll0 - ll1)
  }
  LR_cc <- kupiec(v, alpha)$LR_uc + LR_ind
  data.frame(LR_ind = LR_ind, p_ind = stats::pchisq(LR_ind, 1, lower.tail = FALSE),
             LR_cc = LR_cc, p_cc = stats::pchisq(LR_cc, 2, lower.tail = FALSE))
}

# Cuantil dinámico de Engle y Manganelli (2004)
dq_test <- function(viol, VaR, alpha, p_rezagos = 4) {
  v <- as.integer(viol); n <- length(v); hit <- v - alpha
  X <- cbind(Constante = 1, VaR = VaR)
  for (l in 1:p_rezagos) X <- cbind(X, c(rep(NA, l), hit[1:(n - l)]))
  ok <- stats::complete.cases(X); X <- X[ok, , drop = FALSE]; y <- hit[ok]
  # Un VaR constante es colineal con el intercepto: se descarta esa columna
  cte <- apply(X[, -1, drop = FALSE], 2, function(z) stats::sd(z) < .Machine$double.eps^0.5)
  if (any(cte)) X <- X[, c(TRUE, !cte), drop = FALSE]
  XtX <- crossprod(X)
  if (ncol(X) < 1 || rcond(XtX) < 1e-12)
    return(data.frame(DQ = NA_real_, gl = ncol(X), p_valor = NA_real_))
  b <- solve(XtX, crossprod(X, y))
  DQ <- as.numeric(t(b) %*% XtX %*% b / (alpha * (1 - alpha)))
  data.frame(DQ = DQ, gl = ncol(X), p_valor = stats::pchisq(DQ, df = ncol(X), lower.tail = FALSE))
}

# --- Retrocontraste del déficit esperado (Acerbi y Székely, 2014) ----------------
# Orientación de pérdidas: valores negativos indican subestimación del riesgo.
as_estadisticos <- function(Y, q, e, alpha) {
  ok <- is.finite(Y) & is.finite(q) & is.finite(e)
  Y <- Y[ok]; q <- q[ok]; e <- e[ok]; TT <- length(Y)
  I <- Y > q; NI <- sum(I)
  c(Z_cond = if (NI > 0) 1 - mean(Y[I] / e[I]) else NA_real_,
    Z_uncond = 1 - sum(Y * I / e) / (TT * alpha),
    violaciones = NI)
}

# La distribución nula se simula con la distribución predictiva que el modelo
# supone ('r_sim'), no con el proceso que generó los datos.
as_test <- function(Y, q, e, alpha, sigma, r_sim, M = 9999, semilla = 20260101) {
  set.seed(semilla)
  obs <- as_estadisticos(Y, q, e, alpha); n <- length(Y)
  sim <- replicate(M, as_estadisticos(sigma * r_sim(n), q, e, alpha)[1:2])
  data.frame(Z_cond = obs[["Z_cond"]],
             p_cond = mean(sim[1, ] <= obs[["Z_cond"]], na.rm = TRUE),
             Z_uncond = obs[["Z_uncond"]],
             p_uncond = mean(sim[2, ] <= obs[["Z_uncond"]], na.rm = TRUE),
             violaciones = obs[["violaciones"]])
}

# --- Procesos de referencia para la validación por simulación --------------------
# GARCH(1,1) con innovación t de Student estandarizada
simular_garch <- function(n, omega, a, b, gl = 7, quemado = 1000) {
  N <- n + quemado
  z <- stats::rt(N, df = gl) / sqrt(gl / (gl - 2))
  h <- numeric(N); r <- numeric(N)
  h[1] <- omega / (1 - a - b); r[1] <- sqrt(h[1]) * z[1]
  for (t in 2:N) {
    h[t] <- omega + a * r[t - 1]^2 + b * h[t - 1]
    r[t] <- sqrt(h[t]) * z[t]
  }
  list(r = r[-(1:quemado)], h = h[-(1:quemado)])
}

filtro_garch <- function(r, omega, a, b) {
  n <- length(r); h <- numeric(n); h[1] <- stats::var(r)
  for (t in 2:n) h[t] <- omega + a * r[t - 1]^2 + b * h[t - 1]
  h
}

filtro_ewma <- function(r, lambda = 0.94, h0 = stats::var(r)) {
  n <- length(r); h <- numeric(n); h[1] <- h0
  for (t in 2:n) h[t] <- lambda * h[t - 1] + (1 - lambda) * r[t - 1]^2
  h
}
