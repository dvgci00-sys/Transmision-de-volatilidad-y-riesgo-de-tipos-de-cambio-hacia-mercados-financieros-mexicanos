# =============================================================================
# Fase 1 | Funciones de la Etapa 7 (riesgo de cola)
#
# Distribución semiparamétrica de los residuos estandarizados (McNeil y Frey,
# 2000): cuerpo empírico y colas de Pareto generalizada sobre el percentil 90
# de cada dirección, ajustadas por máxima verosimilitud. VaR y déficit
# esperado con tres tratamientos de la cola (t sesgada paramétrica, simulación
# histórica filtrada y valores extremos) y sus retrocontrastes.
# =============================================================================

COLA <- list(p_umbral = 0.90, p_umbral_sens = c(0.85, 0.95), niveles = c(0.005, 0.01, 0.025, 0.05),
             calentamiento = 250L, min_excesos = 25L, min_exc_es = 5L, B_es = 5000L,
             ventana_historica = 1000L, paso_historico = 20L, ventanas_sens = c(500L, 1500L))

# --- Pareto generalizada ---------------------------------------------------------
gpd_menos_ll <- function(par, y) {
  xi <- par[2]; b <- exp(par[1]); z <- 1 + xi * y / b
  if (any(z <= 0)) return(1e10)
  if (abs(xi) < 1e-8) return(length(y) * log(b) + sum(y) / b)
  length(y) * log(b) + (1 + 1 / xi) * sum(log(z))
}

# Máxima verosimilitud con tres arranques y BFGS sobre (log beta, xi), con el
# error estándar de xi por el Hessiano observado
ajustar_gpd <- function(y, min_excesos = COLA$min_excesos) {
  y <- y[is.finite(y) & y > 0]; n <- length(y)
  if (n < min_excesos) return(list(ok = FALSE, motivo = sprintf("solo %d excesos", n), n_exc = n))
  m <- mean(y); v <- stats::var(y); xi0 <- 0.5 * (1 - m^2 / v); b0 <- max(m * (1 - xi0), 1e-6)
  mejor <- NULL
  for (st in list(c(log(b0), xi0), c(log(m), 0.1), c(log(m), 0.3))) {
    o <- tryCatch(stats::optim(st, gpd_menos_ll, y = y, method = "BFGS", control = list(maxit = 500, reltol = 1e-12)),
                  error = function(e) NULL)
    if (!is.null(o) && is.finite(o$value) && (is.null(mejor) || o$value < mejor$value)) mejor <- o
  }
  if (is.null(mejor) || mejor$convergence != 0) return(list(ok = FALSE, motivo = "sin convergencia", n_exc = n))
  se <- tryCatch({ V <- solve(stats::optimHess(mejor$par, gpd_menos_ll, y = y))
                   if (V[2, 2] > 0) sqrt(V[2, 2]) else NA_real_ }, error = function(e) NA_real_)
  list(ok = TRUE, xi = mejor$par[2], beta = exp(mejor$par[1]), se_xi = se, n_exc = n, ll = -mejor$value)
}

q_gpd <- function(p, u, xi, beta, Nu, n) {
  if (abs(xi) < 1e-8) return(u - beta * log((n / Nu) * (1 - p)))
  u + (beta / xi) * (((n / Nu) * (1 - p))^(-xi) - 1)
}
es_gpd <- function(p, u, xi, beta, Nu, n) {
  if (xi >= 1) return(NA_real_)                   # sin primer momento finito
  q_gpd(p, u, xi, beta, Nu, n) / (1 - xi) + (beta - xi * u) / (1 - xi)
}
# Supervivencia de los excesos (cero más allá del extremo finito si xi < 0)
supervivencia_gpd <- function(y, xi, beta) {
  y <- as.numeric(y); out <- rep(NA_real_, length(y)); ok <- is.finite(y) & y >= 0
  if (!is.finite(xi) || !is.finite(beta) || beta <= 0) return(out)
  if (abs(xi) < 1e-8) out[ok] <- exp(-y[ok] / beta) else {
    base <- 1 + xi * y[ok] / beta; v <- rep(NA_real_, length(base)); dentro <- base > 0
    v[dentro] <- base[dentro]^(-1 / xi)
    if (xi < 0) v[!dentro] <- 0
    out[ok] <- v
  }
  pmin(pmax(out, 0), 1)
}

# --- Distribución semiparamétrica de z en las dos direcciones ---------------------------
# La cola inferior se ajusta sobre -z: umbrales simétricos en probabilidad.
ajustar_colas <- function(z, p_umbral = COLA$p_umbral) {
  z <- z[is.finite(z)]; n <- length(z)
  us <- stats::quantile(z, p_umbral, type = 8, names = FALSE)
  ui <- stats::quantile(-z, p_umbral, type = 8, names = FALSE)
  list(n = n, sup = c(list(u = us), ajustar_gpd(z[z > us] - us)),
       inf = c(list(u = ui), ajustar_gpd(-z[-z > ui] - ui)), z = z, p_umbral = p_umbral)
}

cuantil_semiparametrico <- function(p, fit) {
  n <- fit$n; pu <- fit$p_umbral; out <- numeric(length(p))
  alto <- p > pu; bajo <- p < 1 - pu; medio <- !alto & !bajo
  if (any(medio)) out[medio] <- stats::quantile(fit$z, p[medio], type = 8, names = FALSE)
  if (any(alto)) out[alto] <- if (isTRUE(fit$sup$ok))
    q_gpd(p[alto], fit$sup$u, fit$sup$xi, fit$sup$beta, fit$sup$n_exc, n) else
    stats::quantile(fit$z, p[alto], type = 8, names = FALSE)
  if (any(bajo)) out[bajo] <- if (isTRUE(fit$inf$ok))
    -q_gpd(1 - p[bajo], fit$inf$u, fit$inf$xi, fit$inf$beta, fit$inf$n_exc, n) else
    stats::quantile(fit$z, p[bajo], type = 8, names = FALSE)
  out
}

deficit_semiparametrico <- function(p, fit, cola) {
  n <- fit$n
  if (cola == "Superior") {
    s <- fit$sup
    if (!isTRUE(s$ok) || p <= fit$p_umbral) {
      q <- cuantil_semiparametrico(p, fit); zz <- fit$z[fit$z > q]
      return(if (length(zz)) mean(zz) else NA_real_)
    }
    es_gpd(p, s$u, s$xi, s$beta, s$n_exc, n)
  } else {
    s <- fit$inf
    if (!isTRUE(s$ok) || p >= 1 - fit$p_umbral) {
      q <- cuantil_semiparametrico(p, fit); zz <- fit$z[fit$z < q]
      return(if (length(zz)) mean(zz) else NA_real_)
    }
    -es_gpd(1 - p, s$u, s$xi, s$beta, s$n_exc, n)
  }
}

# Distribución acumulada semiparamétrica (transformada integral de probabilidad).
# El reescalado a [1/(n+1), n/(n+1)] solo se aplica en el cuerpo empírico; en
# las colas se conserva la Pareto y solo se separa de 0 y 1 por el épsilon de
# la máquina. Todo recorte queda marcado.
acumulada_semiparametrica <- function(x, fit, marcar = FALSE) {
  n <- fit$n; us <- fit$sup$u; ui <- fit$inf$u
  out <- stats::ecdf(fit$z)(x) * n / (n + 1); cuerpo <- rep(TRUE, length(out))
  alto <- which(is.finite(x) & x > us); bajo <- which(is.finite(x) & x < -ui)
  if (length(alto) && isTRUE(fit$sup$ok)) {
    s <- fit$sup; out[alto] <- 1 - (s$n_exc / n) * supervivencia_gpd(x[alto] - us, s$xi, s$beta); cuerpo[alto] <- FALSE
  }
  if (length(bajo) && isTRUE(fit$inf$ok)) {
    s <- fit$inf; out[bajo] <- (s$n_exc / n) * supervivencia_gpd(-x[bajo] - ui, s$xi, s$beta); cuerpo[bajo] <- FALSE
  }
  eps <- .Machine$double.eps
  piso <- ifelse(cuerpo, 1 / (n + 1), eps); techo <- ifelse(cuerpo, n / (n + 1), 1 - eps)
  recortado <- is.finite(out) & (out < piso | out > techo)
  out <- pmin(pmax(out, piso), techo)
  if (marcar) attr(out, "recortado") <- recortado
  out
}

# --- t sesgada paramétrica en la orientación original ------------------------------
cuantil_parametrico <- function(p, par, id, signo) {
  gl <- unname(if (motor_de(id) == "rugarch") par["shape"] else par["df"])
  qq <- q_sstd(if (signo == 1) p else 1 - p, gl, unname(par["skew"]))
  if (signo == 1) qq else -qq
}
deficit_parametrico <- function(p, par, id, signo, cola) {
  f <- function(u) cuantil_parametrico(u, par, id, signo)
  tryCatch(if (cola == "Superior") stats::integrate(f, p, 1 - 1e-10, rel.tol = 1e-8)$value / (1 - p)
           else stats::integrate(f, 1e-10, p, rel.tol = 1e-8)$value / p, error = function(e) NA_real_)
}

# --- Retrocontrastes ------------------------------------------------------------------
# Contraste de McNeil y Frey para el déficit esperado: media de (L - ES)/sigma
# en los días de excepción, con bootstrap iid centrado y unilateral
mcneil_frey <- function(res, B = COLA$B_es, minimo = COLA$min_exc_es) {
  res <- res[is.finite(res)]; n <- length(res)
  if (n < minimo) return(list(n = n, media = NA_real_, p = NA_real_,
                              causa = sprintf("solo %d excepciones; se requieren %d", n, minimo)))
  if (stats::sd(res) == 0) return(list(n = n, media = mean(res), p = NA_real_,
                                       causa = "residuos de excepción sin dispersión"))
  m <- mean(res); c0 <- res - m
  bs <- replicate(B, mean(sample(c0, n, replace = TRUE)))
  list(n = n, media = m, p = mean(bs >= m), causa = "")
}

retrocontraste_cola <- function(d, metodo) {
  v <- d[[paste0("VaR_", metodo)]]
  I <- as.integer(if (d$Cola[1] == "Superior") d$r > v else d$r < v)
  ct <- retrocontraste_var(I, d$Nivel[1]); esp <- length(I) * d$Nivel[1]
  out <- data.frame(Serie = d$Serie[1], ID = d$ID[1], Metodo = metodo, Cola = d$Cola[1], Nivel = d$Nivel[1],
                    N = length(I), Esperadas = esp, Observadas = ct[["Excepciones"]],
                    Direccion = if (ct[["Excepciones"]] > esp) "subestima" else if (ct[["Excepciones"]] < esp) "sobreestima" else "exacta",
                    p_uc = ct[["p_uc"]], p_ind = ct[["p_ind"]], p_cc = ct[["p_cc"]], Rechaza_cc = ct[["p_cc"]] < 0.05)
  es <- d[[paste0("ES_", metodo)]]
  if (any(I == 1L)) {
    r1 <- if (d$Cola[1] == "Superior") (d$r[I == 1L] - es[I == 1L]) / d$sigma[I == 1L]
          else (es[I == 1L] - d$r[I == 1L]) / d$sigma[I == 1L]
    mf <- mcneil_frey(r1)
    out$ES_n <- mf$n; out$ES_media <- mf$media; out$ES_p <- mf$p
    out$Rechaza_ES <- if (is.na(mf$p)) NA else mf$p < 0.05; out$ES_causa <- mf$causa
  } else {
    out$ES_n <- 0L; out$ES_media <- NA_real_; out$ES_p <- NA_real_; out$Rechaza_ES <- NA
    out$ES_causa <- "ninguna excepción en el periodo"
  }
  out
}

# Cola en ventana móvil sobre la historia completa: la observación i usa el
# ajuste de la última frontera anterior a i (las primeras, el primer ajuste)
cola_movil <- function(o, ventana = COLA$ventana_historica, paso = COLA$paso_historico) {
  n <- nrow(o)
  fronteras <- seq.int(ventana, n, by = paso)
  if (fronteras[length(fronteras)] < n) fronteras <- c(fronteras, n)
  fits <- lapply(fronteras, function(f) ajustar_colas(o$z[seq.int(f - ventana + 1L, f)]))
  list(fits = fits, fronteras = fronteras, idx = pmax(findInterval(seq_len(n) - 1L, fronteras), 1L),
       ventana = ventana, fechas = o$Fecha, retro = seq_len(n) <= fronteras[1])
}
