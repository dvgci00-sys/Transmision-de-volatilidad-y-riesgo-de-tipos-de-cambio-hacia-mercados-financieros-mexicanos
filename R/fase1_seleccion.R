# =============================================================================
# Fase 1 | Funciones de la Etapa 6 (selección fuera de muestra)
#
# Muestra común, matrices de pérdida, retrocontrastes del anexo de cola,
# cuantil de la t sesgada estandarizada, ajuste de muestra completa del
# canónico y prueba BDS con distribución de referencia por bootstrap
# paramétrico (con reestimación en cada réplica).
# =============================================================================

# Matriz fechas x modelos de una columna de la base de pronósticos
matriz_perdidas <- function(base, serie, ids, fechas, columna) {
  out <- matrix(NA_real_, length(fechas), length(ids), dimnames = list(as.character(fechas), ids))
  g <- base[base$Serie == serie & base$ID %in% ids & base$Fecha %in% fechas, ]
  if (nrow(g)) out[cbind(match(g$Fecha, fechas), match(g$ID, ids))] <- g[[columna]]
  out
}

# Candidatos con cobertura individual mínima y muestra común que retiene al
# menos la fracción 'comun' de las fechas. Si no se alcanza, se retira el
# candidato de menor cobertura (nunca se usan las pérdidas para decidir).
elegir_muestra_comun <- function(base, serie, ids, fechas, piso = 0.95, comun = 0.98) {
  q <- matriz_perdidas(base, serie, ids, fechas, "L_QLIKE")
  cobertura <- colMeans(is.finite(q)); activos <- ids[cobertura >= piso]
  retiros <- lapply(ids[cobertura < piso], function(id)
    data.frame(Serie = serie, ID = id, Motivo = "Umbral individual", Cobertura = cobertura[[id]]))
  while (length(activos)) {
    completo <- rowSums(!is.finite(q[, activos, drop = FALSE])) == 0L
    if (mean(completo) >= comun) break
    peor <- activos[order(cobertura[activos], activos)][1]
    activos <- setdiff(activos, peor)
    retiros[[length(retiros) + 1L]] <- data.frame(Serie = serie, ID = peor, Motivo = "Piso de muestra común",
                                                  Cobertura = cobertura[[peor]])
  }
  completo <- if (length(activos)) rowSums(!is.finite(q[, activos, drop = FALSE])) == 0L else rep(FALSE, length(fechas))
  list(ids = activos, fechas = fechas[completo], cobertura = cobertura, retiros = do.call(rbind, retiros))
}

# Número de parámetros de cada especificación (la media de MSGARCH, que se
# fija con el entrenamiento, cuenta como uno más)
numero_parametros <- function(parametros, serie, id) {
  g <- parametros[parametros$Serie == serie & parametros$ID == id, ]
  length(unique(g$Parametro)) + as.integer(id %in% c("E09", "E10"))
}

# --- Retrocontrastes del VaR del anexo de cola (convención 0 log 0 = 0) --------------
retrocontraste_var <- function(I, p) {
  n <- length(I); x <- sum(I); a <- I[-n]; b <- I[-1]
  n00 <- sum(a == 0 & b == 0); n01 <- sum(a == 0 & b == 1); n10 <- sum(a == 1 & b == 0); n11 <- sum(a == 1 & b == 1)
  pi01 <- if (n00 + n01 > 0) n01 / (n00 + n01) else 0
  pi11 <- if (n10 + n11 > 0) n11 / (n10 + n11) else 0
  pi1 <- (n01 + n11) / (n - 1)
  LR_uc <- -2 * ((xlogy(n - x, 1 - p) + xlogy(x, p)) - (xlogy(n - x, 1 - x / n) + xlogy(x, x / n)))
  l0 <- xlogy(n00 + n10, 1 - pi1) + xlogy(n01 + n11, pi1)
  l1 <- xlogy(n00, 1 - pi01) + xlogy(n01, pi01) + xlogy(n10, 1 - pi11) + xlogy(n11, pi11)
  LR_ind <- -2 * (l0 - l1); LR_cc <- LR_uc + LR_ind
  c(N = n, Excepciones = x, LR_uc = LR_uc, p_uc = stats::pchisq(LR_uc, 1, lower.tail = FALSE),
    LR_ind = LR_ind, p_ind = stats::pchisq(LR_ind, 1, lower.tail = FALSE),
    LR_cc = LR_cc, p_cc = stats::pchisq(LR_cc, 2, lower.tail = FALSE))
}

# Cuantil de la t sesgada de Fernández y Steel estandarizada a media cero y
# varianza uno (la distribución que rugarch y fEGarch llaman sstd)
q_sstd <- function(p, df, skew) {
  s <- sqrt(df / (df - 2))
  M1 <- 2 * sqrt(df - 2) * gamma((df + 1) / 2) / ((df - 1) * sqrt(pi) * gamma(df / 2))
  Ez <- M1 * (skew - 1 / skew); Vz <- (1 - M1^2) * (skew^2 + 1 / skew^2) + 2 * M1^2 - 1
  p0 <- 1 / (1 + skew^2); q <- numeric(length(p)); i <- p < p0
  if (any(i)) q[i] <- stats::qt(p[i] * (1 + skew^2) / 2, df) / s / skew
  if (any(!i)) q[!i] <- skew * stats::qt(0.5 + (p[!i] - p0) * (1 + skew^2) / (2 * skew^2), df) / s
  (q - Ez) / sqrt(Vz)
}

# Cuantil p de z en la orientación original del rendimiento. Si el motor
# estimó -r, el cuantil p de z es menos el cuantil 1 - p del motor.
cuantil_z <- function(id, p, par, signo) {
  if (motor_de(id) == "MSGARCH") stop("Mezcla markoviana: cuantil fuera del alcance del anexo.")
  gl <- unname(if (motor_de(id) == "rugarch") par["shape"] else par["df"])
  qm <- q_sstd(if (signo == 1) p else 1 - p, gl, unname(par["skew"]))
  if (signo == 1) qm else -qm
}

# Media del motor en la orientación en que estimó (MSGARCH no estima media)
media_motor <- function(id, par) if (motor_de(id) == "MSGARCH") 0 else unname(par["mu"])

# --- Ajuste de muestra completa (diagnóstico, no fuera de muestra) ----------------------
ajustar_muestra_completa <- function(id, datos, cota_media = NULL) {
  centro <- mean(datos$r); signo <- signo_de(id)
  y <- signo * (datos$r - centro)
  aj <- ajustar_ventana(id, y, 0L, NULL, detalles = TRUE, cota_media = cota_media)
  mu <- centro + signo * media_motor(id, aj$par); h <- aj$sigma^2
  list(ok = TRUE, ID = id, par = aj$par, centro = centro, signo = signo, fit = aj$fit, loglik = aj$loglik,
       observaciones = data.frame(Fecha = datos$Fecha, r = datos$r, mu = mu, h = h, m2 = h + mu^2,
                                  z = (datos$r - mu) / sqrt(h)))
}

# Trayectoria simulada desde el ajuste de muestra completa, en la orientación
# original y con el centro del ajuste
simular_ajuste <- function(full, n, quemado, semilla) {
  id <- full$ID; p <- full$par; set.seed(semilla)
  if (id %in% c("E09", "E10")) {
    v <- stats::simulate(especificacion_msgarch(id), par = p, nsim = 1L, nahead = n, nburn = quemado, seed = semilla)
    y <- as.numeric(v$draw[, 1L])
  } else if (id == "E14") {
    pars <- list(mu = p[["mu"]], ar = numeric(0), ma = numeric(0), D = 0, omega = p[["omega"]],
                 phi = p[["phi1"]], beta = p[["beta1"]], gamma = p[["gamma"]], delta = p[["delta"]],
                 d = p[["d"]], df = p[["df"]], skew = p[["skew"]])
    y <- fEGarch::fiaparch_sim(pars = pars, cond_dist = "sstd", n = n, nstart = quemado, trunc = "none")$rt
  } else if (id == "E15") {
    pars <- list(mu = p[["mu"]], ar = numeric(0), ma = numeric(0), D = 0, omega_sig = p[["omega_sig"]],
                 phi = p[["phi1"]], psi = numeric(0), kappa = p[["kappa"]], gamma = p[["gamma"]],
                 d = p[["d"]], df = p[["df"]], skew = p[["skew"]])
    y <- fEGarch::fEGarch_sim(spec = fEGarch::fiegarch_spec(orders = c(1, 1), cond_dist = "sstd"),
                              pars = pars, n = n, nstart = quemado, trunc = "none")$rt
  } else {
    v <- rugarch::ugarchsim(full$fit, n.sim = n, n.start = quemado, m.sim = 1L, rseed = semilla)
    y <- as.numeric(methods::slot(v, "simulation")$seriesSim)
  }
  if (length(y) != n || !all(is.finite(y))) stop("Simulación no finita o de longitud incorrecta.")
  full$centro + full$signo * as.numeric(y)
}

# --- Prueba BDS ------------------------------------------------------------------------
bds_estadisticos <- function(z, radios = c(.5, 1, 1.5, 2), recorte = 50L) {
  z <- z[seq.int(recorte + 1L, length(z))]
  bb <- tseries::bds.test(z, m = 3L, eps = radios * stats::sd(z))
  st <- as.matrix(bb$statistic)
  data.frame(Dimension = rep(2:3, times = length(radios)), Radio = rep(radios, each = 2L),
             Estadistico = as.numeric(st), N = length(z))
}

# Una réplica: simula desde el ajuste completo, reestima (arranque en sus
# parámetros) y calcula el estadístico con radio de una desviación estándar
bds_replica <- function(full, n, quemado, recorte, semilla, cota_media = NULL) {
  rr <- simular_ajuste(full, n, quemado, semilla)
  centro <- mean(rr); y <- full$signo * (rr - centro)
  aj <- ajustar_ventana(full$ID, y, 0L, full$par, detalles = FALSE, cota_media = cota_media)
  mu <- centro + full$signo * media_motor(full$ID, aj$par)
  bds_estadisticos((rr - mu) / aj$sigma, radios = 1, recorte = recorte)
}

intervalo_mc <- function(k, fallos, B, delta) {
  c(inferior = if (k == 0) 0 else stats::qbeta(delta / 2, k, B - k + 1),
    superior = if (k + fallos == B) 1 else stats::qbeta(1 - delta / 2, k + fallos + 1, B - k - fallos))
}

# Valor p de Monte Carlo con límites simultáneos (dos dimensiones y dos
# inspecciones) y corrección de Holm; inconcluso si los límites cruzan alpha
bds_resumen <- function(observado, replicas, B, error_mc = .01, alpha = .05) {
  buenos <- vapply(replicas, function(x) is.data.frame(x), logical(1)); nb <- sum(buenos)
  t_obs <- observado$Estadistico[observado$Radio == 1]
  k <- integer(2)
  for (z in replicas[buenos]) k <- k + as.integer(abs(z$Estadistico) >= abs(t_obs))
  ci <- t(vapply(k, intervalo_mc, numeric(2), fallos = length(replicas) - nb, B = length(replicas),
                 delta = error_mc / 4))
  lo <- stats::p.adjust(ci[, 1], "holm"); hi <- stats::p.adjust(ci[, 2], "holm")
  punto <- (1 + k) / (1 + nb)
  data.frame(Dimension = 2:3, Radio = 1, B = B, Validas = nb, Fallidas = length(replicas) - nb,
             Superaciones = k, p_MC = punto, p_Holm = stats::p.adjust(punto, "holm"),
             Limite_Holm_inf = lo, Limite_Holm_sup = hi,
             Estado = if (nb / B < .95) "NO_EVALUABLE" else
               ifelse(hi < alpha, "RECHAZA", ifelse(lo > alpha, "NO_RECHAZA", "INCONCLUSO_MC")))
}
