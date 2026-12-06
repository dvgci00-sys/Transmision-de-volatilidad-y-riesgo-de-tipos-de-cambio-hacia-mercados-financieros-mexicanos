# =============================================================================
# Fase 1. Catálogo de especificaciones de volatilidad y su estimación
#
# Las trece especificaciones univariadas comparten la media constante (ARMA(0,0))
# y, salvo E13, la innovación t de Student sesgada de Fernández y Steel
# estandarizada. Las familias asimétricas se estiman sobre la serie negada
# (r_tilde = -r) para que una innovación negativa del motor sea una depreciación
# del peso; la varianza y la verosimilitud no cambian con esa orientación.
#
# Motores: rugarch (GARCH, IGARCH, GJR, EGARCH, APARCH y FIGARCH), MSGARCH
# (cambio de régimen markoviano) y fEGarch (FIAPARCH y FIEGARCH).
# =============================================================================

CATALOGO_FASE1 <- data.frame(
  ID = c("E01", "E02", "E03", "E04", "E05", "E06", "E07", "E08",
         "E09", "E10", "E13", "E14", "E15"),
  Especificacion = c("GARCH(1,1)", "GARCH(1,2)", "GARCH(2,1)", "IGARCH(1,1)",
                     "GJR-GARCH(1,1)", "EGARCH(1,1)", "APARCH(1,1)", "FIGARCH(1,d,1)",
                     "MS-GARCH, 2 estados", "MS-GARCH, 3 estados",
                     "GARCH(1,1) con GED sesgada", "FIAPARCH(1,d,1)", "FIEGARCH(1,d,1)"),
  Motor = c(rep("rugarch", 8), "MSGARCH", "MSGARCH", "rugarch", "fEGarch", "fEGarch"),
  Familia = c("Línea base", rep("Verificación de orden", 2), "Referencia de persistencia",
              rep("Asimetría", 3), "Memoria larga", rep("Cambio de régimen", 2),
              "Falsación de la distribución", rep("Memoria larga y asimetría", 2)),
  stringsAsFactors = FALSE
)
CATALOGO_FASE1$Negada <- CATALOGO_FASE1$ID %in% c("E05", "E06", "E07", "E14", "E15")
CATALOGO_FASE1$Distribucion <- ifelse(CATALOGO_FASE1$ID == "E13", "sged", "sstd")

motor_de <- function(id) CATALOGO_FASE1$Motor[match(id, CATALOGO_FASE1$ID)]
signo_de <- function(id) ifelse(id %in% CATALOGO_FASE1$ID[CATALOGO_FASE1$Negada], -1, 1)

# Orden de rugarch: garchOrder = c(rezagos ARCH, rezagos GARCH). En la notación
# de Bollerslev, GARCH(p, q) tiene p rezagos de la varianza y q del choque, de
# modo que E02, GARCH(1,2), añade alpha2 y E03, GARCH(2,1), añade beta2.
ORDEN_RUGARCH <- list(
  E01 = list(model = "sGARCH", garchOrder = c(1, 1)),
  E02 = list(model = "sGARCH", garchOrder = c(2, 1)),
  E03 = list(model = "sGARCH", garchOrder = c(1, 2)),
  E04 = list(model = "iGARCH", garchOrder = c(1, 1)),
  E05 = list(model = "gjrGARCH", garchOrder = c(1, 1)),
  E06 = list(model = "eGARCH", garchOrder = c(1, 1)),
  E07 = list(model = "apARCH", garchOrder = c(1, 1)),
  E08 = list(model = "fiGARCH", garchOrder = c(1, 1)),
  E13 = list(model = "sGARCH", garchOrder = c(1, 1))
)

# Especificación de rugarch. Con 'cota_media' se fija el intervalo admisible de
# la media: rugarch lo deriva de la media muestral (±100 veces su valor
# absoluto), así que sobre una serie centrada lo reduce a cero y el optimizador
# queda atrapado en óptimos inferiores. Con una cota explícita se recupera el
# óptimo de la serie sin centrar (ver docs/fase1.md).
especificacion_rugarch <- function(id, fijos = NULL, cota_media = NULL) {
  vm <- ORDEN_RUGARCH[[id]]
  if (is.null(vm)) stop("Identificador sin especificación en rugarch: ", id, call. = FALSE)
  vm$variance.targeting <- FALSE
  sp <- rugarch::ugarchspec(
    variance.model = vm,
    mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
    distribution.model = if (id == "E13") "sged" else "sstd",
    fixed.pars = fijos)
  if (!is.null(cota_media) && is.null(fijos))
    rugarch::setbounds(sp) <- list(mu = c(-cota_media, cota_media))
  sp
}

# MS-GARCH(1,1) con K estados, t sesgada propia de cada estado y sin mezcla
especificacion_msgarch <- function(id) {
  K <- switch(id, E09 = 2L, E10 = 3L, C01 = 2L, K1 = 1L,
              stop("Identificador sin especificación en MSGARCH: ", id, call. = FALSE))
  dist <- if (id == "C01") "std" else "sstd"
  MSGARCH::CreateSpec(
    variance.spec = list(model = rep("sGARCH", K)),
    distribution.spec = list(distribution = rep(dist, K)),
    switch.spec = list(do.mix = FALSE))
}

# Valores iniciales de fEGarch. La función recibe start_pars en la escala de
# varianza unitaria con la que estandariza la serie, no en la de los parámetros
# guardados; la conversión usa solo la ventana de entrenamiento.
inicio_fegarch <- function(par, entrenamiento, id) {
  if (is.null(par)) return(NULL)
  z <- par
  sc <- stats::sd(entrenamiento)
  z["mu"] <- z["mu"] / sc
  if (id == "E14") z["omega"] <- z["omega"] / sc^z["delta"]
  else z["omega_sig"] <- z["omega_sig"] - 2 * log(sc)
  z
}

# FIAPARCH (E14) y FIEGARCH (E15). 'k' observaciones finales quedan reservadas
# para el pronóstico. El parámetro fraccional del FIEGARCH se restringe a
# (0, 0.499), la región con log-varianza estacionaria en covarianza.
ajustar_fegarch <- function(id, y, k = 0L, inicio = NULL, detalles = FALSE) {
  ent <- if (k > 0L) utils::head(y, -k) else y
  a <- list(rt = y, n_test = as.integer(k), skip_vcov = !detalles, parallel = FALSE, ncores = 1L,
            start_pars = inicio_fegarch(inicio, ent, id))
  if (id == "E14") {
    a$cond_dist <- "sstd"
    a$orders <- c(1, 1)
    do.call(fEGarch::fiaparch, a)
  } else {
    a$spec <- fEGarch::fiegarch_spec(orders = c(1, 1), cond_dist = "sstd")
    a$drange <- c(0, 0.499)
    do.call(fEGarch::fEGarch, a)
  }
}

# Ejecuta una expresión, captura sus avisos y convierte los errores en valor
capturar <- function(expr) {
  avisos <- character()
  valor <- tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      avisos <<- c(avisos, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) structure(list(mensaje = conditionMessage(e)), class = "fallo_ajuste"))
  list(valor = valor, avisos = unique(avisos), ok = !inherits(valor, "fallo_ajuste"))
}

# Estado de la matriz de información (Hessiano) devuelta por el motor
estado_hessiano <- function(H) {
  if (!is.matrix(H) || nrow(H) < 2 || nrow(H) != ncol(H) || any(!is.finite(H)))
    return(list(estado = "NO_DISPONIBLE", condicion = NA_real_))
  ev <- eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values
  list(estado = if (min(ev) > 0 && rcond(H) > 1e-10) "POSITIVO" else "DEBIL_O_INDEFINIDO",
       condicion = tryCatch(kappa(H), error = function(e) NA_real_))
}

# -----------------------------------------------------------------------------
# Ajuste de una ventana. Dos intentos: el primero parte de los parámetros del
# bloque anterior (arranque tibio) cuando existen; el segundo, en frío. rugarch
# siempre paga los dos y conserva la mayor verosimilitud; en fEGarch y MSGARCH
# el segundo intento solo se usa si el primero falla. 'tope' acota en segundos
# cada intento.
# -----------------------------------------------------------------------------
# Arranque de FIGARCH desde el GARCH(1,1) de la misma muestra (regla de la
# Etapa 3): misma media, omega, sesgo y grados de libertad; alpha1 y beta1
# acotados a [0.05, 0.4] y [0.2, 0.8], y d = 0.35
arranque_figarch <- function(ent, cota_media = NULL) {
  g <- rugarch::ugarchfit(especificacion_rugarch("E01", cota_media = cota_media), data = ent, solver = "hybrid",
                          solver.control = list(trace = 0), fit.control = list(stationarity = 1, scale = 0))
  cf <- rugarch::coef(g)
  list(mu = cf[["mu"]], omega = cf[["omega"]], alpha1 = min(max(cf[["alpha1"]], 0.05), 0.4),
       beta1 = min(max(cf[["beta1"]], 0.2), 0.8), delta = 0.35, skew = cf[["skew"]], shape = cf[["shape"]])
}

ajustar_ventana <- function(id, y, k = 0L, inicio = NULL, detalles = FALSE,
                            tope = Inf, cota_media = NULL) {
  ent <- if (k > 0L) utils::head(y, -k) else y
  motor <- motor_de(id)
  intentos <- list(); mejor <- NULL; avisos <- character()
  on.exit(suppressWarnings(setTimeLimit()), add = TRUE)
  # FIGARCH (E08) recibe un tercer arranque construido desde el GARCH(1,1) de
  # la misma ventana, con d = 0.35, como en la Etapa 3: con el arranque
  # automático de rugarch el optimizador termina en la frontera d = 1, con una
  # verosimilitud menor que la del propio GARCH(1,1) que FIGARCH anida.
  n_intentos <- if (id == "E08") 3L else 2L
  for (j in seq_len(n_intentos)) {
    tibio <- j == 1L && !is.null(inicio)
    optimizador <- switch(motor, fEGarch = "Rsolnp", MSGARCH = "BFGS",
                          rugarch = if (j == 1L) "hybrid" else "solnp")
    t0 <- proc.time()[["elapsed"]]
    convergencia <- NA_integer_; cotas <- NULL
    if (is.finite(tope)) setTimeLimit(elapsed = tope, transient = FALSE)
    zz <- capturar({
      if (motor == "fEGarch") {
        f <- ajustar_fegarch(id, y, k, if (tibio) inicio else NULL, detalles)
        par <- f@pars; sig <- as.numeric(f@sigt); ll <- as.numeric(f@llhood)
        H <- if (detalles) f@vcov_mat else NULL
      } else if (motor == "MSGARCH") {
        traza <- new.env(parent = emptyenv())
        # Un punto donde el filtro de MSGARCH lanza un error (por ejemplo, una
        # matriz de transición no invertible) se trata como inadmisible, igual
        # que un valor no finito: BFGS acorta el paso. Donde no hay error, la
        # trayectoria del optimizador es idéntica a la de la tesis.
        nll_seguro <- function(v, f_nll, ...) tryCatch(f_nll(v, ...), error = function(e) Inf)
        optimizar <- function(vPw, f_nll, spec, data, do.plm) {
          o <- stats::optim(vPw, nll_seguro, f_nll = f_nll, spec = spec, data = data, do.plm = do.plm,
                            method = "BFGS", control = list(maxit = 10000, reltol = 1e-8))
          traza$convergencia <- o$convergence
          o
        }
        control <- list(do.se = detalles, do.plm = TRUE, OptimFUN = optimizar)
        if (tibio) control$par0 <- inicio
        f <- MSGARCH::FitML(especificacion_msgarch(id), data = ent, ctr = control)
        par <- f$par; sig <- as.numeric(MSGARCH::Volatility(f)); ll <- f$loglik
        convergencia <- if (is.null(traza$convergencia)) NA_integer_ else traza$convergencia
        H <- if (detalles) f$Inference$Hessian else NULL
      } else {
        sp <- especificacion_rugarch(id, cota_media = cota_media)
        if (tibio) rugarch::setstart(sp) <- as.list(inicio)
        if (j == 3L) rugarch::setstart(sp) <- arranque_figarch(ent, cota_media)
        f <- rugarch::ugarchfit(sp, data = ent, solver = optimizador,
                                solver.control = list(trace = 0),
                                fit.control = list(stationarity = 1, scale = 0))
        par <- rugarch::coef(f); sig <- as.numeric(rugarch::sigma(f))
        ll <- as.numeric(rugarch::likelihood(f)); convergencia <- f@fit$convergence
        H <- f@fit$hessian; cotas <- f@model$pars
      }
      if (!(length(par) > 0 && all(is.finite(par)) && length(sig) == length(ent) &&
            all(is.finite(sig) & sig > 0) && length(ll) == 1L && is.finite(ll)))
        stop("Ajuste no finito o incompleto.")
      if (!is.na(convergencia) && convergencia != 0L) stop("No convergió: código ", convergencia)
      list(fit = f, par = par, sigma = sig, loglik = ll, convergencia = convergencia,
           hessiano = estado_hessiano(H), cotas = cotas)
    })
    if (is.finite(tope)) setTimeLimit()
    segundos <- proc.time()[["elapsed"]] - t0
    corte <- !zz$ok && is.finite(tope) && segundos >= 0.95 * tope
    avisos <- unique(c(avisos, zz$avisos))
    malo <- any(grepl("convergence failed|failed to converge|non.convergence",
                      zz$avisos, ignore.case = TRUE))
    ok <- zz$ok && !malo
    intentos[[j]] <- data.frame(
      Intento = j, Tibio = tibio, Arranque = if (tibio) "bloque anterior" else if (j == 3L) "desde E01" else "automático",
      Optimizador = optimizador, OK = ok, Segundos = segundos,
      Corte_tiempo = corte,
      Motivo = if (!zz$ok) zz$valor$mensaje else paste(zz$avisos, collapse = " | "))
    if (ok && (is.null(mejor) || zz$valor$loglik > mejor$loglik)) {
      mejor <- zz$valor
      mejor$intento <- j; mejor$tibio <- tibio; mejor$optimizador <- optimizador
    }
    if (ok && motor != "rugarch") break
    if (corte) break
  }
  if (is.null(mejor))
    stop(paste(vapply(intentos, function(z) z$Motivo, character(1)), collapse = " | "))
  mejor$intentos <- do.call(rbind, intentos)
  mejor$avisos <- avisos
  mejor
}

# Varianza condicional filtrada con parámetros fijos sobre toda 'y'; el estado
# inicial se fija con las primeras 'n_ent' observaciones, como en el ajuste.
filtrar_varianza <- function(id, par, y, n_ent) {
  motor <- motor_de(id)
  if (motor == "MSGARCH")
    return(as.numeric(MSGARCH::Volatility(especificacion_msgarch(id), par = par, data = y))^2)
  if (motor == "fEGarch") stop("fEGarch pronostica con predict_roll().", call. = FALSE)
  as.numeric(rugarch::sigma(rugarch::ugarchfilter(
    especificacion_rugarch(id, fijos = as.list(par)), data = y, n.old = n_ent)))^2
}

# Pronóstico a un paso dentro del bloque: parámetros fijos y estado actualizado
# cada día con el rendimiento observado. Devuelve la varianza y la media del motor.
pronosticar_ventana <- function(ajuste, id, y, n_ent) {
  k <- length(y) - n_ent
  if (motor_de(id) == "fEGarch") {
    f <- ajuste$fit
    f@test_obs <- as.numeric(utils::tail(y, k))
    pr <- fEGarch::predict_roll(f, step_size = 1, refit_after = NULL, parallel = FALSE, ncores = 1L)
    h <- as.numeric(pr@sigt)^2
    if (length(h) != k) stop("predict_roll devolvió una longitud distinta del bloque.")
    list(h = h, media_motor = as.numeric(pr@cmeans))
  } else {
    h <- filtrar_varianza(id, ajuste$par, y, n_ent)
    list(h = utils::tail(h, k),
         media_motor = rep(if (motor_de(id) == "MSGARCH") 0 else unname(ajuste$par["mu"]), k))
  }
}

# Probabilidades predictivas P(S_t | F_{t-1}) y varianzas por estado del MS-GARCH
estados_msgarch <- function(id, par, y, indices) {
  sp <- especificacion_msgarch(id)
  pp <- MSGARCH::State(sp, par = par, data = y)$PredProb
  hh <- sp$rcpp.func$calc_ht(matrix(par, nrow = 1), as.numeric(y))
  p <- matrix(pp[indices, 1, , drop = FALSE], nrow = length(indices), ncol = sp$K)
  h <- matrix(hh[indices, 1, , drop = FALSE], nrow = length(indices), ncol = sp$K)
  list(prob_predictiva = p, h_estado = h, transicion = MSGARCH::TransMat(sp, par = par))
}

# Semilla reproducible derivada de una clave (modelo, serie, bloque, uso)
semilla_clave <- function(x) {
  as.integer(strtoi(substr(digest::digest(x, algo = "sha256", serialize = TRUE), 1, 7), 16L))
}
