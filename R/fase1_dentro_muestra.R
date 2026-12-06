# =============================================================================
# Fase 1. Estimación dentro de muestra (Etapas 1 a 3)
#
# Política de ajuste fijada en el protocolo: para cada arranque se recorre la
# secuencia solnp, nlminb y gosolnp (10 reinicios, semilla fija) hasta obtener
# un ajuste válido, y entre los arranques se conserva el de mayor verosimilitud.
# El primer arranque es el automático de rugarch; el segundo, un punto derivado
# de la línea base (o, en la línea base, el multiarranque de gosolnp).
#
# Clases de convergencia: A (válido para predicción e inferencia), B (válido
# para predicción, con Hessiano débil) y F (fallo).
# =============================================================================

# Semilla de cada combinación de serie y modelo. La etiqueta de la etapa forma
# parte de la clave para reproducir exactamente las semillas de la tesis.
semilla_combinacion <- function(serie, id, etiqueta, base = 20260101L) {
  incremento <- sum(utf8ToInt(paste(serie, id, etiqueta, sep = "|"))) * 1009
  as.integer((as.double(base) + incremento) %% 2147483646) + 1L
}

# Especificación dentro de muestra (sin cota explícita de la media: la serie no
# se centra, así que rugarch deriva un intervalo admisible de sus datos)
especificacion_dentro <- function(id) {
  vm <- ORDEN_RUGARCH[[id]]
  vm$variance.targeting <- FALSE
  rugarch::ugarchspec(
    variance.model = vm,
    mean.model = list(armaOrder = c(0, 0), include.mean = TRUE, arfima = FALSE, archm = FALSE),
    distribution.model = if (id == "E13") "sged" else "sstd")
}

# Solo se fijan valores iniciales de parámetros que la especificación estima
filtrar_arranque <- function(spec, arranque) {
  if (is.null(arranque) || !length(arranque)) return(NULL)
  pars <- spec@model$pars
  libres <- rownames(pars)[as.numeric(pars[, "Estimate"]) == 1]
  arranque <- arranque[names(arranque) %in% libres]
  arranque <- arranque[vapply(arranque, function(z) length(z) == 1L && is.finite(z), logical(1))]
  if (length(arranque)) arranque else NULL
}

# Verificaciones de admisibilidad de cada familia (Etapa 0, cuadro 27)
admisible_rugarch <- function(cf, id, persistencia) {
  v <- function(nm) { z <- unname(cf[nm]); if (length(z)) z[1] else NA_real_ }
  alfas <- cf[grepl("^alpha[0-9]+$", names(cf))]; betas <- cf[grepl("^beta[0-9]+$", names(cf))]
  par_ok <- switch(id,
    E05 = all(is.finite(c(v("omega"), v("alpha1"), v("beta1"), v("gamma1")))) &&
      v("omega") > 0 && v("alpha1") >= 0 && v("beta1") >= 0 && v("alpha1") + v("gamma1") >= 0,
    E06 = all(is.finite(c(v("omega"), v("alpha1"), v("beta1"), v("gamma1")))) && abs(v("beta1")) < 1,
    E07 = all(is.finite(c(v("omega"), v("alpha1"), v("beta1"), v("gamma1"), v("delta")))) &&
      v("omega") > 0 && v("alpha1") > 0 && v("beta1") >= 0 && abs(v("gamma1")) < 1 && v("delta") > 0,
    E08 = all(is.finite(c(v("omega"), v("alpha1"), v("beta1")))) && v("omega") > 0 &&
      v("alpha1") >= 0 && v("beta1") >= 0 && v("beta1") < 1,
    is.finite(v("omega")) && v("omega") > 0 && length(alfas) >= 1L && all(alfas >= 0) &&
      length(betas) >= 1L && all(betas >= 0))
  estacionaria <- if (id == "E04") is.finite(persistencia) && abs(persistencia - 1) <= 1e-6
                  else if (id == "E08") is.finite(v("delta")) && v("delta") > 0 && v("delta") <= 1
                  else is.finite(persistencia) && persistencia < 1
  forma <- if ("shape" %in% names(cf)) v("shape") else NA_real_
  forma_ok <- if (id == "E13") is.finite(forma) && forma > 0 else is.finite(forma) && forma > 2
  isTRUE(par_ok) && isTRUE(estacionaria) && forma_ok && is.finite(v("skew")) && v("skew") > 0
}

# Un intento de ajuste con rugarch y su clasificación
ajustar_intento <- function(spec, y, id, solver, control, semilla, limite = 600) {
  set.seed(semilla)
  t0 <- proc.time()[["elapsed"]]
  r <- capturar({
    setTimeLimit(elapsed = limite, transient = TRUE)
    on.exit(setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE), add = TRUE)
    rugarch::ugarchfit(spec = spec, data = y, out.sample = 0, solver = solver,
                       solver.control = control,
                       fit.control = list(stationarity = if (id == "E04") 0 else 1,
                                          fixed.se = 0, scale = 0, rec.init = "all"))
  })
  segundos <- proc.time()[["elapsed"]] - t0
  if (!r$ok) return(list(ajuste = NULL, clase = "F", solver = solver, segundos = segundos,
                         loglik = NA_real_, mensaje = r$valor$mensaje))
  f <- r$valor
  cf <- rugarch::coef(f)
  persistencia <- tryCatch(as.numeric(rugarch::persistence(f))[1], error = function(e) NA_real_)
  if (id == "E04" && !is.finite(persistencia)) persistencia <- 1
  sig <- as.numeric(rugarch::sigma(f))
  util <- isTRUE(f@fit$convergence == 0L) && admisible_rugarch(cf, id, persistencia) &&
    all(is.finite(sig) & sig > 0) && segundos <= limite
  mc <- f@fit$matcoef
  filas <- rownames(mc)
  if (id == "E04") filas <- setdiff(filas, utils::tail(grep("^beta", names(cf), value = TRUE), 1))
  ee <- if (is.matrix(mc) && length(filas)) mc[filas, 2] else NA_real_
  hess <- all(is.finite(ee) & ee > 0) && is.finite(f@fit$condH)
  list(ajuste = f, clase = if (!util) "F" else if (hess) "A" else "B", solver = solver,
       segundos = segundos, loglik = as.numeric(rugarch::likelihood(f)),
       mensaje = paste(r$avisos, collapse = " | "))
}

# Política completa: secuencia de optimizadores por arranque y mejor verosimilitud
ajustar_con_politica <- function(y, serie, id, arranques, etiqueta_semilla,
                                 n_reinicios = 10L, n_sim = 2000L, limite = 600) {
  semilla <- semilla_combinacion(serie, id, etiqueta_semilla)
  secuencia <- list(
    list(solver = "solnp", control = list(trace = 0)),
    list(solver = "nlminb", control = list(trace = 0)),
    list(solver = "gosolnp", control = list(trace = 0, n.restarts = n_reinicios,
                                            n.sim = n_sim, rseed = semilla, parallel = FALSE)))
  bitacora <- list(); candidatos <- list()
  for (a in seq_along(arranques)) {
    arr <- arranques[[a]]
    spec <- especificacion_dentro(id)
    inicio <- filtrar_arranque(spec, arr$inicio)
    if (!is.null(inicio)) {
      s2 <- try({ s <- especificacion_dentro(id); rugarch::setstart(s) <- inicio; s }, silent = TRUE)
      if (!inherits(s2, "try-error")) spec <- s2
    }
    pasos <- if (is.null(arr$solver_unico)) secuencia
             else Filter(function(z) z$solver == arr$solver_unico, secuencia)
    for (j in seq_along(pasos)) {
      res <- ajustar_intento(spec, y, id, pasos[[j]]$solver, pasos[[j]]$control,
                             semilla + 10L * (a - 1L) + j - 1L, limite)
      bitacora[[length(bitacora) + 1L]] <- data.frame(
        Arranque = arr$etiqueta, Intento = j, Optimizador = res$solver, Clase = res$clase,
        Segundos = res$segundos, LogLik = res$loglik)
      if (res$clase %in% c("A", "B")) {
        candidatos[[length(candidatos) + 1L]] <- c(res, list(arranque = arr$etiqueta))
        break
      }
    }
  }
  intentos <- do.call(rbind, bitacora)
  if (!length(candidatos))
    return(list(ajuste = NULL, clase = "F", intentos = intentos, arranque = NA_character_,
                brecha = NA_real_))
  ll <- vapply(candidatos, function(z) if (is.finite(z$loglik)) z$loglik else -Inf, numeric(1))
  mejor <- candidatos[[which.max(ll)]]
  list(ajuste = mejor$ajuste, clase = mejor$clase, solver = mejor$solver,
       arranque = mejor$arranque, loglik = mejor$loglik, intentos = intentos,
       brecha = if (length(ll) > 1L) max(ll) - min(ll) else NA_real_,
       segundos = sum(intentos$Segundos))
}

# FIAPARCH y FIEGARCH dentro de muestra (Etapa 3): truncamiento del desarrollo
# ARCH(infinito), arranque del filtro y región del parámetro fraccional.
ajustar_fegarch_dentro <- function(y, id, semilla, drange = c(1e-6, 0.499),
                                   truncamiento = 1000L, presample = 50L) {
  set.seed(semilla)
  t0 <- proc.time()[["elapsed"]]
  args <- list(rt = as.numeric(y), n_test = 0, parallel = FALSE, ncores = 1L, trunc = truncamiento,
               presample = presample, drange = drange, control = list(trace = 0),
               meanspec = fEGarch::mean_spec(orders = c(0, 0), long_memo = FALSE, include_mean = TRUE))
  r <- capturar(if (id == "E14") do.call(fEGarch::fiaparch, c(args, list(cond_dist = "sstd")))
                else do.call(fEGarch::fEGarch, c(list(spec = fEGarch::fiegarch_spec(
                  orders = c(1, 1), cond_dist = "sstd")), args)))
  segundos <- proc.time()[["elapsed"]] - t0
  if (!r$ok) return(list(ajuste = NULL, clase = "F", segundos = segundos, mensaje = r$valor$mensaje))
  f <- r$valor
  cf <- fEGarch::pars(f); ee <- fEGarch::se(f)
  d <- unname(cf["d"])
  par_ok <- if (id == "E14") cf["omega"] > 0 && abs(cf["gamma"]) < 1 && cf["delta"] > 0 && abs(cf["beta1"]) < 1
            else abs(cf["phi1"]) < 1
  util <- isTRUE(par_ok) && is.finite(d) && d > 0 && d <= drange[2] && cf["df"] > 2 && cf["skew"] > 0 &&
    !any(grepl("Convergence failed", r$avisos, fixed = TRUE))
  frontera <- is.finite(d) && d >= drange[2] - 0.001
  list(ajuste = f, clase = if (!util) "F" else if (!all(is.finite(ee) & ee > 0) || frontera) "B" else "A",
       solver = "solnp (fEGarch)", arranque = "interno de fEGarch", segundos = segundos,
       loglik = as.numeric(fEGarch::llhood(f)), frontera = frontera, brecha = NA_real_,
       intentos = data.frame(Arranque = "interno de fEGarch", Intento = 1L,
                             Optimizador = "solnp (fEGarch)", Clase = "", Segundos = segundos,
                             LogLik = as.numeric(fEGarch::llhood(f))))
}

# --- Adaptadores comunes a los dos motores -------------------------------------
es_fegarch <- function(fit) inherits(fit, "fEGarch_fit")
coeficientes <- function(fit) if (es_fegarch(fit)) fEGarch::pars(fit) else rugarch::coef(fit)
sigma_ajuste <- function(fit) if (es_fegarch(fit)) as.numeric(fEGarch::sigt(fit)) else as.numeric(rugarch::sigma(fit))
residuos_estandarizados <- function(fit) {
  if (es_fegarch(fit)) as.numeric(fEGarch::etat(fit)) else as.numeric(rugarch::residuals(fit, standardize = TRUE))
}
# Residuo crudo (el contraste de Engle y Ng usa el residuo sin estandarizar)
residuos_crudos <- function(fit) {
  if (!es_fegarch(fit)) return(as.numeric(rugarch::residuals(fit, standardize = FALSE)))
  esc <- tryCatch(fit@scale_fun, error = function(e) 1)
  if (!(is.numeric(esc) && length(esc) && all(is.finite(esc)) && all(esc != 0))) esc <- 1
  as.numeric((fit@rt - fit@cmeans) / esc)
}
verosimilitud <- function(fit) {
  if (es_fegarch(fit)) as.numeric(fEGarch::llhood(fit))[1] else as.numeric(rugarch::likelihood(fit))[1]
}
# Criterios de información en escala por observación, como los reportan los motores
criterios_informacion <- function(fit) {
  if (es_fegarch(fit)) {
    ic <- fEGarch::inf_criteria(fit)
    return(c(AIC = unname(ic[["aic"]]), BIC = unname(ic[["bic"]]), HQIC = NA_real_))
  }
  x <- as.numeric(rugarch::infocriteria(fit))
  c(AIC = x[1], BIC = x[2], HQIC = x[4])
}

# Estimaciones con errores estándar robustos (rugarch) o del Hessiano (fEGarch)
tabla_coeficientes <- function(fit) {
  if (es_fegarch(fit)) {
    cf <- fEGarch::pars(fit); ee <- fEGarch::se(fit)[names(cf)]
    metodo <- "Hessiano"
  } else {
    cf <- rugarch::coef(fit)
    m <- fit@fit$robust.matcoef
    ee <- stats::setNames(m[, 2], rownames(m))[names(cf)]
    metodo <- "Robusto (sándwich)"
  }
  t <- cf / ee
  data.frame(Parametro = names(cf), Estimacion = unname(cf), EE = unname(ee), Metodo_EE = metodo,
             t = unname(t), p_bilateral = 2 * stats::pnorm(-abs(unname(t))),
             stringsAsFactors = FALSE)
}

vida_media <- function(p) ifelse(is.finite(p) & p > 0 & p < 1, log(0.5) / log(p), NA_real_)
