# =============================================================================
# Fase 1 | Etapa 4. Cambio de régimen
#
# MS-GARCH(1,1) de dos (E09) y tres estados (E10) con t sesgada por estado,
# estimados con MSGARCH 2.51 sobre el rendimiento centrado con la media de la
# muestra de estimación, en la orientación original. Se añade un control de un
# estado con el mismo motor (K1) y la contingencia C01 (dos estados con t
# simétrica), que solo se activa si E09 y E10 son inutilizables en una serie.
# Lectura de la cadena, criterios frente al control, diagnósticos, coincidencia
# con la cronología de la Fase 0 y simulación de la memoria aparente (GPH)
# desde el modelo seleccionado. Cuadros 4 a 34 del documento de la etapa.
# =============================================================================

iniciar_fase("fase1/etapa4_cambio_regimen", CFG)
CTL4 <- CFG$fase1$cambio_regimen
NOMBRE_ID4 <- c(E09 = "E09", E10 = "E10", C01 = "C01", K1 = "Control de un estado")

TRAIN4 <- stats::setNames(lapply(SERIES_F1, function(s) {
  r <- MUESTRAS_E1[[s]]$r
  list(r = r, y = r - mean(r), mu = mean(r), dates = MUESTRAS_E1[[s]]$Fecha)
}), SERIES_F1)

# --- Cuadros 4 y 5. Segmentación que informa los arranques --------------------------
SEGMENTOS4 <- lapply(TRAIN4, function(tr) tryCatch(
  c(segmentos_varianza(tr$y), fuente = "Bai-Perron"),
  error = function(e) list(breaks = integer(), variances = stats::var(tr$y), means = 0,
                           fuente = "Varianza global")))
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) data.frame(
  Serie = unname(ETIQ[s]), Quiebres = length(SEGMENTOS4[[s]]$breaks), Estado = SEGMENTOS4[[s]]$fuente,
  `Fechas de corte` = if (length(SEGMENTOS4[[s]]$breaks))
    paste(TRAIN4[[s]]$dates[SEGMENTOS4[[s]]$breaks], collapse = ", ") else "Sin cortes",
  check.names = FALSE))), "cuadro04_05_segmentacion")

# --- Estimación ----------------------------------------------------------------------
MODELOS4 <- list(); ACTIVACION4 <- list()
for (s in SERIES_F1) {
  tr <- TRAIN4[[s]]
  for (id in c("E09", "E10")) {
    o <- ajustar_ms(tr$y, tr$dates, s, id, SEGMENTOS4[[s]], CTL4, SERIES_F1)
    o$mu <- tr$mu; MODELOS4[[paste(id, s, sep = "_")]] <- o
  }
  dispara <- !MODELOS4[[paste("E09", s, sep = "_")]]$usable && !MODELOS4[[paste("E10", s, sep = "_")]]$usable
  ACTIVACION4[[s]] <- data.frame(Serie = unname(ETIQ[s]), Activada = dispara,
                                 Motivo = if (dispara) "E09 y E10 inutilizables" else "Existe E09 o E10 utilizable")
  if (dispara) {
    o <- ajustar_ms(tr$y, tr$dates, s, "C01", SEGMENTOS4[[s]], CTL4, SERIES_F1)
    o$mu <- tr$mu; MODELOS4[[paste("C01", s, sep = "_")]] <- o
  }
  o <- ajustar_ms(tr$y, tr$dates, s, "K1", SEGMENTOS4[[s]], CTL4, SERIES_F1)
  o$mu <- tr$mu; MODELOS4[[paste("K1", s, sep = "_")]] <- o
}
modelo4 <- function(id, s) MODELOS4[[paste(id, s, sep = "_")]]

# --- Cuadros 6 a 8. Convergencia, dispersión entre arranques y contingencia ------------
convergencia4 <- do.call(rbind, lapply(MODELOS4, function(o) data.frame(
  Serie = unname(ETIQ[o$serie]), ID = NOMBRE_ID4[[o$id]], Estados = o$K, Clase = o$class,
  Estable = isTRUE(o$stable), Ganador = if (is.null(o$best_start)) NA_integer_ else o$best_start,
  `Inicios útiles` = sum(o$attempts$Util), `Log-verosimilitud` = if (is.null(o$loglik)) NA_real_ else o$loglik,
  `Rango de log-verosimilitud` = if (is.null(o$ll_range)) NA_real_ else o$ll_range,
  `Rango relativo` = if (is.null(o$ll_range)) NA_real_ else o$ll_range / max(abs(o$loglik), 1),
  Motivo = o$reason, check.names = FALSE)))
guardar_cuadro(convergencia4, "cuadro06_07_convergencia_y_dispersion")
guardar_cuadro(do.call(rbind, lapply(MODELOS4, `[[`, "attempts")), "cuadro06_bitacora_de_arranques")
guardar_cuadro(do.call(rbind, ACTIVACION4), "cuadro08_activacion_c01")

# --- Extracción --------------------------------------------------------------------
UTILES4 <- Filter(function(o) isTRUE(o$usable), MODELOS4)
criterios4 <- do.call(rbind, lapply(UTILES4, function(o) {
  N <- length(o$y) - 1L; p <- length(o$extract$par) + 1L     # la media preestimada cuenta
  data.frame(Serie = o$serie, ID = o$id, LogLik = o$loglik, N = N, p = p,
             AIC = -2 * o$loglik + 2 * p, BIC = -2 * o$loglik + p * log(N),
             HQIC = -2 * o$loglik + 2 * p * log(log(N)))
}))
estados4 <- do.call(rbind, lapply(Filter(function(o) o$id != "K1", UTILES4), function(o) {
  x <- o$extract; K <- o$K
  data.frame(Serie = o$serie, ID = o$id, Estado = 1:K, Sigma_estado = sqrt(x$state_variance),
             Ocupacion = x$occupancy, Permanencia = diag(x$transition),
             Duracion = ifelse(diag(x$transition) < 1, 1 / (1 - diag(x$transition)), Inf),
             Persistencia = as.numeric(x$par[paste0("alpha1_", 1:K)] + x$par[paste0("beta_", 1:K)]),
             Nu = as.numeric(x$par[paste0("nu_", 1:K)]),
             Sesgo = if (o$dist == "sstd") as.numeric(x$par[paste0("xi_", 1:K)]) else rep(1, K),
             Omega = as.numeric(x$par[paste0("alpha0_", 1:K)]))
}))
cadena4 <- do.call(rbind, lapply(Filter(function(o) o$id != "K1", UTILES4), function(o) {
  x <- o$extract; dmin <- min(x$duracion)
  data.frame(Serie = o$serie, ID = o$id, Lambda2 = x$lambda2, Duracion_minima = dmin,
             Duracion_maxima = max(x$duracion),
             Lectura = if (!is.finite(x$lambda2)) "No evaluable"
               else if (x$lambda2 < 0) "Alternante: cambia de estado más que una mezcla independiente"
               else if (x$lambda2 < CTL4$lambda_minima) "Casi independiente: funciona como mezcla de escalas"
               else if (is.finite(dmin) && dmin < CTL4$duracion_minima) "Persistente pero de duración corta"
               else "Regímenes persistentes")
}))
parametros4 <- do.call(rbind, lapply(UTILES4, function(o) {
  se <- if (is.null(o$inference)) rep(NA_real_, length(o$extract$par)) else o$inference$se[names(o$extract$par)]
  data.frame(Serie = unname(ETIQ[o$serie]), ID = NOMBRE_ID4[[o$id]], Parametro = names(o$extract$par),
             Estimacion = as.numeric(o$extract$par), EE = as.numeric(se))
}))
transiciones4 <- do.call(rbind, lapply(Filter(function(o) o$id != "K1", UTILES4), function(o)
  data.frame(Serie = unname(ETIQ[o$serie]), ID = o$id, expand.grid(Origen = 1:o$K, Destino = 1:o$K),
             Probabilidad = as.numeric(o$extract$transition))))
momentos4 <- do.call(rbind, lapply(Filter(function(o) o$id != "K1", UTILES4), function(o) data.frame(
  Serie = unname(ETIQ[o$serie]), ID = o$id, `Radio espectral` = o$extract$moments$rho,
  `Varianza de largo plazo` = o$extract$moments$variance, Clase = o$class, check.names = FALSE)))
diag4 <- list(); engle4 <- list(); pit4 <- list()
for (o in Filter(function(o) o$id != "K1", UTILES4)) {
  x <- o$extract
  d <- diagnosticos_ms(x$z[-1], o$y[-1])   # MSGARCH omite la primera observación de su verosimilitud
  if (!is.null(d)) {
    diag4[[paste(o$id, o$serie)]] <- cbind(Serie = o$serie, ID = o$id, d$portmanteau)
    engle4[[paste(o$id, o$serie)]] <- cbind(Serie = o$serie, ID = o$id, d$engle)
  }
  u <- x$pit[-1]; u <- u[is.finite(u)]
  if (length(u) > 50L) {
    q <- stats::qnorm(pmin(pmax(u, 1e-10), 1 - 1e-10))
    pit4[[paste(o$id, o$serie)]] <- data.frame(
      Serie = unname(ETIQ[o$serie]), ID = o$id, Media = mean(u), Varianza = stats::var(u),
      Cola_1 = mean(u < .01), Cola_5 = mean(u < .05), Cola_95 = mean(u > .95), Cola_99 = mean(u > .99),
      D_KS = unname(suppressWarnings(stats::ks.test(u, "punif")$statistic)),
      p_LB_normal = stats::Box.test(q, lag = 20, type = "Ljung-Box")$p.value,
      p_LB_normal2 = stats::Box.test(q^2, lag = 20, type = "Ljung-Box")$p.value,
      Recortados = sum(u <= 1e-10 | u >= 1 - 1e-10))
  }
}
diag4 <- do.call(rbind, diag4); engle4 <- do.call(rbind, engle4); pit4 <- do.call(rbind, pit4)

# --- Selección descriptiva dentro de la familia ------------------------------------------
# Menor BIC entre los ajustes con óptimo replicado; si ninguno lo replicó, menor
# BIC disponible, con la selección marcada como provisional.
seleccion4 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  q <- criterios4[criterios4$Serie == s & criterios4$ID != "K1", ]
  if (!nrow(q)) return(data.frame(Serie = s, ID = NA_character_, Clase = "F", Regla = "Sin ajuste utilizable"))
  est <- vapply(q$ID, function(id) isTRUE(modelo4(id, s)$stable), logical(1))
  if (any(est)) q <- q[est, ]
  id <- q$ID[which.min(q$BIC)]; o <- modelo4(id, s)
  data.frame(Serie = s, ID = id, Clase = o$class,
             Regla = if (isTRUE(o$stable)) "Óptimo replicado; menor BIC interno"
                     else "Menor BIC disponible; provisional porque el óptimo no se replicó")
}))
SELECCION_E4 <- stats::setNames(seleccion4$ID, SERIES_F1)
es_seleccionado <- function(serie, id) paste(serie, id) %in% paste(seleccion4$Serie, seleccion4$ID)

etq <- function(d) { d$Serie <- unname(ETIQ[d$Serie]); d }
guardar_cuadro(etq(estados4[, c("Serie", "ID", "Estado", "Sigma_estado", "Ocupacion", "Permanencia", "Duracion",
                                "Persistencia", "Nu", "Sesgo")]), "cuadro09_10_estados")
guardar_cuadro(momentos4, "cuadro11_segundo_momento_conjunto")
guardar_cuadro(parametros4, "cuadro12_parametros")
guardar_cuadro(transiciones4, "cuadro13_matrices_de_transicion")
guardar_cuadro(etq(cadena4), "cuadro14_lectura_de_la_cadena")

# --- Cuadro 15. Coincidencia con la cronología de la Fase 0 --------------------------
CRONOLOGIA_FASE0 <- data.frame(
  Episodio = c("Transición a la baja", "Ascenso", "Descenso", "Ascenso", "Quiebre propio de JPY"),
  Inicio = as.Date(c("2004-01-01", "2008-01-01", "2010-01-01", "2015-01-01", "2007-07-01")),
  Fin = as.Date(c("2004-12-31", "2008-12-31", "2012-12-31", "2015-12-31", "2007-07-31")),
  Serie = c("panel", "panel", "panel", "panel", "MXN_JPY"))
coincidencia4 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  o <- modelo4(SELECCION_E4[[s]], s); x <- o$extract
  p_alto <- x$smoothed[, which.max(x$state_variance)]; base <- mean(p_alto)
  do.call(rbind, lapply(seq_len(nrow(CRONOLOGIA_FASE0)), function(i) {
    ev <- CRONOLOGIA_FASE0[i, ]
    dentro <- o$dates >= ev$Inicio & o$dates <= ev$Fin
    if (!(ev$Serie %in% c("panel", s)) || !any(dentro)) return(NULL)
    data.frame(Serie = unname(ETIQ[s]), ID = o$id, Episodio = ev$Episodio,
               Ventana = paste(format(ev$Inicio, "%Y-%m"), "a", format(ev$Fin, "%Y-%m")),
               `Probabilidad media en el episodio` = mean(p_alto[dentro]),
               `Probabilidad media en la muestra` = base, Cociente = mean(p_alto[dentro]) / max(base, 1e-8),
               check.names = FALSE)
  }))
}))
guardar_cuadro(coincidencia4, "cuadro15_coincidencia_con_la_cronologia")

# --- Cuadros 16 a 20. Diagnósticos de residuos, Engle y Ng, PIT y grados de libertad --------
guardar_cuadro(etq(diag4[, c("Serie", "ID", "Rezago", "p_ARCH", "p_Q2", "p_LNS")]), "cuadro16_diagnosticos")
guardar_cuadro(etq(engle4[, c("Serie", "ID", "Signo", "Negativo", "Positivo", "p_conjunto")]),
               "cuadro17_engle_ng")
guardar_cuadro(pit4, "cuadro18_19_pit")
sens_arch <- diag4[es_seleccionado(diag4$Serie, diag4$ID), c("Serie", "ID", "Rezago", "ARCH_LM")]
for (k in c(0L, 2L, 6L)) {
  gl <- sens_arch$Rezago - k
  sens_arch[[paste0("p con descuento de ", k)]] <- ifelse(gl > 0, stats::pchisq(sens_arch$ARCH_LM, pmax(gl, 1), lower.tail = FALSE), NA)
}
guardar_cuadro(etq(sens_arch), "cuadro20_sensibilidad_del_arch_lm")

# --- Cuadros 21 a 24. Criterios, contraste frente a un estado, selección y persistencia ------
guardar_cuadro(etq(criterios4), "cuadro21_criterios_de_informacion", decimales = 3)
contraste4 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  base <- criterios4[criterios4$Serie == s & criterios4$ID == "K1", ]
  otros <- criterios4[criterios4$Serie == s & criterios4$ID != "K1", ]
  do.call(rbind, lapply(seq_len(nrow(otros)), function(i) {
    q <- otros[i, ]; extra <- q$p - base$p
    data.frame(Serie = unname(ETIQ[s]), ID = q$ID, `Razón de verosimilitud` = 2 * (q$LogLik - base$LogLik),
               `Parámetros extra` = extra, `Castigo AIC` = 2 * extra, `Castigo BIC` = extra * log(q$N),
               dAIC = q$AIC - base$AIC, dBIC = q$BIC - base$BIC,
               `Prefiere AIC` = ifelse(q$AIC < base$AIC, "Estados", "Un estado"),
               `Prefiere BIC` = ifelse(q$BIC < base$BIC, "Estados", "Un estado"), check.names = FALSE)
  }))
}))
guardar_cuadro(contraste4, "cuadro22_contraste_frente_a_un_estado", decimales = 3)
guardar_cuadro(etq(seleccion4), "cuadro23_seleccion")
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  x <- modelo4(SELECCION_E4[[s]], s)$extract
  pk <- x$par[grepl("^alpha1_", names(x$par))] + x$par[grepl("^beta_", names(x$par))]
  data.frame(Serie = unname(ETIQ[s]), ID = SELECCION_E4[[s]], `Persistencia E01` = PERSISTENCIA_E01[[s]],
             `Radio conjunto` = x$moments$rho, `Persistencia mínima por estado` = min(pk),
             `Persistencia máxima por estado` = max(pk), check.names = FALSE)
})), "cuadro24_persistencia_frente_a_la_linea_base")

# --- Cuadros 26 y 27. Comparación con las etapas previas ---------------------------------
# Previos: E01, la mejor asimétrica por BIC de la Etapa 2 y el modelo de
# referencia de la Etapa 3. Los residuos de los modelos estimados sobre la
# serie negada se llevan a la orientación original cambiando su signo.
previos <- list(); engle_previos <- list()
for (s in SERIES_F1) {
  o <- modelo4(SELECCION_E4[[s]], s)
  refs <- list(E01 = list(fit = FITS_E01[[s]], signo = 1))
  refs[[MEJOR_ASIMETRICA[[s]]]] <- list(fit = ajuste2(s, MEJOR_ASIMETRICA[[s]]), signo = -1)
  refs[[MODELO_GRAFICO_E3[[s]]]] <- list(fit = ajuste3(s, MODELO_GRAFICO_E3[[s]]), signo = -1)
  for (viejo in names(refs)) {
    sig <- sigma_ajuste(refs[[viejo]]$fit); zo <- refs[[viejo]]$signo * residuos_estandarizados(refs[[viejo]]$fit)
    previos[[paste(s, viejo)]] <- data.frame(Serie = unname(ETIQ[s]), MS = o$id, Previo = viejo, n = length(sig),
                                             `Correlación` = stats::cor(o$extract$sigma, sig),
                                             `Cociente mediano` = stats::median(o$extract$sigma / sig),
                                             check.names = FALSE)
    e <- diagnosticos_ms(zo[-1], (zo * sig)[-1])$engle
    engle_previos[[paste(s, viejo)]] <- data.frame(
      Serie = unname(ETIQ[s]), ID = viejo,
      `Orientación de estimación` = if (refs[[viejo]]$signo > 0) "original" else "negada",
      Signo = e$Signo, Negativo = e$Negativo, Positivo = e$Positivo, p_conjunto = e$p_conjunto, check.names = FALSE)
  }
}
guardar_cuadro(do.call(rbind, previos), "cuadro26_sigma_frente_a_etapas_previas")
guardar_cuadro(do.call(rbind, engle_previos), "cuadro27_engle_ng_de_modelos_previos")

# --- Cuadros 28 y 29. Memoria aparente bajo el modelo de estados -------------------------
# 199 trayectorias de la longitud de cada muestra de estimación con mil
# observaciones de calentamiento, en lotes de veinte con semillas explícitas,
# sin reestimar MSGARCH en ninguna réplica.
simulacion4 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  o <- modelo4(SELECCION_E4[[s]], s)
  lotes <- ceiling(CTL4$replicas_gph / CTL4$lote_gph)
  draws <- do.call(rbind, lapply(seq_len(lotes), function(j) {
    B <- min(CTL4$lote_gph, CTL4$replicas_gph - (j - 1) * CTL4$lote_gph)
    simular_gph_ms(o$extract$par, o$K, o$dist, length(o$y), B, CTL4$semilla + match(s, SERIES_F1) * 10000L + j)
  }))
  obs <- gph_absolutos(o$y)
  q <- apply(draws, 2, stats::quantile, probs = c(.025, .5, .975))
  data.frame(Serie = unname(ETIQ[s]), ID = o$id, `Réplicas` = nrow(draws), Exponente = c(.5, .6, .7),
             `d observado` = obs, P025 = q[1, ], Mediana = q[2, ], P975 = q[3, ],
             Compatible = obs >= q[1, ] & obs <= q[3, ], check.names = FALSE)
}))
guardar_cuadro(simulacion4, "cuadro28_29_memoria_aparente_simulada")

# --- Cuadros 30 y 31. Anatomía de los estados extremos del modelo seleccionado -------------
anatomia4 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  q <- estados4[estados4$Serie == s & estados4$ID == SELECCION_E4[[s]], ]
  lo <- which.min(q$Sigma_estado); hi <- which.max(q$Sigma_estado)
  data.frame(Serie = unname(ETIQ[s]), ID = SELECCION_E4[[s]],
             `Sigma tranquilo` = q$Sigma_estado[lo], `Sigma estrés` = q$Sigma_estado[hi],
             `Razón de escalas` = q$Sigma_estado[hi] / q$Sigma_estado[lo],
             `Ocupación de estrés (%)` = 100 * q$Ocupacion[hi],
             `Duración tranquila` = q$Duracion[lo], `Duración de estrés` = q$Duracion[hi],
             `Persistencia tranquilo` = q$Persistencia[lo], `Persistencia estrés` = q$Persistencia[hi],
             `Nu tranquilo` = q$Nu[lo], `Nu estrés` = q$Nu[hi],
             `Sesgo tranquilo` = q$Sesgo[lo], `Sesgo estrés` = q$Sesgo[hi],
             `Omega tranquilo` = q$Omega[lo], `Omega estrés` = q$Omega[hi], check.names = FALSE)
}))
guardar_cuadro(anatomia4, "cuadro30_31_anatomia_de_los_estados")
ANATOMIA_E4 <- anatomia4

# --- Cuadro 32. Pronóstico ilustrativo de un paso tras la muestra de estimación ---------------
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  o <- modelo4(SELECCION_E4[[s]], s)
  h <- as.numeric(stats::predict(especificacion_ms(o$K, o$dist), par = o$extract$par,
                                 newdata = TRAIN4[[s]]$r - o$mu, nahead = 1L)$vol)^2
  data.frame(Serie = unname(ETIQ[s]), ID = o$id, Media = o$mu, Varianza = h, `Segundo momento` = h + o$mu^2,
             check.names = FALSE)
})), "cuadro32_pronostico_ilustrativo")

# --- Cuadro 34. Cierre verificable ------------------------------------------------------------
e09_nucleo <- vapply(setdiff(SERIES_F1, "MXN_CNY"), function(s) isTRUE(modelo4("E09", s)$stable), logical(1))
guardar_cuadro(data.frame(
  `Condición` = c("E09 con óptimo replicado en al menos dos series del núcleo",
                  "Decisión sobre E10 en MXN/JPY registrada",
                  "Simulación completa para la selección de cada serie"),
  Cumplida = c(sum(e09_nucleo) >= 2, !is.null(modelo4("E10", "MXN_JPY")),
               all(simulacion4$`Réplicas` == CTL4$replicas_gph)), check.names = FALSE),
  "cuadro34_cierre")

# --- Figura 1. Probabilidad suavizada del estado de mayor volatilidad --------------------------
prob4 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  o <- modelo4(SELECCION_E4[[s]], s); x <- o$extract
  data.frame(Fecha = o$dates, Serie = unname(ETIQ[s]), Probabilidad = x$smoothed[, which.max(x$state_variance)])
}))
guardar_figura(ggplot(prob4, aes(Fecha, Probabilidad)) +
                 geom_vline(xintercept = CRONOLOGIA_FASE0$Inicio[CRONOLOGIA_FASE0$Serie == "panel"],
                            linetype = 3, colour = "grey55") +
                 geom_line(linewidth = 0.2, colour = "#1B3A5C") + facet_wrap(~ Serie, ncol = 1) +
                 labs(x = NULL, y = "Probabilidad suavizada del estado de estrés"),
               "figura01_probabilidad_del_estado_de_estres", alto = 8)
