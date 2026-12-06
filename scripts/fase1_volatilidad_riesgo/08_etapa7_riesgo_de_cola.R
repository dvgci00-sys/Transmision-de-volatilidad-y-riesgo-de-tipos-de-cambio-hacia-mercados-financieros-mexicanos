# =============================================================================
# Fase 1 | Etapa 7. Riesgo de cola
#
# Sobre los pronósticos a un paso del modelo canónico de cada serie, VaR y
# déficit esperado (ES) en las dos direcciones (depreciación y apreciación del
# peso) y cuatro niveles, con tres tratamientos de la cola: t sesgada del
# propio modelo, simulación histórica filtrada (FHS) y valores extremos (EVT,
# Pareto generalizada sobre el percentil 90). La cola se reestima en cada
# frontera de bloque solo con residuos anteriores al bloque y exige 250
# observaciones de calentamiento. Retrocontrastes de Kupiec, Christoffersen y
# McNeil y Frey con corrección de Holm, transformada integral de probabilidad
# predictiva y reconstrucción histórica de 1999 a 2026 con colas móviles.
# =============================================================================

iniciar_fase("fase1/etapa7_riesgo_de_cola", CFG)
NIV7 <- COLA$niveles
BASE7 <- CAN_OOS[order(match(CAN_OOS$Serie, SERIES_F1), CAN_OOS$Fecha), ]
etq <- function(d) { d$Serie <- unname(ETIQ[d$Serie]); d }

# --- Módulo A. Evaluación fuera de muestra de la cola ----------------------------------
evaluar_cola <- function(s) {
  g <- BASE7[BASE7$Serie == s, ]; id <- g$ID[1]
  filas <- list(); diag <- list(); u_oos <- rep(NA_real_, nrow(g)); evaluado <- rep(FALSE, nrow(g))
  fuera_soporte <- rep(FALSE, nrow(g))
  for (b in sort(unique(g$Bloque))) {
    ii <- which(g$Bloque == b); hasta <- min(ii) - 1L
    if (hasta < COLA$calentamiento) next
    zh <- g$z[seq_len(hasta)]; fit <- ajustar_colas(zh)
    diag[[as.character(b)]] <- data.frame(
      Serie = s, ID = id, Bloque = b, N_historia = hasta,
      xi_sup = if (isTRUE(fit$sup$ok)) fit$sup$xi else NA_real_, beta_sup = if (isTRUE(fit$sup$ok)) fit$sup$beta else NA_real_,
      exc_sup = fit$sup$n_exc, xi_inf = if (isTRUE(fit$inf$ok)) fit$inf$xi else NA_real_,
      beta_inf = if (isTRUE(fit$inf$ok)) fit$inf$beta else NA_real_, exc_inf = fit$inf$n_exc,
      Estado = if (isTRUE(fit$sup$ok) && isTRUE(fit$inf$ok)) "OK" else "PARCIAL")
    zz <- g$z[ii]
    if (isTRUE(fit$sup$ok) && fit$sup$xi < 0)
      fuera_soporte[ii] <- fuera_soporte[ii] | (zz > fit$sup$u & 1 + fit$sup$xi * (zz - fit$sup$u) / fit$sup$beta <= 0)
    if (isTRUE(fit$inf$ok) && fit$inf$xi < 0)
      fuera_soporte[ii] <- fuera_soporte[ii] | (zz < -fit$inf$u & 1 + fit$inf$xi * (-zz - fit$inf$u) / fit$inf$beta <= 0)
    u_oos[ii] <- acumulada_semiparametrica(zz, fit); evaluado[ii] <- TRUE
    mg <- MARGINALES[[s]][[b]]
    for (niv in NIV7) for (cola in c("Inferior", "Superior")) {
      p <- if (cola == "Superior") 1 - niv else niv
      qe <- cuantil_semiparametrico(p, fit)
      qf <- stats::quantile(zh, p, type = 8, names = FALSE)
      qp <- cuantil_parametrico(p, mg$par, id, mg$signo)
      ee <- deficit_semiparametrico(p, fit, cola)
      ef <- if (cola == "Superior") mean(zh[zh > qf]) else mean(zh[zh < qf])
      ep <- deficit_parametrico(p, mg$par, id, mg$signo, cola)
      filas[[length(filas) + 1L]] <- data.frame(
        Serie = s, ID = id, Bloque = b, Fecha = g$Fecha[ii], Cola = cola, Nivel = niv, r = g$r[ii], mu = g$mu[ii],
        sigma = g$sigma[ii], VaR_EVT = g$mu[ii] + g$sigma[ii] * qe, VaR_FHS = g$mu[ii] + g$sigma[ii] * qf,
        VaR_PAR = g$mu[ii] + g$sigma[ii] * qp, ES_EVT = g$mu[ii] + g$sigma[ii] * ee,
        ES_FHS = g$mu[ii] + g$sigma[ii] * ef, ES_PAR = g$mu[ii] + g$sigma[ii] * ep)
    }
  }
  list(var = do.call(rbind, filas), diag = do.call(rbind, diag),
       pit = data.frame(Serie = s, ID = id, Fecha = g$Fecha, z = g$z, u = u_oos, Fuera_del_soporte = fuera_soporte)[evaluado, ])
}
EVAL7 <- stats::setNames(lapply(SERIES_F1, evaluar_cola), SERIES_F1)
VAR_OOS7 <- do.call(rbind, lapply(EVAL7, `[[`, "var"))
COLA_DIAG7 <- do.call(rbind, lapply(EVAL7, `[[`, "diag"))
PIT_OOS7 <- do.call(rbind, lapply(EVAL7, `[[`, "pit"))
fechas_var <- unique(VAR_OOS7[, c("Serie", "Fecha")])
guardar_cuadro(etq(do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- BASE7[BASE7$Serie == s, ]; v <- fechas_var[fechas_var$Serie == s, ]
  data.frame(Serie = s, `Residuos desde` = min(g$Fecha), `Residuos hasta` = max(g$Fecha), `N residuos` = nrow(g),
             `Calentamiento efectivo` = match(min(v$Fecha), g$Fecha) - 1L, `VaR desde` = min(v$Fecha),
             `VaR hasta` = max(v$Fecha), `N evaluado` = nrow(v), `Fracción evaluada` = nrow(v) / nrow(g), check.names = FALSE)
}))), "cuadro04_06_periodos_de_evaluacion")
guardar_cuadro(etq(COLA_DIAG7), "cuadro07_10_cola_por_bloque")

# --- Retrocontrastes con corrección de Holm ------------------------------------------------
# La familia principal es serie x cola x nivel (40 contrastes) dentro de cada
# enfoque y contraste; la de sensibilidad, serie x cola dentro de cada nivel.
# El bootstrap del ES consume números aleatorios en este orden fijo.
set.seed(as.integer(CFG$fase1$semilla_cola))
grupos <- split(VAR_OOS7, VAR_OOS7[c("Serie", "Cola", "Nivel")], drop = TRUE)
BACKTEST7 <- do.call(rbind, unlist(lapply(c("EVT", "FHS", "PAR"), function(m) lapply(grupos, retrocontraste_cola, metodo = m)),
                                   recursive = FALSE))
rownames(BACKTEST7) <- NULL
BACKTEST7 <- BACKTEST7[order(match(BACKTEST7$Serie, SERIES_F1), BACKTEST7$Cola, BACKTEST7$Nivel, BACKTEST7$Metodo), ]
holm_na <- function(p) { q <- rep(NA_real_, length(p)); i <- !is.na(p); if (any(i)) q[i] <- stats::p.adjust(p[i], "holm"); q }
BACKTEST7$p_cc_Holm <- stats::ave(BACKTEST7$p_cc, BACKTEST7$Metodo, FUN = function(p) stats::p.adjust(p, "holm"))
BACKTEST7$ES_p_Holm <- stats::ave(BACKTEST7$ES_p, BACKTEST7$Metodo, FUN = holm_na)
BACKTEST7$Rechaza_cc_Holm <- BACKTEST7$p_cc_Holm < 0.05
BACKTEST7$Rechaza_ES_Holm <- ifelse(is.na(BACKTEST7$ES_p_Holm), NA, BACKTEST7$ES_p_Holm < 0.05)
gsens <- paste(BACKTEST7$Metodo, BACKTEST7$Nivel)
BACKTEST7$p_cc_Holm_nivel <- stats::ave(BACKTEST7$p_cc, gsens, FUN = function(p) stats::p.adjust(p, "holm"))
BACKTEST7$ES_p_Holm_nivel <- stats::ave(BACKTEST7$ES_p, gsens, FUN = holm_na)
guardar_cuadro(etq(BACKTEST7), "cuadro22_33_retrocontrastes")

RESUMEN7 <- do.call(rbind, lapply(split(BACKTEST7, BACKTEST7$Metodo), function(g) data.frame(
  Metodo = g$Metodo[1], Contrastes = nrow(g), `Rechazos cc` = sum(g$Rechaza_cc), `Rechazos cc Holm` = sum(g$Rechaza_cc_Holm),
  `ES evaluables` = sum(!is.na(g$ES_p)), `Rechazos ES` = sum(g$Rechaza_ES, na.rm = TRUE),
  `Rechazos ES Holm` = sum(g$Rechaza_ES_Holm, na.rm = TRUE),
  `Rechazos cc Holm por nivel` = sum(g$p_cc_Holm_nivel < 0.05),
  `Rechazos ES Holm por nivel` = sum(g$ES_p_Holm_nivel < 0.05, na.rm = TRUE), check.names = FALSE)))
guardar_cuadro(RESUMEN7, "cuadro18_20_resumen_por_enfoque")
AGREGADO7 <- stats::aggregate(cbind(Esperadas, Observadas) ~ Metodo + Cola + Nivel, BACKTEST7, sum)
AGREGADO7$Razon <- AGREGADO7$Observadas / AGREGADO7$Esperadas
guardar_cuadro(AGREGADO7[order(AGREGADO7$Cola, AGREGADO7$Nivel, AGREGADO7$Metodo), ], "cuadro21_excepciones_agregadas")

# Contrastes del ES no evaluables y criterio de cierre de la hoja de ruta (al
# 5 por ciento con EVT, sin rechazo ajustado en al menos tres series del núcleo)
guardar_cuadro(etq(BACKTEST7[is.na(BACKTEST7$ES_p), c("Serie", "Metodo", "Cola", "Nivel", "ES_n", "ES_causa")]),
               "cuadro34_es_no_evaluables")
guardar_cuadro(etq(do.call(rbind, lapply(setdiff(SERIES_F1, "MXN_CNY"), function(s) {
  g <- BACKTEST7[BACKTEST7$Metodo == "EVT" & BACKTEST7$Nivel == 0.05 & BACKTEST7$Serie == s, ]
  data.frame(Serie = s, Contrastes = nrow(g), Rechazos_nominales = sum(g$Rechaza_cc),
             Rechazos_ajustados = sum(g$Rechaza_cc_Holm), Pasa_ajustado = !any(g$Rechaza_cc_Holm))
}))), "cuadro35_criterio_de_cierre")
guardar_cuadro(etq(PIT_OOS7[PIT_OOS7$Fuera_del_soporte, c("Serie", "ID", "Fecha", "z", "u")]),
               "cuadro38_fuera_del_soporte_de_la_pareto")
dep <- VAR_OOS7[VAR_OOS7$Cola == "Superior" & VAR_OOS7$Nivel == 0.01, ]

# --- Módulo B. Marginal semiparamétrica de los residuos fuera de muestra -----------------
COMPLETA7 <- stats::setNames(lapply(SERIES_F1, function(s) ajustar_colas(BASE7$z[BASE7$Serie == s])), SERIES_F1)
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  f <- COMPLETA7[[s]]
  data.frame(Serie = unname(ETIQ[s]), ID = CANONICO[[s]], N = f$n, Umbral_sup = f$sup$u, xi_sup = f$sup$xi,
             beta_sup = f$sup$beta, Excesos_sup = f$sup$n_exc, Umbral_inf = f$inf$u, xi_inf = f$inf$xi,
             beta_inf = f$inf$beta, Excesos_inf = f$inf$n_exc)
})), "cuadro01_02_parametros_de_cola")
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) do.call(rbind, lapply(c(COLA$p_umbral, COLA$p_umbral_sens), function(pu) {
  f <- ajustar_colas(BASE7$z[BASE7$Serie == s], pu)
  data.frame(Serie = unname(ETIQ[s]), p_umbral = pu, Excesos_sup = f$sup$n_exc, xi_sup = f$sup$xi, xi_inf = f$inf$xi)
})))), "cuadro03_sensibilidad_al_umbral")
pit_diag <- function(u, s, etiqueta) {
  ks <- suppressWarnings(stats::ks.test(u, "punif"))
  data.frame(Serie = unname(ETIQ[s]), Construccion = etiqueta, N = length(u), Media = mean(u), DE = stats::sd(u),
             p_KS = ks$p.value, p_LB20_nivel = stats::Box.test(u - mean(u), lag = 20, type = "Ljung-Box")$p.value,
             p_LB20_cuadrado = stats::Box.test((u - mean(u))^2, lag = 20, type = "Ljung-Box")$p.value)
}
PIT_DIAG7 <- rbind(
  do.call(rbind, lapply(SERIES_F1, function(s) pit_diag(PIT_OOS7$u[PIT_OOS7$Serie == s], s, "Predictiva"))),
  do.call(rbind, lapply(SERIES_F1, function(s)
    pit_diag(acumulada_semiparametrica(BASE7$z[BASE7$Serie == s], COMPLETA7[[s]]), s, "Muestra completa (descriptiva)"))))
for (k in unique(PIT_DIAG7$Construccion)) {
  i <- PIT_DIAG7$Construccion == k
  h <- stats::p.adjust(c(PIT_DIAG7$p_LB20_nivel[i], PIT_DIAG7$p_LB20_cuadrado[i]), "holm")
  PIT_DIAG7$p_LB_nivel_Holm[i] <- h[seq_len(sum(i))]; PIT_DIAG7$p_LB_cuadrado_Holm[i] <- h[sum(i) + seq_len(sum(i))]
}
guardar_cuadro(PIT_DIAG7, "cuadro36_37_transformada_integral")

# --- Módulo C. Reconstrucción histórica de 1999 a 2026 (descriptiva) -----------------------
# Volatilidad filtrada con los parámetros de muestra completa de la Etapa 6 y
# cola reajustada cada 20 observaciones sobre ventanas móviles de 1,000
HIST_FITS7 <- list()
HIST7 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  o <- COMPLETOS6[[s]]$observaciones; mv <- cola_movil(o); HIST_FITS7[[s]] <<- mv
  d <- data.frame(Serie = s, ID = COMPLETOS6[[s]]$ID, Fecha = o$Fecha, r = o$r, mu = o$mu, h = o$h, sigma = sqrt(o$h),
                  log_sigma = 0.5 * log(o$h), z = o$z, u = NA_real_, Ventana_cola = ifelse(mv$retro, "inicial", "movil"))
  for (niv in NIV7) for (nm in c("VaR_sup", "VaR_inf", "ES_sup", "ES_inf", "VaR_FHS_sup", "VaR_FHS_inf", "ES_FHS_sup", "ES_FHS_inf"))
    d[[sprintf("%s_%g", nm, niv)]] <- NA_real_
  for (k in seq_along(mv$fits)) {
    ii <- which(mv$idx == k); if (!length(ii)) next
    f <- mv$fits[[k]]; d$u[ii] <- acumulada_semiparametrica(o$z[ii], f)
    for (niv in NIV7) {
      qfs <- stats::quantile(f$z, 1 - niv, type = 8, names = FALSE); qfi <- stats::quantile(f$z, niv, type = 8, names = FALSE)
      d[[sprintf("VaR_sup_%g", niv)]][ii] <- d$mu[ii] + d$sigma[ii] * cuantil_semiparametrico(1 - niv, f)
      d[[sprintf("VaR_inf_%g", niv)]][ii] <- d$mu[ii] + d$sigma[ii] * cuantil_semiparametrico(niv, f)
      d[[sprintf("ES_sup_%g", niv)]][ii] <- d$mu[ii] + d$sigma[ii] * deficit_semiparametrico(1 - niv, f, "Superior")
      d[[sprintf("ES_inf_%g", niv)]][ii] <- d$mu[ii] + d$sigma[ii] * deficit_semiparametrico(niv, f, "Inferior")
      d[[sprintf("VaR_FHS_sup_%g", niv)]][ii] <- d$mu[ii] + d$sigma[ii] * qfs
      d[[sprintf("VaR_FHS_inf_%g", niv)]][ii] <- d$mu[ii] + d$sigma[ii] * qfi
      d[[sprintf("ES_FHS_sup_%g", niv)]][ii] <- d$mu[ii] + d$sigma[ii] * mean(f$z[f$z > qfs])
      d[[sprintf("ES_FHS_inf_%g", niv)]][ii] <- d$mu[ii] + d$sigma[ii] * mean(f$z[f$z < qfi])
    }
  }
  d
}))
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  f <- ajustar_colas(COMPLETOS6[[s]]$observaciones$z)
  data.frame(Serie = unname(ETIQ[s]), ID = COMPLETOS6[[s]]$ID, N = f$n, Umbral_sup = f$sup$u, xi_sup = f$sup$xi,
             se_xi_sup = f$sup$se_xi, beta_sup = f$sup$beta, Excesos_sup = f$sup$n_exc, Umbral_inf = f$inf$u,
             xi_inf = f$inf$xi, se_xi_inf = f$inf$se_xi, beta_inf = f$inf$beta, Excesos_inf = f$inf$n_exc)
})), "cuadro11_14_cola_de_la_historia_en_una_ventana")
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  mv <- HIST_FITS7[[s]]
  do.call(rbind, lapply(seq_along(mv$fits), function(k) {
    f <- mv$fits[[k]]; fr <- mv$fronteras[k]
    data.frame(Serie = unname(ETIQ[s]), Frontera = fr, Desde = mv$fechas[fr - mv$ventana + 1L], Hasta = mv$fechas[fr],
               xi_sup = f$sup$xi, se_xi_sup = f$sup$se_xi, xi_inf = f$inf$xi,
               k_ES_sup_1pc = deficit_semiparametrico(0.99, f, "Superior"))
  }))
})), "cuadro15_cola_movil_de_la_historia")
# Tabla del artículo: volatilidad condicional y ES al 1% de las depreciaciones
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- HIST7[HIST7$Serie == s, ]
  data.frame(Serie = unname(ETIQ[s]), `Sigma mediana` = stats::median(g$sigma), `Sigma máxima` = max(g$sigma),
             `Fecha de la sigma máxima` = g$Fecha[which.max(g$sigma)], `Máximo sobre mediana` = max(g$sigma) / stats::median(g$sigma),
             `ES mediano` = stats::median(g$ES_sup_0.01), `ES máximo` = max(g$ES_sup_0.01),
             `ES sobre sigma mínimo` = min((g$ES_sup_0.01 - g$mu) / g$sigma),
             `ES sobre sigma máximo` = max((g$ES_sup_0.01 - g$mu) / g$sigma), check.names = FALSE)
})), "cuadro_historia_de_volatilidad_y_es")
DIAG_PANEL7 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- HIST7[HIST7$Serie == s, ]; ev <- g$ES_sup_0.01; kk <- (ev - g$mu) / g$sigma
  data.frame(Serie = unname(ETIQ[s]), k_min = min(kk), k_max = max(kk), k_cv = stats::sd(kk) / mean(kk),
             R2_logES_logsigma = stats::cor(log(ev), g$log_sigma)^2, R2_ESFHS_ESEVT = stats::cor(g$ES_FHS_sup_0.01, ev)^2)
}))
guardar_cuadro(DIAG_PANEL7, "cuadro16_redundancia_de_los_paneles")
# Sensibilidad a la longitud de la ventana de cola (solo MXN/USD, por costo)
guardar_cuadro(do.call(rbind, lapply(COLA$ventanas_sens, function(V) {
  o <- COMPLETOS6[["MXN_USD"]]$observaciones; base <- HIST7$ES_sup_0.01[HIST7$Serie == "MXN_USD"]
  mv <- cola_movil(o, V); es <- rep(NA_real_, nrow(o))
  for (k in seq_along(mv$fits)) {
    ii <- which(mv$idx == k)
    if (length(ii)) es[ii] <- o$mu[ii] + sqrt(o$h[ii]) * deficit_semiparametrico(0.99, mv$fits[[k]], "Superior")
  }
  data.frame(Serie = "MXN/USD", Ventana = V, `Correlación con la principal` = stats::cor(es, base),
             `Razón mediana` = stats::median(es / base), `Desvío máximo` = max(abs(es / base - 1)), check.names = FALSE)
})), "cuadro17_sensibilidad_a_la_ventana_de_cola")

# --- Paneles para la Fase 2 (cuatro series del sistema; MXN/CNY aparte) ---------------------
panel7 <- function(col, series = setdiff(SERIES_F1, "MXN_CNY")) {
  f <- Reduce(intersect, lapply(series, function(s) as.character(HIST7$Fecha[HIST7$Serie == s])))
  d <- data.frame(Fecha = as.Date(f))
  for (s in series) d[[s]] <- HIST7[[col]][HIST7$Serie == s][match(f, as.character(HIST7$Fecha[HIST7$Serie == s]))]
  d[order(d$Fecha), ]
}
saveRDS(list(retrocontrastes = BACKTEST7, var_es_oos = VAR_OOS7, pit_oos = PIT_OOS7, historia = HIST7,
             panel_log_sigma = panel7("log_sigma"), panel_es_1pc = panel7("ES_sup_0.01"),
             panel_es_1pc_fhs = panel7("ES_FHS_sup_0.01"), panel_u_historico = panel7("u"),
             panel_cny = HIST7[HIST7$Serie == "MXN_CNY", c("Fecha", "log_sigma", "ES_sup_0.01", "ES_FHS_sup_0.01", "u")],
             naturaleza = "Historia y paneles: descriptivos, con varianza de muestra completa; no son pronósticos."),
        here::here("data", "processed", "fase1", "paquete_cola.rds"))

# --- Figuras ---------------------------------------------------------------------------
guardar_figura(ggplot(etq(dep), aes(Fecha)) + geom_line(aes(y = r), colour = "grey70", linewidth = 0.2) +
                 geom_line(aes(y = VaR_EVT, colour = "VaR EVT"), linewidth = 0.3) +
                 geom_line(aes(y = VaR_PAR, colour = "VaR t sesgada"), linewidth = 0.3) +
                 facet_wrap(~ Serie, ncol = 1, scales = "free_y") +
                 scale_colour_manual(NULL, values = c("VaR EVT" = "#1B3A5C", "VaR t sesgada" = "#C0392B")) +
                 labs(x = NULL, y = "Rendimiento y VaR al 1% de las depreciaciones (%)"),
               "figura01_var_al_1_de_las_depreciaciones", alto = 8)
guardar_figura(ggplot(etq(HIST7), aes(Fecha, ES_sup_0.01)) + geom_line(linewidth = 0.2, colour = "#1B3A5C") +
                 facet_wrap(~ Serie, ncol = 1, scales = "free_y") + labs(x = NULL, y = "ES al 1% de las depreciaciones (%)"),
               "figura02_historia_del_es", alto = 8)
