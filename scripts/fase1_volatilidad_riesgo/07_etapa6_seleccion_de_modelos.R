# =============================================================================
# Fase 1 | Etapa 6 (2 de 2). Selección fuera de muestra
#
# Sobre los pronósticos del script anterior: conjunto de confianza de modelos
# (MCS) con QLIKE y error cuadrático, modelo canónico de cada serie, Diebold y
# Mariano frente a E01 con corrección de Holm, regresión de calibración de
# Mincer y Zarnowitz, sensibilidades del MCS, descomposición de la pérdida por
# año y por magnitud del proxy, identificación del canónico frente a su rival,
# parámetro fraccional por ventana, anexo de cola del VaR, ajuste de muestra
# completa del canónico y prueba BDS con bootstrap paramétrico. Deja en
# data/processed/fase1/ el paquete que usan la Etapa 7 y la Fase 2.
# =============================================================================

iniciar_fase("fase1/etapa6_seleccion", CFG)
S6 <- CFG$fase1$seleccion
SEMILLA6 <- as.integer(S6$semilla)
COTA <- CFG$fase1$cota_media_rugarch
etq <- function(d) { d$Serie <- unname(ETIQ[d$Serie]); d }

# --- Cuadro 8. Muestra común por serie --------------------------------------------
MUESTRAS6 <- stats::setNames(lapply(SERIES_F1, function(s)
  elegir_muestra_comun(BASE_OOS, s, IDS_PRINCIPALES, FECHAS_EVALUACION, S6$cobertura_minima,
                       S6$muestra_comun_minima)), SERIES_F1)
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) data.frame(
  Serie = unname(ETIQ[s]), `N previsto` = length(FECHAS_EVALUACION), `N común` = length(MUESTRAS6[[s]]$fechas),
  `Retención` = length(MUESTRAS6[[s]]$fechas) / length(FECHAS_EVALUACION),
  Candidatos = paste(MUESTRAS6[[s]]$ids, collapse = ", "), check.names = FALSE))), "cuadro08_muestra_comun")

# --- MCS, canónico, Diebold y Mariano, calibración y sensibilidades --------------------------
MCS6 <- DM6 <- MZ6 <- RANKING6 <- CANONICOS6 <- ROBUSTEZ6 <- CEROS6 <- list()
for (s in SERIES_F1) {
  ms <- MUESTRAS6[[s]]; ids <- ms$ids; fe <- ms$fechas
  Lq <- matriz_perdidas(BASE_OOS, s, ids, fe, "L_QLIKE"); Lm <- matriz_perdidas(BASE_OOS, s, ids, fe, "L_MSE")
  for (cual in c("QLIKE", "MSE")) {
    mc <- mcs(if (cual == "QLIKE") Lq else Lm, B = S6$mcs_B, long_bloque = S6$bloque, semilla = SEMILLA6)
    mc$Serie <- s; mc$Perdida <- cual; mc$N <- length(fe)
    mc$MCS90 <- mc$p_MCS >= 0.10; mc$MCS75 <- mc$p_MCS >= 0.25
    # El valor p del MCS es una frecuencia bootstrap con error de simulación
    mc$EE_MC <- sqrt(pmax(mc$p_MCS * (1 - mc$p_MCS), 0) / S6$mcs_B)
    mc$Frontera90_MC <- abs(mc$p_MCS - 0.10) <= 2 * mc$EE_MC
    MCS6[[paste(s, cual)]] <- mc
  }
  K <- vapply(ids, function(id) numero_parametros(PARAMETROS_OOS, s, id), integer(1))
  rk <- data.frame(Serie = s, ID = ids, QLIKE = colMeans(Lq), MSE = colMeans(Lm), N = length(fe), K = unname(K))
  rk <- rk[order(rk$QLIKE, rk$K, rk$ID), ]; RANKING6[[s]] <- rk
  vivos <- MCS6[[paste(s, "QLIKE")]]; vivos <- vivos$Modelo[vivos$MCS90]
  rkv <- rk[rk$ID %in% vivos, ]; rkv <- rkv[rkv$QLIKE <= min(rkv$QLIKE) + S6$tolerancia_empate, ]
  CANONICOS6[[s]] <- data.frame(Serie = s, ID = rkv$ID[order(rkv$K, rkv$ID)][1],
                                MCS90 = paste(vivos, collapse = ", "), Tamano = length(vivos), N = length(fe))
  # Diebold y Mariano frente a E01. La familia de Holm es la de cada serie,
  # pérdida, rezago y papel (principal o auxiliar). Los auxiliares usan las
  # fechas de la muestra común en que ellos y E01 tienen pronóstico.
  for (cual in c("QLIKE", "MSE")) for (lag in unlist(S6$rezagos_dm)) {
    dd <- do.call(rbind, lapply(setdiff(IDS_OOS, "E01"), function(id) {
      mat <- matriz_perdidas(BASE_OOS, s, c(id, "E01"), fe, paste0("L_", cual))
      ok <- rowSums(!is.finite(mat)) == 0
      if (sum(ok) < 20L) return(NULL)
      cbind(data.frame(Serie = s, ID = id, Perdida = cual, Rezago = lag,
                       Papel = if (id %in% IDS_PRINCIPALES) "Principal" else "Auxiliar"),
            dm_test(mat[ok, 1], mat[ok, 2], horizonte = 1L, rezagos = lag))
    }))
    dd$p_Holm <- stats::ave(dd$p_valor, dd$Papel, FUN = function(p) stats::p.adjust(p, "holm"))
    DM6[[paste(s, cual, lag)]] <- dd
  }
  # Calibración del segundo momento (r^2 frente a q) y de la varianza
  for (id in IDS_OOS) for (esc in c("Completa", "Sin2020")) for (tipo in c("Segundo_momento", "Varianza")) {
    g <- BASE_OOS[BASE_OOS$Serie == s & BASE_OOS$ID == id & BASE_OOS$Fecha %in% fe, ]
    if (esc == "Sin2020") g <- g[format(g$Fecha, "%Y") != "2020", ]
    if (nrow(g) < 20L) next
    zz <- mincer_zarnowitz_hac(if (tipo == "Segundo_momento") g$proxy else (g$r - g$mu)^2,
                               if (tipo == "Segundo_momento") g$m2 else g$h, rezagos = 20L)
    cf <- zz$coeficientes
    MZ6[[paste(s, id, esc, tipo)]] <- data.frame(
      Serie = s, ID = id, Escenario = esc, Objetivo = tipo, N = zz$n, a = cf$Estimacion[1], b = cf$Estimacion[2],
      EE_a = cf$Error_HAC[1], EE_b = cf$Error_HAC[2],
      p_b1 = 2 * stats::pnorm(-abs((cf$Estimacion[2] - 1) / cf$Error_HAC[2])),
      R2 = zz$r_cuadrada, Wald = zz$wald_a0_b1, p_conjunta = zz$p_conjunta_a0_b1)
  }
  # Sensibilidades del MCS sin reestimar pronósticos
  px <- BASE_OOS[BASE_OOS$Serie == s & BASE_OOS$ID == ids[1] & BASE_OOS$Fecha %in% fe, ]
  px <- px[match(fe, px$Fecha), ]
  CEROS6[[s]] <- data.frame(Serie = s, N = length(fe), `Proxy cero` = sum(px$proxy == 0),
                            `Horizonte desconocido` = sum(is.na(px$Multidia)), check.names = FALSE)
  Q <- matriz_perdidas(BASE_OOS, s, ids, fe, "m2")
  wins <- winsorizar_superior(px$proxy, 0.99)
  for (esc in c("Sin2020", "Winsor99", "SinCeros", "SoloHorizonteDocumentadoDiario")) {
    mask <- switch(esc, Sin2020 = format(fe, "%Y") != "2020", Winsor99 = rep(TRUE, length(fe)),
                   SinCeros = px$proxy > 0, SoloHorizonteDocumentadoDiario = !is.na(px$Multidia) & px$Multidia == 0)
    if (sum(mask) < 20L) next
    L <- Lq[mask, , drop = FALSE]
    if (esc == "Winsor99") for (j in seq_along(ids)) L[, j] <- qlike(Q[, j], wins$valores)
    mc <- mcs(L, B = S6$mcs_B, long_bloque = S6$bloque, semilla = SEMILLA6)
    mc$Serie <- s; mc$Escenario <- esc; mc$N <- nrow(L); mc$MCS90 <- mc$p_MCS >= 0.10
    ROBUSTEZ6[[paste(s, esc)]] <- mc
  }
}
MCS6 <- do.call(rbind, MCS6); DM6 <- do.call(rbind, DM6); MZ6 <- do.call(rbind, MZ6)
RANKING6 <- do.call(rbind, RANKING6); CANONICOS6 <- do.call(rbind, CANONICOS6)
ROBUSTEZ6 <- do.call(rbind, ROBUSTEZ6); CEROS6 <- do.call(rbind, CEROS6)
CANONICO <- stats::setNames(CANONICOS6$ID, CANONICOS6$Serie)

guardar_cuadro(etq(CANONICOS6), "cuadro09_canonico_y_conjunto_superior")
guardar_cuadro(etq(MCS6[, c("Serie", "Modelo", "Perdida", "N", "Perdida_media", "p_MCS", "Orden_eliminacion",
                            "EE_MC", "MCS90", "MCS75", "Frontera90_MC")]), "cuadro13_14_mcs")
guardar_cuadro(etq(RANKING6), "cuadro_ranking_qlike")
guardar_cuadro(etq(DM6[, c("Serie", "ID", "Perdida", "Rezago", "Papel", "n", "dif_media", "DM_HLN", "p_valor", "p_Holm")]),
               "cuadro15_16_diebold_mariano")

# Regla de los dos rezagos: la evidencia contra E01 solo es concluyente si el
# valor p de Holm es menor que 0.05 con 0 y con 20 rezagos
DM_RESUMEN6 <- do.call(rbind, lapply(split(DM6, DM6[c("Serie", "ID", "Perdida")], drop = TRUE), function(g) {
  p0 <- g$p_Holm[g$Rezago == 0L]; p20 <- g$p_Holm[g$Rezago == 20L]
  data.frame(Serie = g$Serie[1], ID = g$ID[1], Perdida = g$Perdida[1], Papel = g$Papel[1], dif_media = g$dif_media[1],
             p_Holm_0 = p0, p_Holm_20 = p20,
             Veredicto = if (p0 < .05 && p20 < .05) "Rechaza en ambos rezagos" else if (p0 < .05)
               "Solo rezago 0 (no concluyente)" else if (p20 < .05) "Solo rezago 20 (no concluyente)" else "No rechaza")
}))
DM_RESUMEN6 <- DM_RESUMEN6[order(match(DM_RESUMEN6$Serie, SERIES_F1), DM_RESUMEN6$Perdida, DM_RESUMEN6$ID), ]
guardar_cuadro(etq(DM_RESUMEN6), "cuadro17_dm_frente_a_e01_regla_de_dos_rezagos")
guardar_cuadro(etq(MZ6), "cuadro18_mincer_zarnowitz")
guardar_cuadro(etq(ROBUSTEZ6[, c("Serie", "Escenario", "Modelo", "N", "Perdida_media", "p_MCS", "MCS90")]),
               "cuadro19_sensibilidades_del_mcs")
guardar_cuadro(etq(CEROS6), "cuadro20_proxy_nulo_y_horizontes")

# --- Cuadros 10 y 11. Identificación del canónico frente a su rival inmediato ---------------
IDENT6 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  ca <- CANONICO[[s]]; vivos <- MCS6$Modelo[MCS6$Serie == s & MCS6$Perdida == "QLIKE" & MCS6$MCS90]
  rk <- RANKING6[RANKING6$Serie == s & RANKING6$ID %in% vivos, ]; rk <- rk[order(rk$QLIKE, rk$K, rk$ID), ]
  base <- data.frame(Serie = s, Canonico = ca, Tamano_MCS90 = nrow(rk), Rival = NA_character_,
                     N = length(MUESTRAS6[[s]]$fechas), Margen_total = NA_real_, Margen_diario_medio = NA_real_,
                     Dias_que_exceden_el_margen = NA_integer_, Dias_cuya_omision_invierte = NA_integer_,
                     Margen_en_dias_extremos = NA_real_, p_DM_HAC20 = NA_real_)
  if (nrow(rk) < 2L) return(base)
  L <- matriz_perdidas(BASE_OOS, s, c(ca, rk$ID[2]), MUESTRAS6[[s]]$fechas, "L_QLIKE")
  d <- L[, 1] - L[, 2]; tot <- sum(d)
  base$Rival <- rk$ID[2]; base$Margen_total <- tot; base$Margen_diario_medio <- mean(d)
  base$Dias_que_exceden_el_margen <- sum(abs(d) > abs(tot))
  base$Dias_cuya_omision_invierte <- sum(sign(tot - d) != sign(tot))
  base$Margen_en_dias_extremos <- abs(tot) / max(abs(d))
  base$p_DM_HAC20 <- dm_test(L[, 1], L[, 2], horizonte = 1L, rezagos = 20L)$p_valor
  base
}))
guardar_cuadro(etq(IDENT6), "cuadro10_11_identificacion_del_canonico")

# --- Cuadros 21 a 25. Descomposiciones, auxiliares y concentración ----------------------------
DESCOMP6 <- ANUALES6 <- AUX6 <- CONC6 <- list()
for (s in SERIES_F1) {
  ms <- MUESTRAS6[[s]]; fe <- ms$fechas
  ref <- BASE_OOS[BASE_OOS$Serie == s & BASE_OOS$ID == ms$ids[1] & BASE_OOS$Fecha %in% fe, ]
  cortes <- stats::quantile(ref$proxy, c(.75, .95), type = 8, names = FALSE)
  lb <- BASE_OOS[BASE_OOS$Serie == s & BASE_OOS$ID == "E01", ]
  for (id in IDS_OOS) {
    g <- BASE_OOS[BASE_OOS$Serie == s & BASE_OOS$ID == id & BASE_OOS$Fecha %in% fe, ]
    if (!nrow(g)) next
    g <- g[order(g$Fecha), ]
    g$Grupo_magnitud <- ifelse(g$proxy <= cortes[1], "Ordinario", ifelse(g$proxy <= cortes[2], "Alto", "Extremo"))
    g$Dif_E01 <- g$L_QLIKE - lb$L_QLIKE[match(g$Fecha, lb$Fecha)]
    for (tipo in c("Año", "Magnitud")) {
      grupo <- if (tipo == "Año") format(g$Fecha, "%Y") else g$Grupo_magnitud
      for (nombre in unique(grupo)) {
        z <- g[grupo == nombre, ]
        DESCOMP6[[paste(s, id, tipo, nombre)]] <- data.frame(
          Serie = s, ID = id, Tipo = tipo, Grupo = nombre, N = nrow(z), Suma = sum(z$L_QLIKE), Media = mean(z$L_QLIKE),
          Fraccion_magnitud = sum(abs(z$L_QLIKE)) / sum(abs(g$L_QLIKE)), Diferencial_E01 = sum(z$Dif_E01),
          q75 = cortes[1], q95 = cortes[2])
      }
    }
    for (ep in c("Marzo y abril de 2020", "Diez mayores QLIKE")) {
      z <- if (ep == "Marzo y abril de 2020") g[g$Fecha >= as.Date("2020-03-01") & g$Fecha <= as.Date("2020-04-30"), ]
           else utils::head(g[order(-g$L_QLIKE, g$Fecha), ], 10L)
      CONC6[[paste(s, id, ep)]] <- data.frame(Serie = s, ID = id, Episodio = ep, N = nrow(z), Suma = sum(z$L_QLIKE),
                                              Total = sum(g$L_QLIKE), Fraccion_firmada = sum(z$L_QLIKE) / sum(g$L_QLIKE),
                                              Fraccion_magnitud = sum(abs(z$L_QLIKE)) / sum(abs(g$L_QLIKE)))
    }
    if (id %in% IDS_AUXILIARES) {
      ok <- is.finite(g$Dif_E01)
      AUX6[[paste(s, id)]] <- data.frame(Serie = s, ID = id, N = sum(ok), Cobertura = nrow(g) / length(FECHAS_EVALUACION),
                                         QLIKE = mean(g$L_QLIKE[ok]), MSE = mean(g$L_MSE[ok]), Dif_E01 = mean(g$Dif_E01[ok]),
                                         Papel = if (id == "E13") "Falsación distribucional" else "Verificación estructural")
    }
  }
  for (anio in unique(format(fe, "%Y"))) {
    fa <- fe[format(fe, "%Y") == anio]
    medias <- colMeans(matriz_perdidas(BASE_OOS, s, ms$ids, fa, "L_QLIKE"))
    top <- names(medias)[medias <= min(medias) + S6$tolerancia_empate]
    ks <- RANKING6$K[match(paste(s, top), paste(RANKING6$Serie, RANKING6$ID))]
    gana <- top[order(ks, top)][1]
    ANUALES6[[paste(s, anio)]] <- data.frame(Serie = s, Año = anio, N = length(fa), Ganador = gana,
                                             QLIKE = medias[[gana]], Dif_E01 = medias[[gana]] - medias[["E01"]],
                                             check.names = FALSE)
  }
}
DESCOMP6 <- do.call(rbind, DESCOMP6); ANUALES6 <- do.call(rbind, ANUALES6)
AUX6 <- do.call(rbind, AUX6); CONC6 <- do.call(rbind, CONC6)
guardar_cuadro(etq(ANUALES6), "cuadro21_ganador_por_anio")
guardar_cuadro(etq(AUX6), "cuadro22_23_verificaciones_auxiliares")
guardar_cuadro(etq(CONC6), "cuadro24_concentracion_temporal")
guardar_cuadro(etq(DESCOMP6), "cuadro25_perdida_por_anio_y_magnitud")

# --- Cuadros 37 a 40. Parámetro fraccional por ventana --------------------------------------
FRACC6 <- data.frame(ID = c("E08", "E14", "E15"), Parametro = c("delta", "d", "d"), Limite = c(1, 0.499, 0.499))
ESTAC6 <- do.call(rbind, lapply(seq_len(nrow(FRACC6)), function(i) do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- PARAMETROS_OOS[PARAMETROS_OOS$Serie == s & PARAMETROS_OOS$ID == FRACC6$ID[i] &
                        PARAMETROS_OOS$Parametro == FRACC6$Parametro[i], ]
  data.frame(Serie = s, ID = FRACC6$ID[i], Ventanas = nrow(g), d_min = min(g$Valor), d_mediana = stats::median(g$Valor),
             d_max = max(g$Valor), Limite = FRACC6$Limite[i], Fraccion_fuera = mean(g$Valor > FRACC6$Limite[i] + 1e-8),
             Fraccion_en_frontera = mean(abs(g$Valor - FRACC6$Limite[i]) <= 1e-3),
             Canonico = FRACC6$ID[i] == CANONICO[[s]])
}))))
guardar_cuadro(etq(ESTAC6), "cuadro37_38_parametro_fraccional_por_ventana", decimales = 4)

# --- Cuadros 33 a 36. Anexo de cola: VaR al 1 y al 5 por ciento -------------------------------
NIVELES6 <- c(0.01, 0.05)
par_bloque <- function(s, id, b) {
  g <- PARAMETROS_OOS[PARAMETROS_OOS$Serie == s & PARAMETROS_OOS$ID == id & PARAMETROS_OOS$Bloque == b, ]
  list(par = stats::setNames(g$Valor, g$Parametro), signo = g$Signo[1])
}
COLAS6 <- DESC_COLAS6 <- list()
for (s in SERIES_F1) for (id in unique(c(CANONICO[[s]], "E01"))) {
  g <- BASE_OOS[BASE_OOS$Serie == s & BASE_OOS$ID == id, ]; g <- g[order(g$Fecha), ]
  papel <- if (id == CANONICO[[s]]) "Canónico" else "Referencia"
  q <- matrix(NA_real_, nrow(g), 4L)
  for (b in unique(g$Bloque)) {
    pb <- par_bloque(s, id, b); ii <- which(g$Bloque == b)
    q[ii, ] <- matrix(c(cuantil_z(id, NIVELES6, pb$par, pb$signo), cuantil_z(id, 1 - NIVELES6, pb$par, pb$signo)),
                      length(ii), 4L, byrow = TRUE)
  }
  for (k in seq_along(NIVELES6)) for (cola in c("Inferior", "Superior")) {
    lim <- if (cola == "Inferior") g$mu + g$sigma * q[, k] else g$mu + g$sigma * q[, 2L + k]
    I <- as.integer(if (cola == "Inferior") g$r < lim else g$r > lim)
    ct <- retrocontraste_var(I, NIVELES6[k]); esp <- nrow(g) * NIVELES6[k]
    COLAS6[[paste(s, id, cola, k)]] <- data.frame(
      Serie = s, ID = id, Papel = papel, Cola = cola, Nivel = NIVELES6[k], N = nrow(g), Esperadas = esp,
      Observadas = ct[["Excepciones"]],
      Direccion = if (ct[["Excepciones"]] > esp) "Subestima" else if (ct[["Excepciones"]] < esp) "Sobreestima" else "Exacta",
      p_uc = ct[["p_uc"]], p_ind = ct[["p_ind"]], p_cc = ct[["p_cc"]], VaR_medio = mean(lim))
  }
  zz <- g$z
  DESC_COLAS6[[paste(s, id)]] <- data.frame(
    Serie = s, ID = id, Papel = papel, N = length(zz), Media_z = mean(zz), DE_z = stats::sd(zz),
    Asimetria_z = mean((zz - mean(zz))^3) / stats::sd(zz)^3, Curtosis_exceso_z = mean((zz - mean(zz))^4) / stats::sd(zz)^4 - 3,
    q01_empirico = unname(stats::quantile(zz, .01, type = 8)), q01_modelo = mean(q[, 1]),
    q05_empirico = unname(stats::quantile(zz, .05, type = 8)), q05_modelo = mean(q[, 2]),
    q95_empirico = unname(stats::quantile(zz, .95, type = 8)), q95_modelo = mean(q[, 4]),
    q99_empirico = unname(stats::quantile(zz, .99, type = 8)), q99_modelo = mean(q[, 3]))
}
COLAS6 <- do.call(rbind, COLAS6); DESC_COLAS6 <- do.call(rbind, DESC_COLAS6)
guardar_cuadro(etq(COLAS6), "cuadro33_34_anexo_de_cola_var")
guardar_cuadro(etq(DESC_COLAS6), "cuadro35_36_residuos_fuera_de_muestra")

# --- Cuadro 42. Ajuste de muestra completa del canónico (diagnóstico) --------------------------
DATOS_F1 <- stats::setNames(lapply(SERIES_F1, function(s) serie_fase1(ret, s, CFG$fase1$inicio_serie[[s]])), SERIES_F1)
COMPLETOS6 <- stats::setNames(lapply(SERIES_F1, function(s) {
  set.seed(semilla_clave(list(s, CANONICO[[s]], "muestra_completa")))
  ajustar_muestra_completa(CANONICO[[s]], DATOS_F1[[s]], cota_media = COTA)
}), SERIES_F1)
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  f <- COMPLETOS6[[s]]
  data.frame(Serie = unname(ETIQ[s]), ID = f$ID, N = nrow(f$observaciones), `Log-verosimilitud` = f$loglik,
             Parametro = names(f$par), Valor = unname(f$par), check.names = FALSE)
})), "cuadro42_ajustes_de_muestra_completa")

# --- Cuadros 27 a 29. Prueba BDS del canónico ----------------------------------------------
# Observado sobre los residuos del ajuste de muestra completa (radios 0.5 a 2
# desviaciones; solo el radio 1 se usa para inferir). Distribución de referencia
# por bootstrap paramétrico con reestimación: 299 réplicas, ampliadas a 999 si
# los límites de Monte Carlo cruzan el nivel. Cada réplica se guarda en disco.
BDS_OBS6 <- do.call(rbind, lapply(SERIES_F1, function(s)
  cbind(Serie = s, ID = CANONICO[[s]], bds_estadisticos(COMPLETOS6[[s]]$observaciones$z, recorte = S6$bds_recorte))))
guardar_cuadro(etq(BDS_OBS6), "cuadro27_bds_observado", decimales = 4)
DIR_BDS <- here::here("data", "processed", "fase1", "bds")
BDS6 <- list()
for (s in SERIES_F1) {
  full <- COMPLETOS6[[s]]; ligero <- full[c("ID", "par", "centro", "signo")]
  if (motor_de(full$ID) == "rugarch") ligero$fit <- full$fit
  carpeta <- file.path(DIR_BDS, s, full$ID); dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)
  obs <- BDS_OBS6[BDS_OBS6$Serie == s, ]
  for (B in c(S6$bds_B_inicial, S6$bds_B_final)) {
    tareas <- lapply(seq_len(B), function(b) list(
      b = b, f = file.path(carpeta, sprintf("rep_%04d.rds", b)), full = ligero, n = nrow(full$observaciones),
      quemado = S6$bds_calentamiento, recorte = S6$bds_recorte, cota = COTA,
      semilla = semilla_clave(list(SEMILLA6, s, full$ID, "BDS", b))))
    pendientes <- Filter(function(t) !file.exists(t$f), tareas)
    en_paralelo(pendientes, function(t) {
      v <- capturar(bds_replica(t$full, t$n, t$quemado, t$recorte, t$semilla, cota_media = t$cota))
      saveRDS(if (v$ok) v$valor else list(ok = FALSE, motivo = v$valor$mensaje), t$f)
      TRUE
    }, trabajadores = TRABAJADORES)
    replicas <- lapply(vapply(tareas, `[[`, "", "f"), readRDS)
    tb <- cbind(Serie = s, ID = full$ID, bds_resumen(obs, replicas, B, S6$bds_error_mc, S6$bds_alpha))
    BDS6[[s]] <- tb
    if (!any(tb$Estado == "INCONCLUSO_MC")) break
  }
}
BDS6 <- do.call(rbind, BDS6)
guardar_cuadro(etq(BDS6), "cuadro28_29_bds_bootstrap_parametrico", decimales = 4)

# --- Paquete para la Etapa 7 y la Fase 2 ----------------------------------------------------
CAN_OOS <- do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- BASE_OOS[BASE_OOS$Serie == s & BASE_OOS$ID == CANONICO[[s]], ]; g[order(g$Fecha), ]
}))
MARGINALES <- stats::setNames(lapply(SERIES_F1, function(s) lapply(CALENDARIO$Bloque, function(b) {
  pb <- par_bloque(s, CANONICO[[s]], b)
  g <- PARAMETROS_OOS[PARAMETROS_OOS$Serie == s & PARAMETROS_OOS$ID == CANONICO[[s]] & PARAMETROS_OOS$Bloque == b, ]
  list(bloque = b, par = pb$par, signo = pb$signo, centro = g$Centro[1], fecha_ajuste = CALENDARIO$Fecha_ajuste[b],
       fechas = CAN_OOS$Fecha[CAN_OOS$Serie == s & CAN_OOS$Bloque == b])
})), SERIES_F1)
SERIES_MULTI <- setdiff(SERIES_F1, "MXN_CNY")
RESIDUOS_MULTI_OOS <- data.frame(Fecha = FECHAS_EVALUACION)
for (s in SERIES_MULTI) {
  g <- CAN_OOS[CAN_OOS$Serie == s, ]; RESIDUOS_MULTI_OOS[[s]] <- g$z[match(FECHAS_EVALUACION, g$Fecha)]
}
saveRDS(list(canonicos = CANONICOS6, mcs = MCS6, calendario = CALENDARIO, pronosticos_canonicos = CAN_OOS,
             marginales_por_bloque = MARGINALES, residuos_multivariados_oos = RESIDUOS_MULTI_OOS,
             ajustes_muestra_completa = lapply(COMPLETOS6, function(f) f[c("ID", "par", "centro", "signo", "loglik", "observaciones")]),
             orientacion = "r original; z = (r - mu) / sqrt(h)",
             aviso = "Los ajustes de muestra completa no son pronósticos fuera de muestra."),
        here::here("data", "processed", "fase1", "paquete_fase2.rds"))

# --- Figuras ------------------------------------------------------------------------
mag <- DESCOMP6[DESCOMP6$Tipo == "Magnitud" & DESCOMP6$ID == CANONICO[DESCOMP6$Serie], ]
mag$Grupo <- factor(mag$Grupo, levels = c("Ordinario", "Alto", "Extremo"))
guardar_figura(ggplot(etq(mag), aes(Grupo, Diferencial_E01, fill = Grupo)) +
                 geom_hline(yintercept = 0, colour = "grey60") + geom_col(width = 0.65, show.legend = FALSE) +
                 facet_wrap(~ Serie, nrow = 1) + scale_fill_manual(values = c("#9DB2BF", "#526D82", "#1B3A5C")) +
                 labs(x = NULL, y = "Diferencia acumulada de QLIKE frente a E01"),
               "figura01_qlike_por_magnitud", alto = 3.6)

trayectorias <- do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- BASE_OOS[BASE_OOS$Serie == s & BASE_OOS$ID %in% c(CANONICO[[s]], "E01"), ]
  data.frame(Fecha = g$Fecha, Serie = unname(ETIQ[s]), Modelo = ifelse(g$ID == "E01", "E01", "Canónico"), Sigma = g$sigma)
}))
guardar_figura(ggplot(trayectorias, aes(Fecha, Sigma, colour = Modelo)) + geom_line(linewidth = 0.25) +
                 facet_wrap(~ Serie, ncol = 1, scales = "free_y") +
                 scale_colour_manual(values = c("Canónico" = "#1B3A5C", "E01" = "#C0392B")) +
                 labs(x = NULL, y = "Desviación pronosticada (%)"),
               "figura02_volatilidad_canonico_y_linea_base", alto = 8)

dif <- do.call(rbind, lapply(SERIES_F1, function(s) {
  rk <- RANKING6[RANKING6$Serie == s, ]
  ids <- unique(c(CANONICO[[s]], utils::head(setdiff(rk$ID, c(CANONICO[[s]], "E01")), 2)))
  L <- matriz_perdidas(BASE_OOS, s, c(ids, "E01"), MUESTRAS6[[s]]$fechas, "L_QLIKE")
  do.call(rbind, lapply(ids, function(id) data.frame(Fecha = MUESTRAS6[[s]]$fechas, Serie = unname(ETIQ[s]), Modelo = id,
                                                     Acumulado = cumsum(L[, id] - L[, "E01"]))))
}))
guardar_figura(ggplot(dif, aes(Fecha, Acumulado, colour = Modelo)) + geom_hline(yintercept = 0, colour = "grey60") +
                 geom_line(linewidth = 0.35) + facet_wrap(~ Serie, ncol = 1, scales = "free_y") +
                 labs(x = NULL, y = "Diferencia acumulada de QLIKE frente a E01"),
               "figura03_diferencial_acumulado_de_qlike", alto = 8)

pd <- PARAMETROS_OOS[PARAMETROS_OOS$ID %in% c("E14", "E15") & PARAMETROS_OOS$Parametro == "d", ]
pd$Fecha <- CALENDARIO$Fecha_ajuste[pd$Bloque]
guardar_figura(ggplot(etq(pd), aes(Fecha, Valor, colour = ID)) + geom_hline(yintercept = 0.499, linetype = 3) +
                 geom_line(linewidth = 0.4) + facet_wrap(~ Serie, ncol = 1) +
                 labs(x = "Fecha de ajuste", y = "Parámetro fraccional d"),
               "figura04_parametro_fraccional_por_ventana", alto = 7)
