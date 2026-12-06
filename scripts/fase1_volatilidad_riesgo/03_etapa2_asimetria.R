# =============================================================================
# Fase 1 | Etapa 2. Especificaciones asimétricas
#
# GJR-GARCH (E05), EGARCH (E06) y APARCH (E07), todas (1,1) con media constante
# y t sesgada, estimadas sobre la serie negada para que la innovación negativa
# del motor sea una depreciación del peso. Contraste unilateral del coeficiente
# asimétrico en la dirección fijada por la Fase 0, criterios de información
# frente a la línea base, persistencia, diagnósticos, contrastes de Engle y Ng
# y asimetría traducida a razones de varianza. Cuadros 5, 7, 9 a 15, 22 a 25,
# 31 a 35 y 39, y figuras 1 a 3 del documento de la etapa.
# =============================================================================

iniciar_fase("fase1/etapa2_asimetria", CFG)
ETQ2 <- CFG$fase1$etiquetas_semilla$etapa2
IDS_E2 <- c("E05", "E06", "E07")
PAR_ASIM <- c(E05 = "gamma1", E06 = "alpha1", E07 = "gamma1")
SIGNO_ESPERADO <- c(E05 = 1, E06 = -1, E07 = 1)     # sobre la serie negada
FITDF2 <- c(E01 = 2L, E05 = 3L, E06 = 3L, E07 = 4L)
NIVEL <- 0.05

# --- Cuadro 5. Invariancia bajo negación ---------------------------------------
# La línea base reestimada sobre -r desde la solución reflejada debe reproducir
# la verosimilitud y la varianza de E01: valida la convención de signo.
invariancia <- do.call(rbind, lapply(SERIES_F1, function(s) {
  fo <- FITS_E01[[s]]; co <- rugarch::coef(fo)
  sp <- especificacion_dentro("E01")
  rugarch::setstart(sp) <- list(mu = -co[["mu"]], omega = co[["omega"]], alpha1 = co[["alpha1"]],
                                beta1 = co[["beta1"]], skew = 1 / co[["skew"]], shape = co[["shape"]])
  fn <- NULL
  for (sv in c("solnp", "nlminb")) {
    r <- ajustar_intento(sp, -MUESTRAS_E1[[s]]$r, "E01", sv, list(trace = 0),
                         semilla_combinacion(s, "INV", ETQ2))
    if (!is.null(r$ajuste) && r$ajuste@fit$convergence == 0) { fn <- r$ajuste; break }
  }
  cn <- rugarch::coef(fn)
  data.frame(Serie = unname(ETIQ[s]), `Dif. log-verosimilitud` = verosimilitud(fn) - verosimilitud(fo),
             `Máx. dif. relativa en sigma` = max(abs(sigma_ajuste(fn) - sigma_ajuste(fo)) / sigma_ajuste(fo)),
             `mu negado + mu` = cn[["mu"]] + co[["mu"]], `skew por skew negado` = cn[["skew"]] * co[["skew"]],
             check.names = FALSE)
}))
guardar_cuadro(invariancia, "cuadro05_invariancia_bajo_negacion", decimales = 6)

# --- Estimación ---------------------------------------------------------------------
# Segundo arranque desde E01 en la convención negada (mu cambia de signo y el
# sesgo se invierte). GJR y APARCH anidan a E01 con el coeficiente asimétrico en
# un valor pequeño; para el EGARCH se construye un punto coherente con E01.
arranque_desde_e01_negada <- function(id, cf) {
  mu <- -cf[["mu"]]; om <- cf[["omega"]]; al <- cf[["alpha1"]]; be <- cf[["beta1"]]
  sk <- 1 / cf[["skew"]]; sh <- cf[["shape"]]; eps <- 0.02
  switch(id,
    E05 = list(mu = mu, omega = om, alpha1 = max(al - eps / 2, 1e-4), beta1 = be, gamma1 = eps,
               skew = sk, shape = sh),
    E06 = list(mu = mu, omega = log(om / max(1e-8, 1 - al - be)) * (1 - 0.97), alpha1 = -0.03,
               beta1 = 0.97, gamma1 = max(al, 0.05), skew = sk, shape = sh),
    E07 = list(mu = mu, omega = om, alpha1 = al, gamma1 = eps, beta1 = be, delta = 2,
               skew = sk, shape = sh))
}
AJ2 <- list()
for (id in IDS_E2) for (s in SERIES_F1) {
  r <- ajustar_con_politica(-MUESTRAS_E1[[s]]$r, s, id,
                            list(list(etiqueta = "automático"),
                                 list(etiqueta = "desde E01",
                                      inicio = arranque_desde_e01_negada(id, rugarch::coef(FITS_E01[[s]])))),
                            ETQ2)
  r$serie <- s; r$id <- id
  AJ2[[paste(s, id)]] <- r
}
ajuste2 <- function(s, id) AJ2[[paste(s, id)]]$ajuste

# --- Cuadro 7. Convergencia ------------------------------------------------------
guardar_cuadro(do.call(rbind, lapply(AJ2, function(x) data.frame(
  Serie = unname(ETIQ[x$serie]), ID = x$id, Clase = x$clase, Optimizador = x$solver,
  `Arranque ganador` = x$arranque, `Log-verosimilitud` = x$loglik,
  `Brecha entre arranques` = x$brecha, check.names = FALSE))), "cuadro07_convergencia")

# --- Cuadros 9, 16 y 22. Estimaciones con errores estándar robustos -----------------
param2 <- do.call(rbind, lapply(AJ2, function(x)
  cbind(Serie = unname(ETIQ[x$serie]), ID = x$id, tabla_coeficientes(x$ajuste)[, c(
    "Parametro", "Estimacion", "EE", "p_bilateral")])))
guardar_cuadro(param2, "cuadro09_16_22_estimaciones_asimetricas")

# --- Cuadros 10, 17 y 23. Coeficiente asimétrico (unilateral, dirección fijada) ----
asimetria <- do.call(rbind, lapply(AJ2, function(x) {
  tb <- tabla_coeficientes(x$ajuste); p <- PAR_ASIM[[x$id]]
  est <- tb$Estimacion[tb$Parametro == p]; ee <- tb$EE[tb$Parametro == p]; t <- est / ee
  data.frame(Serie = unname(ETIQ[x$serie]), ID = x$id, `Parámetro` = p, `Estimación` = est,
             `EE robusto` = ee, t = t, `Coincide con el signo esperado` = sign(est) == SIGNO_ESPERADO[[x$id]],
             `p unilateral` = if (SIGNO_ESPERADO[[x$id]] > 0) stats::pnorm(t, lower.tail = FALSE)
                              else stats::pnorm(t),
             `p bilateral` = 2 * stats::pnorm(-abs(t)), check.names = FALSE)
}))
guardar_cuadro(asimetria, "cuadro10_17_23_coeficiente_asimetrico")

# --- Cuadros 12, 18 y 27. Criterios de información frente a E01 ----------------------
ref_e01 <- criterios[criterios$ID == "E01", c("Serie", "n", "AIC", "BIC", "LogLik")]
names(ref_e01) <- c("Serie", "n", "AIC_E01", "BIC_E01", "LogLik_E01")
criterios2 <- do.call(rbind, lapply(AJ2, function(x) {
  ic <- criterios_informacion(x$ajuste)
  data.frame(Serie = x$serie, ID = x$id, AIC = ic[["AIC"]], BIC = ic[["BIC"]], LogLik = x$loglik)
}))
criterios2 <- merge(criterios2, ref_e01, by = "Serie", sort = FALSE)
criterios2$dBIC_total <- (criterios2$BIC - criterios2$BIC_E01) * criterios2$n
criterios2$dAIC_total <- (criterios2$AIC - criterios2$AIC_E01) * criterios2$n
criterios2$dLogLik <- criterios2$LogLik - criterios2$LogLik_E01
criterios2 <- criterios2[order(match(criterios2$ID, IDS_E2), match(criterios2$Serie, SERIES_F1)), ]
guardar_cuadro(data.frame(Serie = unname(ETIQ[criterios2$Serie]), ID = criterios2$ID,
                          BIC = criterios2$BIC, `dBIC total vs E01` = criterios2$dBIC_total,
                          `dAIC total vs E01` = criterios2$dAIC_total, `dLogLik vs E01` = criterios2$dLogLik,
                          check.names = FALSE), "cuadro12_18_27_criterios_frente_a_e01", decimales = 4)

# --- Cuadros 11 y 26. Anidamiento contra E01 (GJR y APARCH) ------------------------
anid <- do.call(rbind, lapply(AJ2[vapply(AJ2, function(x) x$id %in% c("E05", "E07"), logical(1))], function(x) {
  cf <- rugarch::coef(x$ajuste)
  frontera <- abs(cf[["gamma1"]]) < 1e-4 && (x$id == "E05" || abs(cf[["delta"]] - 2) < 1e-3)
  g <- x$loglik - ref_e01$LogLik_E01[ref_e01$Serie == x$serie]
  data.frame(Serie = unname(ETIQ[x$serie]), ID = x$id, Ganancia = g, `Coeficiente en la frontera` = frontera,
             `Anomalía` = if (g < -0.01) "Por debajo de E01" else if (g > 0.5 && frontera)
               "Supera a E01 en la frontera" else "Ninguna", check.names = FALSE)
}))
guardar_cuadro(anid, "cuadro11_26_anidamiento")

# --- Cuadros 24 y 25. Potencia e identificación del APARCH -----------------------
ident <- do.call(rbind, lapply(SERIES_F1, function(s) {
  tb <- tabla_coeficientes(ajuste2(s, "E07"))
  d <- tb[tb$Parametro == "delta", ]; g <- tb[tb$Parametro == "gamma1", ]
  inf <- d$Estimacion - 1.96 * d$EE; sup <- d$Estimacion + 1.96 * d$EE
  data.frame(Serie = unname(ETIQ[s]), Clase = AJ2[[paste(s, "E07")]]$clase, delta = d$Estimacion,
             `EE de delta` = d$EE, `IC 95 inferior` = inf, `IC 95 superior` = sup,
             `p de delta = 2` = 2 * stats::pnorm(-abs((d$Estimacion - 2) / d$EE)),
             gamma = g$Estimacion, `EE relativo de gamma` = g$EE / abs(g$Estimacion),
             `IC de delta contiene 1 y 2` = inf <= 1 & sup >= 2, check.names = FALSE)
}))
guardar_cuadro(ident, "cuadro24_25_identificacion_aparch", decimales = 4)

# --- Cuadros 13, 19 y 28. Persistencia -----------------------------------------
pers2 <- do.call(rbind, lapply(AJ2, function(x) {
  p <- as.numeric(rugarch::persistence(x$ajuste))
  data.frame(Serie = unname(ETIQ[x$serie]), ID = x$id, Clase = x$clase, Persistencia = p,
             `Vida media` = vida_media(p), `Persistencia E01` = PERSISTENCIA_E01[[x$serie]],
             `Supera 0.99` = p > 0.99, check.names = FALSE)
}))
guardar_cuadro(pers2, "cuadro13_19_28_persistencia")

# --- Cuadros 14, 15, 20, 21, 29 y 30. Diagnósticos y Engle y Ng ---------------------
diag2 <- do.call(rbind, lapply(AJ2, function(x)
  cbind(Serie = x$serie, ID = x$id, diagnosticar_residuos(residuos_estandarizados(x$ajuste), FITDF2[[x$id]]))))
engle2 <- rbind(
  do.call(rbind, lapply(SERIES_F1, function(s) cbind(Serie = s, ID = "E01",
                                                     engle_ng_rugarch(FITS_E01[[s]], negada = FALSE)))),
  do.call(rbind, lapply(AJ2, function(x) cbind(Serie = x$serie, ID = x$id,
                                               engle_ng_rugarch(x$ajuste, negada = TRUE)))))
diag_e01 <- diagnosticos[diagnosticos$ID == "E01", ]
resumen_diag <- do.call(rbind, lapply(SERIES_F1, function(s) do.call(rbind, lapply(c("E01", IDS_E2), function(id) {
  d <- if (id == "E01") diag_e01[diag_e01$Serie == s, ] else diag2[diag2$Serie == s & diag2$ID == id, ]
  e <- engle2[engle2$Serie == s & engle2$ID == id, ]
  data.frame(Serie = unname(ETIQ[s]), ID = id,
             `ARCH-LM p (5)` = d$p_valor[d$Prueba == "ARCH-LM" & d$Rezago == 5],
             `ARCH-LM p (10)` = d$p_valor[d$Prueba == "ARCH-LM" & d$Rezago == 10],
             `ARCH-LM p (20)` = d$p_valor[d$Prueba == "ARCH-LM" & d$Rezago == 20],
             `Rechazos LNS (de 3)` = sum(d$p_valor[d$Prueba == "LNS Q*"] < NIVEL),
             `p signo` = e$`p signo`, `p tamaño positivo` = e$`p tamaño positivo`,
             `p tamaño negativo` = e$`p tamaño negativo`, `p conjunto` = e$`p conjunto`,
             check.names = FALSE)
}))))
guardar_cuadro(resumen_diag, "cuadro33_diagnosticos_y_engle_ng", decimales = 4)

# --- Cuadros 34 y 35. Mejor asimétrica por serie y criterio de cierre ------------------
seleccion2 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  c_s <- criterios2[criterios2$Serie == s, ]; c_s <- c_s[order(c_s$BIC), ]
  e <- engle2[engle2$Serie == s & engle2$ID == c_s$ID[1], ]
  data.frame(Serie = unname(ETIQ[s]), `Mejor asimétrica` = c_s$ID[1], `dBIC total vs E01` = c_s$dBIC_total[1],
             Segunda = c_s$ID[2], `dBIC total vs segunda` = (c_s$BIC[1] - c_s$BIC[2]) * c_s$n[1],
             `p conjunto Engle y Ng` = e$`p conjunto`,
             `p conjunto E01` = engle2$`p conjunto`[engle2$Serie == s & engle2$ID == "E01"],
             Veredicto = if (e$`p conjunto` >= NIVEL) "No rechaza" else "Rechaza", check.names = FALSE)
}))
guardar_cuadro(seleccion2, "cuadro34_35_seleccion_y_cierre", decimales = 4)
MEJOR_ASIMETRICA <- setNames(seleccion2$`Mejor asimétrica`, SERIES_F1)

# --- Cuadro 39. Asimetría traducida a razones ----------------------------------------
# Razón en varianza: varianza del día siguiente a una depreciación de dos
# desviaciones sobre la del día siguiente a una apreciación del mismo tamaño,
# con la varianza rezagada en el promedio de la varianza filtrada del ajuste.
razones <- do.call(rbind, lapply(SERIES_F1, function(s) {
  fila <- data.frame(Serie = unname(ETIQ[s]))
  for (id in IDS_E2) {
    f <- ajuste2(s, id); cf <- rugarch::coef(f)
    fila[[paste(id, "reacción")]] <- razon_reaccion(id, cf)
    fila[[paste(id, "varianza")]] <- razon_varianza(id, cf, mean(sigma_ajuste(f)^2))
  }
  fila
}))
guardar_cuadro(razones, "cuadro39_razones_de_asimetria", decimales = 3)
RAZON_VARIANZA_EGARCH <- setNames(razones$`E06 varianza`, SERIES_F1)

# --- Figuras 1 a 3 --------------------------------------------------------------------
pers_fig <- rbind(data.frame(Serie = SERIES_F1, ID = "E01", Persistencia = PERSISTENCIA_E01[SERIES_F1]),
                  data.frame(Serie = vapply(AJ2, `[[`, "", "serie"), ID = vapply(AJ2, `[[`, "", "id"),
                             Persistencia = vapply(AJ2, function(x) as.numeric(rugarch::persistence(x$ajuste)), 0)))
guardar_figura(ggplot(pers_fig, aes(ID, Persistencia, colour = unname(ETIQ[Serie]))) +
                 geom_hline(yintercept = 0.99, linetype = 3, colour = "#526D82") +
                 geom_point(size = 2, position = position_dodge(width = 0.5)) +
                 scale_colour_manual(values = PALETA_SERIES) + labs(x = NULL, y = "Persistencia"),
               "figura01_persistencia_por_familia", alto = 3.5, ancho = 7)

curvas <- do.call(rbind, lapply(SERIES_F1, function(s) {
  s2 <- mean(sigma_ajuste(FITS_E01[[s]])^2); eps <- seq(-4, 4, length.out = 201) * sqrt(s2)
  out <- data.frame(Serie = unname(ETIQ[s]), Choque = eps, ID = "E01",
                    Varianza = impacto_noticias(rugarch::coef(FITS_E01[[s]]), "E01", eps, s2))
  for (id in IDS_E2) {
    f <- ajuste2(s, id)
    out <- rbind(out, data.frame(Serie = unname(ETIQ[s]), Choque = eps, ID = id,
                                 Varianza = impacto_noticias(rugarch::coef(f), id, -eps, mean(sigma_ajuste(f)^2))))
  }
  out
}))
guardar_figura(ggplot(curvas, aes(Choque, Varianza, colour = ID, linetype = ID == "E01")) +
                 geom_vline(xintercept = 0, colour = "grey70", linetype = 3) +
                 geom_line(linewidth = 0.5) + guides(linetype = "none") +
                 facet_wrap(~ Serie, ncol = 2, scales = "free") +
                 labs(x = "Choque (positivo = depreciación del peso)", y = "Varianza del día siguiente"),
               "figura02_curvas_de_impacto_de_noticias", alto = 6.5)

sig2 <- do.call(rbind, lapply(SERIES_F1, function(s) rbind(
  data.frame(Fecha = MUESTRAS_E1[[s]]$Fecha, Serie = unname(ETIQ[s]), Modelo = "E01",
             Sigma = sigma_ajuste(FITS_E01[[s]])),
  data.frame(Fecha = MUESTRAS_E1[[s]]$Fecha, Serie = unname(ETIQ[s]), Modelo = MEJOR_ASIMETRICA[[s]],
             Sigma = sigma_ajuste(ajuste2(s, MEJOR_ASIMETRICA[[s]]))))))
guardar_figura(ggplot(sig2, aes(Fecha, Sigma, colour = Modelo)) + geom_line(linewidth = 0.25) +
                 facet_wrap(~ Serie, ncol = 2, scales = "free_y") +
                 labs(x = NULL, y = "Desviación condicional (%)"),
               "figura03_volatilidad_e01_y_mejor_asimetrica", alto = 6.5)
