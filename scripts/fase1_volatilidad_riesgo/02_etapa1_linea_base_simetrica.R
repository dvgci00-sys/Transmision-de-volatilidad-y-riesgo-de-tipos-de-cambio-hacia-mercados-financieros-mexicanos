# =============================================================================
# Fase 1 | Etapa 1. Línea base univariada simétrica
#
# GARCH(1,1) con media constante e innovación t sesgada (E01), sus dos
# verificaciones de orden, GARCH(1,2) y GARCH(2,1) (E02 y E03), y el GARCH
# integrado (E04), estimados en la muestra de estimación de cada serie: de 1999
# a 2019 en los cuatro cruces del panel y desde la flexibilización del yuan
# (22 de julio de 2005) en el MXN/CNY. Parámetros con errores estándar
# robustos, criterios de información, persistencia, diagnósticos de residuos
# y perfil de riesgo de la línea base. Cuadros 2, 8, 10, 13 a 18 y 20 a 24 y 27,
# y figuras 1 a 3 del documento de la etapa.
# =============================================================================

iniciar_fase("fase1/etapa1_linea_base", CFG)
F1 <- CFG$fase1
CORTE <- as.Date(F1$corte_estimacion)
ETQ1 <- F1$etiquetas_semilla$etapa1
IDS_E1 <- c("E01", "E02", "E03", "E04")
FITDF <- c(E01 = 2L, E02 = 3L, E03 = 3L, E04 = 1L)
NIVEL <- 0.05

# Muestra de estimación de cada serie (la del yuan, desde su inicio declarado)
muestra_estimacion <- function(s, inicio = F1$inicio_serie[[s]]) {
  d <- serie_fase1(ret, s, inicio)
  d[d$Fecha <= CORTE, ]
}
MUESTRAS_E1 <- setNames(lapply(SERIES_F1, muestra_estimacion), SERIES_F1)

# --- Cuadro 2. Ventana de estimación por serie ----------------------------------
ventanas <- do.call(rbind, lapply(SERIES_F1, function(s) data.frame(
  Serie = unname(ETIQ[s]), Inicio = format(min(MUESTRAS_E1[[s]]$Fecha)),
  Fin = format(max(MUESTRAS_E1[[s]]$Fecha)), Observaciones = nrow(MUESTRAS_E1[[s]]))))
guardar_cuadro(ventanas, "cuadro02_ventanas_de_estimacion")

# --- Estimación con la política del protocolo ------------------------------------
# E01: arranque automático y multiarranque de gosolnp. E02 a E04: arranque
# automático y otro desde E01 con el coeficiente adicional en un valor pequeño
# (en la frontera el gradiente se anula y el optimizador puede quedarse ahí).
arranque_desde_e01 <- function(id, cf) {
  base <- list(mu = unname(cf["mu"]), omega = unname(cf["omega"]),
               skew = unname(cf["skew"]), shape = unname(cf["shape"]))
  a <- unname(cf["alpha1"]); b <- unname(cf["beta1"]); eps <- 1e-3
  switch(id,
         E02 = c(base, list(alpha1 = max(a - eps, 1e-4), alpha2 = eps, beta1 = b)),
         E03 = c(base, list(alpha1 = a, beta1 = max(b - eps, 1e-4), beta2 = eps)),
         E04 = c(base, list(alpha1 = a)))
}

estimar_e1 <- function(s, id, y, cf_e01 = NULL) {
  arranques <- list(list(etiqueta = "automático"))
  arranques[[2]] <- if (id == "E01") list(etiqueta = "gosolnp multiarranque", solver_unico = "gosolnp")
                    else list(etiqueta = "desde E01", inicio = arranque_desde_e01(id, cf_e01))
  r <- ajustar_con_politica(y, s, id, arranques, ETQ1)
  r$serie <- s; r$id <- id
  r
}

AJ1 <- list()
for (s in SERIES_F1) AJ1[[paste(s, "E01")]] <- estimar_e1(s, "E01", MUESTRAS_E1[[s]]$r)
for (id in IDS_E1[-1]) for (s in SERIES_F1)
  AJ1[[paste(s, id)]] <- estimar_e1(s, id, MUESTRAS_E1[[s]]$r,
                                    rugarch::coef(AJ1[[paste(s, "E01")]]$ajuste))
FITS_E01 <- setNames(lapply(SERIES_F1, function(s) AJ1[[paste(s, "E01")]]$ajuste), SERIES_F1)
ajuste_de <- function(s, id) AJ1[[paste(s, id)]]$ajuste

# --- Cuadro 8. Convergencia y arranque ganador -----------------------------------
convergencia <- do.call(rbind, lapply(AJ1, function(x) data.frame(
  Serie = unname(ETIQ[x$serie]), ID = x$id, Clase = x$clase, Optimizador = x$solver,
  `Arranque ganador` = x$arranque, `Log-verosimilitud` = x$loglik,
  `Brecha entre arranques` = x$brecha, check.names = FALSE)))
guardar_cuadro(convergencia, "cuadro08_convergencia")

# --- Cuadro 10. Estimaciones con errores estándar robustos -----------------------
# p relevante: skew contra 1 (simetría) y shape contra 4 (cuarto momento), ambos
# con error estándar robusto; los demás parámetros, contra cero.
parametros <- do.call(rbind, lapply(AJ1, function(x) {
  if (is.null(x$ajuste)) return(NULL)
  tb <- tabla_coeficientes(x$ajuste)
  libres <- rownames(x$ajuste@model$pars)[x$ajuste@model$pars[, "Estimate"] == 1]
  tb <- tb[tb$Parametro %in% libres, ]
  tb$p_relevante <- tb$p_bilateral; tb$Hipotesis <- "0 (bilateral)"
  k <- tb$Parametro == "skew"
  tb$p_relevante[k] <- 2 * stats::pnorm(-abs((tb$Estimacion[k] - 1) / tb$EE[k]))
  tb$Hipotesis[k] <- "skew = 1 (bilateral)"
  k <- tb$Parametro == "shape"
  tb$p_relevante[k] <- stats::pnorm(-(tb$Estimacion[k] - 4) / tb$EE[k])
  tb$Hipotesis[k] <- "shape <= 4 (unilateral)"
  data.frame(Serie = unname(ETIQ[x$serie]), ID = x$id, Parametro = tb$Parametro,
             `Estimación` = tb$Estimacion, `EE robusto` = tb$EE, `Hipótesis nula` = tb$Hipotesis,
             `p relevante` = tb$p_relevante, check.names = FALSE)
}))
guardar_cuadro(parametros, "cuadro10_estimaciones")

# --- Cuadros 13 y 14. Criterios de información -------------------------------------
N_PAR <- c(E01 = 6L, E02 = 7L, E03 = 7L, E04 = 5L)
criterios <- do.call(rbind, lapply(AJ1, function(x) {
  ic <- criterios_informacion(x$ajuste)
  data.frame(Serie = x$serie, ID = x$id, n = nrow(MUESTRAS_E1[[x$serie]]),
             AIC = ic[["AIC"]], BIC = ic[["BIC"]], HQIC = ic[["HQIC"]], LogLik = x$loglik)
}))
base <- criterios[criterios$ID == "E01", c("Serie", "AIC", "BIC", "LogLik")]
names(base)[-1] <- paste0(names(base)[-1], "_E01")
criterios <- merge(criterios, base, by = "Serie", sort = FALSE)
criterios$dBIC_total <- (criterios$BIC - criterios$BIC_E01) * criterios$n
criterios$dLogLik <- criterios$LogLik - criterios$LogLik_E01
criterios <- criterios[order(match(criterios$Serie, SERIES_F1), criterios$ID), ]
estac <- criterios$ID %in% c("E01", "E02", "E03")
criterios$Mejor_BIC_estacionario <- FALSE
for (s in SERIES_F1) {
  k <- criterios$Serie == s & estac
  criterios$Mejor_BIC_estacionario[k] <- criterios$BIC[k] == min(criterios$BIC[k])
}
guardar_cuadro(data.frame(Serie = unname(ETIQ[criterios$Serie]), ID = criterios$ID,
                          AIC = criterios$AIC, BIC = criterios$BIC, HQIC = criterios$HQIC,
                          `dBIC vs E01 (por observación)` = criterios$BIC - criterios$BIC_E01,
                          `Mejor BIC entre estacionarios` = criterios$Mejor_BIC_estacionario,
                          check.names = FALSE),
               "cuadro13_criterios_de_informacion")

esc <- criterios[criterios$ID != "E01", ]
esc$Evidencia <- as.character(cut(abs(esc$dBIC_total), c(-Inf, 2, 6, 10, Inf),
                                  labels = c("Apenas mencionable", "Positiva", "Fuerte", "Muy fuerte")))
esc$Favorece <- ifelse(esc$dBIC_total > 0, "E01", esc$ID)
guardar_cuadro(data.frame(Serie = unname(ETIQ[esc$Serie]), ID = esc$ID, n = esc$n,
                          `dBIC total` = esc$dBIC_total, Evidencia = esc$Evidencia,
                          Favorece = esc$Favorece, dLogLik = esc$dLogLik, check.names = FALSE),
               "cuadro14_diferencias_en_escala_total", decimales = 3)

# --- Cuadros 15 y 16. Raíces de E03 y anidamiento en sentido inverso --------------
coef_de <- function(s, id, p) unname(rugarch::coef(ajuste_de(s, id))[p])
raices <- do.call(rbind, lapply(SERIES_F1, function(s) {
  b1 <- coef_de(s, "E03", "beta1"); b2 <- coef_de(s, "E03", "beta2"); disc <- b1^2 + 4 * b2
  data.frame(Serie = unname(ETIQ[s]), beta1 = b1, beta2 = b2,
             `Raíz 1` = if (disc >= 0) (b1 + sqrt(disc)) / 2 else NA_real_,
             `Raíz 2` = if (disc >= 0) (b1 - sqrt(disc)) / 2 else NA_real_, check.names = FALSE)
}))
guardar_cuadro(raices, "cuadro15_raices_e03", decimales = 4)

inverso <- do.call(rbind, lapply(c("E02", "E03"), function(id) do.call(rbind, lapply(SERIES_F1, function(s) {
  cf <- coef_de(s, id, if (id == "E02") "alpha2" else "beta2")
  g <- esc$dLogLik[esc$Serie == s & esc$ID == id]
  data.frame(Serie = unname(ETIQ[s]), ID = id, `Coeficiente adicional` = cf,
             `Ganancia sobre E01` = g, `En la frontera` = abs(cf) < 1e-4, check.names = FALSE)
}))))
guardar_cuadro(inverso[order(-inverso$`Ganancia sobre E01`), ], "cuadro16_anidamiento_inverso",
               decimales = 6)

# --- Cuadro 17 y figura 1. Persistencia y vida media --------------------------------
persistencia <- do.call(rbind, lapply(AJ1, function(x) {
  p <- if (x$id == "E04") 1 else as.numeric(rugarch::persistence(x$ajuste))
  data.frame(Serie = x$serie, ID = x$id, Clase = x$clase, Persistencia = p,
             `Vida media` = if (x$id == "E01") vida_media(p) else NA_real_,
             `Supera 0.99` = p > 0.99, check.names = FALSE)
}))
PERSISTENCIA_E01 <- setNames(persistencia$Persistencia[persistencia$ID == "E01"],
                             persistencia$Serie[persistencia$ID == "E01"])
pers_tab <- persistencia; pers_tab$Serie <- unname(ETIQ[pers_tab$Serie])
guardar_cuadro(pers_tab, "cuadro17_persistencia")

fig_pers <- ggplot(persistencia, aes(ID, Persistencia, colour = unname(ETIQ[Serie]),
                                     shape = unname(ETIQ[Serie]))) +
  geom_hline(yintercept = 0.99, linetype = 3, colour = "#526D82") +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = PALETA_SERIES) + labs(x = NULL, y = "Persistencia")
guardar_figura(fig_pers, "figura01_persistencia", alto = 3.5, ancho = 7)

# --- Cuadros 18, 20 y 21. Diagnósticos de residuos -------------------------------
diagnosticos <- do.call(rbind, lapply(AJ1, function(x) {
  z <- residuos_estandarizados(x$ajuste)
  cbind(Serie = x$serie, ID = x$id, diagnosticar_residuos(z, FITDF[[x$id]]))
}))
p_de <- function(prueba, col = "p_valor") {
  d <- diagnosticos[diagnosticos$Prueba == prueba, ]
  w <- stats::reshape(d[, c("Serie", "ID", "Rezago", col)], idvar = c("Serie", "ID"),
                      timevar = "Rezago", direction = "wide")
  names(w) <- sub(paste0("^", col, "\\."), paste(prueba, ""), names(w))
  w
}
diag_tab <- merge(p_de("ARCH-LM"), p_de("LNS Q*"), by = c("Serie", "ID"), sort = FALSE)
diag_tab <- diag_tab[order(match(diag_tab$Serie, SERIES_F1), diag_tab$ID), ]
diag_tab$Serie <- unname(ETIQ[diag_tab$Serie])
guardar_cuadro(diag_tab, "cuadro18_diagnosticos_de_residuos", decimales = 4)

comp <- merge(p_de("ARCH-LM", "p_ajustado"), p_de("Box ponderado FG"), by = c("Serie", "ID"))
comp <- comp[comp$ID == "E01", ]
names(comp) <- sub("^ARCH-LM ", "ARCH ajustado ", names(comp))
comp$Serie <- unname(ETIQ[comp$Serie])
guardar_cuadro(comp[order(match(comp$Serie, ETIQ[SERIES_F1])), ],
               "cuadro20_diagnosticos_complementarios_e01", decimales = 4)

gof <- do.call(rbind, lapply(AJ1, function(x)
  cbind(Serie = x$serie, ID = x$id, bondad_ajuste(x$ajuste))))
gof_min <- stats::aggregate(p_valor ~ Serie + ID, data = gof, FUN = min)
names(gof_min)[3] <- "p mínimo de Pearson ajustado"
gof_min <- gof_min[order(match(gof_min$Serie, SERIES_F1), gof_min$ID), ]
gof_min$Serie <- unname(ETIQ[gof_min$Serie])
guardar_cuadro(gof_min, "cuadro21_bondad_de_ajuste_de_la_distribucion", decimales = 4)

# --- Figura 2. Autocorrelación de los residuos estandarizados al cuadrado (E01) ---
acf_tab <- do.call(rbind, lapply(SERIES_F1, function(s) {
  z <- residuos_estandarizados(FITS_E01[[s]])
  a <- stats::acf(z^2, lag.max = 30, plot = FALSE)
  data.frame(Serie = unname(ETIQ[s]), Rezago = 1:30, ACF = as.numeric(a$acf)[-1],
             Banda = 1.96 / sqrt(length(z)))
}))
fig_acf <- ggplot(acf_tab, aes(Rezago, ACF)) +
  geom_hline(aes(yintercept = Banda), linetype = 2, colour = "#D55E00", linewidth = 0.3) +
  geom_hline(aes(yintercept = -Banda), linetype = 2, colour = "#D55E00", linewidth = 0.3) +
  geom_segment(aes(xend = Rezago, yend = 0), colour = "#005A9C") +
  facet_wrap(~ Serie, ncol = 2) + labs(x = "Rezago", y = "Autocorrelación")
guardar_figura(fig_acf, "figura02_acf_residuos_cuadrados_e01", alto = 6.5)

# --- Figura 3. Volatilidad condicional filtrada por E01 ---------------------------
sig_tab <- do.call(rbind, lapply(SERIES_F1, function(s) data.frame(
  Fecha = MUESTRAS_E1[[s]]$Fecha, Serie = unname(ETIQ[s]), Sigma = sigma_ajuste(FITS_E01[[s]]))))
fig_sig <- ggplot(sig_tab, aes(Fecha, Sigma, colour = Serie)) +
  geom_line(linewidth = 0.25, show.legend = FALSE) +
  scale_colour_manual(values = PALETA_SERIES) +
  facet_wrap(~ Serie, ncol = 2, scales = "free_y") + labs(x = NULL, y = "Desviación condicional (%)")
guardar_figura(fig_sig, "figura03_volatilidad_filtrada_e01", alto = 6.5)

# --- Cuadros 22 y 23. Perfil de riesgo y colas de la innovación de E01 -------------
perfil <- do.call(rbind, lapply(SERIES_F1, function(s) {
  cf <- rugarch::coef(FITS_E01[[s]]); p <- PERSISTENCIA_E01[[s]]
  sig <- sqrt(cf[["omega"]] / (1 - p)); st <- sigma_ajuste(FITS_E01[[s]])
  data.frame(Serie = unname(ETIQ[s]), `Sigma de largo plazo` = sig,
             Anualizada = sig * sqrt(CFG$fase0$dias_anuales),
             `Salto ante 3 sigmas (%)` = 100 * (sqrt(9 * cf[["alpha1"]] + cf[["beta1"]]) - 1),
             `Vida media` = vida_media(p), `Sigma mínima` = min(st), `Sigma máxima` = max(st),
             `Razón máxima a mínima` = max(st) / min(st), check.names = FALSE)
}))
guardar_cuadro(perfil, "cuadro22_perfil_de_riesgo_e01", decimales = 3)

colas <- do.call(rbind, lapply(SERIES_F1, function(s) {
  cf <- rugarch::coef(FITS_E01[[s]])
  q <- function(p) rugarch::qdist("sstd", p = p, mu = 0, sigma = 1, skew = cf[["skew"]], shape = cf[["shape"]])
  q01 <- q(0.01); q99 <- q(0.99)
  data.frame(Serie = unname(ETIQ[s]), `Cuantil 1%` = q01, `Cuantil 99%` = q99,
             `Razón con la normal, apreciación` = abs(q01) / abs(stats::qnorm(0.01)),
             `Razón con la normal, depreciación` = q99 / stats::qnorm(0.99),
             `Cola derecha sobre izquierda` = q99 / abs(q01), check.names = FALSE)
}))
guardar_cuadro(colas, "cuadro23_cuantiles_de_la_innovacion_e01", decimales = 4)

# --- Cuadro 24. Señales de especificación insuficiente en E01 -----------------------
senales <- do.call(rbind, lapply(SERIES_F1, function(s) {
  d <- diagnosticos[diagnosticos$Serie == s & diagnosticos$ID == "E01", ]
  arch <- any(d$p_valor[d$Prueba == "ARCH-LM"] < NIVEL)
  lns <- any(d$p_valor[d$Prueba == "LNS Q*"] < NIVEL)
  pg <- min(gof$p_valor[gof$Serie == s & gof$ID == "E01"]) < NIVEL
  data.frame(Serie = unname(ETIQ[s]), `ARCH residual` = arch, `Dependencia lineal` = lns,
             `Forma de la distribución` = pg, `Señales` = arch + lns + pg, check.names = FALSE)
}))
guardar_cuadro(senales, "cuadro24_senales_de_especificacion_e01")

# --- Cuadro 27. E01 del panel en la ventana del yuan (comparabilidad) -------------
corta <- do.call(rbind, lapply(PANEL_FX, function(s) {
  y <- muestra_estimacion(s, F1$inicio_serie$MXN_CNY)$r
  r <- estimar_e1(s, "E01", y)
  cf <- rugarch::coef(r$ajuste); p <- as.numeric(rugarch::persistence(r$ajuste))
  rbind(data.frame(Serie = unname(ETIQ[s]), Ventana = "Declarada", n = nrow(MUESTRAS_E1[[s]]),
                   alpha1 = coef_de(s, "E01", "alpha1"), beta1 = coef_de(s, "E01", "beta1"),
                   Persistencia = PERSISTENCIA_E01[[s]], `Vida media` = vida_media(PERSISTENCIA_E01[[s]]),
                   check.names = FALSE),
        data.frame(Serie = unname(ETIQ[s]), Ventana = "Corta", n = length(y),
                   alpha1 = unname(cf["alpha1"]), beta1 = unname(cf["beta1"]),
                   Persistencia = p, `Vida media` = vida_media(p), check.names = FALSE))
}))
guardar_cuadro(corta, "cuadro27_e01_en_la_ventana_del_yuan")

message("  Etapa 1: ", sum(convergencia$Clase %in% c("A", "B")), " de ", nrow(convergencia),
        " ajustes utilizables")
