# =============================================================================
# Fase 1 | Etapa 3. Memoria larga
#
# FIGARCH(1,d,1) (E08, con rugarch) y sus variantes asimétricas FIAPARCH(1,d,1)
# y FIEGARCH(1,d,1) (E14 y E15, con fEGarch), estimadas sobre la serie negada
# en la muestra de estimación de cada serie. En FIAPARCH y FIEGARCH el
# parámetro fraccional se busca en (0, 0.499), la región estacionaria de
# memoria larga, con truncamiento de 1000 rezagos del desarrollo ARCH(infinito)
# y 50 observaciones de arranque del filtro. Cada familia se compara con su
# padre de memoria corta estimado con el mismo motor. Cuadros 13, 16, 18, 19,
# 21 a 25, 27 y 29, y figuras 1 y 2 del documento de la etapa.
# =============================================================================

iniciar_fase("fase1/etapa3_memoria_larga", CFG)
ETQ3 <- CFG$fase1$etiquetas_semilla$etapa3
IDS_E3 <- c("E08", "E14", "E15")
PAR_MEMORIA <- c(E08 = "delta", E14 = "d", E15 = "d")
FITDF3 <- c(E08 = 3L, E14 = 5L, E15 = 4L)
NIVEL <- 0.05

# --- Estimación ----------------------------------------------------------------------
AJ3 <- list()
for (s in SERIES_F1) {
  y <- -MUESTRAS_E1[[s]]$r
  cf <- rugarch::coef(FITS_E01[[s]])
  ini08 <- list(mu = -cf[["mu"]], omega = cf[["omega"]], alpha1 = min(max(cf[["alpha1"]], 0.05), 0.4),
                beta1 = min(max(cf[["beta1"]], 0.2), 0.8), delta = 0.35, skew = 1 / cf[["skew"]],
                shape = cf[["shape"]])
  r <- ajustar_con_politica(y, s, "E08", list(list(etiqueta = "automático"),
                                              list(etiqueta = "desde E01", inicio = ini08)), ETQ3)
  r$serie <- s; r$id <- "E08"; AJ3[[paste(s, "E08")]] <- r
  for (id in c("E14", "E15")) {
    r <- ajustar_fegarch_dentro(y, id, semilla_combinacion(s, id, ETQ3))
    r$serie <- s; r$id <- id; AJ3[[paste(s, id)]] <- r
  }
}
ajuste3 <- function(s, id) AJ3[[paste(s, id)]]$ajuste

# Padres de memoria corta con el mismo motor que la familia fraccional
padre_fegarch <- function(y, tipo) {
  comunes <- list(rt = as.numeric(y), meanspec = fEGarch::mean_spec(orders = c(0, 0), long_memo = FALSE,
                                                                     include_mean = TRUE),
                  n_test = 0, parallel = FALSE, ncores = 1L, presample = 50L, control = list(trace = 0), trunc = "none")
  switch(tipo,
         APARCH = do.call(fEGarch::aparch, c(comunes, list(cond_dist = "sstd"))),
         EGARCH = do.call(fEGarch::fEGarch, c(list(spec = fEGarch::egarch_spec(orders = c(1, 1),
                                                                              cond_dist = "sstd")), comunes)))
}
PADRES <- list()
for (s in SERIES_F1) {
  PADRES[[paste(s, "E14")]] <- padre_fegarch(-MUESTRAS_E1[[s]]$r, "APARCH")
  PADRES[[paste(s, "E15")]] <- padre_fegarch(-MUESTRAS_E1[[s]]$r, "EGARCH")
}

# --- Cuadro 16. Convergencia ---------------------------------------------------------
guardar_cuadro(do.call(rbind, lapply(AJ3, function(x) data.frame(
  Serie = unname(ETIQ[x$serie]), ID = x$id, Clase = x$clase, Optimizador = x$solver,
  `Arranque ganador` = x$arranque, `Log-verosimilitud` = x$loglik, Segundos = x$segundos,
  check.names = FALSE))), "cuadro16_convergencia")

# --- Cuadro 18. Parámetro fraccional ---------------------------------------------------
memoria <- do.call(rbind, lapply(AJ3, function(x) {
  tb <- tabla_coeficientes(x$ajuste); p <- tb[tb$Parametro == PAR_MEMORIA[[x$id]], ]
  frontera <- x$id != "E08" && p$Estimacion >= 0.499 - 0.001
  data.frame(Serie = unname(ETIQ[x$serie]), ID = x$id, d = p$Estimacion,
             EE = if (frontera) NA_real_ else p$EE,
             `IC 95 inferior` = if (frontera) NA_real_ else p$Estimacion - 1.96 * p$EE,
             `IC 95 superior` = if (frontera) NA_real_ else p$Estimacion + 1.96 * p$EE,
             `p de Wald (d = 0)` = if (frontera) NA_real_ else p$p_bilateral,
             `En la frontera superior` = frontera, check.names = FALSE)
}))
guardar_cuadro(memoria, "cuadro18_parametro_fraccional")
D_MEMORIA <- memoria

# --- Cuadro 19. Diagnóstico de frontera (solo informativo) ---------------------------
# Con el límite levantado a 0.999 se ve dónde cae el óptimo que la verosimilitud
# pide; no entra en ninguna otra tabla ni en las etapas siguientes.
frontera <- do.call(rbind, lapply(AJ3[vapply(AJ3, function(x) x$id != "E08" && isTRUE(x$frontera), logical(1))],
  function(x) {
    r <- ajustar_fegarch_dentro(-MUESTRAS_E1[[x$serie]]$r, x$id,
                                semilla_combinacion(x$serie, paste0(x$id, "_SENSIBILIDAD"), ETQ3),
                                drange = c(1e-6, 0.999))
    data.frame(Serie = unname(ETIQ[x$serie]), ID = x$id,
               `d restringido` = unname(fEGarch::pars(x$ajuste)["d"]), `LogLik restringido` = x$loglik,
               `d sin restringir` = if (is.null(r$ajuste)) NA_real_ else unname(fEGarch::pars(r$ajuste)["d"]),
               `LogLik sin restringir` = if (is.null(r$ajuste)) NA_real_ else r$loglik,
               check.names = FALSE)
  }))
if (!is.null(frontera)) guardar_cuadro(frontera, "cuadro19_diagnostico_de_frontera")

# --- Cuadro 21 y figura 2. Ponderadores del desarrollo ARCH(infinito) ------------------
pesos <- list()
decaimiento <- do.call(rbind, lapply(SERIES_F1, function(s) do.call(rbind, lapply(c("E01", "E08", "E14"), function(id) {
  cf <- if (id == "E01") rugarch::coef(FITS_E01[[s]]) else coeficientes(ajuste3(s, id))
  lam <- ponderadores_modelo(cf, id, 500L)
  pesos[[paste(s, id)]] <<- data.frame(Serie = unname(ETIQ[s]), ID = id, Rezago = seq_along(lam), Peso = lam)
  cbind(data.frame(Serie = unname(ETIQ[s]), ID = id), t(resumen_decaimiento(lam)))
}))))
names(decaimiento) <- c("Serie", "ID", "Rezagos para la mitad del peso", "Peso 100 sobre peso 1",
                        "Fracción del peso más allá de 100")
guardar_cuadro(decaimiento, "cuadro21_decaimiento_de_los_ponderadores")
pesos <- do.call(rbind, pesos)
guardar_figura(ggplot(pesos[pesos$Rezago <= 250 & pesos$Peso > 0, ], aes(Rezago, Peso, colour = ID)) +
                 geom_line(linewidth = 0.4) + scale_x_log10() + scale_y_log10() +
                 facet_wrap(~ Serie, ncol = 2) + labs(x = "Rezago (escala log)", y = "Ponderador (escala log)"),
               "figura02_ponderadores_arch_infinito", alto = 6.5)

# --- Cuadros 22 y 23. Estimaciones y coeficiente asimétrico ------------------------------
param3 <- do.call(rbind, lapply(AJ3, function(x)
  cbind(Serie = unname(ETIQ[x$serie]), ID = x$id, tabla_coeficientes(x$ajuste)[, c(
    "Parametro", "Estimacion", "EE", "Metodo_EE", "p_bilateral")])))
guardar_cuadro(param3, "cuadro22_estimaciones")
asim3 <- param3[(param3$ID == "E14" & param3$Parametro == "gamma") |
                (param3$ID == "E15" & param3$Parametro == "kappa"), ]
guardar_cuadro(asim3, "cuadro23_coeficiente_asimetrico")

# --- Cuadros 13, 24 y 25. Contra el padre de memoria corta y criterios -----------------
contra_padre <- do.call(rbind, lapply(AJ3, function(x) {
  largo <- x$ajuste
  padre <- if (x$id == "E08") FITS_E01[[x$serie]] else PADRES[[paste(x$serie, x$id)]]
  ll_l <- verosimilitud(largo); ll_p <- verosimilitud(padre); n <- length(sigma_ajuste(largo))
  k_l <- length(coeficientes(largo)); k_p <- length(coeficientes(padre))
  LR <- 2 * (ll_l - ll_p)
  data.frame(Serie = unname(ETIQ[x$serie]), ID = x$id,
             Padre = c(E08 = "GARCH(1,1), rugarch", E14 = "APARCH(1,1), fEGarch",
                       E15 = "EGARCH(1,1), fEGarch")[[x$id]],
             `LogLik padre` = ll_p, `LogLik memoria larga` = ll_l, `Delta LogLik` = ll_l - ll_p,
             `Delta BIC total` = (-2 * ll_l + k_l * log(n)) - (-2 * ll_p + k_p * log(n)),
             `LR para d = 0` = LR,
             `p frontera aproximado` = if (LR > 0) 0.5 * stats::pchisq(LR, 1, lower.tail = FALSE) else 1,
             `Compatible con el anidamiento` = LR >= -1e-6, check.names = FALSE)
}))
guardar_cuadro(contra_padre, "cuadro13_contra_el_padre_de_memoria_corta")

# --- Cuadro 14. Puente entre motores ---------------------------------------------------
# El mismo modelo de memoria corta estimado con fEGarch y con rugarch: si los dos
# paquetes devuelven el mismo BIC total, la escala es común y las comparaciones
# entre motores son lícitas; la discrepancia en el padre de cada familia fija
# el margen por debajo del cual una ventaja de BIC puede venir del motor.
bic_total <- function(fit) {
  n <- length(sigma_ajuste(fit))
  -2 * verosimilitud(fit) + length(coeficientes(fit)) * log(n)
}
puente <- do.call(rbind, lapply(SERIES_F1, function(s) {
  garch_feg <- fEGarch::garch(rt = -MUESTRAS_E1[[s]]$r, cond_dist = "sstd",
                              meanspec = fEGarch::mean_spec(orders = c(0, 0), long_memo = FALSE, include_mean = TRUE),
                              n_test = 0, parallel = FALSE, ncores = 1L, presample = 50L, control = list(trace = 0), trunc = "none")
  do.call(rbind, list(
    data.frame(Serie = s, Puente = "GARCH", Referencia = "E01", Familia = "E08",
               BIC_fEGarch = bic_total(garch_feg), BIC_rugarch = bic_total(FITS_E01[[s]])),
    data.frame(Serie = s, Puente = "APARCH", Referencia = "E07", Familia = "E14",
               BIC_fEGarch = bic_total(PADRES[[paste(s, "E14")]]), BIC_rugarch = bic_total(ajuste2(s, "E07"))),
    data.frame(Serie = s, Puente = "EGARCH", Referencia = "E06", Familia = "E15",
               BIC_fEGarch = bic_total(PADRES[[paste(s, "E15")]]), BIC_rugarch = bic_total(ajuste2(s, "E06")))))
}))
puente$Diferencia <- puente$BIC_fEGarch - puente$BIC_rugarch
guardar_cuadro(data.frame(Serie = unname(ETIQ[puente$Serie]), Puente = puente$Puente, Referencia = puente$Referencia,
                          `BIC total fEGarch` = puente$BIC_fEGarch, `BIC total rugarch` = puente$BIC_rugarch,
                          `Diferencia BIC total` = puente$Diferencia,
                          `Comparable con tolerancia 2` = abs(puente$Diferencia) <= 2, check.names = FALSE),
               "cuadro14_puente_entre_motores", decimales = 4)

# --- Cuadros 25 y 26. Criterios frente a las referencias y selección por serie -----------
# La escala se da por verificada en una serie si algún puente coincide dentro
# de 0.5 unidades de BIC total. El margen de motor es cero para E08 (mismo
# motor que las referencias) y la discrepancia del padre en E14 y E15.
criterios3 <- do.call(rbind, lapply(AJ3, function(x) {
  s <- x$serie; n <- length(sigma_ajuste(x$ajuste)); ic <- criterios_informacion(x$ajuste)
  ref1 <- criterios[criterios$Serie == s & criterios$ID == "E01", ]
  ref2 <- criterios2[criterios2$Serie == s & criterios2$ID == MEJOR_ASIMETRICA[[s]], ]
  pz <- puente[puente$Serie == s, ]
  data.frame(Serie = s, ID = x$id, n = n, BIC = ic[["BIC"]],
             dBIC_E01 = (ic[["BIC"]] - ref1$BIC) * n, dLogLik_E01 = x$loglik - ref1$LogLik,
             Ref_E2 = MEJOR_ASIMETRICA[[s]], dBIC_E2 = (ic[["BIC"]] - ref2$BIC) * n,
             dLogLik_E2 = x$loglik - ref2$LogLik,
             Escala = min(abs(pz$Diferencia)) <= 0.5,
             Margen = if (x$id == "E08") 0 else abs(pz$Diferencia[pz$Familia == x$id]))
}))
criterios3$Supera <- ifelse(!criterios3$Escala, "No evaluable", ifelse(abs(criterios3$dBIC_E2) > criterios3$Margen, "Sí", "No"))
guardar_cuadro(data.frame(Serie = unname(ETIQ[criterios3$Serie]), ID = criterios3$ID, n = criterios3$n,
                          BIC = criterios3$BIC, `Dif. BIC total vs E01` = criterios3$dBIC_E01,
                          `Dif. LogLik vs E01` = criterios3$dLogLik_E01, `Ref. Etapa 2` = criterios3$Ref_E2,
                          `Dif. BIC total vs Etapa 2` = criterios3$dBIC_E2,
                          `Dif. LogLik vs Etapa 2` = criterios3$dLogLik_E2, `Margen de motor` = criterios3$Margen,
                          `Supera el margen de motor` = criterios3$Supera, check.names = FALSE),
               "cuadro25_criterios_frente_a_las_referencias", decimales = 4)
seleccion3 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  x <- criterios3[criterios3$Serie == s & criterios3$Escala, ]; x <- x[order(x$BIC), ]
  ventaja <- (x$BIC[2] - x$BIC[1]) * x$n[1]; margen <- max(x$Margen[1:2])
  robusta <- ventaja > margen
  data.frame(Serie = s, `ID con menor BIC` = x$ID[1], `Ventaja en BIC total` = ventaja,
             `Margen de motor` = margen, `Separación robusta` = if (robusta) "Sí" else "No",
             `Modelo de referencia` = if (robusta) x$ID[1] else "E08", check.names = FALSE)
}))
MODELO_GRAFICO_E3 <- stats::setNames(seleccion3$`Modelo de referencia`, SERIES_F1)
seleccion3$Serie <- unname(ETIQ[seleccion3$Serie])
guardar_cuadro(seleccion3, "cuadro26_seleccion_por_serie", decimales = 3)

# --- Cuadros 27 y 29. Diagnósticos y Engle y Ng --------------------------------------
diag3 <- do.call(rbind, lapply(AJ3, function(x) {
  d <- diagnosticar_residuos(residuos_estandarizados(x$ajuste), FITDF3[[x$id]])
  e <- engle_ng(residuos_estandarizados(x$ajuste), residuos_crudos(x$ajuste), negada = TRUE)
  data.frame(Serie = unname(ETIQ[x$serie]), ID = x$id,
             `ARCH-LM p (5)` = d$p_valor[d$Prueba == "ARCH-LM" & d$Rezago == 5],
             `ARCH-LM p (10)` = d$p_valor[d$Prueba == "ARCH-LM" & d$Rezago == 10],
             `ARCH-LM p (20)` = d$p_valor[d$Prueba == "ARCH-LM" & d$Rezago == 20],
             `LNS p (5)` = d$p_valor[d$Prueba == "LNS Q*" & d$Rezago == 5],
             `LNS p (10)` = d$p_valor[d$Prueba == "LNS Q*" & d$Rezago == 10],
             `LNS p (20)` = d$p_valor[d$Prueba == "LNS Q*" & d$Rezago == 20],
             `p signo` = e$`p signo`, `p tamaño positivo` = e$`p tamaño positivo`,
             `p tamaño negativo` = e$`p tamaño negativo`, `p conjunto` = e$`p conjunto`,
             check.names = FALSE)
}))
guardar_cuadro(diag3, "cuadro27_29_diagnosticos_y_engle_ng", decimales = 4)

# --- Figura 1. Parámetro fraccional frente al GPH de la Fase 0 --------------------------
guardar_figura(ggplot(memoria, aes(Serie, d, colour = ID)) +
                 geom_hline(yintercept = 0.499, linetype = 3, colour = "#526D82") +
                 geom_pointrange(aes(ymin = `IC 95 inferior`, ymax = `IC 95 superior`),
                                 position = position_dodge(width = 0.5), na.rm = TRUE) +
                 geom_point(data = memoria[memoria$`En la frontera superior`, ], shape = 1, size = 2.5,
                            position = position_dodge(width = 0.5)) +
                 labs(x = NULL, y = "Parámetro fraccional d"),
               "figura01_parametro_fraccional", alto = 3.5, ancho = 7)
