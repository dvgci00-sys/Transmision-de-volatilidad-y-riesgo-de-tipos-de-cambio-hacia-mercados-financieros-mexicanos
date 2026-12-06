# =============================================================================
# Fase 1 | Etapa 10. Consolidación y entrega a la Fase 2
#
# Reúne los resultados de las Etapas 1 a 7 en las magnitudes que usa el
# capítulo y el artículo (escala y cola del riesgo cambiario, costo de la
# elección del supuesto de cola, selección frente a la línea base) y construye
# el objeto de entrega a la Fase 2: especificación por serie, paneles diarios
# de volatilidad, residuos y riesgo de cola de 1999 a 2026 para las cuatro
# series del sistema (MXN/CNY aparte), con verificaciones de identidad.
# =============================================================================

iniciar_fase("fase1/etapa10_consolidacion", CFG)
EXPOSICION <- 1e6                                  # pesos de exposición para traducir el ES
NUCLEO <- setdiff(SERIES_F1, "MXN_CNY")
NOMBRE_ID <- stats::setNames(CATALOGO_FASE1$Especificacion, CATALOGO_FASE1$ID)
etq <- function(d) { d$Serie <- unname(ETIQ[d$Serie]); d }

# --- Selección frente a la línea base (tabla de selección del artículo) -------------------
ql <- function(s, id) RANKING6$QLIKE[RANKING6$Serie == s & RANKING6$ID == id]
dm_p <- function(s, rez) {
  g <- DM6[DM6$Serie == s & DM6$ID == CANONICO[[s]] & DM6$Perdida == "QLIKE" & DM6$Rezago == rez, ]
  g$p_Holm[1]
}
SELECCION10 <- do.call(rbind, lapply(SERIES_F1, function(s) data.frame(
  Serie = unname(ETIQ[s]), ID = CANONICO[[s]], Modelo = NOMBRE_ID[[CANONICO[[s]]]],
  `QLIKE E01` = ql(s, "E01"), `QLIKE canónico` = ql(s, CANONICO[[s]]),
  `Reducción (%)` = 100 * (1 - ql(s, CANONICO[[s]]) / ql(s, "E01")),
  `Tamaño MCS 90% (QLIKE)` = sum(MCS6$MCS90[MCS6$Serie == s & MCS6$Perdida == "QLIKE"]),
  `Tamaño MCS 90% (MSE)` = sum(MCS6$MCS90[MCS6$Serie == s & MCS6$Perdida == "MSE"]),
  `p Holm HAC 0` = dm_p(s, 0), `p Holm HAC 20` = dm_p(s, 20),
  Concluyente = dm_p(s, 0) < 0.05 && dm_p(s, 20) < 0.05, check.names = FALSE)))
guardar_cuadro(SELECCION10, "cuadro_seleccion_frente_a_la_linea_base")

# Dónde gana el canónico: diferencia acumulada de QLIKE frente a E01 por magnitud
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- DESCOMP6[DESCOMP6$Serie == s & DESCOMP6$ID == CANONICO[[s]] & DESCOMP6$Tipo == "Magnitud", ]
  v <- stats::setNames(g$Diferencial_E01, g$Grupo)[c("Ordinario", "Alto", "Extremo")]
  data.frame(Serie = unname(ETIQ[s]), ID = CANONICO[[s]], Ordinario = v[["Ordinario"]], Alto = v[["Alto"]],
             Extremo = v[["Extremo"]], `Gana en` = paste(names(v)[v < 0], collapse = ", "),
             `Fechas por grupo` = paste(g$N[match(c("Ordinario", "Alto", "Extremo"), g$Grupo)], collapse = ", "),
             check.names = FALSE)
})), "cuadro_ventaja_por_magnitud")
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- ANUALES6[ANUALES6$Serie == s, ]; t <- sort(table(g$Ganador), decreasing = TRUE)
  data.frame(Serie = unname(ETIQ[s]), Años = nrow(g), `Ganadores distintos` = length(t), `Más frecuente` = names(t)[1],
             Veces = as.integer(t[1]), `Años en que gana el canónico` = paste(g$Año[g$Ganador == CANONICO[[s]]], collapse = ", "),
             check.names = FALSE)
})), "cuadro_ganador_anual_resumen")

# --- Magnitudes económicas -------------------------------------------------------------
ECO10 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- HIST7[HIST7$Serie == s, ]; e <- g$ES_sup_0.01
  data.frame(Serie = unname(ETIQ[s]), `Sigma mediana` = stats::median(g$sigma), `Sigma máxima` = max(g$sigma),
             `Fecha de la máxima` = g$Fecha[which.max(g$sigma)], `Máxima sobre mediana` = max(g$sigma) / stats::median(g$sigma),
             `ES mediano` = stats::median(e), `ES máximo` = max(e),
             `Pesos por millón (ES mediano)` = EXPOSICION * stats::median(e) / 100,
             `Pesos por millón (ES máximo)` = EXPOSICION * max(e) / 100,
             `k mínimo` = min((e - g$mu) / g$sigma), `k máximo` = max((e - g$mu) / g$sigma), check.names = FALSE)
}))
guardar_cuadro(ECO10, "cuadro_magnitudes_economicas", decimales = 3)
COSTE10 <- do.call(rbind, lapply(SERIES_F1, function(s) {
  g <- VAR_OOS7[VAR_OOS7$Serie == s & VAR_OOS7$Nivel == 0.01 & VAR_OOS7$Cola == "Superior", ]
  data.frame(Serie = unname(ETIQ[s]), N = nrow(g), `ES medio EVT` = mean(g$ES_EVT), `ES medio t` = mean(g$ES_PAR),
             `Diferencia (pp)` = mean(g$ES_PAR - g$ES_EVT), `Diferencia (% de EVT)` = 100 * (mean(g$ES_PAR) / mean(g$ES_EVT) - 1),
             `Pesos por millón` = EXPOSICION * mean(g$ES_PAR - g$ES_EVT) / 100,
             `Excepciones EVT` = sum(g$r > g$VaR_EVT), `Excepciones t` = sum(g$r > g$VaR_PAR), Esperadas = 0.01 * nrow(g),
             check.names = FALSE)
}))
guardar_cuadro(COSTE10, "cuadro_costo_del_supuesto_de_cola", decimales = 3)
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) data.frame(
  Serie = unname(ETIQ[s]), `Razón de varianzas EGARCH` = RAZON_VARIANZA_EGARCH[[s]],
  `Diferencia de varianza (%)` = 100 * (RAZON_VARIANZA_EGARCH[[s]] - 1), `Persistencia E01` = PERSISTENCIA_E01[[s]],
  `Vida media E01 (días)` = log(0.5) / log(PERSISTENCIA_E01[[s]]), check.names = FALSE))),
  "cuadro_asimetria_y_persistencia")

# --- Compuerta del Acta 01 y tamizado de la Etapa 5 -------------------------------------------
# El aprendizaje automático (Etapa 8) solo se ejecutaba si el BDS con
# bootstrap rechazaba en al menos dos de las cuatro series del núcleo; la
# variable exógena (Etapa 5) solo podía añadirse a familias con soporte nativo.
COMPUERTA10 <- do.call(rbind, lapply(NUCLEO, function(s) {
  g <- BDS6[BDS6$Serie == s, ]
  data.frame(Serie = unname(ETIQ[s]), ID = CANONICO[[s]], p_Holm_dim2 = g$p_Holm[g$Dimension == 2],
             p_Holm_dim3 = g$p_Holm[g$Dimension == 3], Estado = paste(unique(g$Estado), collapse = ", "),
             Rechaza = any(g$Estado == "RECHAZA"))
}))
guardar_cuadro(COMPUERTA10, "cuadro_compuerta_bds_del_acta_01", decimales = 4)
NATIVO <- c("E01", "E02", "E03", "E04", "E05", "E06", "E07", "E08", "E13")
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  m <- MCS6$Modelo[MCS6$Serie == s & MCS6$Perdida == "QLIKE" & MCS6$MCS90]
  data.frame(Serie = unname(ETIQ[s]), Canonico = CANONICO[[s]], `Canónico con soporte nativo` = CANONICO[[s]] %in% NATIVO,
             `Tamaño MCS 90%` = length(m), Extensibles = paste(intersect(m, NATIVO), collapse = ", "), check.names = FALSE)
})), "cuadro_tamizado_de_la_etapa_5")

# --- Objeto de entrega a la Fase 2 -------------------------------------------------------------
ancho <- function(columna, series = NUCLEO) {
  w <- Reduce(function(a, b) merge(a, b, by = "Fecha"), lapply(series, function(s) {
    g <- HIST7[HIST7$Serie == s, c("Fecha", columna)]; names(g)[2] <- s; g }))
  w[order(w$Fecha), ]
}
ENTREGA <- list(
  especificacion = data.frame(Serie = SERIES_F1, ID = unname(CANONICO[SERIES_F1]), Especificacion = unname(NOMBRE_ID[CANONICO[SERIES_F1]]),
                              Distribucion = "t de Student sesgada estandarizada", Media = "constante",
                              Papel = ifelse(SERIES_F1 %in% NUCLEO, "Panel principal de la Fase 2", "Ilustrativa, fuera del panel principal")),
  volatilidad = list(h = ancho("h"), sigma = ancho("sigma"), log_sigma = ancho("log_sigma"), mu = ancho("mu")),
  residuos = list(z = ancho("z"), pit = ancho("u")),
  riesgo = list(es_evt_sup_1pc = ancho("ES_sup_0.01"), es_fhs_sup_1pc = ancho("ES_FHS_sup_0.01"),
                var_evt_sup_1pc = ancho("VaR_sup_0.01"), es_evt_inf_1pc = ancho("ES_inf_0.01"),
                diagnostico_paneles = DIAG_PANEL7, metodo_principal = "EVT", robustez = "FHS"),
  cny = HIST7[HIST7$Serie == "MXN_CNY", ],
  fuera_de_muestra = list(pronosticos_canonicos = CAN_OOS, var_es = VAR_OOS7, retrocontrastes = BACKTEST7),
  historia_completa = HIST7,
  naturaleza = c(fuera_de_muestra = "Pronósticos, VaR, ES y retrocontrastes con información hasta el día anterior.",
                 dentro_de_muestra = "Historia y paneles con la varianza del ajuste de muestra completa: descriptivos, no predictivos."))

# Verificaciones de identidad de la entrega
VER10 <- data.frame(
  Verificacion = c("Residuos de la historia = (r - mu) / sigma", "Residuos fuera de muestra = (r - mu) / sigma",
                   "log sigma = log(h) / 2 en el panel", "Paneles con las mismas fechas y sin huecos",
                   "Rendimientos de la historia iguales a los de la Fase 0", "PIT histórico en (0, 1)"),
  OK = c(max(abs(HIST7$z - (HIST7$r - HIST7$mu) / HIST7$sigma)) < 1e-8,
         max(abs(CAN_OOS$z - (CAN_OOS$r - CAN_OOS$mu) / CAN_OOS$sigma)) < 1e-8,
         max(abs(as.matrix(ENTREGA$volatilidad$log_sigma[NUCLEO]) - 0.5 * log(as.matrix(ENTREGA$volatilidad$h[NUCLEO])))) < 1e-8,
         identical(ENTREGA$volatilidad$log_sigma$Fecha, ENTREGA$riesgo$es_evt_sup_1pc$Fecha) &&
           !anyNA(ENTREGA$volatilidad$log_sigma[NUCLEO]) && !anyNA(ENTREGA$riesgo$es_evt_sup_1pc[NUCLEO]),
         all(vapply(SERIES_F1, function(s) {
           g <- HIST7[HIST7$Serie == s, ]; max(abs(g$r - ret[[s]][match(g$Fecha, as.Date(ret$fecha))])) < 1e-10
         }, logical(1))),
         all(ENTREGA$residuos$pit[NUCLEO] > 0 & ENTREGA$residuos$pit[NUCLEO] < 1)))
guardar_cuadro(VER10, "cuadro_verificaciones_de_la_entrega")
if (!all(VER10$OK)) warning("Alguna verificación de identidad de la entrega falló; revise el cuadro.")
ENTREGA$verificacion <- VER10
saveRDS(ENTREGA, here::here("data", "processed", "fase1", "entrega_fase1_a_fase2.rds"))
for (nm in c("log_sigma", "h")) guardar_procesado(ENTREGA$volatilidad[[nm]], paste0("fase1/panel_", nm))
guardar_procesado(ENTREGA$residuos$z, "fase1/panel_z")
guardar_procesado(ENTREGA$riesgo$es_evt_sup_1pc, "fase1/panel_es_evt_sup_1pc")
guardar_procesado(ENTREGA$riesgo$es_fhs_sup_1pc, "fase1/panel_es_fhs_sup_1pc")

# =============================================================================
# Tablas y figura del artículo 1 (Capítulo 3 de la tesis, donde la Tabla N es
# el Cuadro 3.N), en el orden del artículo (output/fase1/articulo_1/). La tabla
# 1 (fuentes) está en el README.
# =============================================================================
iniciar_fase("fase1/articulo_1", CFG)
p_asim <- function(s, id) asimetria$`p bilateral`[asimetria$Serie == ETIQ[[s]] & asimetria$ID == id]
dbic <- function(s, id) criterios2$dBIC_total[criterios2$Serie == s & criterios2$ID == id]
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) data.frame(
  Cruce = unname(ETIQ[s]), `Persistencia GARCH(1,1)` = PERSISTENCIA_E01[[s]],
  `dBIC GJR-GARCH` = dbic(s, "E05"), `p GJR` = p_asim(s, "E05"), `dBIC EGARCH` = dbic(s, "E06"), `p EGARCH` = p_asim(s, "E06"),
  `dBIC APARCH` = dbic(s, "E07"), `p APARCH` = p_asim(s, "E07"),
  `Clase APARCH` = AJ2[[paste(s, "E07")]]$clase, `Razón de varianzas EGARCH` = RAZON_VARIANZA_EGARCH[[s]],
  check.names = FALSE))), "tabla2_base_y_asimetria", decimales = 4)
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  d <- function(id) D_MEMORIA$d[D_MEMORIA$Serie == ETIQ[[s]] & D_MEMORIA$ID == id]
  f <- function(id) D_MEMORIA$`En la frontera superior`[D_MEMORIA$Serie == ETIQ[[s]] & D_MEMORIA$ID == id]
  data.frame(Cruce = unname(ETIQ[s]), `d FIGARCH` = d("E08"), `d FIAPARCH` = d("E14"), `d FIEGARCH` = d("E15"),
             `FIEGARCH en la cota` = f("E15"), check.names = FALSE)
})), "tabla3_memoria_larga", decimales = 3)
guardar_cuadro(data.frame(Cruce = ANATOMIA_E4$Serie, `Duración tranquila` = ANATOMIA_E4$`Duración tranquila`,
                          `Duración de estrés` = ANATOMIA_E4$`Duración de estrés`,
                          `Razón de escalas` = ANATOMIA_E4$`Razón de escalas`,
                          `Ocupación de estrés (%)` = ANATOMIA_E4$`Ocupación de estrés (%)`, check.names = FALSE),
               "tabla4_cambio_de_regimen", decimales = 3)
guardar_cuadro(data.frame(Cruce = SELECCION10$Serie, Modelo = SELECCION10$Modelo, `QLIKE base` = SELECCION10$`QLIKE E01`,
                          `QLIKE elegida` = SELECCION10$`QLIKE canónico`, `MCS 90%` = SELECCION10$`Tamaño MCS 90% (QLIKE)`,
                          `Valor p (DM, HAC 20, Holm)` = SELECCION10$`p Holm HAC 20`, check.names = FALSE),
               "tabla5_seleccion", decimales = 4)
guardar_cuadro(do.call(rbind, lapply(SERIES_F1, function(s) {
  b <- BACKTEST7[BACKTEST7$Serie == s & BACKTEST7$Cola == "Superior" & BACKTEST7$Nivel == 0.01, ]
  d <- VAR_OOS7[VAR_OOS7$Serie == s & VAR_OOS7$Cola == "Superior" & VAR_OOS7$Nivel == 0.01, ]
  data.frame(Cruce = unname(ETIQ[s]), `t sesgada` = b$Observadas[b$Metodo == "PAR"], FHS = b$Observadas[b$Metodo == "FHS"],
             EVT = b$Observadas[b$Metodo == "EVT"], `ES medio t` = mean(d$ES_PAR), `ES medio EVT` = mean(d$ES_EVT),
             Fechas = nrow(d), check.names = FALSE)
})), "tabla6_colas", decimales = 3)
guardar_cuadro(ECO10[, c("Serie", "Sigma mediana", "Sigma máxima", "ES mediano", "ES máximo")], "tabla7_economia",
               decimales = 3)
guardar_figura(ggplot(etq(mag), aes(Grupo, Diferencial_E01, fill = Grupo)) +
                 geom_hline(yintercept = 0, colour = "grey60") + geom_col(width = 0.65, show.legend = FALSE) +
                 facet_wrap(~ Serie, nrow = 1) + scale_fill_manual(values = c("#9DB2BF", "#526D82", "#1B3A5C")) +
                 labs(x = NULL, y = "Diferencia acumulada de QLIKE frente a GARCH(1,1)"),
               "figura1_qlike_por_magnitud", alto = 3.6)
