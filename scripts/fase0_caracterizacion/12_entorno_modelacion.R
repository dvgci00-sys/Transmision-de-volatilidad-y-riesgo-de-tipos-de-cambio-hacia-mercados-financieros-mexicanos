# =============================================================================
# Fase 0 | 12. Entorno de modelación: VIX y mercados financieros mexicanos
#
# Variable global predeterminada (VIX) y mercados del sistema de transmisión:
# S&P/BMV IPC, TIIE a 28 días y Bono M de referencia de 7 a 10 años. Construye
# el calendario maestro (H.10), las muestras núcleo (IPC y TIIE) y ampliada
# (agrega el Bono M) y caracteriza las series de trabajo. Cuadros 51 a 63 y
# figura 11. Las muestras se guardan en data/processed/ para la Fase 2.
#
# Alineación del VIX: el rendimiento r_t va del mediodía de Nueva York de la
# fecha maestra anterior al de t, de modo que se usa el último cierre del VIX
# estrictamente anterior a la apertura de esa ventana (en un calendario regular,
# t-2). El regresor no se centra ni se escala aquí para no filtrar información.
# =============================================================================

FECHA_INI <- as.Date(CFG$muestra$inicio)
FECHA_FIN <- as.Date(CFG$muestra$fin)
FECHA_TIIE <- as.Date(CFG$fase0$cambio_metodologia_tiie)

# --- Carga y rendimiento al vencimiento del Bono M ------------------------------
entorno    <- leer_entorno(CFG)
vix        <- entorno$vix
ipc        <- entorno$ipc
tiie       <- entorno$tiie
bono_crudo <- entorno$bono          # sin filtrar, para la auditoría de cobertura
bono       <- preparar_bono(bono_crudo)

# --- Calendario maestro y muestras ----------------------------------------------
maestro <- sort(niv$fecha[niv$fecha >= FECHA_INI & niv$fecha <= FECHA_FIN])

dias_ipc  <- ipc$Fecha[is.finite(ipc$IPC)]
dias_tiie <- tiie$Fecha[is.finite(tiie$TIIE28)]
dias_bono <- bono$Fecha[is.finite(bono$YTM)]
dias_mx   <- dias_ipc[dias_ipc %in% dias_tiie]

vix_ok <- vix[is.finite(vix$VIX) & vix$VIX > 0, ]
vix_ok <- vix_ok[order(vix_ok$Fecha), ]

fechas_nucleo   <- maestro[maestro %in% dias_mx]
fechas_ampliada <- fechas_nucleo[fechas_nucleo %in% dias_bono]

vars_nucleo   <- c(paste0("R_", PANEL_FX), "R_IPC", "D_TIIE_pb", "Log_VIX")
vars_ampliada <- c(vars_nucleo, "D_YTM_pb")

nucleo   <- construir_muestra(fechas_nucleo, niv, PANEL_FX, ipc, tiie, vix_ok, maestro,
                              fecha_cambio_tiie = FECHA_TIIE)
ampliada <- construir_muestra(fechas_ampliada, niv, PANEL_FX, ipc, tiie, vix_ok, maestro,
                              bono = bono, fecha_cambio_tiie = FECHA_TIIE)

nucleo_modelo   <- nucleo[stats::complete.cases(nucleo[, vars_nucleo]), ]
ampliada_modelo <- ampliada[stats::complete.cases(ampliada[, vars_ampliada]), ]

# --- Cuadro 51. Auditoría de cobertura de las series del entorno ---------------
audita_serie <- function(z, variable, nombre) {
  x  <- z[[variable]]
  ok <- is.finite(x)
  f  <- sort(unique(z$Fecha[ok]))
  data.frame(
    Serie = nombre,
    `Filas fechadas` = nrow(z),
    `Observaciones válidas` = sum(ok),
    `Filas en fin de semana` = sum(as.POSIXlt(z$Fecha)$wday %in% c(0, 6)),
    `Faltantes en día hábil` = sum(!ok & as.POSIXlt(z$Fecha)$wday %in% 1:5),
    Duplicados = sum(duplicated(z$Fecha)),
    Inicio = if (length(f)) format(min(f)) else "",
    Fin    = if (length(f)) format(max(f)) else "",
    check.names = FALSE)
}
auditoria_entorno <- rbind(
  audita_serie(vix,  "VIX",           "VIXCLS"),
  audita_serie(ipc,  "IPC",           "S&P/BMV IPC cierre"),
  audita_serie(tiie, "TIIE28",        "TIIE a 28 días"),
  audita_serie(bono_crudo, "Precio_Limpio", "Bono M 7–10 años"))
guardar_cuadro(auditoria_entorno, "cuadro51_auditoria_entorno")

# --- Cuadro 52. Conciliación de los tres calendarios ----------------------------
conc <- data.frame(
  Concepto = c(
    "Fechas del calendario maestro (H.10) en el horizonte",
    "Fechas maestras sin observación del IPC o de la TIIE (feriados de México)",
    "Fechas de la muestra núcleo",
    "Fechas de la muestra ampliada (exige Bono M)",
    "Días hábiles mexicanos fuera del calendario maestro (feriados de EE. UU.)",
    "Rendimientos que abarcan más de un paso del calendario maestro (núcleo)",
    "Rezago mediano del VIX respecto de la fecha de observación (días naturales)",
    "Rezago máximo del VIX (días naturales)"),
  Valor = c(
    format(length(maestro), big.mark = ","),
    format(length(maestro) - length(fechas_nucleo), big.mark = ","),
    format(nrow(nucleo_modelo), big.mark = ","),
    format(nrow(ampliada_modelo), big.mark = ","),
    format(sum(dias_mx >= FECHA_INI & dias_mx <= FECHA_FIN &
                 !(dias_mx %in% maestro)), big.mark = ","),
    format(sum(nucleo_modelo$Multidia), big.mark = ","),
    format(stats::median(nucleo_modelo$Rezago_VIX_dias, na.rm = TRUE)),
    format(max(nucleo_modelo$Rezago_VIX_dias, na.rm = TRUE))),
  stringsAsFactors = FALSE)
guardar_cuadro(conc, "cuadro52_conciliacion_calendarios")

# --- Cuadros 53 y 54. Horizonte de los rendimientos y rezago del VIX ------------
salto_tab <- as.data.frame(table(nucleo_modelo$Salto_maestro), responseName = "Rendimientos")
names(salto_tab) <- c("Pasos del calendario maestro", "Rendimientos")
salto_tab$`Participación (%)` <- 100 * salto_tab$Rendimientos / sum(salto_tab$Rendimientos)
guardar_cuadro(salto_tab, "cuadro53_horizonte_rendimientos_nucleo")

rez_tab <- as.data.frame(table(nucleo_modelo$Rezago_VIX_dias), responseName = "Observaciones")
names(rez_tab) <- c("Rezago del VIX (días naturales)", "Observaciones")
rez_tab$`Participación (%)` <- 100 * rez_tab$Observaciones / sum(rez_tab$Observaciones)
guardar_cuadro(rez_tab, "cuadro54_rezago_vix")

# --- Cuadro 55. Reemplazos del Bono M de referencia -----------------------------
# El cambio de tasa que conecta dos referencias distintas se declara faltante
roll_tab <- bono[bono$Cambio_referencia,
                 c("Fecha", "Plazo", "Cupon", "Precio_Limpio", "YTM")]
names(roll_tab) <- c("Fecha del reemplazo", "Nuevo plazo (días)", "Nuevo cupón (%)",
                     "Nuevo precio limpio", "Nuevo rendimiento (%)")
roll_tab$`Fecha del reemplazo` <- format(roll_tab$`Fecha del reemplazo`)
guardar_cuadro(roll_tab, "cuadro55_reemplazos_bono_m")

# --- Cuadro 56. Duración decreciente y rendimiento de precio --------------------
# La sensibilidad implícita aproxima la duración modificada; su variación entre
# cuartiles es el artefacto que elimina trabajar con el rendimiento al vencimiento.
mm <- bono[is.finite(bono$Plazo), ]
mm$R_Precio <- c(NA_real_, 100 * diff(log(mm$Precio_Limpio)))
mm$D_YTM_pb <- c(NA_real_, 100 * diff(mm$YTM))
mm$R_Precio[mm$Cambio_referencia] <- NA_real_
mm$D_YTM_pb[mm$Cambio_referencia] <- NA_real_
mm <- mm[is.finite(mm$R_Precio) & is.finite(mm$D_YTM_pb), ]

cortes_plazo <- stats::quantile(mm$Plazo, probs = seq(0, 1, 0.25))
grp <- cut(mm$Plazo, breaks = cortes_plazo, include.lowest = TRUE,
           labels = c("Q1 (más corto)", "Q2", "Q3", "Q4 (más largo)"))

dur_tab <- do.call(rbind, lapply(levels(grp), function(g) {
  z <- mm[which(grp == g), ]
  data.frame(
    `Cuartil de plazo residual` = g,
    n = nrow(z),
    `Plazo medio (años)` = mean(z$Plazo) / 365.25,
    `D.E. del precio (%)` = sd(z$R_Precio),
    `D.E. de la tasa (pb)` = sd(z$D_YTM_pb),
    `Sensibilidad implícita (años)` = 100 * sd(z$R_Precio) / sd(z$D_YTM_pb),
    check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(dur_tab, "cuadro56_duracion_bono_m")

# --- Cuadro 57. Estadísticos descriptivos de las series de trabajo --------------
# Curtosis de Pearson (no en exceso); cada serie en la muestra donde se estimará
resume_serie <- function(x, nombre, unidad) {
  x <- as.numeric(x[is.finite(x)])
  data.frame(Serie = nombre, Unidad = unidad, N = length(x),
             Media = mean(x), `D.E.` = sd(x),
             `Asimetría` = moments::skewness(x),
             Curtosis = moments::kurtosis(x),
             `Mínimo` = min(x), `Máximo` = max(x),
             `Ceros (%)` = 100 * mean(x == 0),
             check.names = FALSE, row.names = NULL)
}

series_trabajo <- list(
  `log(VIX) predeterminado`   = nucleo_modelo$Log_VIX,
  `Rendimiento del IPC`       = nucleo_modelo$R_IPC,
  `Cambio de la TIIE`         = nucleo_modelo$D_TIIE_pb,
  `Cambio de tasa del Bono M` = ampliada_modelo$D_YTM_pb)
unidades <- c("log índice", "% diario", "puntos base", "puntos base")

desc_entorno <- do.call(rbind, Map(function(nm, u)
  resume_serie(series_trabajo[[nm]], nm, u), names(series_trabajo), unidades))
guardar_cuadro(desc_entorno, "cuadro57_descriptivos_series_de_trabajo")

# --- Cuadro 58. TIIE antes y después del cambio metodológico de 2025 -----------
resume_tiie <- function(z, etiqueta) {
  x <- z$D_TIIE_pb[is.finite(z$D_TIIE_pb)]
  data.frame(`Metodología` = etiqueta, N = length(x),
             Media = mean(x), `D.E.` = sd(x),
             `Ceros (%)` = 100 * mean(x == 0),
             `P1 (pb)`  = unname(stats::quantile(x, 0.01)),
             `P99 (pb)` = unname(stats::quantile(x, 0.99)),
             check.names = FALSE, row.names = NULL)
}
tiie_metodo_tab <- rbind(
  resume_tiie(nucleo_modelo[nucleo_modelo$Fecha <  FECHA_TIIE, ],
              "Cotizaciones bancarias; hasta 2024"),
  resume_tiie(nucleo_modelo[nucleo_modelo$Fecha >= FECHA_TIIE, ],
              "Hechos de mercado; desde 2025"))
guardar_cuadro(tiie_metodo_tab, "cuadro58_tiie_cambio_metodologico")

# --- Cuadro 59. Raíz unitaria sobre las series de trabajo -----------------------
ru_entorno <- do.call(rbind, lapply(names(series_trabajo), function(nm)
  cbind(Serie = nm, prueba_ru(series_trabajo[[nm]], "rendimiento"))))
ru_entorno$Conclusion <- with(ru_entorno,
  ifelse(ADF < ADF_5 & PP < PP_5 & KPSS < KPSS_5, "I(0)",
  ifelse(ADF > ADF_5 & PP > PP_5 & KPSS > KPSS_5, "I(1)", "Ambigua")))
names(ru_entorno) <- c("Serie", "ADF", "ADF 5%", "PP", "PP 5%",
                       "KPSS", "KPSS 5%", "Conclusión")
guardar_cuadro(ru_entorno, "cuadro59_raiz_unitaria_series_de_trabajo")

# --- Cuadros 60 y 61. Memoria larga en las series con verdicto ambiguo ---------
ambiguas <- ru_entorno$Serie[ru_entorno$`Conclusión` == "Ambigua"]
if (length(ambiguas) == 0L) ambiguas <- names(series_trabajo)[1]

gph_entorno <- do.call(rbind, lapply(ambiguas, function(nm)
  cbind(Serie = nm, gph_multi(as.numeric(stats::na.omit(series_trabajo[[nm]]))))))
guardar_cuadro(gph_entorno, "cuadro60_memoria_gph_series_ambiguas")

lo_entorno <- do.call(rbind, lapply(ambiguas, function(nm)
  cbind(Serie = nm, lo_rs(as.numeric(stats::na.omit(series_trabajo[[nm]]))))))
names(lo_entorno) <- c("Serie", "Estadístico V", "Ancho q", "Decisión al 5%")
guardar_cuadro(lo_entorno, "cuadro61_memoria_lo_series_ambiguas")

# --- Cuadro 62. Dependencia en la media y efectos ARCH de los mercados ----------
# Filtro AR por BIC entre los órdenes 0 y 5. El VIX se excluye porque es un
# regresor predeterminado y no una ecuación del sistema.
mercados <- names(series_trabajo)[-1]
diag_entorno <- do.call(rbind, lapply(mercados, function(nm) {
  f <- filtra_ar_bic(series_trabajo[[nm]])
  e <- f$residuos
  lb <- lb_robusto(e, lags = 10)
  data.frame(
    Serie = nm,
    `AR seleccionado` = f$p,
    `Q robusto (10)` = lb$Q_robusto,
    `p de Q robusto` = lb$p_valor,
    `ARCH-LM p (5)`  = FinTS::ArchTest(e, lags = 5)$p.value,
    `ARCH-LM p (10)` = FinTS::ArchTest(e, lags = 10)$p.value,
    check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(diag_entorno, "cuadro62_media_y_arch_mercados")

# --- Figura 11. Series de trabajo del entorno -----------------------------------
trabajo_entorno <- rbind(
  data.frame(Fecha = nucleo_modelo$Fecha, Serie = "log(VIX) predeterminado",
             Valor = nucleo_modelo$Log_VIX),
  data.frame(Fecha = nucleo_modelo$Fecha, Serie = "Rendimiento del IPC (%)",
             Valor = nucleo_modelo$R_IPC),
  data.frame(Fecha = nucleo_modelo$Fecha, Serie = "Cambio de la TIIE (pb)",
             Valor = nucleo_modelo$D_TIIE_pb),
  data.frame(Fecha = ampliada_modelo$Fecha, Serie = "Cambio de tasa del Bono M (pb)",
             Valor = ampliada_modelo$D_YTM_pb))
trabajo_entorno$Serie <- factor(trabajo_entorno$Serie, levels = c(
  "log(VIX) predeterminado", "Rendimiento del IPC (%)",
  "Cambio de la TIIE (pb)", "Cambio de tasa del Bono M (pb)"))

fig_entorno <- ggplot(trabajo_entorno, aes(Fecha, Valor, colour = Serie)) +
  geom_line(linewidth = 0.3, show.legend = FALSE, na.rm = TRUE) +
  scale_colour_manual(values = c(
    "log(VIX) predeterminado" = "#7A5195",
    "Rendimiento del IPC (%)" = "#005A9C",
    "Cambio de la TIIE (pb)" = "#D55E00",
    "Cambio de tasa del Bono M (pb)" = "#009E73")) +
  facet_wrap(~ Serie, scales = "free_y", ncol = 2) +
  geom_hline(yintercept = 0, colour = "#526D82", linewidth = 0.25) +
  labs(x = NULL, y = NULL)
guardar_figura(fig_entorno, "figura11_series_de_trabajo_entorno", alto = 6)

# --- Cuadro 63. Muestras de estimación y dimensión del sistema -----------------
# El VIX es regresor de las ecuaciones marginales; no cuenta como serie endógena
dimension_tab <- data.frame(
  Muestra = c("Núcleo", "Ampliada"),
  Inicio  = c(format(min(nucleo_modelo$Fecha)), format(min(ampliada_modelo$Fecha))),
  Fin     = c(format(max(nucleo_modelo$Fecha)), format(max(ampliada_modelo$Fecha))),
  Observaciones = c(nrow(nucleo_modelo), nrow(ampliada_modelo)),
  `Series endógenas` = c(length(PANEL_FX) + 2L, length(PANEL_FX) + 3L),
  `Correlaciones bilaterales` = c(
    choose(length(PANEL_FX) + 2L, 2), choose(length(PANEL_FX) + 3L, 2)),
  `Mercados mexicanos` = c("IPC y TIIE 28", "IPC, TIIE 28 y Bono M"),
  check.names = FALSE)
guardar_cuadro(dimension_tab, "cuadro63_muestras_de_estimacion")

# Muestras que hereda la Fase 2 (no se versionan)
guardar_procesado(nucleo_modelo,   "muestra_nucleo")
guardar_procesado(ampliada_modelo, "muestra_ampliada")
