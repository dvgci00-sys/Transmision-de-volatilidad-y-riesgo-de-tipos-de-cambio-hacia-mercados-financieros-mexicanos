# =============================================================================
# Fase 2 | Datos de los mercados mexicanos sobre el calendario común
#
# Funciones de la Etapa 2.0: rendimiento del Bono M con la corrección del
# calendario de cupón, TIIE a 28 días en fecha de determinación, cambios
# efectivos de la tasa objetivo, asignación del VIX, calendarios comunes,
# sistemas de cambios y alineación de los paneles cambiarios de la Fase 1.
# =============================================================================

# Tasa objetivo del Banco de México (SF61745, cuadro CF101). La serie comienza
# años después que el resto del archivo; si las filas con que readxl infiere el
# tipo solo contienen N/E, la columna se lee como lógica y los niveles se
# pierden o se convierten en 1. Por eso se lee siempre como texto (en la tesis,
# la "lectura textual de respaldo").
leer_tasa_objetivo <- function(d) {
  ruta <- ruta_dato(d$archivo)
  columnas <- names(suppressMessages(readxl::read_excel(ruta, range = d$rango_respaldo, n_max = 0, col_types = "text")))
  z <- suppressMessages(readxl::read_excel(ruta, range = d$rango_respaldo, na = VALORES_FALTANTES,
                                           col_types = c("date", rep("text", length(columnas) - 1L))))
  if (!all(c("Fecha", d$serie) %in% names(z)))
    stop("Identificadores ausentes en ", d$archivo, ": Fecha o ", d$serie, call. = FALSE)
  out <- data.frame(Fecha = fecha_segura(z[["Fecha"]]), Tasa_objetivo = numero_sie(z[[d$serie]]))
  out <- out[!is.na(out$Fecha), , drop = FALSE]
  out[order(out$Fecha), , drop = FALSE]
}

# --- Bono M -----------------------------------------------------------------------

# Rendimiento al vencimiento con la corrección de la Fase 2. Además de los
# reemplazos del título de referencia (preparar_bono()), marca los niveles con
# cupón espurio: el SIE registra interés devengado nulo con 1 día sobre el
# múltiplo de 182 días por vencer, de modo que el precio sucio no incluye el
# cupón y el rendimiento calculado es incorrecto. Esos niveles quedan en NA.
preparar_bono_fase2 <- function(bono) {
  bono <- bono[is.finite(bono$Plazo) & is.finite(bono$Precio_Limpio) & is.finite(bono$Precio_Sucio) &
                 is.finite(bono$Cupon) & bono$Precio_Limpio > 0 & bono$Precio_Sucio > 0 & bono$Plazo > 0, ,
               drop = FALSE]
  bono <- preparar_bono(bono)
  names(bono)[names(bono) == "YTM"] <- "YTM_crudo"
  bono$Interes_Devengado <- bono$Precio_Sucio - bono$Precio_Limpio
  bono$Modulo_182 <- bono$Plazo %% 182
  bono$Fecha_vencimiento_implicita <- bono$Fecha + bono$Plazo
  bono$Anomalia_cupon <- abs(bono$Interes_Devengado) < 1e-8 & abs(bono$Modulo_182 - 1) < 1e-8
  bono$YTM_f2 <- bono$YTM_crudo
  bono$YTM_f2[bono$Anomalia_cupon] <- NA_real_
  rownames(bono) <- NULL
  bono
}

# Precio sucio con la convención del Banco de México (para el ejemplo oficial)
precio_sucio_bono <- function(y_decimal, plazo, cupon_pct) {
  N <- max(1L, as.integer(ceiling(plazo / 182)))
  d <- plazo - (N - seq_len(N)) * 182
  z <- 1 + y_decimal * 182 / 360
  sum(cupon_pct * 182 / 360 * z^(-d / 182)) + 100 * z^(-plazo / 182)
}

# --- TIIE a 28 días -----------------------------------------------------------------

# Enmienda E02. El SIE fecha la TIIE un día hábil bancario después de la
# información que contiene: en la fecha efectiva de un cambio de la tasa
# objetivo la serie no se mueve y en la observación siguiente sí. Cada valor se
# lleva a la observación anterior de la propia serie (fecha de determinación)
# antes de intersecar con la H.10; la última observación de la fuente se
# pierde. El cambio del día del puente metodológico queda en NA.
refechar_tiie <- function(tiie, fecha_puente, fin_cotizaciones) {
  sie <- tiie[is.finite(tiie$TIIE28), c("Fecha", "TIIE28")]
  sie <- sie[order(sie$Fecha), ]
  rownames(sie) <- NULL
  sie$D_TIIE_pb_crudo <- c(NA_real_, 100 * diff(sie$TIIE28))
  valida <- data.frame(Fecha = sie$Fecha[-nrow(sie)], TIIE28 = sie$TIIE28[-1L], Fecha_SIE = sie$Fecha[-1L])
  valida$D_TIIE_pb_crudo <- c(NA_real_, 100 * diff(valida$TIIE28))
  valida$D_TIIE_pb_f2 <- valida$D_TIIE_pb_crudo
  valida$D_TIIE_pb_f2[valida$Fecha == fecha_puente] <- NA_real_
  valida$Regimen_TIIE <- ifelse(valida$Fecha <= fin_cotizaciones, "Cotizaciones bancarias",
                                "Metodología posterior a 2024")
  list(sie = sie, valida = valida)
}

# Desviación y proporción de ceros del cambio diario de la TIIE por régimen
regimenes_tiie <- function(serie, fecha_puente, fin_cotizaciones) {
  resumen <- function(g, periodo) {
    x <- g$D_TIIE_pb_crudo[is.finite(g$D_TIIE_pb_crudo)]
    x_sin <- g$D_TIIE_pb_crudo[is.finite(g$D_TIIE_pb_crudo) & g$Fecha != fecha_puente]
    data.frame(Periodo = periodo, N = length(x), Desviacion_pb = stats::sd(x),
               Desviacion_sin_puente_pb = stats::sd(x_sin), Porcentaje_ceros = 100 * mean(abs(x) < 1e-10))
  }
  rbind(resumen(serie[serie$Fecha <= fin_cotizaciones, ], paste("Hasta", fin_cotizaciones)),
        resumen(serie[serie$Fecha >= fecha_puente, ], paste("Desde", fecha_puente)))
}

ceros_anuales_tiie <- function(serie, anios = c(2006, 2007, 2024, 2025, 2026)) {
  do.call(rbind, lapply(anios, function(a) {
    g <- serie[format(serie$Fecha, "%Y") == as.character(a) & is.finite(serie$D_TIIE_pb_crudo), ]
    data.frame(Anio = a, N = nrow(g), Porcentaje_ceros = 100 * mean(abs(g$D_TIIE_pb_crudo) < 1e-10))
  }))
}

# Cambios efectivos de la tasa objetivo (puntos base)
cambios_tasa_objetivo <- function(objetivo) {
  o <- objetivo[is.finite(objetivo$Tasa_objetivo), c("Fecha", "Tasa_objetivo")]
  o <- o[order(o$Fecha), ]
  o$Cambio_objetivo_pb <- c(NA_real_, 100 * diff(o$Tasa_objetivo))
  list(niveles = o, cambios = o[is.finite(o$Cambio_objetivo_pb) & abs(o$Cambio_objetivo_pb) > 1e-8, , drop = FALSE])
}

# Cada cambio se asigna a la ventana de rendimiento que lo contiene, (t - 1, t],
# sobre el calendario dado; un cambio vigente en una fecha eliminada del
# calendario queda en el rendimiento de varios pasos siguiente.
asignar_eventos <- function(fechas_cal, eventos) {
  fechas_cal <- sort(fechas_cal)
  pos <- findInterval(as.numeric(eventos) - 1e-6, as.numeric(fechas_cal)) + 1L
  pos[pos > length(fechas_cal) | eventos <= fechas_cal[1]] <- NA_integer_
  fechas_cal[pos]
}

# Fracción de la varianza (centrada) de una serie que cae en ventanas con un
# cambio efectivo de la tasa objetivo
fraccion_varianza_politica <- function(base, variable, nombre, desde, hasta, fechas_evento) {
  ok <- is.finite(base[[variable]]) & base$Fecha >= desde & base$Fecha <= hasta
  x <- base[[variable]][ok]
  en_evento <- base$Fecha[ok] %in% fechas_evento
  xc <- x - mean(x)
  data.frame(Serie = nombre, Desde = desde, Hasta = hasta, N = length(x), Ventanas_con_cambio = sum(en_evento),
             Fraccion_de_dias = mean(en_evento),
             Fraccion_de_varianza = if (length(x) > 1L && sum(xc^2) > 0) sum(xc[en_evento]^2) / sum(xc^2) else NA_real_)
}

# --- Calendario y bases -------------------------------------------------------------

# intersect() pierde la clase Date en algunas versiones de R
interseccion_fechas <- function(...)
  sort(as.Date(Reduce(intersect, lapply(list(...), function(f) as.numeric(as.Date(f)))), origin = "1970-01-01"))

# Nivel relativo de un cruce reconstruido con los rendimientos de la Fase 1
# sobre el calendario maestro de la H.10 (la primera fecha vale 1).
nivel_relativo_fx <- function(historia, serie, calendario) {
  g <- historia[historia$Serie == serie, c("Fecha", "r")]
  r <- g$r[match(calendario, g$Fecha)]
  if (any(is.na(r) & seq_along(r) > 1L)) stop("Hay rendimientos interiores faltantes en ", serie, call. = FALSE)
  r[is.na(r)] <- 0
  data.frame(Fecha = calendario, Nivel_relativo = exp(cumsum(r / 100)))
}

# Último cierre del VIX estrictamente anterior a la apertura de cada ventana
asignar_vix <- function(fechas, vix) {
  v <- vix[is.finite(vix$VIX) & vix$VIX > 0, ]
  v <- v[order(v$Fecha), ]
  apertura <- c(as.Date(NA_character_), utils::head(fechas, -1L))
  ind <- findInterval(as.numeric(apertura) - 1e-6, as.numeric(v$Fecha))
  ind[is.na(apertura) | ind < 1L] <- NA_integer_
  fv <- as.Date(rep(NA_real_, length(fechas)), origin = "1970-01-01")
  vv <- rep(NA_real_, length(fechas))
  ok <- !is.na(ind)
  fv[ok] <- v$Fecha[ind[ok]]
  vv[ok] <- v$VIX[ind[ok]]
  data.frame(Fecha = fechas, Fecha_VIX = fv, VIX = vv, Log_VIX = log(vv), Rezago_VIX_dias = as.integer(fechas - fv))
}

# Base de la Fase 2 sobre un conjunto de fechas: rendimientos cambiarios (de
# varios días cuando el calendario mexicano salta fechas de la H.10), IPC, TIIE
# en fecha de determinación, cambio del rendimiento del Bono M con las dos
# correcciones, horizonte múltiple y VIX.
construir_base_fase2 <- function(fechas, insumos, fx, fecha_puente, fin_s1) {
  fechas <- sort(unique(fechas))
  d <- data.frame(Fecha = fechas)
  for (s in fx) {
    lev <- insumos$niveles_fx[[s]]$Nivel_relativo[match(fechas, insumos$niveles_fx[[s]]$Fecha)]
    d[[paste0("Nivel_rel_", s)]] <- lev
    d[[paste0("R_", s)]] <- c(NA_real_, 100 * diff(log(lev)))
  }
  d$IPC <- insumos$ipc$IPC[match(fechas, insumos$ipc$Fecha)]
  d$TIIE28 <- insumos$tiie$valida$TIIE28[match(fechas, insumos$tiie$valida$Fecha)]
  d$TIIE28_fecha_SIE <- insumos$tiie$sie$TIIE28[match(fechas, insumos$tiie$sie$Fecha)]
  kb <- match(fechas, insumos$bono$Fecha)
  d$Plazo_Bono <- insumos$bono$Plazo[kb]
  d$ID_referencia_Bono <- insumos$bono$ID_referencia[kb]
  d$YTM_crudo <- insumos$bono$YTM_crudo[kb]
  d$YTM_f2 <- insumos$bono$YTM_f2[kb]
  d$Anomalia_cupon <- insumos$bono$Anomalia_cupon[kb]
  d$R_IPC <- c(NA_real_, 100 * diff(log(d$IPC)))
  d$D_TIIE_pb_crudo <- c(NA_real_, 100 * diff(d$TIIE28))
  d$D_TIIE_pb_f2 <- d$D_TIIE_pb_crudo
  d$D_TIIE_pb_f2[d$Fecha == fecha_puente] <- NA_real_
  # TIIE con la fecha del SIE: solo para comparar con la Enmienda E02
  d$D_TIIE_pb_SIE_v15 <- c(NA_real_, 100 * diff(d$TIIE28_fecha_SIE))
  d$D_TIIE_pb_SIE_v15[d$Fecha == fecha_puente] <- NA_real_
  d$Regimen_TIIE <- ifelse(d$Fecha <= fin_s1, "Cotizaciones bancarias", "Metodología posterior a 2024")
  d$D_YTM_pb_sin_filtros <- c(NA_real_, 100 * diff(d$YTM_crudo))
  d$D_YTM_pb_crudo <- d$D_YTM_pb_sin_filtros
  cambia_ref <- c(FALSE, diff(d$ID_referencia_Bono) != 0L)
  d$Cambio_referencia_Bono <- cambia_ref
  d$D_YTM_pb_crudo[cambia_ref] <- NA_real_
  d$D_YTM_pb_f2 <- c(NA_real_, 100 * diff(d$YTM_f2))
  d$D_YTM_pb_f2[cambia_ref] <- NA_real_
  d$Cambio_excluido_cupon <- is.finite(d$D_YTM_pb_crudo) & !is.finite(d$D_YTM_pb_f2)
  pos <- match(fechas, insumos$maestro)
  d$Pasos_maestro <- c(NA_integer_, diff(pos))
  d$Horizonte_multiple <- !is.na(d$Pasos_maestro) & d$Pasos_maestro > 1L
  vx <- asignar_vix(fechas, insumos$vix)
  d[c("Fecha_VIX", "VIX", "Log_VIX", "Rezago_VIX_dias")] <- vx[c("Fecha_VIX", "VIX", "Log_VIX", "Rezago_VIX_dias")]
  d
}

recortar_s1 <- function(d, fin_s1) {
  d <- d[d$Fecha <= fin_s1, , drop = FALSE]
  rownames(d) <- NULL
  d
}

# Sistema de cambios. Alineación A: rendimiento cambiario del mismo día;
# alineación B: el del día hábil siguiente (se adelanta sobre el calendario
# común completo, de modo que el último día de S1 conserva el rendimiento
# cambiario del día siguiente).
armar_sistema <- function(base, fx, alineacion = c("A", "B"), sin_tiie = FALSE) {
  alineacion <- match.arg(alineacion)
  adelantar <- function(v) if (alineacion == "B") c(v[-1L], v[NA_integer_]) else v
  m <- base[paste0("R_", fx)]
  m[] <- lapply(m, adelantar)
  names(m) <- fx
  nodos <- c(fx, "IPC", if (!sin_tiie) "TIIE", "Bono_M")
  out <- data.frame(Fecha = base$Fecha, Fecha_FX = adelantar(base$Fecha), m,
                    IPC = base$R_IPC, TIIE = base$D_TIIE_pb_f2, Bono_M = base$D_YTM_pb_f2,
                    Horizonte_multiple = base$Horizonte_multiple,
                    Horizonte_multiple_FX = adelantar(base$Horizonte_multiple),
                    Regimen_TIIE = base$Regimen_TIIE, stringsAsFactors = FALSE, check.names = FALSE)
  out <- out[stats::complete.cases(out[nodos]),
             c("Fecha", "Fecha_FX", nodos, "Horizonte_multiple", "Horizonte_multiple_FX", "Regimen_TIIE"), drop = FALSE]
  rownames(out) <- NULL
  out
}

# Panel cambiario de la Fase 1 (log sigma, ES o residuos) sobre un calendario,
# con la alineación A o B
alinear_panel_fx <- function(panel, fechas, fx, alineacion = c("A", "B")) {
  alineacion <- match.arg(alineacion)
  panel$Fecha <- as.Date(panel$Fecha)
  adelantar <- function(v) if (alineacion == "B") c(v[-1L], v[NA_integer_]) else v
  out <- data.frame(Fecha = fechas, Fecha_FX = adelantar(fechas))
  for (s in fx) out[[s]] <- adelantar(panel[[s]][match(fechas, panel$Fecha)])
  completo <- stats::complete.cases(out[fx])
  out <- out[completo, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "descartadas") <- sum(!completo)
  out
}

# Momentos del cambio diario (puntos base) para el cuadro superseder del Bono M
momentos_cambio <- function(x, etiqueta) {
  x <- x[is.finite(x)]
  m <- mean(x); m2 <- mean((x - m)^2)
  data.frame(Construccion = etiqueta, N = length(x), Media_pb = m, Desviacion_pb = stats::sd(x),
             Asimetria = mean((x - m)^3) / m2^(3 / 2), Curtosis_Pearson = mean((x - m)^4) / m2^2,
             Minimo_pb = min(x), Maximo_pb = max(x))
}

# Partición fuera de muestra de la Fase 1 sobre el calendario común de los
# cuatro cruces: estimación hasta el corte y bloques consecutivos de 'cada'
# observaciones después (83 bloques, 1 655 fechas)
calendario_oos_fase2 <- function(historia, fx, corte, cada) {
  h <- historia[historia$Serie %in% fx & is.finite(historia$r), ]
  comunes <- sort(as.Date(Reduce(intersect, lapply(split(h$Fecha, h$Serie), as.numeric)), origin = "1970-01-01"))
  oos <- comunes[comunes > as.Date(corte)]
  list(fechas_comunes = comunes,
       calendario = data.frame(Fecha = oos, Bloque = as.integer(ceiling(seq_along(oos) / cada))))
}
