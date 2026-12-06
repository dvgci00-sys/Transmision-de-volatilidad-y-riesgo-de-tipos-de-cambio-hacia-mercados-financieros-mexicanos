# =============================================================================
# Fase 2 | Etapa 2.0. Infraestructura, alineación y protocolo
#
# Construye sobre un calendario común las variables de los mercados mexicanos
# (IPC, TIIE a 28 días y Bono M de 7 a 10 años), corrige dos anomalías de los
# datos (los rendimientos del Bono M con cupón espurio y el fechado de la
# TIIE), arma los sistemas de cambios con las alineaciones A y B, alinea los
# paneles cambiarios de la Fase 1 y valida por simulación la descomposición
# generalizada de la varianza antes de estimar cualquier conectividad.
# Ningún resultado de transmisión se estima en esta etapa.
# =============================================================================

iniciar_fase("fase2/etapa2_0_infraestructura", CFG)
F2 <- CFG$fase2
FX <- unlist(F2$nodos_fx)
NODOS_7 <- c(FX, "IPC", "TIIE", "Bono_M")
NODOS_6 <- setdiff(NODOS_7, "TIIE")
FECHA_FIN <- as.Date(CFG$muestra$fin)
FIN_S1 <- as.Date(F2$fin_s1)
PUENTE <- as.Date(F2$puente_tiie)
VENTANA <- as.integer(F2$ventana_conectividad)

# --- Fuentes ------------------------------------------------------------------------
ENT <- leer_entorno(CFG)
OBJETIVO <- leer_tasa_objetivo(CFG$datos$tasa_objetivo)
TIIE_CRUDA <- ENT$tiie
TIIE_CRUDA$Tasa_objetivo <- OBJETIVO$Tasa_objetivo[match(TIIE_CRUDA$Fecha, OBJETIVO$Fecha)]

cobertura <- function(z, variable, nombre) {
  ok <- is.finite(z[[variable]]); f <- sort(unique(z$Fecha[ok])); dia <- as.POSIXlt(z$Fecha)$wday
  data.frame(Serie = nombre, `Filas fechadas` = nrow(z), `Observaciones válidas` = sum(ok),
             `Filas en fin de semana` = sum(dia %in% c(0, 6)), `Faltantes en día hábil` = sum(!ok & dia %in% 1:5),
             Duplicados = sum(duplicated(z$Fecha)), Inicio = min(f), Fin = max(f), check.names = FALSE)
}
guardar_cuadro(rbind(cobertura(ENT$vix, "VIX", "VIXCLS"), cobertura(ENT$ipc, "IPC", "S&P/BMV IPC"),
                     cobertura(TIIE_CRUDA, "TIIE28", "TIIE a 28 días"),
                     cobertura(ENT$bono, "Precio_Limpio", "Bono M 7 a 10 años")),
               "cuadro04_cobertura_de_los_archivos")

# --- Bono M: rendimiento al vencimiento y corrección del calendario de cupón ----------
BONO <- preparar_bono_fase2(ENT$bono)
guardar_cuadro(data.frame(`Cupón (%)` = 7, `YTM (%)` = 8, `Plazo (días)` = 1036,
                          `Precio sucio calculado` = precio_sucio_bono(0.08, 1036, 7), `Precio sucio esperado` = 98.54857,
                          `YTM recuperado (%)` = ytm_bono(98.54857, 1036, 7), check.names = FALSE),
               "cuadro07_ejemplo_oficial_de_valuacion", decimales = 6)
guardar_cuadro(BONO[BONO$Anomalia_cupon, c("Fecha", "Plazo", "Cupon", "Precio_Limpio", "Precio_Sucio",
                                           "Interes_Devengado", "Modulo_182", "YTM_crudo")],
               "cuadro08_niveles_con_cupon_espurio", decimales = 6)

# --- TIIE en fecha de determinación (Enmienda E02) y tasa objetivo ---------------------
TIIE <- refechar_tiie(TIIE_CRUDA, PUENTE, FIN_S1)
OBJ <- cambios_tasa_objetivo(TIIE_CRUDA)
CAMBIOS_OBJETIVO <- OBJ$cambios

# --- Calendario común --------------------------------------------------------------------
# El calendario maestro son las fechas de la H.10 en que se observan las cinco
# series primarias (niveles de la Fase 0); sobre él se intersecan las fechas
# mexicanas válidas. Los niveles se alinean primero y se diferencian después
# sobre el mismo subcalendario, de modo que un feriado mexicano no enfrenta un
# cambio mexicano de varios días con un cambio cambiario de un solo paso.
niv0 <- utils::read.csv(here::here("data", "processed", "tipos_cambio_niveles.csv"))
MAESTRO <- sort(unique(as.Date(niv0$fecha)))
MAESTRO <- MAESTRO[MAESTRO <= FECHA_FIN]
HIST_F1 <- ENTREGA$historia_completa
INSUMOS <- list(niveles_fx = stats::setNames(lapply(FX, function(s) nivel_relativo_fx(HIST_F1, s, MAESTRO)), FX),
                ipc = ENT$ipc, tiie = TIIE, bono = BONO, maestro = MAESTRO, vix = ENT$vix)

FECHAS_NUCLEO <- interseccion_fechas(MAESTRO, ENT$ipc$Fecha[is.finite(ENT$ipc$IPC)], TIIE$valida$Fecha)
FECHAS_S3 <- interseccion_fechas(FECHAS_NUCLEO, BONO$Fecha[is.finite(BONO$YTM_crudo)])
FECHAS_S3 <- FECHAS_S3[FECHAS_S3 >= as.Date(F2$inicio_s3) & FECHAS_S3 <= FECHA_FIN]
BASE_S3 <- construir_base_fase2(FECHAS_S3, INSUMOS, FX, PUENTE, FIN_S1)
BASE_S1 <- recortar_s1(BASE_S3, FIN_S1)
BASE_NUCLEO <- construir_base_fase2(FECHAS_NUCLEO, INSUMOS, FX, PUENTE, FIN_S1)

# --- Bono M: cambios excluidos y cuadro que sustituye a la Fase 0 ------------------------
idx <- which(BASE_S3$Cambio_excluido_cupon)
CAMBIOS_EXCLUIDOS <- data.frame(
  `Fecha del cambio` = BASE_S3$Fecha[idx],
  `Fecha del nivel anómalo` = as.Date(vapply(idx, function(i) {
    v <- intersect(c(i - 1L, i), seq_len(nrow(BASE_S3))); j <- v[which(BASE_S3$Anomalia_cupon[v])]
    if (length(j)) as.numeric(BASE_S3$Fecha[j[1]]) else NA_real_ }, numeric(1)), origin = "1970-01-01"),
  `Cambio crudo (pb)` = BASE_S3$D_YTM_pb_crudo[idx], check.names = FALSE)
guardar_cuadro(CAMBIOS_EXCLUIDOS, "cuadro09_cambios_excluidos_del_bono_m", decimales = 6)

MOM_BONO <- rbind(momentos_cambio(BASE_S3$D_YTM_pb_crudo, "Fase 0 (sin corrección de cupón)"),
                  momentos_cambio(BASE_S3$D_YTM_pb_f2, "Fase 2 (corrección conservadora)"))
guardar_cuadro(MOM_BONO, "cuadro10_cambio_del_bono_m_antes_y_despues_de_la_correccion", decimales = 6)
guardar_cuadro(data.frame(
  Medida = c("Cambios excluidos", "Muestra conservada (%)", "Reducción de la desviación (%)",
             "Reducción de la curtosis (%)"),
  Valor = c(sum(BASE_S3$Cambio_excluido_cupon, na.rm = TRUE), 100 * MOM_BONO$N[2] / MOM_BONO$N[1],
            100 * (1 - MOM_BONO$Desviacion_pb[2] / MOM_BONO$Desviacion_pb[1]),
            100 * (1 - MOM_BONO$Curtosis_Pearson[2] / MOM_BONO$Curtosis_Pearson[1]))),
  "cuadro11_magnitud_de_la_correccion_del_bono_m", decimales = 4)

# --- Eventos de política y fechado de la TIIE ----------------------------------------------
EVENTOS_POLITICA <- data.frame(Fecha_efectiva = CAMBIOS_OBJETIVO$Fecha,
                               Cambio_objetivo_pb = CAMBIOS_OBJETIVO$Cambio_objetivo_pb,
                               Fecha_asignada = asignar_eventos(BASE_S3$Fecha, CAMBIOS_OBJETIVO$Fecha))
EVENTOS_POLITICA$En_muestra <- EVENTOS_POLITICA$Fecha_efectiva > min(BASE_S3$Fecha) &
  EVENTOS_POLITICA$Fecha_efectiva <= max(BASE_S3$Fecha)
EVENTOS_POLITICA$Misma_fecha <- EVENTOS_POLITICA$Fecha_asignada == EVENTOS_POLITICA$Fecha_efectiva
EVENTOS_POLITICA$Ventana_de_varios_pasos <- BASE_S3$Horizonte_multiple[match(EVENTOS_POLITICA$Fecha_asignada, BASE_S3$Fecha)]

# Estudio de eventos: pendiente del cambio de la TIIE sobre el cambio de la
# tasa objetivo el día anterior, en la fecha efectiva y el día siguiente. Con
# la serie bien fechada la respuesta máxima cae en la fecha efectiva.
ev <- EVENTOS_POLITICA[EVENTOS_POLITICA$Misma_fecha %in% TRUE, ]
pos_ev <- match(ev$Fecha_efectiva, BASE_S3$Fecha)
pendiente <- function(variable, desde, hasta, k) {
  sel <- ev$Fecha_efectiva >= as.Date(desde) & ev$Fecha_efectiva <= as.Date(hasta)
  i <- pos_ev[sel] + k; x <- ev$Cambio_objetivo_pb[sel]
  ok <- !is.na(i) & i >= 1L & i <= nrow(BASE_S3)
  y <- BASE_S3[[variable]][i[ok]]; x <- x[ok]; v <- is.finite(y) & is.finite(x)
  if (sum(v) < 3L || stats::var(x[v]) == 0) return(NA_real_)
  unname(stats::coef(stats::lm(y[v] ~ x[v]))[2])
}
SERIES_FECHADO <- c("Fecha del SIE" = "D_TIIE_pb_SIE_v15", "Fecha de determinación (E02)" = "D_TIIE_pb_f2")
PERIODOS <- list(c(F2$inicio_politica, F2$fin_s1), c(format(PUENTE + 1), format(FECHA_FIN)))
FECHADO <- do.call(rbind, lapply(PERIODOS, function(p) do.call(rbind, lapply(names(SERIES_FECHADO), function(nm) {
  b <- vapply(-1:1, function(k) pendiente(SERIES_FECHADO[[nm]], p[1], p[2], k), numeric(1))
  data.frame(Serie = nm, Periodo = paste(p[1], "a", p[2]),
             Eventos = sum(ev$Fecha_efectiva >= as.Date(p[1]) & ev$Fecha_efectiva <= as.Date(p[2])),
             `Pendiente día anterior` = b[1], `Pendiente fecha efectiva` = b[2], `Pendiente día siguiente` = b[3],
             `Máximo en la fecha efectiva` = isTRUE(b[2] > b[1] && b[2] > b[3]), check.names = FALSE)
}))))
guardar_cuadro(FECHADO, "cuadro12_respuesta_de_la_tiie_segun_su_fechado", decimales = 3)
guardar_cuadro(BASE_S3[BASE_S3$Fecha == PUENTE, c("Fecha", "TIIE28", "D_TIIE_pb_crudo", "D_TIIE_pb_f2", "Regimen_TIIE")],
               "cuadro13_puente_metodologico_de_la_tiie")

cifras_tiie <- function(serie) {
  reg <- regimenes_tiie(serie, PUENTE, FIN_S1); ce <- ceros_anuales_tiie(serie)
  c(reg$N[1], reg$Desviacion_pb[1], reg$Porcentaje_ceros[1], reg$N[2], reg$Desviacion_pb[2],
    reg$Desviacion_sin_puente_pb[2], reg$Porcentaje_ceros[2], ce$Porcentaje_ceros)
}
guardar_cuadro(data.frame(
  Cifra = c(paste("Cambios hasta", FIN_S1), paste("Desviación hasta", FIN_S1, "(pb)"), paste("Ceros hasta", FIN_S1, "(%)"),
            paste("Cambios desde", PUENTE), paste("Desviación desde", PUENTE, "(pb)"),
            paste("Desviación desde", PUENTE, "sin el puente (pb)"), paste("Ceros desde", PUENTE, "(%)"),
            paste0("Ceros en ", c(2006, 2007, 2024, 2025, 2026), " (%)")),
  `Fecha del SIE` = cifras_tiie(TIIE$sie), `Fecha de determinación (E02)` = cifras_tiie(TIIE$valida),
  check.names = FALSE), "cuadro14_cifras_de_la_tiie_por_fechado", decimales = 4)

guardar_cuadro(data.frame(Medida = c("Mediana", "Máximo"),
                          `Días naturales` = c(stats::median(BASE_NUCLEO$Rezago_VIX_dias, na.rm = TRUE),
                                               max(BASE_NUCLEO$Rezago_VIX_dias, na.rm = TRUE)), check.names = FALSE),
               "cuadro15_rezago_del_vix")
guardar_cuadro(data.frame(
  Medida = c("Niveles válidos", "Número de cambios", "Primer cambio", "Último cambio", "Mínimo absoluto (pb)",
             "Máximo absoluto (pb)"),
  Valor = c(nrow(OBJ$niveles), nrow(CAMBIOS_OBJETIVO), format(min(CAMBIOS_OBJETIVO$Fecha)),
            format(max(CAMBIOS_OBJETIVO$Fecha)), sprintf("%.2f", min(abs(CAMBIOS_OBJETIVO$Cambio_objetivo_pb))),
            sprintf("%.2f", max(abs(CAMBIOS_OBJETIVO$Cambio_objetivo_pb))))),
  "cuadro16_cambios_de_la_tasa_objetivo")

CONCENTRACION_POLITICA <- do.call(rbind, lapply(
  list(c(F2$inicio_politica, F2$fin_s1), c(format(PUENTE + 1), format(FECHA_FIN)), c(F2$inicio_politica, format(FECHA_FIN))),
  function(p) rbind(
    fraccion_varianza_politica(BASE_S3, "D_TIIE_pb_f2", "TIIE a 28 días, fecha de determinación (E02)",
                               as.Date(p[1]), as.Date(p[2]), EVENTOS_POLITICA$Fecha_asignada),
    fraccion_varianza_politica(BASE_S3, "D_TIIE_pb_SIE_v15", "TIIE a 28 días, fecha del SIE",
                               as.Date(p[1]), as.Date(p[2]), EVENTOS_POLITICA$Fecha_asignada),
    fraccion_varianza_politica(BASE_S3, "D_YTM_pb_f2", "Bono M 7 a 10 años",
                               as.Date(p[1]), as.Date(p[2]), EVENTOS_POLITICA$Fecha_asignada))))
guardar_cuadro(CONCENTRACION_POLITICA, "cuadro17_fraccion_de_varianza_en_cambios_de_politica", decimales = 4)

# Conciliación con el Cuadro 52 de la Fase 0: los cambios crudos faltantes del
# Bono M son la primera fecha y los cambios que enlazan dos referencias
na_crudo <- which(!is.finite(BASE_S3$D_YTM_pb_crudo)); reemplazos <- which(BASE_S3$Cambio_referencia_Bono)
guardar_cuadro(data.frame(
  Concepto = c("Fechas con nivel en la muestra ampliada", "Cambios crudos utilizables del Bono M", "Diferencia",
               "Cambios que enlazan dos referencias en el calendario común",
               "Faltantes explicados por la primera fecha y esos cambios", "Faltantes no explicados"),
  Valor = c(nrow(BASE_S3), sum(is.finite(BASE_S3$D_YTM_pb_crudo)), nrow(BASE_S3) - sum(is.finite(BASE_S3$D_YTM_pb_crudo)),
            length(reemplazos), length(intersect(na_crudo, c(1L, reemplazos))),
            length(setdiff(na_crudo, c(1L, reemplazos))))),
  "cuadro18_conciliacion_del_cuadro_52_de_la_fase_0")

# --- Sistemas de cambios y paneles cambiarios alineados ------------------------------------
SISTEMAS <- list(S1D_A = recortar_s1(armar_sistema(BASE_S3, FX, "A"), FIN_S1),
                 S1D_B = recortar_s1(armar_sistema(BASE_S3, FX, "B"), FIN_S1),
                 S3D_A = armar_sistema(BASE_S3, FX, "A"), S3D_B = armar_sistema(BASE_S3, FX, "B"),
                 S3TD_A = armar_sistema(BASE_S3, FX, "A", sin_tiie = TRUE),
                 S3TD_B = armar_sistema(BASE_S3, FX, "B", sin_tiie = TRUE))
guardar_cuadro(do.call(rbind, lapply(names(SISTEMAS), function(nm) {
  d <- SISTEMAS[[nm]]
  data.frame(Objeto = nm, Nodos = length(intersect(names(d), NODOS_7)), Observaciones = nrow(d),
             Inicio = min(d$Fecha), Fin = max(d$Fecha), `Horizonte múltiple mexicano` = sum(d$Horizonte_multiple),
             `Horizonte múltiple cambiario` = sum(d$Horizonte_multiple_FX), check.names = FALSE)
})), "cuadro20_paneles_de_cambios")

PANELES_F1 <- list(log_sigma = ENTREGA$volatilidad$log_sigma, ES = ENTREGA$riesgo$es_evt_sup_1pc, z = ENTREGA$residuos$z)
FX_HEREDADO <- list(); resumen_fx <- list()
for (nm in names(PANELES_F1)) for (al in c("A", "B")) {
  s3 <- alinear_panel_fx(PANELES_F1[[nm]], BASE_S3$Fecha, FX, al)
  FX_HEREDADO[[paste0("S1_", nm, "_", al)]] <- recortar_s1(s3, FIN_S1)
  resumen_fx[[length(resumen_fx) + 1L]] <- data.frame(Objeto = paste0("S1 ", nm, " ", al), Filas = nrow(FX_HEREDADO[[paste0("S1_", nm, "_", al)]]),
                                                      `Filas del calendario` = nrow(BASE_S1), check.names = FALSE)
  if (nm != "z") {
    FX_HEREDADO[[paste0("S3T_", nm, "_", al)]] <- s3
    resumen_fx[[length(resumen_fx) + 1L]] <- data.frame(Objeto = paste0("S3T ", nm, " ", al), Filas = nrow(s3),
                                                        `Filas del calendario` = nrow(BASE_S3), check.names = FALSE)
  }
}
resumen_fx <- do.call(rbind, resumen_fx)
resumen_fx$Descartadas <- resumen_fx$`Filas del calendario` - resumen_fx$Filas
guardar_cuadro(resumen_fx, "cuadro22_paneles_cambiarios_heredados")

pos_puente <- match(PUENTE, BASE_S3$Fecha)
VENTANAS_TIIE <- data.frame(Inicio_ventanas_afectadas = PUENTE,
                            Fin_ventanas_afectadas = BASE_S3$Fecha[min(nrow(BASE_S3), pos_puente + VENTANA - 1L)],
                            Primera_ventana_no_afectada = BASE_S3$Fecha[min(nrow(BASE_S3), pos_puente + VENTANA)])
guardar_cuadro(VENTANAS_TIIE, "cuadro24_ventanas_afectadas_por_el_puente_de_la_tiie")

# --- Orientación de las pérdidas ---------------------------------------------------------------
# La pérdida es el movimiento adverso con signo positivo: depreciación del peso,
# caída del IPC, alza de la TIIE y alza del rendimiento del Bono M. Además de la
# excedencia empírica se verifica que los días por encima del cuantil sean
# movimientos adversos en la serie natural; el intervalo [P(L > q), P(L >= q)]
# acomoda los empates de la TIIE y del Bono M.
NATURAL <- SISTEMAS$S1D_A[NODOS_7]
PERDIDAS <- NATURAL; PERDIDAS$IPC <- -PERDIDAS$IPC
SIGNO_ADVERSO <- c(MXN_USD = 1, MXN_EUR = 1, MXN_GBP = 1, MXN_JPY = 1, IPC = -1, TIIE = 1, Bono_M = 1)
CUANTILES_PERDIDA <- do.call(rbind, lapply(NODOS_7, function(nm) {
  x <- PERDIDAS[[nm]]; natural <- NATURAL[[nm]]; tol <- max(0.0025, 2 / length(x))
  do.call(rbind, lapply(c(0.95, 0.99), function(tau) {
    q <- as.numeric(stats::quantile(x, probs = tau, type = 8, names = FALSE)); sobre <- x > q
    adversas <- mean(sign(natural[sobre]) == SIGNO_ADVERSO[[nm]])
    data.frame(Nodo = nm, Tau = tau, Cuantil = q, `Excedencia estricta` = mean(x > q), `Excedencia débil` = mean(x >= q),
               `Excedencia objetivo` = 1 - tau, `Adversas en la serie natural` = adversas,
               Cumple = q > 0 && (1 - tau) >= mean(x > q) - tol && (1 - tau) <= mean(x >= q) + tol && isTRUE(all.equal(adversas, 1)),
               check.names = FALSE)
  }))
}))
guardar_cuadro(CUANTILES_PERDIDA, "cuadro26_cuantiles_superiores_de_perdida", decimales = 4)

# --- Episodios de estrés (H2.3) ------------------------------------------------------------------
EPISODIOS <- do.call(rbind, lapply(F2$episodios, function(e)
  data.frame(ID = e$id, Episodio = e$nombre, Inicio = as.Date(e$inicio), Fin = as.Date(e$fin))))
fines <- SISTEMAS$S1D_A$Fecha[seq.int(VENTANA, nrow(SISTEMAS$S1D_A))]
EPISODIOS$`Ventanas que terminan dentro` <- vapply(seq_len(nrow(EPISODIOS)), function(i)
  sum(fines >= EPISODIOS$Inicio[i] & fines <= EPISODIOS$Fin[i]), integer(1))
guardar_cuadro(EPISODIOS, "cuadro37_episodios_de_estres")

# --- Validación de la GFEVD con procesos generadores conocidos -----------------------------------
V <- F2$validacion_gfevd; H <- as.integer(V$horizonte)
A_SIM <- matrix(c(0.45, 0.20, 0.00, 0.00, 0.35, 0.15, 0.10, 0.00, 0.25), 3, 3, byrow = TRUE,
                dimnames = list(c("x1", "x2", "x3"), c("x1", "x2", "x3")))
SIGMA_SIM <- matrix(c(1.00, 0.30, 0.10, 0.30, 1.20, 0.25, 0.10, 0.25, 0.80), 3, 3, byrow = TRUE, dimnames = dimnames(A_SIM))
THETA_VERDADERA <- gfevd_var1(A_SIM, SIGMA_SIM, H)
X_SIM <- simular_var1(A_SIM, SIGMA_SIM, V$observaciones, V$calentamiento, F2$semillas$simulacion)
AJ_SIM <- estimar_var1(X_SIM); dimnames(AJ_SIM$A) <- dimnames(A_SIM); dimnames(AJ_SIM$Sigma) <- dimnames(SIGMA_SIM)
THETA_RECUPERADA <- gfevd_var1(AJ_SIM$A, AJ_SIM$Sigma, H)
CA_SIM <- suppressMessages(ConnectednessApproach::TimeConnectedness(Phi = AJ_SIM$A, Sigma = AJ_SIM$Sigma, nfore = H,
                                                                   generalized = TRUE, corrected = FALSE))
ESCALA <- escala_ct(CA_SIM$CT[, , 1])
THETA_PAQUETE <- ESCALA * CA_SIM$CT[, , 1]; dimnames(THETA_PAQUETE) <- dimnames(THETA_RECUPERADA)
MET <- metricas_gfevd(THETA_RECUPERADA)

# Proceso direccional: x1 transmite a x2 y x3 sin retroalimentación; se estima
# con la ruta completa del paquete que usa la Etapa 2.3
A_DIR <- matrix(c(0.50, 0, 0, 0.40, 0.30, 0, 0.40, 0, 0.30), 3, 3, byrow = TRUE, dimnames = dimnames(A_SIM))
SIGMA_DIR <- diag(c(1.0, 0.8, 1.2)); dimnames(SIGMA_DIR) <- dimnames(A_SIM)
THETA_DIR_VERDADERA <- gfevd_var1(A_DIR, SIGMA_DIR, H)
MET_DIR <- metricas_gfevd(THETA_DIR_VERDADERA)
X_DIR <- simular_var1(A_DIR, SIGMA_DIR, V$observaciones, V$calentamiento, F2$semillas$simulacion_direccional)
fechas_sint <- function(n) seq(as.Date("1900-01-01"), by = "day", length.out = n)
CA_DIR <- suppressMessages(ConnectednessApproach::ConnectednessApproach(
  zoo::zoo(X_DIR, order.by = fechas_sint(nrow(X_DIR))), nlag = 1, nfore = H, window.size = NULL,
  model = "VAR", connectedness = "Time"))
THETA_DIR_PAQUETE <- ESCALA * CA_DIR$CT[, , 1]; dimnames(THETA_DIR_PAQUETE) <- dimnames(A_DIR)

# Convención de ventana: con window.size = W y nlag = p, el paquete estima cada
# ventana con W - p observaciones
set.seed(F2$semillas$simulacion_direccional)
X_SONDA <- zoo::zoo(matrix(stats::rnorm(3L * 300L), 300L, 3L, dimnames = list(NULL, rownames(A_SIM))),
                    order.by = fechas_sint(300L))
CA_SONDA <- suppressMessages(ConnectednessApproach::ConnectednessApproach(
  X_SONDA, nlag = 1, nfore = H, window.size = VENTANA, model = "VAR", connectedness = "Time"))
OBS_SONDA <- match(as.Date(dimnames(CA_SONDA$CT)[[3]][1]), zoo::index(X_SONDA))

matriz <- function(m) data.frame(Receptor = rownames(m), m, check.names = FALSE)
guardar_cuadro(matriz(THETA_VERDADERA), "cuadro38_gfevd_teorica_del_primer_proceso", decimales = 4)
guardar_cuadro(matriz(THETA_RECUPERADA), "cuadro39_gfevd_recuperada_del_primer_proceso", decimales = 4)
guardar_cuadro(matriz(THETA_DIR_VERDADERA), "cuadro40_gfevd_teorica_del_proceso_direccional", decimales = 4)
guardar_cuadro(matriz(THETA_DIR_PAQUETE), "cuadro41_gfevd_del_proceso_direccional_con_el_paquete", decimales = 4)
VALIDACION_GFEVD <- data.frame(
  Prueba = c("Recuperación del proceso con innovaciones correlacionadas", "Reimplementación frente al paquete",
             "TO del paquete frente a columnas", "FROM del paquete frente a filas", "NET igual a TO menos FROM",
             "TCI igual al promedio de FROM", "Ruta completa del paquete frente al proceso direccional",
             "FROM del transmisor puro en la ruta completa", "Nodos con signo de NET distinto del verdadero",
             "Observaciones por ventana con window.size y nlag"),
  Discrepancia = c(max(abs(THETA_RECUPERADA - THETA_VERDADERA)), max(abs(THETA_RECUPERADA - THETA_PAQUETE)),
                   max(abs(as.numeric(CA_SIM$TO[1, ]) - MET$TO)), max(abs(as.numeric(CA_SIM$FROM[1, ]) - MET$FROM)),
                   max(abs(as.numeric(CA_SIM$NET[1, ]) - MET$NET)), abs(as.numeric(CA_SIM$TCI[1, 1]) - MET$TCI),
                   max(abs(THETA_DIR_PAQUETE - THETA_DIR_VERDADERA)),
                   abs(as.numeric(CA_DIR$FROM[1, 1]) - MET_DIR$FROM[["x1"]]),
                   sum(sign(as.numeric(CA_DIR$NET[1, ])) != sign(MET_DIR$NET)), abs(OBS_SONDA - (VENTANA - 1L))),
  Tolerancia = c(1, rep(0.06, 5), 1, 1, 0, 0),
  Unidad = c(rep("pp", 8), "nodos", "observaciones"))
VALIDACION_GFEVD$Cumple <- VALIDACION_GFEVD$Discrepancia <= VALIDACION_GFEVD$Tolerancia
guardar_cuadro(VALIDACION_GFEVD, "cuadro42_validacion_de_la_gfevd", decimales = 6)
if (!all(VALIDACION_GFEVD$Cumple))
  stop("La GFEVD no recupera los procesos simulados (punto de decisión D2.1); revise el cuadro 42.", call. = FALSE)

# --- Verificaciones de construcción ------------------------------------------------------------------
stopifnot(identical(sort(BONO$Fecha[BONO$Anomalia_cupon]), as.Date(c("2003-12-31", "2008-12-24", "2019-12-11"))),
          !is.na(pos_puente), all(!is.na(EVENTOS_POLITICA$Fecha_asignada[EVENTOS_POLITICA$En_muestra])),
          all(vapply(SISTEMAS, function(d) !anyNA(d[intersect(names(d), NODOS_7)]), logical(1))))

# --- Hipótesis registradas antes de estimar -----------------------------------------------------------
HIPOTESIS <- data.frame(
  ID = paste0("H2.", 1:10),
  Enunciado = c("El panel cambiario es transmisor neto hacia los tres mercados mexicanos",
                "El Bono M es el mayor receptor y la TIIE el menor",
                "La transmisión se amplifica en los episodios de estrés",
                "El riesgo extremo se transmite con mayor intensidad que la volatilidad media",
                "La dependencia de cola se atenúa después de filtrar la volatilidad",
                "El horizonte de predicción confiable es corto",
                "El sistema de riesgo reproduce al sistema de volatilidad",
                "Ninguna distribución alternativa supera la t sesgada con GPD al uno por ciento",
                "La componente propia del yuan no transmite hacia los mercados mexicanos",
                "La dirección neta de FX hacia México sobrevive a la asincronía"),
  Regla = c("Netos FX positivos con intervalo bootstrap fuera de cero en S1sigma A",
            "Orden de derrame recibido desde FX: Bono M mayor y TIIE menor",
            paste0("TCI móvil mayor que mediana más una desviación en al menos ", F2$h23$minimo_episodios, " de ",
                   nrow(EPISODIOS), " episodios"),
            "Delta CoVaR a 0.99 distinto de cero en 2 de 3 receptores por cruce y QCI 0.95 mayor que 0.50",
            "Delta CoVaR normalizado menor en W03 que en W01 en la mayoría de pares",
            "h estrella no mayor que 5 para TIIE y entre 5 y 10 para IPC y Bono M",
            "Diferencia estática máxima menor que 5 pp y correlación móvil mayor que 0.95",
            "Compuerta distribucional de la Etapa 2.1",
            "Neto y Delta CoVaR del componente propio del yuan no distinguibles de cero",
            "Signo de H2.1 y orden de H2.2 sobreviven en B; rango Cholesky no mayor que 10 pp"),
  Expectativa = c("Se confirma; MXN/USD es el mayor transmisor", "Se confirma; la lectura de TIIE reconoce sus ceros",
                  "Se confirma en 2008 a 2009, marzo y abril de 2020 y junio de 2024; dudosa en 2010 a 2012, 2013, 2014 a 2016 y 2022",
                  "Se confirma para IPC y Bono M; ambigua para TIIE", "Se confirma", "Se confirma solo si se ejecuta la Etapa 2.5",
                  "Se confirma; de no hacerlo, la diferencia es un resultado central",
                  "Se confirma; posible mejora marginal al 0.5 por ciento", "Se confirma solo si se ejecuta la Etapa 2.6",
                  "Se confirma el signo; la magnitud disminuye en B"),
  Condicion = c(rep("Obligatoria", 5), "Solo si D2.8 abre", rep("Obligatoria", 2), "Solo si D2.8 abre", "Obligatoria"))
guardar_cuadro(HIPOTESIS, "cuadro34_hipotesis_registradas")

# --- Entrega a las etapas siguientes -------------------------------------------------------------------
ETAPA20 <- list(
  calendario = list(maestro_h10 = MAESTRO, fechas_nucleo = FECHAS_NUCLEO, fechas_s3 = FECHAS_S3,
                    ventanas_puente_tiie = VENTANAS_TIIE, episodios = EPISODIOS),
  datos = list(base_nucleo = BASE_NUCLEO, base_s1 = BASE_S1, base_s3 = BASE_S3, sistemas = SISTEMAS,
               fx_heredado = FX_HEREDADO,
               vix_alineado_nucleo = BASE_NUCLEO[c("Fecha", "Fecha_VIX", "VIX", "Log_VIX", "Rezago_VIX_dias")],
               cambios_tasa_objetivo = CAMBIOS_OBJETIVO, eventos_politica = EVENTOS_POLITICA),
  concentracion_politica = CONCENTRACION_POLITICA,
  signo_adverso = SIGNO_ADVERSO,
  protocolo = list(hipotesis = HIPOTESIS, semillas = F2$semillas),
  validacion = list(gfevd = VALIDACION_GFEVD))
dir.create(here::here("data", "processed", "fase2"), recursive = TRUE, showWarnings = FALSE)
saveRDS(ETAPA20, here::here("data", "processed", "fase2", "etapa20.rds"))
