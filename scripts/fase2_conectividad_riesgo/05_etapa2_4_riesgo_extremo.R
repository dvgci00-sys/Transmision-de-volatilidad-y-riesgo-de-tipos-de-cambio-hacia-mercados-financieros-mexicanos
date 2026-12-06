# =============================================================================
# Fase 2 | Etapa 2.4. Transmisión del riesgo extremo
#
# Dependencia de cola entre los cruces del peso y los mercados mexicanos:
# Delta CoVaR por regresión cuantílica (Adrian y Brunnermeier, 2016) con
# variables de estado (W01), sin ellas (W02), sobre residuos estandarizados
# (W03) y por excedencia del VaR de valores extremos (W04); intervalos por
# bootstrap de bloques móviles con la calibración de la Enmienda E05.1;
# inferencia analítica con errores HAC y placebo (E06); conectividad
# cuantílica (QVAR) estática y móvil; retrocontraste de cobertura; traducción
# económica del Delta CoVaR (pesos por millón y valuación del Bono M), e
# hipótesis H2.4 y H2.5.
#
# El código conserva el de la etapa original; los cuadros siguen la
# numeración de su documento (los Cuadros 1 a 3, de procedencia y
# resolución de insumos, no se reproducen). Las réplicas y estimaciones se
# guardan en data/processed/fase2/etapa24/. Tarda varias horas.
# =============================================================================

iniciar_fase("fase2/etapa2_4_riesgo_extremo", CFG)
options(tesis.cuadro = 3L)
MODO <- match.arg(Sys.getenv("FASE2_MODO", "completo"), c("completo", "piloto"))   # piloto: prueba rápida, no reproduce la tesis
TRABAJADORES <- as.integer(Sys.getenv("FASE2_TRABAJADORES", max(1L, parallel::detectCores() - 1L)))
fnum <- function(x, d = 2L) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "NE")
fp <- function(x, d = 4L) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "NE")
fsi_no <- function(x) ifelse(is.na(x), "NE", ifelse(x, "Sí", "No"))
params <- list(rendimiento_bono = CFG$fase2$riesgo_extremo$bono_referencia$rendimiento,
               plazo_bono = CFG$fase2$riesgo_extremo$bono_referencia$plazo_anios)

FX <- c("MXN_USD", "MXN_EUR", "MXN_GBP", "MXN_JPY")
MX3 <- c("IPC", "TIIE", "Bono_M")
NODOS <- c(FX, MX3)
E20 <- readRDS(here::here("data", "processed", "fase2", "etapa20.rds"))
E21 <- readRDS(here::here("data", "processed", "fase2", "etapa21.rds"))
E22 <- readRDS(here::here("data", "processed", "fase2", "etapa22.rds"))
E23 <- readRDS(here::here("data", "processed", "fase2", "etapa23.rds"))
# Insumos que la Etapa 2.3 no usó
PANEL_VIX <- E20$datos$base_s1                       # Log_VIX con la alineación de apertura de la Etapa 2.0
PANEL_Z <- E22$paneles$S1_z_A                        # residuos estandarizados en alineación A, orientados a pérdida
PANEL_VAR_EVT <- ENTREGA$riesgo$var_evt_sup_1pc      # VaR de valores extremos al 1 por ciento de los cruces (Fase 1)
FECHAS_POLITICA <- E20$datos$eventos_politica        # fechas asignadas de los cambios de la tasa objetivo
RESOLUCION <- data.frame(Insumo = c("vix", "z", "var_evt", "politica"),
                         Ruta = c("E20$datos$base_s1", "E22$paneles$S1_z_A", "Fase 1: riesgo$var_evt_sup_1pc",
                                  "E20$datos$eventos_politica"))
FIRMA_ENTRADAS <- hash_e22(list(E20$datos$sistemas, E20$datos$base_s1[c("Fecha", "Log_VIX")], E22$paneles,
                                E23$estaticos$S1_Delta_A$theta, PANEL_VAR_EVT, FECHAS_POLITICA$Fecha_asignada))
DIR_CACHE24 <- here::here("data", "processed", "fase2", "etapa24")

# D2.2, heredada de la Etapa 2.1: cerrada sin tercer panel; el panel de valores
# extremos sigue siendo el principal.
asegurar(is.null(E21$panel_alternativo), "D2.2 no está cerrada sin tercer panel; la Etapa 2.4 no puede fijar sus insumos.")
# --- insumos-derivados ---
# --- VIX -------------------------------------------------------------------
# Advertencia de implementación que decide un resultado, no un detalle: la
# Etapa 2.0 asigna a cada fecha el último VIX disponible ANTES de la apertura
# de esa sesión (función asigna_vix, con apertura = c(NA, head(fechas, -1))).
# El Log_VIX de la fila t es, por construcción, información de t-1 o anterior.
# Rezagarlo otra vez al armar la matriz maestra usaría t-2, perdería un día de
# información sin ganar nada y rompería la afirmación de que Z es el conjunto de
# estado del día previo. Por eso este panel entra SIN rezago adicional y el
# control C17 verifica sobre el propio panel que el rezago publicado es de al
# menos un día.
col_vix <- if ("Log_VIX" %in% names(PANEL_VIX)) "Log_VIX" else "VIX"
VIX_A <- data.frame(Fecha = normalizar_fecha(PANEL_VIX$Fecha),
                    log_VIX = if (identical(col_vix, "Log_VIX"))
                      as.numeric(PANEL_VIX$Log_VIX) else
                        log(as.numeric(PANEL_VIX$VIX)))
VIX_A <- VIX_A[is.finite(VIX_A$log_VIX), , drop = FALSE]
VIX_A <- VIX_A[order(VIX_A$Fecha), , drop = FALSE]
REZAGO_VIX <- if ("Rezago_VIX_dias" %in% names(PANEL_VIX))
  as.integer(PANEL_VIX$Rezago_VIX_dias) else NA_integer_
VIX_REZAGADO_OK <- !all(is.na(REZAGO_VIX)) && min(REZAGO_VIX, na.rm = TRUE) >= 1L
VIX_REZAGO_MEDIANO <- if (all(is.na(REZAGO_VIX))) NA_real_ else
  stats::median(REZAGO_VIX, na.rm = TRUE)
# --- Calendario de política ------------------------------------------------
# De las dos columnas de fecha que entrega la Etapa 2.0, la que sirve aquí es
# Fecha_asignada: la fecha del panel a la que quedó imputado el cambio efectivo.
# Fecha_efectiva puede caer en un día que el calendario común no contiene, y
# entonces la coincidencia daría cero por una razón de calendario y no de
# economía.
COLUMNA_POLITICA <- "Fecha_asignada"
FECHAS_POLITICA_D <- sort(unique(normalizar_fecha(
  FECHAS_POLITICA$Fecha_asignada[!is.na(FECHAS_POLITICA$Fecha_asignada)])))
# La serie SF61745 no cubre toda la muestra de S1: la tasa objetivo se publica
# desde 2008. Evaluar la coincidencia sobre todo S1 metería en el denominador
# años en los que NINGÚN día podía coincidir, y la fracción resultante diría más
# sobre el calendario que sobre la economía. La ventana observable se define por
# la primera fecha del calendario de política, y se reporta el denominador.
INICIO_POLITICA <- if (length(FECHAS_POLITICA_D)) min(FECHAS_POLITICA_D) else as.Date(NA)
FIN_POLITICA <- if (length(FECHAS_POLITICA_D)) max(FECHAS_POLITICA_D) else as.Date(NA)
# --- configuracion ---
CFG24 <- list(
  taus = c(0.99, 0.95),
  tau_dinamico = 0.95,
  taus_qvar = c(0.95, 0.50, 0.05),
  tau_referencia = 0.50,
  ventana_covar = 500L,
  ventana_qvar = 250L,
  # Paso de la rejilla móvil del QVAR. Ajustar un VAR cuantílico por ventana es
  # mucho más caro que una regresión cuantílica por par; el paso submuestrea la
  # rejilla sin alterar la ventana, que es la misma que la Etapa 2.3 usó.
  paso_qvar = if (MODO == "completo") 5L else 20L,
  # Los TRES cuantiles registrados también en la versión móvil: E05 retira las
  # bandas de G04, no sus cuantiles ni sus ventanas. El paso es una reducción
  # declarada de la rejilla, no del alcance, y se reporta junto a la convención.
  taus_qvar_movil = c(0.95, 0.50, 0.05),
  h = 10L,
  p_max = 5L,
  bloques = if (MODO == "completo") c(18L, 60L, 120L, 250L) else c(18L, 60L),
  tolerancia_relativa = 0.025,
  franja_centrado = c(0.25, 0.75),
  B = if (MODO == "completo") 500L else 49L,
  nivel = 0.95,
  semilla = as.integer(E20$protocolo$semillas$bootstrap),
  tolerancia_cobertura = 0.10,
  # Filas mínimas para admitir una regresión cuantílica y tolerancia numérica
  # con la que se declara nulo un residuo (E05.8c). La segunda se expresa como
  # fracción de la desviación típica del receptor para que sea adimensional.
  minimo_filas_rq = 500L,
  tolerancia_residuo = 1e-7,
  # Mínimo de réplicas utilizables para leer un intervalo. Por debajo de eso el
  # intervalo se declara no evaluable en vez de calcularse sobre un subconjunto.
  minimo_replicas = if (MODO == "completo") 450L else 40L,
  minimo_estres = 30L,
  fecha_d28 = as.Date("2026-11-08"),
  episodio_excluir_inicio = as.Date("2020-03-01"),
  episodio_excluir_fin = as.Date("2020-04-30")
)
# La rejilla, la semilla, B y el nivel son los mismos que E04.1 congeló para la
# Etapa 2.3. Lo único propio de E05 es el estadístico de diagnóstico y que la
# tolerancia sea relativa en vez de absoluta en puntos porcentuales.
asegurar(identical(CFG24$bloques[1L], 18L) && !is.unsorted(CFG24$bloques) &&
           !anyDuplicated(CFG24$bloques),
         "La rejilla de longitud de bloque debe estar ordenada, sin repeticiones y empezar en 18.")
asegurar(MODO != "completo" || identical(CFG24$bloques, c(18L, 60L, 120L, 250L)),
         "En modo completo la rejilla de E05.1(b) es 18, 60, 120 y 250.")
asegurar(identical(CFG24$semilla, 20260915L),
         "La semilla no reproduce la precisión firmada de la Etapa 2.0.")
asegurar(isTRUE(all.equal(CFG24$tolerancia_relativa, 0.025)),
         "La tolerancia relativa de E05.1(d) es 0.025.")
ETIQUETA <- c(
  MXN_USD = "MXN/USD", MXN_EUR = "MXN/EUR", MXN_GBP = "MXN/GBP",
  MXN_JPY = "MXN/JPY", IPC = "IPC", TIIE = "TIIE a 28 días",
  Bono_M = "Bono M de 7 a 10 años"
)
ETIQUETA_CORTA <- c(MXN_USD = "USD", MXN_EUR = "EUR", MXN_GBP = "GBP",
                    MXN_JPY = "JPY", IPC = "IPC", TIIE = "TIIE", Bono_M = "Bono M")
# Sección 4.1 del acta. El IPC es el único nodo cuya serie de pérdida está
# negada: su movimiento adverso es una caída del índice. Los tres restantes y
# los cuatro cruces tienen movimiento adverso positivo en su serie original.
SIGNO_PERDIDA <- c(MXN_USD = 1, MXN_EUR = 1, MXN_GBP = 1, MXN_JPY = 1,
                   IPC = -1, TIIE = 1, Bono_M = 1)
# Unidad de cada nodo, sección 4.4 del acta. Decide la traducción económica.
UNIDAD <- c(MXN_USD = "% diario", MXN_EUR = "% diario", MXN_GBP = "% diario",
            MXN_JPY = "% diario", IPC = "% diario", TIIE = "puntos base",
            Bono_M = "puntos base")
# Paneles de trabajo. Los cambios y rendimientos vienen de la Etapa 2.0; el log
# sigma condicional y los residuos estandarizados, de la 2.2; el valor en riesgo
# de los cruces, del paquete terminal de la Fase 1.
D_A <- preparar_panel_e24(E20$datos$sistemas$S1D_A, NODOS)
D_B <- preparar_panel_e24(E20$datos$sistemas$S1D_B, NODOS)
L_A <- a_perdida_e24(D_A, NODOS)
L_B <- a_perdida_e24(D_B, NODOS)
# S3 completo en cambios, referencia registrada del periodo 2025-2026 por D2.6
# de la Etapa 2.3. Sólo lo usa G04; las variantes W01 a W04 siguen en S1, que es
# el sistema que el acta registra para el CoVaR.
D_S3 <- preparar_panel_e24(E20$datos$sistemas$S3D_A, NODOS)
L_S3 <- a_perdida_e24(D_S3, NODOS)
SIG_A <- preparar_panel_e24(E22$paneles$S1_log_sigma_A, NODOS)
# La robustez de alineación tiene que ser coherente en las dos capas: si las
# pérdidas vienen de la alineación B, la volatilidad de estado también. Mezclar
# L_B con SIG_A introduciría un desfase artificial de un día en la variable de
# estado y la robustez dejaría de medir lo que dice medir.
SIG_B <- preparar_panel_e24(E22$paneles$S1_log_sigma_B, NODOS)
# El panel de residuos de la Etapa 2.2 YA ESTÁ ORIENTADO A PÉRDIDA y por eso no
# pasa por a_perdida_e24(). La orientación no es homogénea en su origen y conviene
# dejar escrito por qué coincide: en los cuatro cruces la columna es la z de la
# Fase 1 sobre el rendimiento, cuya cola de riesgo es la superior porque la
# depreciación del peso es un rendimiento positivo; en los tres receptores la
# Etapa 2.2 guarda zL = (L - mu_L)/sigma, ya negada donde corresponde. El
# resultado es un panel homogéneo en el que el movimiento adverso es positivo en
# los siete nodos. Aplicarle otra vez el vector de signos invertiría la cola del
# IPC y W03 mediría exactamente lo contrario de lo que afirma. El control C18 lo
# verifica contra el panel de pérdidas en vez de darlo por supuesto.
Z_A <- preparar_panel_e24(PANEL_Z, NODOS)
VAR_EVT_A <- preparar_panel_e24(alinear_fx_f1_e24(PANEL_VAR_EVT, D_A$Fecha, "A"), FX,
                            finitos = FALSE)
VAR_EVT_B <- preparar_panel_e24(alinear_fx_f1_e24(PANEL_VAR_EVT, D_B$Fecha, "B"), FX,
                            finitos = FALSE)
L_IDIO_A <- componentes_idiosincraticos_e24(L_A, NODOS)
EPISODIOS <- E20$calendario$episodios
EPISODIOS$Inicio <- normalizar_fecha(EPISODIOS$Inicio)
EPISODIOS$Fin <- normalizar_fecha(EPISODIOS$Fin)
PARES <- expand.grid(Fuente = FX, Receptor = MX3, stringsAsFactors = FALSE)
PARES_INV <- data.frame(Fuente = PARES$Receptor, Receptor = PARES$Fuente,
                        stringsAsFactors = FALSE)
PARES_ORD <- rbind(cbind(PARES, Direccion = "FX->MX"),
                   cbind(PARES_INV, Direccion = "MX->FX"))
asegurar(nrow(PARES) == 12L && nrow(PARES_ORD) == 24L,
         "El conjunto de pares no es el registrado: 12 pares y 24 pares ordenados.")
# --- verificacion-orientacion ---
ORIENT <- do.call(rbind, lapply(NODOS, function(nm) {
  q <- stats::quantile(L_A[[nm]], c(0.99, 0.95, 0.50, 0.05), type = 6, names = FALSE)
  data.frame(Nodo = ETIQUETA[[nm]], Unidad = UNIDAD[[nm]],
             Signo = SIGNO_PERDIDA[[nm]],
             Correlacion_con_original = stats::cor(L_A[[nm]], D_A[[nm]]),
             q099 = q[1L], q095 = q[2L], mediana = q[3L], q005 = q[4L],
             Orden_correcto = q[1L] > q[2L] && q[2L] > q[3L] && q[3L] > q[4L],
             stringsAsFactors = FALSE)
}))
ORIENT_OK <- all(abs(abs(ORIENT$Correlacion_con_original) - 1) < 1e-10) &&
  all(ORIENT$Signo * ORIENT$Correlacion_con_original > 0) && all(ORIENT$Orden_correcto)
# E05.4(c) sobre el panel de residuos. La orientación del panel z no se hereda
# del vector de signos, sino de cómo lo armó la Etapa 2.2: z de la Fase 1 en los
# cruces, zL = -z en los receptores. El resultado debería ser un panel en el que
# el movimiento adverso es positivo en los siete nodos, igual que en el de
# pérdidas. La comprobación es la correlación entre la columna z de cada nodo y
# su propia serie de pérdida sobre las fechas comunes: debe ser positiva y alta.
# Si en algún nodo saliera negativa, W03 y H2.5 estarían midiendo la cola
# contraria en ese nodo y la etapa se detiene.
ORIENT_Z <- do.call(rbind, lapply(NODOS, function(nm) {
  j <- match(Z_A$Fecha, L_A$Fecha)
  ok <- !is.na(j)
  r <- stats::cor(Z_A[[nm]][ok], L_A[[nm]][j[ok]], use = "complete.obs")
  data.frame(Nodo = ETIQUETA[[nm]],
             Correlacion_z_con_perdida = r,
             Media_z = mean(Z_A[[nm]], na.rm = TRUE),
             DE_z = stats::sd(Z_A[[nm]], na.rm = TRUE),
             Orientado_a_perdida = is.finite(r) && r > 0,
             stringsAsFactors = FALSE)
}))
ORIENT_Z_OK <- all(ORIENT_Z$Orientado_a_perdida)
asegurar(ORIENT_Z_OK, paste0(
  "El panel de residuos estandarizados no está orientado a pérdida en ",
  paste(ORIENT_Z$Nodo[!ORIENT_Z$Orientado_a_perdida], collapse = ", "),
  ". W03 y H2.5 medirían la cola contraria en esos nodos. Revise si la Etapa 2.2 ",
  "cambió la convención de zL antes de continuar."))
# --- tabla-orientacion ---
guardar_tabla(ORIENT[c("Nodo", "Unidad", "Signo", "Correlacion_con_original",
               "q099", "q095", "mediana", "q005", "Orden_correcto")],
      paste0("Verificación de orientación de pérdida (E05.4c). La correlación con ",
             "la serie original debe valer exactamente el signo registrado en la ",
             "sección 4.1 del acta, y los cuantiles deben ordenarse de forma ",
             "decreciente de la cola adversa a la favorable."),
      digits = 4)
guardar_tabla(ORIENT_Z, paste0("Verificación de orientación del panel de residuos ",
                       "estandarizados heredado de la Etapa 2.2, que W03 y H2.5 usan ",
                       "sin volver a aplicarle el vector de signos."),
      digits = 4,
      nota = paste("La Etapa 2.2 guarda la z de la Fase 1 en los cuatro cruces y",
                   "zL = (L - mu_L)/sigma en los tres receptores. Las dos",
                   "convenciones coinciden en dejar el movimiento adverso arriba,",
                   "pero coincidir no es lo mismo que estar comprobado."))
# --- maestras ---
# Control doméstico compartido: cambio observado del rendimiento del Bono M,
# construido siempre desde el panel de pérdidas y nunca desde el panel que cambia
# entre W01 y W03.
ESTADO_BONO <- data.frame(Fecha = L_A$Fecha, estado_dy_bono = L_A$Bono_M)
# Muestra común de W01--W03. Se calcula sobre los insumos y se impone a las dos
# matrices, de modo que ambas tengan las mismas filas en el mismo orden.
FECHAS_COMUN <- Reduce(intersect, list(as.character(L_A$Fecha), as.character(Z_A$Fecha),
                                       as.character(SIG_A$Fecha), as.character(VIX_A$Fecha),
                                       as.character(ESTADO_BONO$Fecha)))
FECHAS_COMUN <- normalizar_fecha(sort(FECHAS_COMUN))
M_L <- construir_maestro_e24(L_A, SIG_A, VIX_A, contemporaneo = FALSE, VAR = VAR_EVT_A,
                         ESTADO_BONO = ESTADO_BONO, fechas = FECHAS_COMUN)
M_Z <- construir_maestro_e24(Z_A, SIG_A, VIX_A, contemporaneo = FALSE,
                         ESTADO_BONO = ESTADO_BONO, fechas = FECHAS_COMUN)
M_C <- construir_maestro_e24(L_A, SIG_A, VIX_A, contemporaneo = TRUE, VAR = VAR_EVT_A,
                         ESTADO_BONO = ESTADO_BONO, fechas = FECHAS_COMUN)
# Capa contemporánea: solo el EVENTO del emisor pasa al día t. La especificación
# declara las variables de estado rezagadas una observación (volatilidad
# condicional del receptor y cambio del rendimiento del Bono M), y esa datación
# no cambia en la sensibilidad. La matriz que arma construir_maestro_e24() con
# contemporaneo = TRUE fecha también los controles en t, y con el Bono M como
# receptor el control estado_dy_bono es idéntico a la variable dependiente: el
# ajuste cuantílico es exacto, la pendiente del cruce vale cero salvo ruido de
# máquina y su signo depende de la plataforma (en la tesis, 9 de 12 signos
# iguales a la base; en dos equipos con el mismo código, 8 y 10). Por eso se
# toman los controles de la matriz rezagada, fecha por fecha, y del armado
# contemporáneo solo la fecha, las pérdidas y el VaR del emisor. Con false en
# config.yml se conserva la capa de la tesis.
if (!isFALSE(CFG$fase2$riesgo_extremo$controles_rezagados_en_capa_contemporanea)) {
  COLS_EVENTO <- c("Fecha_x", grep("^(x|u)_", names(M_C), value = TRUE))
  M_C <- merge(M_L[setdiff(names(M_L), COLS_EVENTO)], M_C[c("Fecha", COLS_EVENTO)],
               by = "Fecha")
  M_C <- M_C[order(M_C$Fecha), names(M_L), drop = FALSE]
  rownames(M_C) <- NULL
  asegurar(nrow(M_C) == nrow(M_L) && all(M_C$Fecha == M_C$Fecha_x),
           "La capa contemporánea no quedó alineada con la matriz rezagada.")
}
M_B <- construir_maestro_e24(L_B, SIG_B, VIX_A, contemporaneo = FALSE, VAR = VAR_EVT_B,
                         ESTADO_BONO = data.frame(Fecha = L_B$Fecha,
                                                  estado_dy_bono = L_B$Bono_M))
M_IDIO <- construir_maestro_e24(L_IDIO_A, SIG_A, VIX_A, contemporaneo = FALSE,
                            ESTADO_BONO = ESTADO_BONO, fechas = FECHAS_COMUN)
# Comprobación explícita, no supuesto: el bootstrap empareja por posición.
PAREADAS_OK <- nrow(M_L) == nrow(M_Z) && identical(M_L$Fecha, M_Z$Fecha) &&
  identical(M_L$Fecha_x, M_Z$Fecha_x)
asegurar(PAREADAS_OK, paste0(
  "Las matrices maestras de W01 y W03 no comparten filas ni orden (",
  nrow(M_L), " frente a ", nrow(M_Z), "). Con la misma semilla, el bootstrap ",
  "remuestrearía filas distintas y el par (W01, W03) de cada réplica no sería ",
  "comparable, que es justamente lo que H2.5 contrasta."))
TRAZA <- do.call(rbind, list(
  trazabilidad_e24(M_L, "W01/W02 (pérdidas, A, rezagada)"),
  trazabilidad_e24(M_Z, "W03 (residuos, A, rezagada)"),
  trazabilidad_e24(M_C, "Contemporánea (sensibilidad)"),
  trazabilidad_e24(M_B, "Alineación B"),
  trazabilidad_e24(M_IDIO, "Componentes idiosincráticos")))
MAESTRAS <- list(L = M_L, Z = M_Z)
VARIANTES_DE <- list(L = c("W01", "W02"), Z = "W03")
PUNTO <- lapply(names(MAESTRAS), function(nm)
  vector_covar_e24(MAESTRAS[[nm]], VARIANTES_DE[[nm]], CFG24$taus, PARES_ORD))
names(PUNTO) <- names(MAESTRAS)
# Estado celda a celda sobre la muestra observada, antes del bootstrap costoso.
CELDAS <- do.call(rbind, lapply(names(MAESTRAS), function(nm)
  estado_celdas_e24(MAESTRAS[[nm]], VARIANTES_DE[[nm]], CFG24$taus, PARES_ORD, nm)))
CELDAS_FALLIDAS <- CELDAS[CELDAS$Estado != "ok", , drop = FALSE]
CELDAS_OK <- nrow(CELDAS_FALLIDAS) == 0L
UNIVERSO_ESTATICO <- length(VARIANTES_DE$L) * length(CFG24$taus) * nrow(PARES_ORD) +
  length(VARIANTES_DE$Z) * length(CFG24$taus) * nrow(PARES_ORD)
# Los fallos de identificación se detienen ANTES del bootstrap: gastar horas de
# remuestreo sobre una matriz singular y descubrirlo en la tabla de controles es
# el orden equivocado. La corrida se interrumpe con el diagnóstico a la vista.
if (!CELDAS_OK) {
  print(utils::head(CELDAS_FALLIDAS[c("Panel", "Variante", "Tau", "Fuente",
                                      "Receptor", "Estado", "Rango", "Columnas")], 30L))
}
asegurar(CELDAS_OK, paste0(
  nrow(CELDAS_FALLIDAS), " de ", nrow(CELDAS), " celdas estáticas no se estimaron. ",
  "Estados observados: ",
  paste(names(table(CELDAS_FALLIDAS$Estado)), table(CELDAS_FALLIDAS$Estado),
        sep = " x", collapse = "; "),
  ". Revise la identificación de la matriz de diseño antes de lanzar el bootstrap."))
# La cobertura se agrega desde CELDAS, que ya trae las tres proporciones por
# celda. E05.8(c): la condición correcta con empates no es una igualdad, es que
# 1 - tau quede entre la proporción estrictamente por encima y la que incluye
# los residuos numéricamente nulos.
# Holgura de una observación a cada lado. Las condiciones de primer orden
# garantizan que 1 - tau quede en el intervalo, pero la detección numérica de un
# residuo nulo puede fallar en una observación aislada y estrechar el intervalo
# en 1/n. Con n del orden de varios miles, 1/n es dos órdenes de magnitud menor
# que 1 - tau, de modo que la holgura no vuelve vacua la prueba: sigue
# detectando un cuantil mal orientado o una serie mal construida, que desvían la
# cobertura en décimas, no en una observación.
HOLGURA_COB <- 1.5 / stats::median(CELDAS$N, na.rm = TRUE)
CELDAS$Cobertura_en_intervalo <-
  (1 - CELDAS$Tau) >= CELDAS$Cobertura_estricta - HOLGURA_COB &
  (1 - CELDAS$Tau) <= CELDAS$Cobertura_inclusiva + HOLGURA_COB
COBERTURA <- do.call(rbind, lapply(
  split(CELDAS, list(CELDAS$Variante, CELDAS$Tau), drop = TRUE), function(z) {
    dentro <- z$Cobertura_en_intervalo
    data.frame(Variante = z$Variante[1L], Tau = z$Tau[1L], Esperada = 1 - z$Tau[1L],
               Media_estricta = mean(z$Cobertura_estricta, na.rm = TRUE),
               Media_inclusiva = mean(z$Cobertura_inclusiva, na.rm = TRUE),
               Max_residuos_nulos = suppressWarnings(max(z$Residuos_nulos, na.rm = TRUE)),
               Celdas_en_intervalo = sum(dentro, na.rm = TRUE),
               Celdas = length(dentro),
               Maxima_desviacion = suppressWarnings(
                 max(abs(z$Cobertura_estricta - (1 - z$Tau[1L])), na.rm = TRUE)),
               Cumple = all(dentro, na.rm = TRUE) && !anyNA(dentro),
               stringsAsFactors = FALSE)
  }))
row.names(COBERTURA) <- NULL
COBERTURA <- COBERTURA[order(COBERTURA$Variante, -COBERTURA$Tau), , drop = FALSE]
COBERTURA_OK <- all(COBERTURA$Cumple)
if (!COBERTURA_OK) {
  print(COBERTURA)
  print(utils::head(CELDAS[!CELDAS$Cobertura_en_intervalo,
                           c("Variante", "Tau", "Fuente", "Receptor", "N",
                             "Cobertura_estricta", "Cobertura_inclusiva",
                             "Residuos_nulos")], 20L))
}
asegurar(COBERTURA_OK, paste0(
  "La condición de cuantil de E05.4(a), leída con empates según E05.8(c) y con ",
  "holgura de una observación (", fp(HOLGURA_COB, 6), "), falla en ",
  sum(COBERTURA$Celdas - COBERTURA$Celdas_en_intervalo), " celdas. ",
  "Es un defecto de implementación y se resuelve antes de estimar nada más. ",
  "La comprobación ocurre ANTES del bootstrap, de modo que la parada no cuesta ",
  "tiempo de remuestreo."))
# --- tabla-cobertura ---
guardar_tabla(COBERTURA, paste0("Verificación de cuantil de la sección 4.3 del acta, leída con ",
                        "empates según E05.8(c): cobertura dentro de muestra del cuantil ",
                        "condicional ajustado, sobre los 24 pares ordenados de cada ",
                        "combinación de variante y cuantil."),
      digits = 5,
      nota = paste("Media_estricta es la proporción de residuos estrictamente positivos y",
                   "Media_inclusiva la que añade los numéricamente nulos. La condición no",
                   "es una igualdad: exige que 1 - tau quede ENTRE ambas, con holgura de",
                   "una observación. E05.4(a) declara este control de implementación; su",
                   "cumplimiento no es evidencia a favor de ninguna hipótesis, y su",
                   "incumplimiento señalaría un error de especificación o de convergencia."))
# --- bootstrap ---
# La firma de la caché incorpora el código de estimación (las funciones de
# R/fase2_cola.R), la configuración completa, los insumos y un resumen del
# contenido de las matrices: un cambio en cualquiera invalida las réplicas.
FIRMA_CODIGO_EFECTIVA <- hash_e22(readLines(here::here("R", "fase2_cola.R"), encoding = "UTF-8"))
FIRMA_ESTIMACION <- hash_e22(list(
  entradas = FIRMA_ENTRADAS, codigo = FIRMA_CODIGO_EFECTIVA, cfg = CFG24,
  resolucion = RESOLUCION, pares = PARES_ORD, variantes = VARIANTES_DE,
  maestras = lapply(MAESTRAS, huella_matriz_e24)))
BOOT <- list()
for (nm in names(MAESTRAS)) for (l in CFG24$bloques)
  BOOT[[paste0(nm, "_l", l)]] <- correr_boot_e24(nm, l)
ESTADO_BOOT <- do.call(rbind, lapply(names(BOOT), function(k) {
  z <- BOOT[[k]]
  data.frame(Bloque_panel = k, B = z$B, No_nulas = z$no_nulas,
             Utilizables = z$utilizables,
             Celdas_con_fallo = sum(z$fallos_por_celda > 0),
             Fallos_maximos_en_una_celda = if (length(z$fallos_por_celda))
               max(z$fallos_por_celda) else 0L,
             Resolucion_p = 2 / (z$utilizables + 1),
             stringsAsFactors = FALSE)
}))
BOOT_OK <- all(ESTADO_BOOT$Utilizables >= CFG24$minimo_replicas)
COMBINACIONES <- do.call(rbind, lapply(names(MAESTRAS), function(nm)
  expand.grid(Panel = nm, Variante = VARIANTES_DE[[nm]], Tau = CFG24$taus,
              stringsAsFactors = FALSE)))
CALIBRACION <- do.call(rbind, lapply(seq_len(nrow(COMBINACIONES)), function(i) {
  nm <- COMBINACIONES$Panel[i]; v <- COMBINACIONES$Variante[i]; tau <- COMBINACIONES$Tau[i]
  clave <- paste("DIAG", v, fp(tau, 2), sep = "__")
  est <- unname(PUNTO[[nm]][clave])
  do.call(rbind, lapply(CFG24$bloques, function(l) {
    bo <- BOOT[[paste0(nm, "_l", l)]]
    b <- if (nrow(bo$muestras)) bo$muestras[, clave] else numeric()
    # Sin na.rm: las réplicas del objeto ya son las utilizables, y el agregado
    # sólo existe cuando sus 24 celdas existen (E05.8b). Si el diagnóstico de la
    # muestra observada no es finito, o no hay réplicas suficientes, la
    # combinación queda no calibrada y no se rescata con un denominador menor.
    ok_base <- is.finite(est) && abs(est) > 0 && length(b) >= CFG24$minimo_replicas &&
      all(is.finite(b))
    med <- if (ok_base) stats::median(b) else NA_real_
    frac <- if (ok_base) mean(b < est) else NA_real_
    rel <- if (ok_base) abs(med - est) / abs(est) else NA_real_
    data.frame(Panel = nm, Variante = v, Tau = tau, Bloque = l,
               Diagnostico = est, Mediana = med, Sesgo_relativo = rel,
               Fraccion_debajo = frac, Replicas = length(b),
               Pasa = isTRUE(is.finite(rel) && rel <= CFG24$tolerancia_relativa &&
                 frac >= CFG24$franja_centrado[1L] && frac <= CFG24$franja_centrado[2L]),
               stringsAsFactors = FALSE)
  }))
}))
BLOQUE_REGISTRO <- vapply(seq_len(nrow(COMBINACIONES)), function(i) {
  z <- CALIBRACION[CALIBRACION$Panel == COMBINACIONES$Panel[i] &
                     CALIBRACION$Variante == COMBINACIONES$Variante[i] &
                     abs(CALIBRACION$Tau - COMBINACIONES$Tau[i]) < 1e-12, ]
  ok <- z$Bloque[z$Pasa]
  if (!length(ok)) NA_integer_ else as.integer(min(ok))
}, integer(1))
names(BLOQUE_REGISTRO) <- paste(COMBINACIONES$Panel, COMBINACIONES$Variante,
                                fp(COMBINACIONES$Tau, 2), sep = "__")
SIN_CALIBRAR <- names(BLOQUE_REGISTRO)[is.na(BLOQUE_REGISTRO)]
# Cuando una combinación no calibra, sus intervalos se reportan igualmente, con
# la longitud mayor de la rejilla, pero rotulados como descriptivos: E05.1(e).
BLOQUE_USO <- ifelse(is.na(BLOQUE_REGISTRO), max(CFG24$bloques), BLOQUE_REGISTRO)
names(BLOQUE_USO) <- names(BLOQUE_REGISTRO)
CALIBRACION_ANCHO <- do.call(rbind, lapply(seq_len(nrow(COMBINACIONES)), function(i) {
  z <- CALIBRACION[CALIBRACION$Panel == COMBINACIONES$Panel[i] &
                     CALIBRACION$Variante == COMBINACIONES$Variante[i] &
                     abs(CALIBRACION$Tau - COMBINACIONES$Tau[i]) < 1e-12, ]
  fila <- data.frame(Combinacion = names(BLOQUE_REGISTRO)[i],
                     Diagnostico = z$Diagnostico[1L], stringsAsFactors = FALSE)
  for (l in CFG24$bloques) {
    fila[[paste0("Sesgo_l", l)]] <- z$Sesgo_relativo[z$Bloque == l]
    fila[[paste0("Frac_l", l)]] <- z$Fraccion_debajo[z$Bloque == l]
  }
  fila$Bloque_registro <- if (is.na(BLOQUE_REGISTRO[i])) "ninguno" else
    as.character(BLOQUE_REGISTRO[i])
  fila
}))
# --- tabla-calibracion ---
guardar_tabla(CALIBRACION_ANCHO,
      paste0("Prueba de calibración de E05.1(d) por combinación y longitud de bloque. ",
             "El diagnóstico es el promedio, sobre los 24 pares ordenados, del valor ",
             "absoluto del ΔCoVaR normalizado por el rango intercuartílico del receptor. ",
             "El sesgo es relativo y su tolerancia es ",
             fp(CFG24$tolerancia_relativa, 3), "; la fracción de réplicas por debajo de la ",
             "estimación debe caer en [", fp(CFG24$franja_centrado[1L], 2), ", ",
             fp(CFG24$franja_centrado[2L], 2), "]."),
      digits = 4, cuerpo = "\\scriptsize")
# --- lectura-calibracion ---
n_cal <- sum(!is.na(BLOQUE_REGISTRO)); n_tot <- length(BLOQUE_REGISTRO)
traj <- stats::aggregate(Sesgo_relativo ~ Bloque, data = CALIBRACION, FUN = mean)
# P-R11. La versión anterior comparaba sólo el primer y el último bloque y, si el
# primero era mayor, escribía "el sesgo cae con la longitud del bloque, que es
# la firma del mecanismo". Con una trayectoria que sube en medio, la frase
# contradecía los números impresos en la misma oración. Ahora se exige
# monotonía, y se reporta también la combinación que decide H2.4.
BAJA_MONOTONA <- nrow(traj) >= 2L && all(diff(traj$Sesgo_relativo) < 0)
traj_w01 <- CALIBRACION[CALIBRACION$Panel == "L" & CALIBRACION$Variante == "W01" &
                          abs(CALIBRACION$Tau - 0.99) < 1e-12, c("Bloque", "Sesgo_relativo")]
traj_w01 <- traj_w01[order(traj_w01$Bloque), , drop = FALSE]
# --- intervalos ---
INTERVALOS <- do.call(rbind, lapply(seq_len(nrow(COMBINACIONES)), function(i) {
  nm <- COMBINACIONES$Panel[i]; v <- COMBINACIONES$Variante[i]; tau <- COMBINACIONES$Tau[i]
  clave <- names(BLOQUE_REGISTRO)[i]
  l <- BLOQUE_USO[[clave]]
  b <- BOOT[[paste0(nm, "_l", l)]]
  sel <- grepl(paste0("^(D|N|G|CM|CE)__", v, "__", fp(tau, 2), "__"), names(PUNTO[[nm]]))
  z <- intervalos_covar_e24(PUNTO[[nm]][sel], b)
  registrado <- unname(BLOQUE_REGISTRO[i])   # sin el nombre, que data.frame() descartaría con un aviso
  cbind(partir_metrica_e24(z$Metrica), z[setdiff(names(z), "Metrica")],
        Bloque = l, Calibrado = !is.na(registrado),
        Uso = ifelse(is.na(registrado), "Descriptivo", "Registro"),
        stringsAsFactors = FALSE)
}))
INTERVALOS$Signo_percentil <- signo_excluye_e24(INTERVALOS$LI, INTERVALOS$LS)
INTERVALOS$Signo_basico <- signo_excluye_e24(INTERVALOS$LI_basico, INTERVALOS$LS_basico)
INTERVALOS$Invariante <- !is.na(INTERVALOS$Signo_percentil) &
  !is.na(INTERVALOS$Signo_basico) &
  INTERVALOS$Signo_percentil == INTERVALOS$Signo_basico
INTERVALOS$Distinto_de_cero <- INTERVALOS$Invariante & INTERVALOS$Signo_percentil != 0L
# Lectura permisiva, sólo para la prueba de invariancia del veredicto: la celda
# discrepante se cuenta como distinta de cero si el intervalo de registro lo
# dice. Nunca se usa para reportar la celda, sólo para comprobar si la
# discrepancia llega a cambiar el veredicto agregado de H2.4.
INTERVALOS$Distinto_permisivo <- !is.na(INTERVALOS$Signo_percentil) &
  INTERVALOS$Signo_percentil != 0L
NOTA_INTERVALOS <- paste(
  "Clave: LI y LS, intervalo de percentil al 95 por ciento; LIb y LSb, intervalo",
  "básico; Med.b, mediana de las réplicas; Sesgo, mediana menos estimación; p,",
  "valor p bilateral de réplicas; B, réplicas utilizables; l, longitud de bloque",
  "de registro; Cen., estimación dentro del intervalo de percentil; Dist.,",
  "distinto de cero bajo ambas construcciones y con el mismo signo (E05.8e).")
# --- inferencia-e06 ---
# ===========================================================================
# E06.1. Inferencia analítica para la regresión cuantílica con dependencia.
#
# Por qué existe este bloque. El remuestreo de bloques de E05.1 no superó su
# propia prueba de calibración en W01 con tau = 0.99, que es la combinación que
# decide la cláusula 1 de H2.4, y por E05.1(e) eso deja la hipótesis central del
# capítulo no evaluable. La Enmienda E06 NO relaja esa prueba ni toca el
# remuestreo: registra un SEGUNDO procedimiento de inferencia, independiente del
# primero, con su propia validación fijada antes de mirar el veredicto.
#
# Qué se estima. El ΔCoVaR de una celda es, por construcción,
#
#     Delta = beta_tau * ( q_tau(x) - q_0.5(x) ),
#
# y el multiplicador es una constante ESTRICTAMENTE POSITIVA, porque tau > 0.5 y
# la serie emisora está orientada a pérdida. De ahí se sigue algo que simplifica
# el problema y que conviene dejar escrito: contrastar Delta = 0 es exactamente
# contrastar beta_tau = 0, y el signo de Delta es el signo de beta. La banda de
# error del ΔCoVaR no necesita remuestrear el estadístico completo; basta con la
# distribución de un coeficiente de regresión cuantílica, para la que existe
# teoría asintótica estándar.
#
# Cómo se estima la varianza. Bajo dependencia serial,
#
#     sqrt(n) ( beta_hat - beta )  ->  N( 0 , H^{-1} J H^{-1} ),
#     H = (1/n) sum_i f_i(0|x_i) x_i x_i' ,
#     J = Var( (1/sqrt(n)) sum_t psi_tau(u_t) x_t ),  psi_tau(u) = tau - 1{u<0}.
#
# H se estima por el método de Hendricks y Koenker: la densidad condicional en
# el cuantil se obtiene diferenciando dos ajustes vecinos, en tau+h y tau-h, con
# h de Hall y Sheather acotado para que ambos queden dentro del intervalo
# unitario. J se estima con núcleo de Bartlett y K rezagos, que es la corrección
# de Newey y West aplicada al proceso de puntajes: bajo independencia J se
# reduce a tau(1-tau) E[x x'], y con K = 0 este estimador devuelve ese caso.
#
# Lo que este procedimiento NO hereda del remuestreo es su defecto: no
# reconstruye pseudomuestras, de modo que no puede destruir el agrupamiento
# conjunto de realizaciones extremas ni atenuar por esa vía la pendiente
# cuantílica, que es el mecanismo que el propio documento identificó como causa
# probable del descentramiento.
# ===========================================================================
# La configuración de E06 va en un objeto SEPARADO de CFG a propósito. CFG entra
# en FIRMA_ESTIMACION, de modo que añadirle una clave invalidaría la caché del
# remuestreo entero y obligaría a repetir horas de cómputo que esta enmienda no
# altera. La firma de la caché propia de E06 sí incluye CFG_E06.
CFG_E06 <- list(
  variante = "W01",
  tau = 0.99,
  nivel = CFG24$nivel,
  # Rezagos del núcleo de Bartlett. El base es la regla de Newey y West,
  # K = floor(4 (n/100)^(2/9)); la rejilla sirve para la prueba de invariancia.
  K_multiplos = c(0L, 1L, 2L, 4L),
  # Validación por placebo: rotaciones circulares de las columnas emisoras.
  placebo_R = if (MODO == "completo") 150L else 20L,
  placebo_margen = 0.05,
  cobertura_minima = 0.90,
  cobertura_celda_minima = 0.85,
  cobertura_conservadora = 0.98,
  semilla_placebo = CFG24$semilla + 1L,
  # Marca de revisión del código de E06. Entra en FIRMA_E06 e invalida la caché
  # de esta enmienda, y sólo la de esta enmienda: la del remuestreo de E05.1
  # depende de CFG y de la huella declarada, y sigue siendo válida. Sin esta
  # marca, corregir el estimador reutilizaría en silencio los resultados
  # defectuosos, porque la firma de caché se ancla en la huella DECLARADA del
  # documento y no en su código vigente.
  revision = "E06-r2 (corrección del truncamiento de la densidad)"
)
K_BASE <- max(1L, as.integer(floor(4 * (nrow(MAESTRAS[["L"]]) / 100)^(2 / 9))))
K_REJILLA <- sort(unique(as.integer(CFG_E06$K_multiplos * K_BASE)))
FIRMA_E06 <- hash_e22(list(FIRMA_ESTIMACION, "E06_ANALITICA", CFG_E06, K_REJILLA,
                       huella_matriz_e24(MAESTRAS[["L"]]), huella_matriz_e24(MAESTRAS[["Z"]])))
# Familia registrada: los 12 pares de dirección cambiario a mercado, W01,
# tau = 0.99, sobre toda la rejilla de rezagos.
PARES_FAM <- expand.grid(Fuente = FX, Receptor = MX3, stringsAsFactors = FALSE)
E06_REG <- cache_obj(file.path(DIR_CACHE24, "e06", "analitica_registrada.rds"), FIRMA_E06,
  function() do.call(rbind, lapply(K_REJILLA, function(k)
    do.call(rbind, lapply(seq_len(nrow(PARES_FAM)), function(i)
      celda_e06_e24(MAESTRAS[["L"]], PARES_FAM$Fuente[i], PARES_FAM$Receptor[i],
                CFG_E06$tau, CFG_E06$variante, k))))))
# Compañía descriptiva: el resto de combinaciones con el rezago base, para que
# el cuadro analítico cubra el mismo universo que el del remuestreo y no sólo la
# celda que decide.
E06_OTRAS <- cache_obj(file.path(DIR_CACHE24, "e06", "analitica_otras.rds"), FIRMA_E06,
  function() {
    comb <- rbind(
      data.frame(Panel = "L", Variante = "W01", Tau = 0.95, stringsAsFactors = FALSE),
      data.frame(Panel = "L", Variante = "W02", Tau = c(0.99, 0.95), stringsAsFactors = FALSE),
      data.frame(Panel = "Z", Variante = "W03", Tau = c(0.99, 0.95), stringsAsFactors = FALSE))
    do.call(rbind, lapply(seq_len(nrow(comb)), function(r)
      do.call(rbind, lapply(seq_len(nrow(PARES_FAM)), function(i)
        celda_e06_e24(MAESTRAS[[comb$Panel[r]]], PARES_FAM$Fuente[i], PARES_FAM$Receptor[i],
                  comb$Tau[r], comb$Variante[r], K_BASE)))))
  })
E06_REG$Signo <- marca_signo_e24(E06_REG)
E06_REG$Distinto <- !is.na(E06_REG$Signo) & E06_REG$Signo != 0L
E06_OTRAS$Signo <- marca_signo_e24(E06_OTRAS)
E06_OTRAS$Distinto <- !is.na(E06_OTRAS$Signo) & E06_OTRAS$Signo != 0L
E06_FAM <- E06_REG[E06_REG$K == K_BASE, ]
E06_COMPLETA <- nrow(E06_FAM) == 12L && all(is.finite(E06_FAM$se))
E06_POR_K <- do.call(rbind, lapply(K_REJILLA, function(k) {
  z <- E06_REG[E06_REG$K == k, ]
  data.frame(K = k, Celdas_distintas = sum(z$Distinto, na.rm = TRUE),
             Cruces_que_cumplen = sum(vapply(FX, function(f)
               sum(z$Distinto[z$Fuente == f], na.rm = TRUE) >= 2L, logical(1))),
             Clausula_1 = veredicto_c1_e24(z), stringsAsFactors = FALSE)
}))
E06_INVARIANTE <- length(unique(E06_POR_K$Clausula_1)) == 1L
FIRMA_PLACEBO <- hash_e22(list(FIRMA_E06, "E06_PLACEBO", K_BASE, CFG_E06$placebo_R))
PLACEBO <- cache_obj(file.path(DIR_CACHE24, "e06", "placebo.rds"), FIRMA_PLACEBO,
  function() placebo_e06_e24(MAESTRAS[["L"]], CFG_E06$tau, CFG_E06$variante, K_BASE,
                         CFG_E06$placebo_R, CFG_E06$semilla_placebo,
                         CFG_E06$placebo_margen))
PLACEBO$Valido <- is.finite(PLACEBO$LI) & is.finite(PLACEBO$LS)
PLACEBO$Cubre <- PLACEBO$Valido & PLACEBO$LI <= 0 & PLACEBO$LS >= 0
COBERTURA_CELDA <- do.call(rbind, lapply(
  split(PLACEBO, paste(PLACEBO$Fuente, PLACEBO$Receptor)), function(z)
    data.frame(Par = paste(ETIQUETA_CORTA[z$Fuente[1L]], "->",
                           ETIQUETA_CORTA[z$Receptor[1L]]),
               Replicas_validas = sum(z$Valido),
               Cobertura = if (sum(z$Valido)) mean(z$Cubre[z$Valido]) else NA_real_,
               stringsAsFactors = FALSE)))
row.names(COBERTURA_CELDA) <- NULL
COBERTURA_CELDA <- COBERTURA_CELDA[order(COBERTURA_CELDA$Cobertura), ]
COBERTURA_FAMILIA <- if (any(PLACEBO$Valido)) mean(PLACEBO$Cubre[PLACEBO$Valido]) else NA_real_
E06_VALIDA <- isTRUE(E06_COMPLETA) &&
  is.finite(COBERTURA_FAMILIA) && COBERTURA_FAMILIA >= CFG_E06$cobertura_minima &&
  all(is.finite(COBERTURA_CELDA$Cobertura)) &&
  all(COBERTURA_CELDA$Cobertura >= CFG_E06$cobertura_celda_minima)
E06_CONSERVADORA <- is.finite(COBERTURA_FAMILIA) &&
  COBERTURA_FAMILIA > CFG_E06$cobertura_conservadora
# --- E06.3. Conteo por cruce y familia de Holm con los valores p analíticos ---
CONTEO_CRUCE_E06 <- do.call(rbind, lapply(FX, function(f) {
  z <- E06_FAM[E06_FAM$Fuente == f, ]
  data.frame(Cruce = ETIQUETA[[f]], Mercados_distintos = sum(z$Distinto, na.rm = TRUE),
             De = nrow(z), Cumple = sum(z$Distinto, na.rm = TRUE) >= 2L,
             stringsAsFactors = FALSE)
}))
H24_C1_E06 <- all(CONTEO_CRUCE_E06$Cumple)
HOLM_E06 <- data.frame(
  Componente = paste0("H2.4: ", ETIQUETA_CORTA[E06_FAM$Fuente], " -> ",
                      ETIQUETA_CORTA[E06_FAM$Receptor]),
  p = E06_FAM$p, stringsAsFactors = FALSE)
HOLM_E06 <- HOLM_E06[order(HOLM_E06$p), ]
m_e06 <- nrow(HOLM_E06)
HOLM_E06$p_Holm <- cummax(pmin((m_e06 - seq_len(m_e06) + 1) * HOLM_E06$p, 1))
HOLM_E06$Rechaza_05 <- is.finite(HOLM_E06$p_Holm) & HOLM_E06$p_Holm <= 0.05
# --- tabla-w01-99 ---
guardar_tabla(cuadro_delta_e24("W01", 0.99, "FX->MX"),
      paste0("W01. ΔCoVaR al uno por ciento ($\\tau=0.99$), dirección cambiario a mercado ",
             "mexicano, con variables de estado y evento condicionante rezagado un día. ",
             "Unidades del receptor."),
      digits = 4, cuerpo = "\\scriptsize",
      nota = paste(NOTA_INTERVALOS,
                   "Uso = Descriptivo significa que la combinación no pasó la prueba de",
                   "calibración y el intervalo no sostiene veredicto."))
# --- tabla-w01-95 ---
guardar_tabla(cuadro_delta_e24("W01", 0.95, "FX->MX"),
      "W01. ΔCoVaR al cinco por ciento ($\\tau=0.95$), dirección cambiario a mercado mexicano.",
      digits = 4, cuerpo = "\\scriptsize", nota = NOTA_INTERVALOS)
# --- lectura-w01 ---
z99 <- INTERVALOS[INTERVALOS$Tipo == "D" & INTERVALOS$Variante == "W01" &
                    abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
# Los promedios y ordenamientos usan la métrica NORMALIZADA, no la natural:
# promediar por ciento diario del IPC con puntos base del Bono M y de la TIIE
# daría un ranking que cambiaría solo con reexpresar las tasas en otra unidad.
n99 <- INTERVALOS[INTERVALOS$Tipo == "N" & INTERVALOS$Variante == "W01" &
                    abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
n_distinto <- sum(z99$Distinto_de_cero)
RIC_RECEPTOR <- vapply(MX3, function(nm) {
  q <- stats::quantile(M_L[[paste0("y_", nm)]], c(0.75, 0.25), type = 6, names = FALSE)
  q[1L] - q[2L]
}, numeric(1))
PASO_RECEPTOR <- vapply(MX3, function(nm) paso_minimo_e24(M_L[[paste0("y_", nm)]]), numeric(1))
ESCALA_RECEPTOR <- data.frame(
  Receptor = unname(ETIQUETA[MX3]), Unidad = unname(UNIDAD[MX3]),
  RIC = unname(RIC_RECEPTOR), Paso_minimo = unname(PASO_RECEPTOR),
  Pasos_en_el_RIC = unname(RIC_RECEPTOR / PASO_RECEPTOR),
  Media_abs_natural = unname(vapply(MX3, function(nm)
    mean(abs(z99$Estimacion[z99$Receptor == nm]), na.rm = TRUE), numeric(1))),
  Media_abs_normalizada = unname(vapply(MX3, function(nm)
    mean(abs(n99$Estimacion[n99$Receptor == nm]), na.rm = TRUE), numeric(1))),
  stringsAsFactors = FALSE)
row.names(ESCALA_RECEPTOR) <- NULL
ESCALA_RECEPTOR <- ESCALA_RECEPTOR[order(ESCALA_RECEPTOR$Pasos_en_el_RIC), ]
RIC_ESTRECHO <- ESCALA_RECEPTOR[is.finite(ESCALA_RECEPTOR$Pasos_en_el_RIC) &
                                  ESCALA_RECEPTOR$Pasos_en_el_RIC <= 4, , drop = FALSE]
# Comparacion legitima: solo entre receptores que comparten unidad natural.
CMP_UNIDAD <- local({
  g <- split(ESCALA_RECEPTOR, ESCALA_RECEPTOR$Unidad)
  g <- g[vapply(g, nrow, integer(1)) >= 2L]
  if (!length(g)) return(NULL)
  z <- g[[which.max(vapply(g, nrow, integer(1)))]]
  list(unidad = z$Unidad[1L],
       nat = z[order(-z$Media_abs_natural), c("Receptor", "Media_abs_natural")],
       nor = z[order(-z$Media_abs_normalizada), c("Receptor", "Media_abs_normalizada")])
})
INVIERTE_ORDEN <- !is.null(CMP_UNIDAD) &&
  !identical(CMP_UNIDAD$nat$Receptor, CMP_UNIDAD$nor$Receptor)
por_receptor <- resumen_por_e24("Receptor")
por_fuente <- resumen_por_e24("Fuente")
guardar_tabla(ESCALA_RECEPTOR,
      paste0("Escala de cada receptor: el denominador con que se construye la metrica ",
             "normalizada, y lo que ese denominador vale medido en pasos minimos de la ",
             "propia serie."),
      digits = 4, cuerpo = "\\scriptsize",
      nota = paste("RIC es el rango intercuartilico de la serie de perdida del receptor",
                   "sobre la muestra maestra, que es exactamente el divisor de la",
                   "columna normalizada de todos los cuadros de esta etapa.",
                   "Paso_minimo es la menor diferencia no nula entre valores distintos",
                   "observados de esa serie. Pasos_en_el_RIC es el cociente de ambos:",
                   "cuantos pasos de cotizacion caben entre el primer y el tercer",
                   "cuartil. Las dos ultimas columnas son medias de valores absolutos",
                   "sobre los cuatro cruces, en unidad natural y normalizada, y permiten",
                   "ver si el divisor cambia el ordenamiento. El cuadro es descriptivo y",
                   "ninguna regla registrada lo usa."))
if (!is.null(CMP_UNIDAD)) {
}
CAL_W01_99 <- !is.na(BLOQUE_REGISTRO[["L__W01__0.99"]])
# P-R3. La version anterior tomaba el valor ABSOLUTO de la mediana del receptor
# que encabeza y describia el resultado como un desplazamiento adicional del
# cuantil de perdida. Cuando ese receptor tiene ΔCoVaR negativo, eso invierte el
# sentido economico de la cifra y contradice tanto la nota del cuadro de
# ordenamiento de W04 como el resumen economico final, que la reportan con
# signo. La mediana se reporta ahora CON SIGNO y la direccion se dice en
# palabras, que es la regla que el propio documento fija.
TOP_REC <- por_receptor$Clave[1L]
TOP_MEDIANA <- stats::median(z99$Estimacion[z99$Receptor == TOP_REC], na.rm = TRUE)
# --- lectura-w01-95 ---
# Comparación entre los dos cuantiles registrados sobre la MISMA métrica
# adimensional. Es la pregunta de si la dependencia se intensifica al entrar más
# en la cola, que es distinta de si existe dependencia en la cola.
n95 <- INTERVALOS[INTERVALOS$Tipo == "N" & INTERVALOS$Variante == "W01" &
                    abs(INTERVALOS$Tau - 0.95) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
PROF <- merge(n99[c("Fuente", "Receptor", "Estimacion")],
              n95[c("Fuente", "Receptor", "Estimacion")],
              by = c("Fuente", "Receptor"), suffixes = c("_99", "_95"))
PROF$Razon <- ifelse(is.finite(PROF$Estimacion_95) & abs(PROF$Estimacion_95) > 0,
                     abs(PROF$Estimacion_99) / abs(PROF$Estimacion_95), NA_real_)
PROF_R <- do.call(rbind, lapply(split(PROF, PROF$Receptor), function(z) data.frame(
  Receptor = unname(ETIQUETA_CORTA[z$Receptor[1L]]),
  Magnitud_media_99 = mean(abs(z$Estimacion_99), na.rm = TRUE),
  Magnitud_media_95 = mean(abs(z$Estimacion_95), na.rm = TRUE),
  Razon_99_95 = mean(abs(z$Estimacion_99), na.rm = TRUE) /
    mean(abs(z$Estimacion_95), na.rm = TRUE),
  stringsAsFactors = FALSE)))
row.names(PROF_R) <- NULL
PROF_R <- PROF_R[order(-PROF_R$Razon_99_95), ]
RAZON_PROF <- stats::median(PROF$Razon, na.rm = TRUE)
CRECE_PROF <- sum(PROF$Razon > 1, na.rm = TRUE)
guardar_tabla(PROF_R, paste0("Profundidad de la cola: magnitud media del ΔCoVaR normalizado por el ",
                     "rango intercuartílico del receptor, en $\\tau=0.99$ y en $\\tau=0.95$, ",
                     "sobre los 12 pares de dirección cambiario a mercado."),
      digits = 4,
      nota = paste("Razon\\_99\\_95 mayor que uno significa que la dependencia estimada",
                   "es más intensa cuanto más adentro de la cola se mide. Ambas",
                   "combinaciones se reportan con intervalos descriptivos si su",
                   "remuestreo no calibró."))
# --- tabla-w01-inversa ---
guardar_tabla(cuadro_delta_e24("W01", 0.99, "MX->FX"),
      paste0("W01. Dirección inversa, de mercado mexicano a cruce, al uno por ciento. ",
             "Se reporta como verificación: no entra en la regla de H2.4 ni en la familia ",
             "de Holm (E05.3)."),
      digits = 4, cuerpo = "\\scriptsize", nota = NOTA_INTERVALOS)
# --- lectura-inversa ---
zinv <- INTERVALOS[INTERVALOS$Tipo == "D" & INTERVALOS$Variante == "W01" &
                     abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% MX3, ]
# --- tabla-w02 ---
guardar_tabla(cuadro_delta_e24("W02", 0.99, "FX->MX"),
      paste0("W02. ΔCoVaR al uno por ciento sin variables de estado. Reporte obligatorio ",
             "junto a W01 (catálogo de la sección 7 del acta)."),
      digits = 4, cuerpo = "\\scriptsize", nota = NOTA_INTERVALOS)
# --- lectura-w02 ---
d01 <- INTERVALOS[INTERVALOS$Tipo == "D" & INTERVALOS$Variante == "W01" &
                    abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
d02 <- INTERVALOS[INTERVALOS$Tipo == "D" & INTERVALOS$Variante == "W02" &
                    abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
comp <- merge(d01[c("Fuente", "Receptor", "Estimacion")],
              d02[c("Fuente", "Receptor", "Estimacion")],
              by = c("Fuente", "Receptor"), suffixes = c("_W01", "_W02"))
razon <- stats::median(comp$Estimacion_W01 / comp$Estimacion_W02, na.rm = TRUE)
# --- tabla-w03 ---
guardar_tabla(cuadro_delta_e24("W03", 0.99, "FX->MX"),
      paste0("W03. ΔCoVaR al uno por ciento sobre residuos estandarizados. Las unidades son ",
             "desviaciones estándar condicionales, no unidades del receptor."),
      digits = 4, cuerpo = "\\scriptsize", nota = NOTA_INTERVALOS)
# --- h25 ---
g01 <- INTERVALOS[INTERVALOS$Tipo == "G" & INTERVALOS$Variante == "W01" &
                    abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
g03 <- INTERVALOS[INTERVALOS$Tipo == "G" & INTERVALOS$Variante == "W03" &
                    abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
H25 <- merge(g01[c("Fuente", "Receptor", "Estimacion")],
             g03[c("Fuente", "Receptor", "Estimacion")],
             by = c("Fuente", "Receptor"), suffixes = c("_W01", "_W03"))
# Criterio registrado: comparación FIRMADA del normalizado, W03 menor que W01.
H25$Atenua <- is.finite(H25$Estimacion_W03) & is.finite(H25$Estimacion_W01) &
  (H25$Estimacion_W03 < H25$Estimacion_W01)
H25_K <- sum(H25$Atenua)
H25_CUMPLE <- H25_K >= 7L
# P05. "Menor" no es lo mismo que "de menor intensidad": un valor que pasa de
# -0.2 a -0.8 es menor y tiene MAYOR magnitud, y un cambio de signo no es
# atenuación. El criterio firmado es el registrado y no se sustituye; se añaden
# como descriptivos el signo de cada extremo, el cambio de signo y la
# comparación de valores absolutos, que es la que autoriza la palabra
# "atenuación de intensidad".
H25$Signo_W01 <- sign(H25$Estimacion_W01)
H25$Signo_W03 <- sign(H25$Estimacion_W03)
H25$Cambia_signo <- is.finite(H25$Signo_W01) & is.finite(H25$Signo_W03) &
  H25$Signo_W01 != H25$Signo_W03
H25$Menor_magnitud <- is.finite(H25$Estimacion_W03) & is.finite(H25$Estimacion_W01) &
  (abs(H25$Estimacion_W03) < abs(H25$Estimacion_W01))
H25_K_ABS <- sum(H25$Menor_magnitud)
H25_CAMBIOS <- sum(H25$Cambia_signo)
# P01. La prueba binomial exigiría que la suma de los 12 indicadores fuese
# Bin(12, 1/2) bajo la nula. Los 12 comparten cruces, receptores, fechas y
# variables de estado: son intercambiables, pero la intercambiabilidad NO
# implica esa distribución (si los 12 signos coincidieran siempre, la suma
# valdría 0 o 12). El p binomial se conserva como REFERENCIA DESCRIPTIVA, se
# rotula como tal y ya no se llama exacto ni entra en la familia de Holm.
H25_P_REF <- stats::pbinom(H25_K - 1L, size = nrow(H25), prob = 0.5, lower.tail = FALSE)
# P-R6. El conteo firmado y el de magnitud difieren exactamente en los pares
# cuyo ΔCoVaR de W01 es negativo: esos "atenuan" volviendose mas negativos. Se
# registra cuanto del veredicto formal depende de ellos, porque un veredicto que
# se sostiene solo sobre los pares de signo negativo no se puede citar en la
# consolidacion sin decirlo.
H25$Negativo_W01 <- is.finite(H25$Signo_W01) & H25$Signo_W01 < 0
H25_K_SIN_NEG <- sum(H25$Atenua & !H25$Negativo_W01)
H25_NEG_QUE_ATENUAN <- sum(H25$Atenua & H25$Negativo_W01)
H25_DEPENDE_DE_NEG <- isTRUE(H25_CUMPLE) && H25_K_SIN_NEG < 7L
H25_RECEPTORES_NEG <- unique(H25$Receptor[H25$Negativo_W01])
H25_EJEMPLO <- H25[H25$Atenua & H25$Negativo_W01 & !H25$Menor_magnitud, , drop = FALSE]
# P-R10. Desglose por receptor de la atenuación ENTRE LOS PARES DE SIGNO
# POSITIVO. La versión anterior afirmaba que ningún par de signo positivo
# respaldaba la atenuación, y era falso: la atenuación existe entre ellos,
# pero concentrada en un receptor. Lo que es cierto es que por sí sola no
# alcanza el mínimo agregado. Se calcula dónde está, par por par.
H25_POS <- H25[!H25$Negativo_W01, , drop = FALSE]
ATEN_REC <- do.call(rbind, lapply(split(H25_POS, H25_POS$Receptor), function(z) {
  r <- z$Estimacion_W03 / z$Estimacion_W01
  r <- r[is.finite(r)]
  data.frame(Receptor = z$Receptor[1L], Pares = nrow(z), Atenuan = sum(z$Atenua),
             Razon_min = if (length(r)) min(r) else NA_real_,
             Razon_max = if (length(r)) max(r) else NA_real_,
             stringsAsFactors = FALSE)
}))
ATEN_REC <- ATEN_REC[order(-ATEN_REC$Atenuan / ATEN_REC$Pares), , drop = FALSE]
row.names(ATEN_REC) <- NULL
ATEN_TODOS <- ATEN_REC$Receptor[ATEN_REC$Atenuan == ATEN_REC$Pares]
ATEN_POCOS <- ATEN_REC$Receptor[ATEN_REC$Atenuan <= ATEN_REC$Pares / 4]
TXT_ATEN_REC <- paste(paste0(ATEN_REC$Atenuan, " de ", ATEN_REC$Pares, " pares en ",
                             unname(ETIQUETA[ATEN_REC$Receptor]), " (W03 entre ",
                             fnum(ATEN_REC$Razon_min, 2), " y ",
                             fnum(ATEN_REC$Razon_max, 2), " veces W01)"), collapse = "; ")
# --- tabla-h25 ---
guardar_tabla(data.frame(Fuente = unname(ETIQUETA_CORTA[H25$Fuente]),
                 Receptor = unname(ETIQUETA_CORTA[H25$Receptor]),
                 N_W01 = H25$Estimacion_W01, N_W03 = H25$Estimacion_W03,
                 Atenua = fsi_no(H25$Atenua), stringsAsFactors = FALSE),
      paste0("H2.5. ΔCoVaR normalizado por $q_{0.95}(L_m)-\\mathrm{med}(L_m)$ del receptor, ",
             "en W01 y en W03, sobre los 12 pares de dirección cambiario a mercado."),
      digits = 4,
      nota = paste("La normalización es la que fijó la corrección C09 del acta, que",
                   "señaló que la versión 1.0 comparaba cantidades de unidades distintas.",
                   "La diferencia entre columnas no es una descomposición aditiva."))
guardar_tabla(data.frame(Fuente = unname(ETIQUETA_CORTA[H25$Fuente]),
                 Receptor = unname(ETIQUETA_CORTA[H25$Receptor]),
                 Signo_W01 = H25$Signo_W01, Signo_W03 = H25$Signo_W03,
                 Cambia_signo = fsi_no(H25$Cambia_signo),
                 Menor_en_magnitud = fsi_no(H25$Menor_magnitud),
                 stringsAsFactors = FALSE),
      paste0("Descriptivos que acompañan a H2.5 y no la sustituyen: signo de cada ",
             "extremo, cambios de signo y comparación de valores absolutos."),
      digits = 0)
# --- w04 ---
# Recorte que impone la ventana de calentamiento de la cola móvil de la Fase 1:
# las primeras filas del umbral son NA por construcción y W04 sólo puede
# calificar los días con umbral disponible. Se reporta para que la submuestra de
# W04 no se confunda con la de W01 a W03, que usan toda la matriz.
FILAS_CON_UMBRAL <- vapply(FX, function(f) sum(is.finite(M_L[[paste0("u_", f)]])),
                           integer(1))
RECORTE_W04 <- nrow(M_L) - min(FILAS_CON_UMBRAL)
PRIMER_DIA_UMBRAL <- min(M_L$Fecha[Reduce(`&`, lapply(FX, function(f)
  is.finite(M_L[[paste0("u_", f)]])))])
# Se recorre el universo ORDENADO completo para dejar constancia explícita de
# qué celdas quedan fuera y por qué, en vez de calcular sólo 12 y callar el
# resto. Las 12 inversas salen con estado "fuera_de_universo" (E05.8a).
W04 <- do.call(rbind, lapply(CFG24$taus, function(tau) {
  do.call(rbind, lapply(seq_len(nrow(PARES_ORD)), function(k) {
    f <- PARES_ORD$Fuente[k]; m <- PARES_ORD$Receptor[k]
    z <- excedencia_par_e24(M_L, f, m, tau)
    data.frame(Tau = tau, Fuente = f, Receptor = m,
               Direccion = PARES_ORD$Direccion[k], Delta = z$delta,
               CoVaR_estres = z$covar_estres, CoVaR_calma = z$covar_calma,
               Dias_estres = z$n_estres, Dias_calma = z$n_calma,
               Distintos = z$distintos, Orden_usado = z$orden,
               En_maximo = z$en_maximo, Estado = z$estado,
               stringsAsFactors = FALSE)
  }))
}))
W04_EN_UNIVERSO <- W04[W04$Estado != "fuera_de_universo", , drop = FALSE]
W04_UNIVERSO_N <- length(CFG24$taus) * nrow(PARES)
W04_COMPLETO <- nrow(W04_EN_UNIVERSO) == W04_UNIVERSO_N &&
  all(is.finite(W04_EN_UNIVERSO$Delta))
W04_EN_MAXIMO <- sum(W04_EN_UNIVERSO$En_maximo, na.rm = TRUE)
# C06. Los ordenamientos entre receptores se hacen sobre la métrica
# ADIMENSIONAL, no sobre unidades naturales: promediar por ciento diario del
# IPC con puntos base del Bono M y de la TIIE produce un orden que cambiaría
# solo con reexpresar las tasas en otra unidad. Para W01 se usa el normalizado
# por el rango intercuartílico (tipo N); para W04, el mismo normalizador
# aplicado a su propio delta.
IQR_RECEPTOR <- vapply(NODOS, function(nm) {
  q <- stats::quantile(M_L[[paste0("y_", nm)]], c(0.75, 0.25), type = 6, names = FALSE)
  q[1L] - q[2L]
}, numeric(1))
# Cuantil en el que se comparan los dos ordenamientos. E05.8(a) prohíbe
# interpretar como estimación del cuantil poblacional una celda cuyo estadístico
# de orden cae en el máximo de la submuestra, y ordenar receptores con esas
# cifras es interpretarlas. Por eso la comparación se hace en el cuantil más
# alto de los registrados en que W04 conserve información extrema en TODAS sus
# celdas; si ninguno la conserva, el ordenamiento de W04 no se calcula.
TAUS_W04_VALIDOS <- vapply(CFG24$taus, function(tt) {
  z <- W04_EN_UNIVERSO[abs(W04_EN_UNIVERSO$Tau - tt) < 1e-12, ]
  nrow(z) > 0L && all(!z$En_maximo, na.rm = TRUE) && all(is.finite(z$Delta))
}, logical(1))
TAU_ORDEN <- if (any(TAUS_W04_VALIDOS)) max(CFG24$taus[TAUS_W04_VALIDOS]) else NA_real_
n01 <- INTERVALOS[INTERVALOS$Tipo == "N" & INTERVALOS$Variante == "W01" &
                    INTERVALOS$Fuente %in% FX, ]
ORDEN_W01 <- if (is.na(TAU_ORDEN)) character() else {
  z <- n01[abs(n01$Tau - TAU_ORDEN) < 1e-12, ]
  orden_por_e24(z$Receptor, z$Estimacion)
}
w04_ord <- if (is.na(TAU_ORDEN)) W04_EN_UNIVERSO[0, ] else
  W04_EN_UNIVERSO[abs(W04_EN_UNIVERSO$Tau - TAU_ORDEN) < 1e-12, ]
ORDEN_W04 <- if (is.na(TAU_ORDEN)) character() else
  orden_por_e24(w04_ord$Receptor, w04_ord$Delta / IQR_RECEPTOR[w04_ord$Receptor])
ORDEN_COINCIDE <- !is.na(TAU_ORDEN) && identical(ORDEN_W01, ORDEN_W04)
# Signos del ordenamiento. orden_por_e24() ordena por valor absoluto, de modo que el
# receptor que encabeza puede ser aquel cuyo cuantil condicional BAJA con la
# depreciación. Presentarlo como "el más afectado" sin el signo sería engañoso.
SIGNO_ORDEN <- if (is.na(TAU_ORDEN)) data.frame() else do.call(rbind, lapply(
  ORDEN_W01, function(m) {
    z <- n01[abs(n01$Tau - TAU_ORDEN) < 1e-12 & n01$Receptor == m, ]
    data.frame(Receptor = ETIQUETA[[m]],
               Magnitud_media = mean(abs(z$Estimacion), na.rm = TRUE),
               Signo_dominante = ifelse(mean(z$Estimacion, na.rm = TRUE) >= 0,
                                        "positivo", "NEGATIVO"),
               Celdas_positivas = sum(z$Estimacion > 0, na.rm = TRUE),
               De = nrow(z), stringsAsFactors = FALSE)
  }))
# La hoja de ruta pide esta comparación identificando por separado el MXN/USD,
# y sobre fechas comunes, para que la diferencia entre definiciones de estrés no
# se confunda con la diferencia de muestra.
FECHAS_W04 <- M_L$Fecha[Reduce(`&`, lapply(FX, function(f)
  is.finite(M_L[[paste0("u_", f)]])))]
M_L_COMUN <- M_L[M_L$Fecha %in% FECHAS_W04, , drop = FALSE]
# La comparación se hace en cada cuantil registrado, pero marcando cuál de ellos
# tiene información extrema suficiente en W04: la fila de tau = 0.99 se publica
# para dejar constancia y no para compararse.
COMP_USD <- do.call(rbind, lapply(CFG24$taus, function(tt)
  do.call(rbind, lapply(MX3, function(m) {
    cq <- covar_par_e24(M_L_COMUN, "MXN_USD", m, tt, "W01")
    ce <- excedencia_par_e24(M_L_COMUN, "MXN_USD", m, tt)
    data.frame(Tau = tt, Receptor = ETIQUETA[[m]], Unidad = UNIDAD[[m]],
               W01_delta = cq$delta, W04_delta = ce$delta,
               W01_normalizado = cq$delta / IQR_RECEPTOR[[m]],
               W04_normalizado = ce$delta / IQR_RECEPTOR[[m]],
               Dias_estres = ce$n_estres,
               W04_en_maximo = fsi_no(ce$en_maximo),
               Comparable = fsi_no(isTRUE(!ce$en_maximo)),
               stringsAsFactors = FALSE)
  }))))
# --- tabla-w04 ---
guardar_tabla(data.frame(Tau = W04_EN_UNIVERSO$Tau,
                 Fuente = unname(ETIQUETA_CORTA[W04_EN_UNIVERSO$Fuente]),
                 Receptor = unname(ETIQUETA_CORTA[W04_EN_UNIVERSO$Receptor]),
                 Unidad = unname(UNIDAD[W04_EN_UNIVERSO$Receptor]),
                 CoVaR_calma = W04_EN_UNIVERSO$CoVaR_calma,
                 CoVaR_estres = W04_EN_UNIVERSO$CoVaR_estres,
                 Delta = W04_EN_UNIVERSO$Delta,
                 Dias_estres = W04_EN_UNIVERSO$Dias_estres,
                 Dias_calma = W04_EN_UNIVERSO$Dias_calma,
                 Distintos = W04_EN_UNIVERSO$Distintos,
                 Orden = W04_EN_UNIVERSO$Orden_usado,
                 En_maximo = fsi_no(W04_EN_UNIVERSO$En_maximo),
                 stringsAsFactors = FALSE),
      paste0("W04. CoVaR por excedencia, universo de fuente cambiaria (E05.8a). Cuantil de ",
             "la pérdida del receptor en los días en que la pérdida rezagada del cruce ",
             "supera el valor en riesgo que la Fase 1 pronosticó para ese día, frente a los ",
             "días en que está a menos de una desviación de su mediana. Se conservan los dos ",
             "niveles, no sólo su diferencia."),
      digits = 4, cuerpo = "\\scriptsize",
      nota = paste("Distintos es el número de valores distintos de la submuestra de estrés;",
                   "Orden, la posición del estadístico de orden que type = 6 utiliza; y",
                   "En_maximo señala las celdas en que esa posición alcanza o excede el",
                   "tamaño de la submuestra, de modo que el cuantil ES el máximo observado."))
guardar_tabla(COMP_USD, paste0("Comparación W01 frente a W04 para el MXN/USD sobre las MISMAS ",
                       "fechas, que es la que la hoja de ruta pide identificar por separado. ",
                       "Al fijar la muestra, la diferencia entre columnas es de definición de ",
                       "estrés y no de periodo."),
      digits = 4, cuerpo = "\\scriptsize",
      nota = paste("La columna Comparable marca las filas en que el cuantil de W04 no cae",
                   "en el máximo de su submuestra de estrés. Las demás se publican para",
                   "dejar constancia y no se comparan: no son estimaciones del cuantil."))
if (is.na(TAU_ORDEN)) {
} else {
  guardar_tabla(SIGNO_ORDEN,
        paste0("Signo que acompaña al ordenamiento. Se ordena por magnitud, de modo que un ",
               "receptor puede encabezar la lista con un ΔCoVaR negativo."),
        digits = 4,
        nota = paste("Un signo NEGATIVO significa que el cuantil condicional de pérdida del",
                     "receptor BAJA cuando el cruce se deprecia de forma extrema. Llamar a",
                     "ese receptor el más afectado, sin decir en qué dirección, invertiría",
                     "el sentido económico del resultado."))
}
# --- e056-tiie ---
DIAG_TIIE <- do.call(rbind, lapply(FX, function(f) {
  v <- M_L[[paste0("u_", f)]]
  estres <- is.finite(v) & (M_L[[paste0("x_", f)]] > v)
  # El día de estrés es t-1, pero la reacción de la TIIE que interesa es la del
  # día t, que es la que entra como y en el cuantil condicional. La coincidencia
  # se evalúa por tanto sobre M_L$Fecha, la fecha de la variable dependiente.
  fechas <- M_L$Fecha[estres]
  cambio <- M_L$y_TIIE[estres] != 0
  # Denominador acotado al calendario observable de la tasa objetivo.
  en_cal <- !is.na(INICIO_POLITICA) & fechas >= INICIO_POLITICA & fechas <= FIN_POLITICA
  fechas_cal <- fechas[en_cal]
  cambio_cal <- cambio[en_cal]
  # Tres cifras distintas que antes se presentaban como una sola:
  #   (1) proporción de días de estrés en que la TIIE se movió;
  #   (2) proporción de días de estrés que caen en una fecha de decisión;
  #   (3) proporción CONDICIONAL: de los días en que la TIIE se movió, cuántos
  #       coinciden con una fecha de decisión. Es la que sostiene la lectura de
  #       función de reacción, y no se deduce de las dos anteriores.
  data.frame(Cruce = ETIQUETA[[f]],
             Dias_estres = sum(estres),
             Dias_estres_en_calendario = length(fechas_cal),
             Frac_TIIE_movio = if (length(fechas_cal))
               mean(cambio_cal, na.rm = TRUE) else NA_real_,
             Frac_en_fecha_de_decision = if (length(fechas_cal))
               mean(fechas_cal %in% FECHAS_POLITICA_D) else NA_real_,
             Frac_condicional_en_decision = if (sum(cambio_cal, na.rm = TRUE) > 0L)
               mean(fechas_cal[which(cambio_cal)] %in% FECHAS_POLITICA_D) else NA_real_,
             stringsAsFactors = FALSE)
}))
guardar_tabla(DIAG_TIIE,
      paste0("E05.6. Diagnóstico obligatorio de la TIIE, restringido al calendario ",
             "observable de la tasa objetivo (desde ", format(INICIO_POLITICA),
             "). Se separan la proporción de reacción, la coincidencia con fechas de ",
             "decisión y la coincidencia condicional a que la TIIE se haya movido."),
      digits = 4, cuerpo = "\\scriptsize",
      nota = paste("Dias_estres cuenta todos los días de estrés cambiario de la muestra;",
                   "Dias_estres_en_calendario, sólo los que caen dentro del periodo con",
                   "tasa objetivo publicada, que es el denominador de las tres fracciones.",
                   "Evaluar sobre toda la muestra metería años en que ningún día podía",
                   "coincidir y la cifra hablaría del calendario, no de la economía."))
FRAC_MOVIO <- mean(DIAG_TIIE$Frac_TIIE_movio, na.rm = TRUE)
FRAC_COND <- mean(DIAG_TIIE$Frac_condicional_en_decision, na.rm = TRUE)
# Tasa base: proporción de días del calendario observable que son fecha de
# decisión. Sin ella, una coincidencia del 4 % parece pequeña o grande según
# quién la lea; con ella, se sabe si excede lo que daría el azar.
DIAS_OBSERVABLES <- sum(M_L$Fecha >= INICIO_POLITICA & M_L$Fecha <= FIN_POLITICA)
TASA_BASE_POLITICA <- if (DIAS_OBSERVABLES > 0L)
  sum(FECHAS_POLITICA_D %in% M_L$Fecha) / DIAS_OBSERVABLES else NA_real_
# --- qvar ---
P_QVAR <- seleccionar_p_e24(L_A, NODOS)
QVAR_EST <- lapply(CFG24$taus_qvar, function(tau) {
  firma <- hash_e22(list(FIRMA_ESTIMACION, "QVAR_EST", "S1", tau, P_QVAR, CFG24$h,
                     dim(L_A), range(L_A$Fecha)))
  cache_obj(file.path(DIR_CACHE24, "qvar", paste0("est_S1_", fp(tau, 2), ".rds")), firma,
            function() qvar_estatico_e24(L_A, NODOS, P_QVAR, tau))
})
names(QVAR_EST) <- fp(CFG24$taus_qvar, 2)
# G04 sobre S3, el sistema completo de cambios que la Etapa 2.3 usó como
# referencia del periodo 2025-2026. La hoja de ruta lo pide en los tres
# cuantiles y con sus nodos y calendario heredados. S3 es el sistema COMPLETO y
# conserva los SIETE nodos, incluida la TIIE: la exclusión que fijó E03 recae
# sobre el sistema de riesgo de la Etapa 2.2 --la TIIE no admite déficit
# esperado evaluable-- y no sobre esta intersección de nodos. El número efectivo
# se calcula abajo y se reporta en el cuadro, de modo que el texto no lo
# sustituye por un supuesto.
NODOS_S3 <- intersect(NODOS, names(L_S3))
P_QVAR_S3 <- seleccionar_p_e24(L_S3, NODOS_S3)
QVAR_EST_S3 <- lapply(CFG24$taus_qvar, function(tau) {
  firma <- hash_e22(list(FIRMA_ESTIMACION, "QVAR_EST", "S3", tau, P_QVAR_S3, CFG24$h,
                     dim(L_S3), range(L_S3$Fecha), NODOS_S3))
  cache_obj(file.path(DIR_CACHE24, "qvar", paste0("est_S3_", fp(tau, 2), ".rds")), firma,
            function() qvar_estatico_e24(L_S3, NODOS_S3, P_QVAR_S3, tau))
})
names(QVAR_EST_S3) <- fp(CFG24$taus_qvar, 2)
TCI_QVAR <- tci_de_e24(QVAR_EST, "S1", NODOS)
TCI_QVAR_S3 <- tci_de_e24(QVAR_EST_S3, "S3", NODOS_S3)
TCI_TODOS <- rbind(TCI_QVAR, TCI_QVAR_S3)
# La cláusula 2 de H2.4 se resuelve sobre S1, que es el sistema registrado para
# esta etapa; S3 se reporta y se compara, pero no decide.
H24_C2 <- TCI_QVAR$TCI[abs(TCI_QVAR$Tau - 0.95) < 1e-12] >
  TCI_QVAR$TCI[abs(TCI_QVAR$Tau - 0.50) < 1e-12]
H24_C2_CENTRADA <- TCI_QVAR$TCI_centrada[abs(TCI_QVAR$Tau - 0.95) < 1e-12] >
  TCI_QVAR$TCI_centrada[abs(TCI_QVAR$Tau - 0.50) < 1e-12]
H24_C2_S3 <- TCI_QVAR_S3$TCI[abs(TCI_QVAR_S3$Tau - 0.95) < 1e-12] >
  TCI_QVAR_S3$TCI[abs(TCI_QVAR_S3$Tau - 0.50) < 1e-12]
QVAR_ESTABLE <- all(is.finite(TCI_TODOS$Modulo_companera) &
                      TCI_TODOS$Modulo_companera < 1)
SIMETRIA_COLAS <- do.call(rbind, lapply(split(TCI_TODOS, TCI_TODOS$Sistema), brecha_de_e24))
row.names(SIMETRIA_COLAS) <- NULL
# Umbrales del diagnóstico, declarados aquí y no ajustados a lo observado: las
# dos colas se consideran indistinguibles si difieren en menos del 10 % de la
# brecha adversa, y la brecha se considera atribuible a la convención de matriz
# si al centrar conserva menos de la mitad de su tamaño.
COLAS_INDISTINGUIBLES <- all(abs(SIMETRIA_COLAS$Dif_entre_colas) <
                               0.10 * abs(SIMETRIA_COLAS$Brecha_adversa))
BRECHA_SOBREVIVE <- all(SIMETRIA_COLAS$Cociente_centrada_sin_centrar > 0.5)
G04_ARTEFACTO <- COLAS_INDISTINGUIBLES && !BRECHA_SOBREVIVE
# Identidades de la descomposición: cada fila de theta debe sumar 100 tras la
# normalización, y ninguna entrada puede ser negativa. Es la comprobación
# interna que C09 exigía y que antes se daba por hecha.
IDENT_GFEVD <- do.call(rbind, lapply(c("S1", "S3"), function(sis) {
  lista <- if (sis == "S1") QVAR_EST else QVAR_EST_S3
  do.call(rbind, lapply(names(lista), function(nm) {
    th <- lista[[nm]]$theta
    data.frame(Sistema = sis, Tau = as.numeric(nm), Nodos = nrow(th),
               Max_desviacion_filas = max(abs(rowSums(th) - 100)),
               Minimo = min(th),
               Cumple = max(abs(rowSums(th) - 100)) < 1e-8 && min(th) >= 0,
               stringsAsFactors = FALSE)
  }))
}))
IDENT_OK <- all(IDENT_GFEVD$Cumple)
# Control heredado de D2.1: la descomposición manual, alimentada con un VAR por
# mínimos cuadrados sobre el mismo panel de cambios, debe reproducir la tabla
# estática que la Etapa 2.3 firmó, dentro de la tolerancia de 0.06 pp. El orden
# de nodos se toma EXPRESAMENTE del objeto de 2.3, no del de esta etapa.
TH_E23 <- tryCatch(E23$estaticos$S1_Delta_A$theta, error = function(e) NULL)
ORDEN_E23 <- if (is.null(TH_E23)) NODOS else rownames(TH_E23)
P_E23 <- tryCatch(as.integer(E23$estaticos$S1_Delta_A$p), error = function(e) P_QVAR)
if (!length(P_E23) || is.na(P_E23)) P_E23 <- P_QVAR
TH_OLS <- gfevd_manual_e24(ajustar_var_ols_e24(as.matrix(D_A[ORDEN_E23]), P_E23), CFG24$h)
DIF_E23 <- if (is.null(TH_E23)) NA_real_ else
  max(abs(TH_OLS[rownames(TH_E23), colnames(TH_E23)] - TH_E23))
# --- tabla-qvar ---
for (tau in CFG24$taus_qvar) {
  z <- QVAR_EST[[fp(tau, 2)]]
  guardar_tabla(tabla_dy_e24(z$theta, z$metricas),
        paste0("Conectividad cuantílica de S1 en $\\tau=", fp(tau, 2), "$ sobre las series de ",
               "pérdida, con la misma descomposición generalizada y el mismo horizonte de ",
               "la Etapa 2.3."),
        digits = 3, cuerpo = "\\scriptsize")
}
for (tau in CFG24$taus_qvar) {
  z <- QVAR_EST_S3[[fp(tau, 2)]]
  guardar_tabla(tabla_dy_e24(z$theta, z$metricas),
        paste0("Conectividad cuantílica de **S3 completo** en $\\tau=", fp(tau, 2),
               "$, la referencia que D2.6 de la Etapa 2.3 registró para 2025 y 2026."),
        digits = 3, cuerpo = "\\scriptsize")
}
guardar_tabla(TCI_TODOS, paste0("Índice total y derrame neto del bloque cambiario por sistema y ",
                        "cuantil, con los diagnósticos que exige la convención de matriz."),
      digits = 3,
      nota = paste("TCI_centrada recalcula el mismo índice con la covarianza centrada de",
                   "los residuos; Media_residual_max es el mayor desplazamiento de media",
                   "en valor absoluto; y Modulo_companera es el módulo máximo de los",
                   "valores propios de la matriz compañera, que debe ser menor que uno."))
guardar_tabla(IDENT_GFEVD, paste0("Identidades internas de la descomposición generalizada: cada ",
                          "fila de $\\widetilde\\theta$ debe sumar 100 tras normalizar y ",
                          "ninguna entrada puede ser negativa."),
      digits = 8)
guardar_tabla(SIMETRIA_COLAS,
      paste0("Diagnóstico de simetría de colas. Compara la brecha de la cola adversa ",
             "contra la de la cola favorable, y ambas contra su versión con matriz ",
             "de residuos centrada."),
      digits = 3,
      nota = paste("Dif_entre_colas es TCI(0.95) menos TCI(0.05).",
                   "Cociente_centrada_sin_centrar es qué fracción de la brecha adversa",
                   "sobrevive al centrar la matriz de residuos. Umbrales declarados:",
                   "colas indistinguibles si difieren en menos del 10 por ciento de la",
                   "brecha adversa; brecha atribuible a la convención si al centrar",
                   "conserva menos de la mitad."))
# --- lectura-simetria ---
TCI_CEN_95 <- TCI_QVAR$TCI_centrada[abs(TCI_QVAR$Tau - 0.95) < 1e-12]
TCI_CEN_50 <- TCI_QVAR$TCI_centrada[abs(TCI_QVAR$Tau - 0.50) < 1e-12]
# --- lectura-qvar ---
t95 <- TCI_QVAR$TCI[abs(TCI_QVAR$Tau - 0.95) < 1e-12]
t50 <- TCI_QVAR$TCI[abs(TCI_QVAR$Tau - 0.50) < 1e-12]
t05 <- TCI_QVAR$TCI[abs(TCI_QVAR$Tau - 0.05) < 1e-12]
# --- qvar-movil ---
QVAR_MOV <- cache_obj(
  file.path(DIR_CACHE24, "qvar", paste0("movil_W", CFG24$ventana_qvar,
                                      "_p", CFG24$paso_qvar, ".rds")),
  hash_e22(list(FIRMA_ESTIMACION, "QVAR_MOV", CFG24$ventana_qvar, CFG24$paso_qvar,
            CFG24$taus_qvar_movil, P_QVAR, CFG24$h, dim(L_A), range(L_A$Fecha))),
  function() do.call(rbind, lapply(CFG24$taus_qvar_movil, function(tau)
    qvar_movil_e24(L_A, NODOS, P_QVAR, tau))))
QM_ESTADO <- do.call(rbind, lapply(split(QVAR_MOV, QVAR_MOV$Tau), function(z)
  data.frame(Tau = z$Tau[1L], Ventanas_evaluadas = nrow(z),
             N_v_convencion = z$N_v_convencion[1L], Paso = CFG24$paso_qvar,
             Finitas = sum(is.finite(z$TCI)),
             Desde = min(z$Fecha), Hasta = max(z$Fecha),
             Mediana = if (any(is.finite(z$TCI))) stats::median(z$TCI, na.rm = TRUE) else NA_real_,
             Minimo = if (any(is.finite(z$TCI))) min(z$TCI, na.rm = TRUE) else NA_real_,
             Maximo = if (any(is.finite(z$TCI))) max(z$TCI, na.rm = TRUE) else NA_real_,
             stringsAsFactors = FALSE)))
row.names(QM_ESTADO) <- NULL
# Brecha de cola: diferencia entre el índice del cuantil adverso y el de la
# mediana en las fechas comunes. Es la versión dinámica de la cláusula 2 de
# H2.4, y se reporta como descriptivo: E05.1(g) le niega intervalo y E05.5
# fija la cláusula sobre la tabla estática, no sobre esta curva.
q95m <- QVAR_MOV[abs(QVAR_MOV$Tau - 0.95) < 1e-12, c("Fecha", "TCI")]
q50m <- QVAR_MOV[abs(QVAR_MOV$Tau - 0.50) < 1e-12, c("Fecha", "TCI")]
q05m <- QVAR_MOV[abs(QVAR_MOV$Tau - 0.05) < 1e-12, c("Fecha", "TCI")]
BRECHA <- merge(q95m, q50m, by = "Fecha", suffixes = c("_95", "_50"))
names(q05m)[2L] <- "TCI_05"
BRECHA <- merge(BRECHA, q05m, by = "Fecha")
BRECHA$Brecha <- BRECHA$TCI_95 - BRECHA$TCI_50
# La misma brecha en la cola FAVORABLE. Es el control que convierte la figura
# en evidencia o la desactiva: si ambas curvas se separan de la mediana por lo
# mismo y a la vez, la separación no es un fenómeno del estrés.
BRECHA$Brecha_favorable <- BRECHA$TCI_05 - BRECHA$TCI_50
BRECHA$Dif_colas <- BRECHA$TCI_95 - BRECHA$TCI_05
BRECHA_EPISODIO <- vapply(seq_len(nrow(BRECHA)), function(i)
  any(BRECHA$Fecha[i] >= EPISODIOS$Inicio & BRECHA$Fecha[i] <= EPISODIOS$Fin),
  logical(1))
BRECHA$En_episodio <- BRECHA_EPISODIO
BRECHA_DENTRO <- mean(BRECHA$Brecha[BRECHA_EPISODIO], na.rm = TRUE)
BRECHA_FUERA <- mean(BRECHA$Brecha[!BRECHA_EPISODIO], na.rm = TRUE)
BRECHA_POSITIVA <- mean(BRECHA$Brecha > 0, na.rm = TRUE)
BRECHA_FAV_DENTRO <- mean(BRECHA$Brecha_favorable[BRECHA_EPISODIO], na.rm = TRUE)
BRECHA_FAV_FUERA <- mean(BRECHA$Brecha_favorable[!BRECHA_EPISODIO], na.rm = TRUE)
# Correlación entre las dos brechas a lo largo del tiempo: cerca de uno indica
# que se mueven juntas, es decir que ambas responden al mismo factor común y no
# al estrés, que sólo debería mover la adversa.
BRECHA_CORR <- stats::cor(BRECHA$Brecha, BRECHA$Brecha_favorable,
                          use = "complete.obs")
BRECHA_DIF_MEDIA <- mean(abs(BRECHA$Dif_colas), na.rm = TRUE)
BRECHA_INFORMATIVA <- is.finite(BRECHA_CORR) && BRECHA_CORR < 0.8 &&
  BRECHA_DIF_MEDIA > 0.10 * mean(abs(BRECHA$Brecha), na.rm = TRUE)
# --- tabla-qvar-movil ---
guardar_tabla(QM_ESTADO,
      paste0("Estado de la conectividad cuantílica móvil. Ventana de ", CFG24$ventana_qvar,
             " días, la misma de la Etapa 2.3. La rejilla está **submuestreada**: se ",
             "recorre con paso declarado de ", CFG24$paso_qvar, " días, de modo que se ",
             "evalúan ", QM_ESTADO$Ventanas_evaluadas[1L], " puntos de los ",
             QM_ESTADO$N_v_convencion[1L], " que la convención $N_v=n-W+1$ admite por ",
             "cuantil."),
      digits = 3,
      nota = paste("El submuestreo está declarado y no es una pérdida de ventanas:",
                   "con una ventana de", CFG24$ventana_qvar, "días y un paso de",
                   CFG24$paso_qvar, "días, dos puntos consecutivos comparten",
                   CFG24$ventana_qvar - CFG24$paso_qvar, "de sus", CFG24$ventana_qvar,
                   "observaciones, de modo que la rejilla completa no añadiría",
                   "trayectorias distintas. Ninguna regla registrada usa esta serie:",
                   "por E05.1(g) se reporta sin intervalo y es descriptiva. El control",
                   "N07 verifica que todas las ventanas PROGRAMADAS se estimaran, no",
                   "cobertura exhaustiva de la rejilla."))
# --- figura-qvar-movil ---
gq <- QVAR_MOV
gq$Cuantil <- factor(fp(gq$Tau, 2), levels = fp(CFG24$taus_qvar_movil, 2),
                     labels = c("Cola adversa (0.95)", "Mediana (0.50)",
                                "Cola favorable (0.05)"))
G_QM <- ggplot2::ggplot(gq, ggplot2::aes(x = Fecha, y = TCI,
                                         colour = Cuantil, linetype = Cuantil)) +
  ggplot2::geom_rect(data = EPISODIOS, inherit.aes = FALSE,
                     ggplot2::aes(xmin = Inicio, xmax = Fin, ymin = -Inf, ymax = Inf),
                     fill = "grey85", alpha = 0.6) +
  ggplot2::geom_line(linewidth = 0.4) +
  ggplot2::scale_colour_manual(values = c("#8c1c13", "#1f3b73", "#2d6a4f")) +
  ggplot2::labs(x = NULL, y = "TCI (puntos porcentuales)", colour = NULL, linetype = NULL) +
  ggplot2::theme_minimal(base_size = 8) +
  ggplot2::theme(legend.position = "bottom",
                 panel.grid.minor = ggplot2::element_blank())
G_QM
# --- lectura-qvar-movil ---
guardar_tabla(data.frame(
  Serie = c("Cola adversa menos mediana", "Cola favorable menos mediana",
            "Diferencia entre colas"),
  Dentro_de_episodio = c(BRECHA_DENTRO, BRECHA_FAV_DENTRO,
                         mean(BRECHA$Dif_colas[BRECHA_EPISODIO], na.rm = TRUE)),
  Fuera_de_episodio = c(BRECHA_FUERA, BRECHA_FAV_FUERA,
                        mean(BRECHA$Dif_colas[!BRECHA_EPISODIO], na.rm = TRUE)),
  Promedio = c(mean(BRECHA$Brecha, na.rm = TRUE),
               mean(BRECHA$Brecha_favorable, na.rm = TRUE),
               mean(BRECHA$Dif_colas, na.rm = TRUE)),
  stringsAsFactors = FALSE),
  paste0("Brechas móviles dentro y fuera de los episodios cerrados por E01, en puntos ",
         "porcentuales. La segunda fila es el control: la cola favorable no debería ",
         "separarse de la mediana si la separación midiera acoplamiento por estrés."),
  digits = 3,
  nota = paste("Correlación temporal entre las dos brechas:",
               formatC(BRECHA_CORR, format = "f", digits = 4),
               "- cerca de uno indica que se mueven juntas y responden al mismo",
               "factor común, no al estrés, que sólo debería mover la adversa."))
# --- dinamica ---
# Las 24 direcciones ordenadas, no sólo las 12 de cambiario a mercado: la
# actividad registrada es la trayectoria del sistema y el sentido inverso es
# parte de ella. Sobre pérdidas (W01) y sobre residuos (W03), para que la
# lectura de mediación por volatilidad también tenga versión dinámica.
PLAN_DIN <- expand.grid(k = seq_len(nrow(PARES_ORD)), variante = c("W01", "W03"),
                        stringsAsFactors = FALSE)
DIN <- cache_obj(
  file.path(DIR_CACHE24, "dinamica", paste0("covar_W", CFG24$ventana_covar, ".rds")),
  hash_e22(list(FIRMA_ESTIMACION, "DIN", CFG24$ventana_covar, CFG24$tau_dinamico,
            PARES_ORD, unique(PLAN_DIN$variante),
            huella_matriz_e24(M_L), huella_matriz_e24(M_Z))),
  function() {
    z <- lapply(seq_len(nrow(PLAN_DIN)), function(j) {
      k <- PLAN_DIN$k[j]; v <- PLAN_DIN$variante[j]
      M <- if (identical(v, "W03")) M_Z else M_L
      out <- covar_movil_e24(M, PARES_ORD$Fuente[k], PARES_ORD$Receptor[k],
                         CFG24$tau_dinamico, v, CFG24$ventana_covar)
      if (is.null(out)) return(NULL)
      out$Variante <- v
      out$Fuente <- PARES_ORD$Fuente[k]; out$Receptor <- PARES_ORD$Receptor[k]
      out$Direccion <- PARES_ORD$Direccion[k]
      out$Ventanas_esperadas <- attr(out, "ventanas_esperadas")
      out$Ventanas_perdidas <- attr(out, "ventanas_perdidas")
      out
    })
    do.call(rbind, z[!vapply(z, is.null, logical(1))])
  })
N_V_ESPERADO <- nrow(M_L) - CFG24$ventana_covar + 1L
DIN_ESTADO <- do.call(rbind, lapply(
  split(DIN, list(DIN$Variante, DIN$Fuente, DIN$Receptor), drop = TRUE),
  function(z) data.frame(
    Variante = z$Variante[1L],
    Par = paste(ETIQUETA_CORTA[z$Fuente[1L]], "->", ETIQUETA_CORTA[z$Receptor[1L]]),
    Direccion = z$Direccion[1L],
    Ventanas = nrow(z), Esperadas = z$Ventanas_esperadas[1L],
    Finitos = sum(is.finite(z$Delta)),
    Desde = min(z$Fecha_fin_ajuste), Hasta = max(z$Fecha_fin_ajuste),
    Mediana = if (any(is.finite(z$Delta))) stats::median(z$Delta, na.rm = TRUE) else NA_real_,
    Maximo = if (any(is.finite(z$Delta))) max(z$Delta, na.rm = TRUE) else NA_real_,
    Fecha_maximo = if (any(is.finite(z$Delta)))
      z$Fecha_fin_ajuste[which.max(z$Delta)] else as.Date(NA),
    stringsAsFactors = FALSE)))
row.names(DIN_ESTADO) <- NULL
# C11 comparado contra el universo esperado, no contra lo que DIN contenga:
# 24 direcciones x 2 variantes = 48 trayectorias.
TRAYECTORIAS_ESPERADAS <- nrow(PARES_ORD) * length(unique(PLAN_DIN$variante))
DIN_COMPLETO <- nrow(DIN_ESTADO) == TRAYECTORIAS_ESPERADAS
DIN_SIN_HUECOS <- DIN_COMPLETO && all(DIN_ESTADO$Ventanas == DIN_ESTADO$Finitos)
DIN_CONVENCION <- DIN_COMPLETO && all(DIN_ESTADO$Esperadas == N_V_ESPERADO) &&
  all(DIN_ESTADO$Ventanas == DIN_ESTADO$Esperadas)
# --- figura-dinamica ---
g <- DIN[DIN$Variante == "W01" & DIN$Direccion == "FX->MX", ]
g$Par <- factor(paste(ETIQUETA_CORTA[g$Fuente], "\u2192", ETIQUETA_CORTA[g$Receptor]))
G_DIN <- ggplot2::ggplot(g, ggplot2::aes(x = Fecha_fin_ajuste, y = Delta)) +
  ggplot2::geom_rect(data = EPISODIOS, inherit.aes = FALSE,
                     ggplot2::aes(xmin = Inicio, xmax = Fin, ymin = -Inf, ymax = Inf),
                     fill = "grey85", alpha = 0.6) +
  ggplot2::geom_line(linewidth = 0.3, colour = "#1f3b73") +
  ggplot2::facet_wrap(~ Par, scales = "free_y", ncol = 3) +
  ggplot2::labs(x = NULL, y = expression(Delta * "CoVaR (" * tau * " = 0.95)"),
                title = NULL) +
  ggplot2::theme_minimal(base_size = 8) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
G_DIN
# --- tabla-dinamica-estado ---
guardar_tabla(DIN_ESTADO[c("Variante", "Par", "Direccion", "Ventanas", "Esperadas",
                   "Finitos", "Mediana", "Maximo", "Fecha_maximo")],
      paste0("Estado de las ", TRAYECTORIAS_ESPERADAS, " trayectorias móviles: 24 ",
             "direcciones ordenadas en W01 y en W03. La figura anterior muestra ",
             "sólo las 12 de cambiario a mercado en W01; el resto está en el CSV ",
             "de la corrida."),
      digits = 3, cuerpo = "\\scriptsize")
# --- cobertura-fuera ---
COB_FUERA <- do.call(rbind, lapply(
  split(DIN, list(DIN$Variante, DIN$Fuente, DIN$Receptor), drop = TRUE), function(z) {
    ok <- is.finite(z$Cuantil_predicho) & is.finite(z$Perdida_observada)
    if (!any(ok)) return(NULL)
    data.frame(
      Variante = z$Variante[1L],
      Par = paste(ETIQUETA_CORTA[z$Fuente[1L]], "->", ETIQUETA_CORTA[z$Receptor[1L]]),
      Predicciones = sum(ok), Esperada = 1 - CFG24$tau_dinamico,
      Excedencias = sum(z$Excede[ok]),
      Cobertura = mean(z$Excede[ok]),
      Primera_objetivo = min(z$Fecha_objetivo[ok]),
      Ultima_objetivo = max(z$Fecha_objetivo[ok]),
      Posterior_al_ajuste = all(z$Fecha_objetivo[ok] > z$Fecha_fin_ajuste[ok]),
      stringsAsFactors = FALSE)
  }))
row.names(COB_FUERA) <- NULL
COB_FUERA_OK <- !is.null(COB_FUERA) && nrow(COB_FUERA) == TRAYECTORIAS_ESPERADAS &&
  all(COB_FUERA$Posterior_al_ajuste)
# --- tabla-cobertura-fuera ---
guardar_tabla(COB_FUERA, paste0("E05.4(b), reformulado. Predicción un día adelante: frecuencia con ",
                        "que la pérdida observada en $t+1$ supera el cuantil condicional ",
                        "predicho con el ajuste de la ventana terminada en $t$. La columna ",
                        "de posterioridad certifica que la fecha objetivo es estrictamente ",
                        "posterior a la última del ajuste."),
      digits = 4, cuerpo = "\\scriptsize",
      nota = paste("A diferencia de la cobertura dentro de muestra, ésta sí puede fallar sin",
                   "que nada esté mal implementado, y su fallo es informativo sobre la",
                   "estabilidad temporal de la dependencia estimada."))
# --- retrocontraste-cobertura ---
RETRO <- do.call(rbind, lapply(
  split(DIN, list(DIN$Variante, DIN$Fuente, DIN$Receptor), drop = TRUE), function(z) {
    ok <- is.finite(z$Cuantil_predicho) & is.finite(z$Perdida_observada)
    if (!any(ok)) return(NULL)
    z <- z[ok, ]
    z <- z[order(z$Fecha_objetivo), ]
    e <- as.integer(z$Excede)
    n <- length(e); x <- sum(e); p <- 1 - CFG24$tau_dinamico
    uc <- lr_kupiec_e24(x, n, p); ind <- lr_independencia_e24(e)
    cc <- if (is.finite(uc) && is.finite(ind)) uc + ind else NA_real_
    data.frame(
      Variante = z$Variante[1L],
      Par = paste(ETIQUETA_CORTA[z$Fuente[1L]], "->", ETIQUETA_CORTA[z$Receptor[1L]]),
      Receptor = z$Receptor[1L], Direccion = z$Direccion[1L],
      n = n, Excedencias = x, Cobertura = x / n,
      LR_uc = uc, p_uc = stats::pchisq(uc, df = 1, lower.tail = FALSE),
      LR_ind = ind, p_ind = stats::pchisq(ind, df = 1, lower.tail = FALSE),
      LR_cc = cc, p_cc = stats::pchisq(cc, df = 2, lower.tail = FALSE),
      stringsAsFactors = FALSE)
  }))
row.names(RETRO) <- NULL
# Holm sobre las trayectorias, por prueba. Es un ajuste post hoc y se declara
# como tal: la familia registrada de E05.8(d) sigue siendo la de los 12
# contrastes de W01 y no se amplía por este diagnóstico.
RETRO$p_uc_Holm <- stats::p.adjust(RETRO$p_uc, method = "holm")
RETRO$p_cc_Holm <- stats::p.adjust(RETRO$p_cc, method = "holm")
RETRO$Rechaza_uc <- is.finite(RETRO$p_uc_Holm) & RETRO$p_uc_Holm <= 0.05
RETRO$Rechaza_cc <- is.finite(RETRO$p_cc_Holm) & RETRO$p_cc_Holm <= 0.05
RETRO_RECHAZOS <- sum(RETRO$Rechaza_uc)
RETRO_TIIE <- RETRO[RETRO$Receptor == "TIIE", ]
TIIE_NO_CALIBRADA <- nrow(RETRO_TIIE) > 0L && all(RETRO_TIIE$Rechaza_uc)
RETRO_POR_VARIANTE <- do.call(rbind, lapply(split(RETRO, RETRO$Variante), function(z)
  data.frame(Variante = z$Variante[1L], Trayectorias = nrow(z),
             Cobertura_mediana = stats::median(z$Cobertura, na.rm = TRUE),
             Rechazos_uc = sum(z$Rechaza_uc), Rechazos_cc = sum(z$Rechaza_cc),
             stringsAsFactors = FALSE)))
row.names(RETRO_POR_VARIANTE) <- NULL
# --- tabla-retrocontraste ---
guardar_tabla(RETRO_POR_VARIANTE,
      paste0("Resumen del retrocontraste por variante. W01 usa pérdidas observadas; W03 usa ",
             "innovaciones estandarizadas y **no es enteramente ex ante**, porque la ",
             "volatilidad que las estandariza se estimó con la muestra completa en la ",
             "Etapa 2.2."),
      digits = 4,
      nota = paste("Rechazos con Holm al 0.05 sobre las trayectorias de la etapa.",
                   "Diagnóstico post hoc: no decide ninguna hipótesis registrada."))
guardar_tabla(data.frame(Variante = RETRO$Variante, Par = RETRO$Par,
                 n = RETRO$n, Exced. = RETRO$Excedencias,
                 Cobertura = RETRO$Cobertura, LR_uc = RETRO$LR_uc,
                 p_uc_Holm = RETRO$p_uc_Holm, p_ind = RETRO$p_ind,
                 p_cc_Holm = RETRO$p_cc_Holm,
                 Rechaza = fsi_no(RETRO$Rechaza_uc),
                 check.names = FALSE, stringsAsFactors = FALSE),
      paste0("Retrocontraste de cobertura de la predicción un día adelante, trayectoria a ",
             "trayectoria: Kupiec para la cobertura incondicional, Christoffersen para la ",
             "independencia de excepciones y la prueba conjunta. Tasa nominal ",
             fp(1 - CFG24$tau_dinamico, 2), "."),
      digits = 4, cuerpo = "\\scriptsize",
      nota = paste("p\\_uc\\_Holm y p\\_cc\\_Holm aplican Holm sobre las",
                   "trayectorias de este cuadro. Un valor NE en p\\_ind indica que la",
                   "secuencia no tiene transiciones de alguno de los dos tipos y el",
                   "estadístico de independencia no está definido. Rechaza se refiere a",
                   "la cobertura incondicional tras Holm."))
RUC_W01 <- RETRO_POR_VARIANTE$Rechazos_uc[RETRO_POR_VARIANTE$Variante == "W01"]
RUC_W03 <- RETRO_POR_VARIANTE$Rechazos_uc[RETRO_POR_VARIANTE$Variante == "W03"]
RCC_W01 <- RETRO_POR_VARIANTE$Rechazos_cc[RETRO_POR_VARIANTE$Variante == "W01"]
RCC_W03 <- RETRO_POR_VARIANTE$Rechazos_cc[RETRO_POR_VARIANTE$Variante == "W03"]
# --- traduccion ---
# Convenciones de la sección 4.4 del acta. La traducción usa LOS DOS NIVELES del
# CoVaR, no sólo su diferencia, porque en el IPC la conversión exacta es no
# lineal y en el Bono M la corrección de convexidad exige ambos movimientos.
#
#   IPC      las series son pérdidas logarítmicas por cien. La aproximación
#            lineal es V*delta/100; la conversión exacta de la diferencia de
#            pérdidas entre los dos estados es V*(exp(-c0/100) - exp(-c1/100)),
#            con c0 y c1 los niveles mediano y de estrés. Se reportan ambas.
#   Bono M   sensibilidad por año de duración modificada. La valuación completa
#            exige duración y convexidad, V*[D_mod*(d1-d0) - 0.5*C*(d1^2-d0^2)],
#            y ni D_mod ni C forman parte de la cadena firmada. E06.5 las
#            resuelve por la aproximación de bono a la par al rendimiento
#            declarado en params, en el bloque valuacion-bono: esta tabla
#            conserva la sensibilidad por año de duración, que es comparable
#            entre versiones, y aquella entrega la cifra en pesos.
#   TIIE     costo simple de fondeo por millón a 28 días, base 360. Esa es su
#            denominación y no se presenta como valuación de un instrumento.
CM_W01 <- INTERVALOS[INTERVALOS$Tipo == "CM" & INTERVALOS$Variante == "W01" &
                       abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
CE_W01 <- INTERVALOS[INTERVALOS$Tipo == "CE" & INTERVALOS$Variante == "W01" &
                       abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
# Los nombres se fijan ANTES de unir, no después con suffixes: el piloto dejó en
# el CSV firmado una columna llamada Estimacion.x, que es un accidente de merge y
# no un nombre.
TRAD <- d01[c("Fuente", "Receptor", "Estimacion")]
names(TRAD)[3L] <- "Delta"
cm <- CM_W01[c("Fuente", "Receptor", "Estimacion")]; names(cm)[3L] <- "CoVaR_mediano"
ce <- CE_W01[c("Fuente", "Receptor", "Estimacion")]; names(ce)[3L] <- "CoVaR_estres"
TRAD <- merge(merge(TRAD, cm, by = c("Fuente", "Receptor")), ce,
              by = c("Fuente", "Receptor"))
TRAD$Pesos <- vapply(seq_len(nrow(TRAD)), function(i)
  traducir_e24(TRAD$Receptor[i], TRAD$Delta[i]), numeric(1))
TRAD$Pesos_exacta <- vapply(seq_len(nrow(TRAD)), function(i)
  traducir_exacta_e24(TRAD$Receptor[i], TRAD$CoVaR_mediano[i], TRAD$CoVaR_estres[i]),
  numeric(1))
TRAD$Concepto <- ifelse(TRAD$Receptor == "IPC", "pesos por millón de exposición accionaria",
                 ifelse(TRAD$Receptor == "Bono_M",
                        "pesos por millón y por año de duración modificada",
                        "costo de fondeo, pesos por millón a 28 días base 360"))
# --- tabla-traduccion ---
guardar_tabla(data.frame(Fuente = unname(ETIQUETA_CORTA[TRAD$Fuente]),
                 Receptor = unname(ETIQUETA_CORTA[TRAD$Receptor]),
                 CoVaR_mediano = TRAD$CoVaR_mediano, CoVaR_estres = TRAD$CoVaR_estres,
                 Delta = TRAD$Delta, Unidad = unname(UNIDAD[TRAD$Receptor]),
                 Pesos_lineal = round(TRAD$Pesos, 1),
                 Pesos_exacta = round(TRAD$Pesos_exacta, 1),
                 Concepto = TRAD$Concepto, stringsAsFactors = FALSE),
      paste0("Traducción del ΔCoVaR al uno por ciento a unidades naturales, con las ",
             "convenciones de la sección 4.4 del acta. Se conservan los dos niveles del ",
             "CoVaR porque la conversión del IPC es no lineal y no se reconstruye desde ",
             "el incremento."),
      digits = 3, cuerpo = "\\scriptsize",
      nota = paste("Pesos_exacta sólo aplica al IPC, donde la diferencia de pérdidas entre",
                   "los dos estados es V*(exp(-c0/100) - exp(-c1/100)); en los demás",
                   "receptores la relación ya es lineal en la unidad reportada. Para el",
                   "Bono M la cifra es una SENSIBILIDAD por año de duración modificada, no",
                   "la valuación de una posición: multiplíquese por la duración concreta."))
# --- valuacion-bono ---
# E06.5. La valuación del Bono M deja de estar pendiente. Lo que faltaba no era
# el método --la fórmula ya estaba escrita en el bloque de traducción-- sino dos
# números que la cadena firmada no transporta: la duración modificada y la
# convexidad del instrumento de referencia. La enmienda los resuelve por la vía
# que no abre insumos nuevos: la aproximación de BONO A LA PAR al rendimiento
# declarado, cuyas dos cantidades tienen forma cerrada.
#
#   r = y/m,  n = N m,  v = (1+r)^{-n}
#   D_mac (años)   = [ (1+r)/r ] [ 1 - v ] / m
#   D_mod (años)   = D_mac / (1+r)
#   Convexidad     = { (2/r^2)(1 - v) - 2n / [ r (1+r)^{n+1} ] } / m^2
#
# y la pérdida relativa de un movimiento de rendimiento dy es
#   dP/P = - D_mod dy + 0.5 C dy^2,
# de modo que la diferencia entre el estado de estrés y el mediano es
#   V [ D_mod (d1 - d0) - 0.5 C (d1^2 - d0^2) ].
#
# El rendimiento es un PARÁMETRO DECLARADO, no un dato estimado por esta etapa,
# y por eso la valuación se reporta también sobre una rejilla de rendimientos:
# la duración depende del nivel y esconder esa dependencia detrás de una sola
# cifra sería peor que no dar ninguna.
CFG_BONO <- list(
  rendimiento = as.numeric(params$rendimiento_bono),
  plazo_anios = as.numeric(params$plazo_bono),
  cupones_por_anio = 2,
  rejilla = c(0.07, 0.08, 0.09, 0.10, 0.11)
)
asegurar(is.finite(CFG_BONO$rendimiento) && CFG_BONO$rendimiento > 0 &&
           CFG_BONO$rendimiento < 0.5,
         "params$rendimiento_bono debe ser un rendimiento anual en decimales, entre 0 y 0.5.")
asegurar(is.finite(CFG_BONO$plazo_anios) && CFG_BONO$plazo_anios > 0,
         "params$plazo_bono debe ser el plazo en años del bono de referencia.")
DC_BONO <- duracion_convexidad_par_e24(CFG_BONO$rendimiento, CFG_BONO$plazo_anios,
                                   CFG_BONO$cupones_por_anio)
BONO <- TRAD[TRAD$Receptor == "Bono_M", c("Fuente", "Delta", "CoVaR_mediano", "CoVaR_estres")]
BONO$dy0 <- BONO$CoVaR_mediano / 1e4
BONO$dy1 <- BONO$CoVaR_estres / 1e4
BONO$Pesos_duracion <- 1e6 * DC_BONO$D_mod * (BONO$dy1 - BONO$dy0)
BONO$Pesos_convexidad <- -1e6 * 0.5 * DC_BONO$C * (BONO$dy1^2 - BONO$dy0^2)
BONO$Pesos_total <- BONO$Pesos_duracion + BONO$Pesos_convexidad
BONO$Peso_relativo_convexidad <- ifelse(BONO$Pesos_duracion != 0,
                                        BONO$Pesos_convexidad / BONO$Pesos_duracion,
                                        NA_real_)
BONO_REJILLA <- do.call(rbind, lapply(CFG_BONO$rejilla, function(y) {
  z <- duracion_convexidad_par_e24(y, CFG_BONO$plazo_anios, CFG_BONO$cupones_por_anio)
  d0 <- stats::median(BONO$dy0, na.rm = TRUE); d1 <- stats::median(BONO$dy1, na.rm = TRUE)
  data.frame(Rendimiento = y, D_mod_anios = z$D_mod, Convexidad = z$C,
             Pesos_duracion = 1e6 * z$D_mod * (d1 - d0),
             Pesos_convexidad = -1e6 * 0.5 * z$C * (d1^2 - d0^2),
             stringsAsFactors = FALSE)
}))
BONO_REJILLA$Pesos_total <- BONO_REJILLA$Pesos_duracion + BONO_REJILLA$Pesos_convexidad
# --- tabla-valuacion-bono ---
guardar_tabla(data.frame(Fuente = unname(ETIQUETA_CORTA[BONO$Fuente]),
                 Delta_pb = BONO$Delta,
                 Duracion = BONO$Pesos_duracion,
                 Convexidad = BONO$Pesos_convexidad,
                 Total = BONO$Pesos_total,
                 Peso_conv = BONO$Peso_relativo_convexidad,
                 check.names = FALSE, stringsAsFactors = FALSE),
      paste0("E06.5. Valuación del Bono M por millón de valor nominal, con duración y ",
             "convexidad de un bono a la par a ", fnum(CFG_BONO$plazo_anios, 0),
             " años con rendimiento declarado de ", fp(100 * CFG_BONO$rendimiento, 2),
             " por ciento y cupones semestrales: duración modificada ",
             fnum(DC_BONO$D_mod, 3), " años y convexidad ", fnum(DC_BONO$C, 2), "."),
      digits = 2,
      nota = paste("Duración y Convexidad son las dos componentes de la pérdida en pesos;",
                   "Total su suma; Peso\\_conv el cociente entre la segunda y la primera.",
                   "El rendimiento es un parámetro declarado, no una estimación de esta",
                   "etapa, y la valuación es de un bono de referencia a la par, no de una",
                   "posición concreta."))
guardar_tabla(BONO_REJILLA,
      paste0("Sensibilidad de la valuación al nivel de rendimiento supuesto, sobre el ",
             "movimiento mediano de los cuatro cruces."),
      digits = 2)
SENS_BONO_ANIO <- stats::median(TRAD$Pesos[TRAD$Receptor == "Bono_M"], na.rm = TRUE)
VAL_BONO_TOTAL <- stats::median(BONO$Pesos_total, na.rm = TRUE)
# --- robustez ---
BASE_PUNTUAL <- normalizado_de_e24(M_L, PARES)
M_SIN2020 <- M_L[!(M_L$Fecha >= CFG24$episodio_excluir_inicio &
                     M_L$Fecha <= CFG24$episodio_excluir_fin), , drop = FALSE]
CAPAS <- list(
  `Base (W01, A, rezagado)` = M_L,
  `Componentes idiosincráticos` = M_IDIO,
  `Sin marzo y abril de 2020` = M_SIN2020,
  `Alineación B` = M_B,
  `Contemporáneo (sensibilidad)` = M_C
)
ROBUSTEZ <- do.call(rbind, lapply(names(CAPAS), function(nm) {
  z <- normalizado_de_e24(CAPAS[[nm]], PARES)
  data.frame(Capa = nm, Filas = nrow(CAPAS[[nm]]), Pares_finitos = sum(is.finite(z)),
             Media_abs_normalizada = mean(abs(z), na.rm = TRUE),
             Correlacion_con_base = stats::cor(z, BASE_PUNTUAL, use = "complete.obs"),
             Signos_iguales = sum(sign(z) == sign(BASE_PUNTUAL), na.rm = TRUE),
             stringsAsFactors = FALSE)
}))
ROBUSTEZ_COMPLETA <- all(ROBUSTEZ$Pares_finitos == nrow(PARES))
R2_IDIO <- attr(L_IDIO_A, "R2_factor_USD")
APRECIACION <- do.call(rbind, lapply(CFG24$taus, function(tau)
  do.call(rbind, lapply(MX3, function(m) {
    z <- covar_asimetrico_e24(M_L, "MXN_USD", m, tau, "W01")
    lin <- covar_par_e24(M_L, "MXN_USD", m, tau, "W01")
    iqr_m <- IQR_RECEPTOR[[m]]
    data.frame(Tau = tau, Receptor = ETIQUETA[[m]], Unidad = UNIDAD[[m]],
               Beta_depreciacion = z$beta_pos, Beta_apreciacion = z$beta_neg,
               Dif_pendientes = z$beta_pos - z$beta_neg,
               Depreciacion = z$delta_dep, Apreciacion = z$delta_apr,
               Dep_normalizada = z$delta_dep / iqr_m,
               Apr_normalizada = z$delta_apr / iqr_m,
               Razon_intensidad = abs(z$delta_apr) / abs(z$delta_dep),
               Delta_lineal = lin$delta,
               Estado = z$estado, stringsAsFactors = FALSE)
  }))))
APRECIACION_OK <- all(APRECIACION$Estado == "ok") &&
  all(is.finite(APRECIACION$Razon_intensidad))
# Prueba de que la capa no es vacua: si el cociente fuese idéntico en los tres
# receptores, la especificación estaría midiendo la asimetría del emisor y no la
# de la transmisión, que es el defecto que esta versión corrige.
APRECIACION_INFORMATIVA <- any(vapply(split(APRECIACION$Razon_intensidad,
                                            APRECIACION$Tau),
                                      function(v) diff(range(v)) > 1e-8, logical(1)))
# --- tabla-robustez ---
guardar_tabla(ROBUSTEZ, paste0("Capas de robustez obligatoria, estimaciones puntuales de W01 al uno ",
                       "por ciento sobre los 12 pares. Sin intervalo, por E05.1(g)."),
      digits = 4)
guardar_tabla(APRECIACION[c("Tau", "Receptor", "Unidad", "Beta_depreciacion",
                    "Beta_apreciacion", "Dif_pendientes", "Depreciacion",
                    "Apreciacion", "Razon_intensidad")],
      paste0("Sensibilidad a las apreciaciones del MXN/USD con pendiente separada por ",
             "signo del choque: $Q_\\tau(L_m)=\\alpha+\\beta^{+}x^{+}+\\beta^{-}x^{-}+",
             "\\delta^{\\prime}Z$, con $x^{+}$ la parte positiva del choque y $x^{-}$ ",
             "la negativa."),
      digits = 4, cuerpo = "\\scriptsize",
      nota = paste("Razon_intensidad es el cociente de valores absolutos entre el",
                   "incremento de apreciación y el de depreciación; por debajo de uno",
                   "la depreciación transmite más. Dif_pendientes es la diferencia",
                   "beta positiva menos beta negativa, descriptiva: E05.1(g) niega",
                   "intervalo a las robusteces y esta capa es una de ellas."))
# --- tabla-e06-analitica ---
guardar_tabla(data.frame(
  Fuente = unname(ETIQUETA_CORTA[E06_FAM$Fuente]),
  Recep. = unname(ETIQUETA_CORTA[E06_FAM$Receptor]),
  Beta = E06_FAM$beta, EE = E06_FAM$se, Mult. = E06_FAM$Multiplicador,
  Delta = E06_FAM$Estimacion, LI = E06_FAM$LI, LS = E06_FAM$LS,
  Estad. = E06_FAM$Estadistico, p = E06_FAM$p,
  Dens. = E06_FAM$Frac_densidad,
  Dist. = fsi_no(E06_FAM$Distinto), Estado = E06_FAM$Estado,
  check.names = FALSE, stringsAsFactors = FALSE),
  paste0("E06.1. Inferencia analítica sobre los 12 contrastes de la familia registrada: ",
         "W01, cuantil 0.99, dirección cambiario a mercado. Rezagos del núcleo de ",
         "Bartlett: ", K_BASE, ", por la regla de Newey y West sobre ", nrow(MAESTRAS[["L"]]),
         " observaciones. Nivel ", fp(CFG_E06$nivel, 2), "."),
  digits = 4, cuerpo = "\\scriptsize",
  nota = paste("Beta es el coeficiente de la emisora en la regresión cuantílica; EE su",
               "error estándar por el sándwich de Hendricks-Koenker con núcleo de",
               "Bartlett; Mult. el multiplicador q(tau) menos q(0.5) de la emisora, que",
               "es positivo por construcción; Delta el ΔCoVaR en unidades del receptor;",
               "Dens. la fracción de observaciones con densidad condicional positiva, que",
               "es la que informa la hessiana. Dist. indica exclusión del cero al nivel",
               "declarado."))
guardar_tabla(E06_POR_K,
      paste0("Invariancia del veredicto de la cláusula 1 a lo largo de la rejilla de ",
             "rezagos del núcleo. La rejilla anida el caso sin autocorrelación en K = 0."),
      digits = 0)
guardar_tabla(COBERTURA_CELDA,
      paste0("Validación por placebo. Cobertura empírica del intervalo nominal de ",
             fp(CFG_E06$nivel, 2), " bajo ", CFG_E06$placebo_R, " rotaciones circulares ",
             "de las columnas emisoras, que hacen cierta la nula por construcción. ",
             "Umbrales registrados: ", fp(CFG_E06$cobertura_minima, 2), " para la familia y ",
             fp(CFG_E06$cobertura_celda_minima, 2), " por celda."),
      digits = 4,
      nota = paste("Una rotación circular conserva la dinámica propia de cada serie y",
                   "destruye sólo la relación cruzada. Sobre la muestra rotada, el",
                   "coeficiente poblacional de la emisora es cero, de modo que la",
                   "cobertura empírica mide el tamaño del procedimiento."))
# --- lectura-e06 ---
# P-R7. La validacion se decide sobre coberturas estimadas con un numero FINITO
# de rotaciones. Si el margen que separa una celda de su piso es del orden del
# error de Monte Carlo de esa misma cobertura, el rotulo que resulta es
# formalmente correcto y materialmente fragil, y callarlo seria presentar como
# solida una frontera que no lo es. No se recalcula nada: E06 no admite
# reintentos, y repetir el placebo con mas rotaciones despues de ver el
# resultado seria exactamente la busqueda de ruta que la enmienda prohibe.
R_PLACEBO <- stats::median(COBERTURA_CELDA$Replicas_validas)
REPLICAS_TOTALES <- sum(COBERTURA_CELDA$Replicas_validas)
CELDAS_BAJO_PISO <- COBERTURA_CELDA[is.finite(COBERTURA_CELDA$Cobertura) &
  COBERTURA_CELDA$Cobertura < CFG_E06$cobertura_celda_minima, , drop = FALSE]
REPLICAS_FALTANTES <- if (nrow(CELDAS_BAJO_PISO))
  sum(ceiling((CFG_E06$cobertura_celda_minima - CELDAS_BAJO_PISO$Cobertura) *
                CELDAS_BAJO_PISO$Replicas_validas)) else 0L
EE_PLACEBO <- sqrt(CFG_E06$cobertura_celda_minima *
                     (1 - CFG_E06$cobertura_celda_minima) / R_PLACEBO)
MARGEN_MAX <- if (nrow(CELDAS_BAJO_PISO))
  max(CFG_E06$cobertura_celda_minima - CELDAS_BAJO_PISO$Cobertura) else NA_real_
FAMILIA_PASA <- is.finite(COBERTURA_FAMILIA) &&
  COBERTURA_FAMILIA >= CFG_E06$cobertura_minima
CELDAS_CONSERVADORAS <- COBERTURA_CELDA[is.finite(COBERTURA_CELDA$Cobertura) &
  COBERTURA_CELDA$Cobertura >= CFG_E06$nivel, , drop = FALSE]
CRUCES_BOOT_E06 <- sum(vapply(FX, function(f)
  sum(d01$Distinto_de_cero[d01$Fuente == f], na.rm = TRUE) >= 2L, logical(1)))
C1_BOOT_E06 <- CRUCES_BOOT_E06 == length(FX)
# --- Lectura del patrón del placebo por receptor -------------------------------
COB_RECEPTOR <- stats::aggregate(Cubre ~ Receptor, data = PLACEBO[PLACEBO$Valido, ], FUN = mean)
COB_RECEPTOR <- COB_RECEPTOR[order(COB_RECEPTOR$Cubre), ]
# --- Precisión relativa: cuánto vale la banda frente a la estimación -----------
E06_FAM$Semiancho <- stats::qnorm(1 - (1 - CFG_E06$nivel) / 2) * E06_FAM$se * E06_FAM$Multiplicador
E06_FAM$Razon_precision <- ifelse(abs(E06_FAM$Estimacion) > 0,
                                  E06_FAM$Semiancho / abs(E06_FAM$Estimacion), NA_real_)
PREC_REC <- stats::aggregate(Razon_precision ~ Receptor, data = E06_FAM, FUN = stats::median)
PREC_REC <- PREC_REC[order(PREC_REC$Razon_precision), ]
P_MIN <- E06_FAM[which.min(E06_FAM$p), ]
# P-R8. La rama alternativa anterior atribuia SIEMPRE a discrepancia entre rutas
# cualquier fallo de la condicion, aunque las rutas coincidieran y lo que
# ocurriera fuese que alguna de las dos si encuentra celdas. Se separan las tres
# causas para que el documento no afirme una discrepancia que no existe.
RUTAS_IGUALES_E06 <- identical(H24_C1_E06, C1_BOOT_E06)
N_E06_DISTINTAS <- sum(E06_FAM$Distinto, na.rm = TRUE)
N_BOOT_DISTINTAS <- sum(d01$Distinto_de_cero)
# --- tabla-e06-95 ---
# Descriptivo: la validación por placebo se registró para la familia de 0.99 y
# no se extiende aquí. El cuadro sirve para responder una pregunta que el
# capítulo necesita: si la imprecisión es propia del uno por ciento o de toda
# la cola.
E06_95 <- E06_OTRAS[E06_OTRAS$Variante == "W01" & abs(E06_OTRAS$Tau - 0.95) < 1e-12, ]
E06_95 <- E06_95[order(match(E06_95$Receptor, MX3), match(E06_95$Fuente, FX)), ]
E06_95$Semiancho <- stats::qnorm(1 - (1 - CFG_E06$nivel) / 2) * E06_95$se * E06_95$Multiplicador
guardar_tabla(data.frame(
  Fuente = unname(ETIQUETA_CORTA[E06_95$Fuente]),
  Recep. = unname(ETIQUETA_CORTA[E06_95$Receptor]),
  Delta = E06_95$Estimacion, Semiancho = E06_95$Semiancho,
  LI = E06_95$LI, LS = E06_95$LS, p = E06_95$p, Dens. = E06_95$Frac_densidad,
  Dist. = fsi_no(E06_95$Distinto), Estado = E06_95$Estado,
  check.names = FALSE, stringsAsFactors = FALSE),
  paste0("Ruta analítica de E06.1 aplicada, como DESCRIPTIVO, a W01 en el cuantil 0.95, ",
         "con el rezago base de ", K_BASE, ". La validación por placebo se registró para ",
         "la familia de 0.99 y no se extiende a este cuadro."),
  digits = 4, cuerpo = "\\scriptsize",
  nota = paste("Semiancho es la mitad de la anchura del intervalo en unidades del receptor.",
               "Las cinco veces más observaciones de cola que hay en 0.95 respecto de 0.99",
               "se traducen en errores estándar menores; la estimación puntual también",
               "es menor, y el cuadro muestra cuál de los dos efectos domina."))
D95 <- sum(E06_95$Distinto, na.rm = TRUE); D99 <- sum(E06_FAM$Distinto, na.rm = TRUE)
CRUCES_95 <- sum(vapply(FX, function(f)
  sum(E06_95$Distinto[E06_95$Fuente == f], na.rm = TRUE) >= 2L, logical(1)))
# --- hipotesis ---
CONTEO_CRUCE <- conteo_cruce_e24("Distinto_de_cero")
CONTEO_PERMISIVO <- conteo_cruce_e24("Distinto_permisivo")
CALIBRADO_W01_99 <- !is.na(BLOQUE_REGISTRO[["L__W01__0.99"]])
CELDAS_DISCREPANTES <- sum(!d01$Invariante)
H24_C1_BOOT <- all(CONTEO_CRUCE$Cumple)
H24_C1_PERMISIVO <- all(CONTEO_PERMISIVO$Cumple)
VEREDICTO_INVARIANTE <- identical(H24_C1_BOOT, H24_C1_PERMISIVO)
# E06.3. La cláusula 1 admite ahora DOS rutas de inferencia, y el orden de
# precedencia está fijado por la enmienda y no por el resultado: si la ruta
# analítica supera su validación registrada, ella decide; si no, decide el
# remuestreo cuando haya calibrado; y si ninguna de las dos está disponible, la
# hipótesis sigue siendo no evaluable. E06 no admite una tercera ruta en esta
# fase: ese compromiso es lo que separa una enmienda de una búsqueda.
RUTA_E05_OK <- isTRUE(CALIBRADO_W01_99) && isTRUE(VEREDICTO_INVARIANTE)
RUTA_E06_OK <- isTRUE(E06_VALIDA) && isTRUE(E06_INVARIANTE)
RUTA_C1 <- if (RUTA_E06_OK) "E06.1 (sándwich analítico con núcleo de Bartlett)" else
  if (RUTA_E05_OK) "E05.1 (remuestreo de bloques)" else "ninguna"
H24_C1 <- if (RUTA_E06_OK) H24_C1_E06 else H24_C1_BOOT
RUTAS_COINCIDEN <- identical(H24_C1_E06, H24_C1_BOOT)
H24_EVALUABLE <- RUTA_E06_OK || RUTA_E05_OK
H24_ESTADO <- if (!H24_EVALUABLE) "No evaluable" else if (H24_C1 && H24_C2) "Sí" else "No"
H24_CUMPLE <- if (!H24_EVALUABLE) NA else (H24_C1 && H24_C2)
H24_MOTIVO <- if (H24_EVALUABLE) "" else
  paste0(if (!CALIBRADO_W01_99)
           "el remuestreo de W01 en tau = 0.99 no pasó la prueba de calibración de E05.1(d)"
         else if (!VEREDICTO_INVARIANTE)
           paste0("las ", CELDAS_DISCREPANTES, " celdas discrepantes entre percentil y ",
                  "básico cambian el veredicto de la cláusula 1 (E05.8e)")
         else "la ruta de E05.1 no quedó disponible",
         "; y la ruta analítica de E06.1 tampoco: ",
         if (!isTRUE(E06_COMPLETA)) "no se obtuvo error estándar finito en las 12 celdas"
         else if (!isTRUE(E06_VALIDA)) "no superó la validación por placebo de E06.2"
         else "el veredicto no es invariante al rezago del núcleo (E06.2)")
# E05.8(d). La familia de Holm queda en 12 componentes: los 12 contrastes de
# W01 en tau = 0.99 dirección FX a MX. El contraste de signos de H2.5 sale
# porque su distribución binomial no está justificada con 12 indicadores
# dependientes, y Holm exige valores p válidos: corregir por multiplicidad no
# repara un contraste base mal calibrado.
HOLM_FAM <- data.frame(
  Componente = paste0("H2.4: ", ETIQUETA_CORTA[d01$Fuente], " -> ",
                      ETIQUETA_CORTA[d01$Receptor]),
  p = d01$p_boot, stringsAsFactors = FALSE)
# La composición de la familia no cambia --12 contrastes, E05.8(d)--; lo que
# cambia con E06.3 es de dónde salen los valores p cuando decide la ruta
# analítica. Los dos ajustes se reportan, y el que acompaña al veredicto es el
# de la ruta que lo decide.
HOLM_FAM <- HOLM_FAM[order(HOLM_FAM$p), ]
m_fam <- nrow(HOLM_FAM)
HOLM_FAM$p_Holm <- cummax(pmin((m_fam - seq_len(m_fam) + 1) * HOLM_FAM$p, 1))
RESOLUCION_P <- if (all(is.finite(d01$Resolucion_p))) max(d01$Resolucion_p) else NA_real_
HOLM_FAM$En_resolucion_minima <- is.finite(HOLM_FAM$p) & is.finite(RESOLUCION_P) &
  abs(HOLM_FAM$p - RESOLUCION_P) < 1e-9
HOLM_FAM$Rechaza_05 <- is.finite(HOLM_FAM$p_Holm) & HOLM_FAM$p_Holm <= 0.05
HOLM_FAM$Uso <- ifelse(CALIBRADO_W01_99, "Auxiliar", "Descriptivo")
HOLM_VIGENTE <- if (RUTA_E06_OK) HOLM_E06 else HOLM_FAM
HOLM_COMPLETA <- nrow(HOLM_FAM) == 12L && !anyDuplicated(HOLM_FAM$Componente) &&
  all(is.finite(HOLM_FAM$p))
# El primer escalón de Holm exige p <= 0.05/12. Si el menor p de la familia
# está en el piso de resolución del bootstrap, conviene saber si ese piso
# alcanza o no, y decirlo antes de mirar el resultado.
UMBRAL_PRIMER_ESCALON <- 0.05 / m_fam
PISO_ALCANZA <- is.finite(RESOLUCION_P) && RESOLUCION_P <= UMBRAL_PRIMER_ESCALON
# El estado simple no representa el resultado económico y por eso se desdobla.
# La regla firmada de H2.5 compara valores CON SIGNO, y los pares con receptor
# TIIE la satisfacen volviéndose MÁS negativos, es decir aumentando su
# intensidad: cumplir la desigualdad firmada no es lo mismo que observar
# atenuación. Se reportan por tanto dos campos. Regla_formal es el resultado
# pre-registrado y no se altera; Interpretacion_economica exige, además, que la
# magnitud baje en la mayoría de los pares y que ningún par cambie de signo.
# Para H2.4 la interpretación económica exige, además del cumplimiento formal,
# que la cláusula 2 sobreviva al diagnóstico de simetría de colas (N12).
TCI_C95 <- TCI_QVAR$TCI_centrada[abs(TCI_QVAR$Tau - 0.95) < 1e-12]
TCI_C50 <- TCI_QVAR$TCI_centrada[abs(TCI_QVAR$Tau - 0.50) < 1e-12]
H25_ECONOMICA <- (H25_K_ABS >= 7L) && (H25_CAMBIOS == 0L)
H24_ECONOMICA <- isTRUE(H24_EVALUABLE) && isTRUE(H24_CUMPLE) && !isTRUE(G04_ARTEFACTO)
HIPOTESIS <- data.frame(
  ID = c("H2.4", "H2.5"),
  Regla = c(paste0("Cláusula 1 (E05.5a): en cada cruce, al menos 2 de 3 mercados con ",
                   "ΔCoVaR de W01 en tau = 0.99 distinto de cero bajo ambas construcciones. ",
                   "Cláusula 2 (E05.5b): TCI(0.95) > TCI(0.50)"),
            "ΔCoVaR normalizado menor en W03 que en W01 en al menos 7 de 12 pares (E05.5c)"),
  Resultado = c(paste0("cláusula 1: ", fsi_no(H24_C1), " (cruces que cumplen: ",
                       if (RUTA_E06_OK) sum(CONTEO_CRUCE_E06$Cumple) else
                         sum(CONTEO_CRUCE$Cumple), " de 4; ruta ", RUTA_C1,
                       ifelse(RUTA_E06_OK || CALIBRADO_W01_99, "",
                              "; intervalos descriptivos, W01 en tau = 0.99 no calibró"),
                       "); cláusula 2: ", fsi_no(H24_C2),
                       " (TCI 0.95 = ", fnum(t95, 2), " frente a 0.50 = ", fnum(t50, 2),
                       "; con matriz centrada, ", fnum(TCI_C95, 2), " frente a ",
                       fnum(TCI_C50, 2), ")"),
                paste0(H25_K, " de ", nrow(H25), " pares cumplen la desigualdad firmada; ",
                       H25_K_ABS, " de ", nrow(H25), " bajan en magnitud; ", H25_CAMBIOS,
                       " cambio(s) de signo")),
  Cumple = c(H24_CUMPLE, H25_CUMPLE),
  Regla_formal = c(H24_ESTADO, ifelse(H25_CUMPLE, "Cumple", "No cumple")),
  Interpretacion_economica = c(
    if (!H24_EVALUABLE)
      "No disponible: la regla quedó no evaluable" else
    if (H24_ECONOMICA)
      "Confirmada" else
      paste0("No confirmada: la cláusula 2 se cumple sobre el índice registrado, pero el ",
             "diagnóstico de simetría de colas atribuye la brecha a la convención de ",
             "matriz no centrada (N12)"),
    if (H25_ECONOMICA)
      "Confirmada" else
      paste0("No confirmada: la atenuación de intensidad no se observa (", H25_K_ABS,
             " de ", nrow(H25), " pares en magnitud y ", H25_CAMBIOS,
             " cambio(s) de signo)")),
  stringsAsFactors = FALSE
)
# --- tabla-hipotesis ---
guardar_tabla(CONTEO_CRUCE, paste0("Cláusula de conteo de H2.4 por la ruta del remuestreo de ",
                           "bloques (E05.1), desglosada por cruce bajo la lectura universal ",
                           "de E05.5(a)."), digits = 0)
guardar_tabla(CONTEO_CRUCE_E06, paste0("La misma cláusula por la ruta analítica de E06.1. La que ",
                               "decide el veredicto es ", RUTA_C1, "."), digits = 0)
guardar_tabla(HIPOTESIS[c("ID", "Regla", "Resultado", "Regla_formal", "Interpretacion_economica")],
      paste0("Veredicto de las hipótesis obligatorias de la Etapa 2.4. El veredicto ",
             "pre-registrado es el de la columna Regla\\_formal; la última columna dice si ",
             "la lectura económica que la hipótesis enuncia queda o no respaldada por ese ",
             "cumplimiento."),
      digits = 0, cuerpo = "\\scriptsize",
      align = c("l", "p{3.6cm}", "p{4.2cm}", "l", "p{4.2cm}"),
      nota = paste("Las dos columnas pueden discrepar sin contradicción: una regla de",
                   "conteo puede cumplirse con pares que aumentan su intensidad, y un",
                   "umbral puede superarse por una convención de cálculo. Separar los dos",
                   "campos evita que el capítulo traslade a la consolidación un",
                   "\u201cSí\u201d que el resultado económico no sostiene."))
guardar_tabla(HOLM_FAM, paste0("Familia (ii) de Holm, con los ", m_fam, " contrastes que E05.8(d) ",
                       "deja en ella. Resolución del valor p con las réplicas utilizables: ",
                       fp(RESOLUCION_P, 6), "."),
      digits = 5,
      nota = paste("Holm controla la tasa de error por familia sin suponer independencia,",
                   "lo que importa porque las 12 celdas provienen de la misma matriz de",
                   "diseño y están correlacionadas. Es un control auxiliar: las reglas",
                   "registradas de H2.4 y H2.5 son de conteo y de umbral, no de",
                   "significancia."))
# --- semejanza-23 ---
TH23 <- tryCatch(E23$estaticos$S1_sigma_A$theta, error = function(e) NULL)
if (!is.null(TH23)) {
  neto_par <- vapply(seq_len(nrow(PARES)), function(k)
    TH23[PARES$Receptor[k], PARES$Fuente[k]] - TH23[PARES$Fuente[k], PARES$Receptor[k]],
    numeric(1))
  rho <- stats::cor(neto_par, BASE_PUNTUAL, method = "spearman", use = "complete.obs")
  # P-R9. La comparacion se hace sobre el normalizado CON SIGNO. Como los pares
  # se agrupan en tres receptores y el signo es propio del receptor, una
  # correlacion alta puede venir de que los dos instrumentos separen un receptor
  # del resto en bloque, y no de que ordenen igual los pares DENTRO de cada
  # receptor. Se reportan las dos lecturas alternativas para acotar cuanto de la
  # concordancia es efecto de bloque.
  rho_mag <- stats::cor(neto_par, abs(BASE_PUNTUAL), method = "spearman",
                        use = "complete.obs")
  RHO_DENTRO <- vapply(split(seq_along(neto_par), PARES$Receptor), function(ix)
    if (length(ix) >= 3L)
      suppressWarnings(stats::cor(neto_par[ix], BASE_PUNTUAL[ix], method = "spearman",
                                  use = "complete.obs")) else NA_real_, numeric(1))
  # Tres casos, no dos: abs(rho) > 0.6 daba "ordenan parecido" también con
  # rho = -0.9, que es exactamente lo contrario. La concordancia exige signo
  # positivo; el signo negativo fuerte es inversión y merece su propia lectura.
  CONCORDANCIA <- if (!is.finite(rho)) "no calculable" else
    if (rho > 0.6) "concordante" else if (rho < -0.6) "invertida" else "débil"
  SEMEJANZA <- data.frame(
    Objeto_2_3 = "Derrame NETO bidireccional por par del sistema de volatilidad de S1 (A)",
    Objeto_2_4 = "ΔCoVaR normalizado de W01 al uno por ciento, una sola dirección",
    Pares = nrow(PARES), Correlacion_de_rangos = rho,
    Relacion = CONCORDANCIA, stringsAsFactors = FALSE)
  guardar_tabla(SEMEJANZA, "Semejanza entre la Etapa 2.3 y la Etapa 2.4, por ordenamiento.",
        digits = 4, align = c("p{5.0cm}", "p{4.6cm}", "l", "r", "l"))
} else {
  # Mismas columnas que la rama que sí calcula, para que el paquete tenga una
  # estructura estable con independencia de si la semejanza pudo evaluarse.
  SEMEJANZA <- data.frame(Objeto_2_3 = NA_character_, Objeto_2_4 = NA_character_,
                          Pares = NA_integer_, Correlacion_de_rangos = NA_real_,
                          Relacion = "no calculable", stringsAsFactors = FALSE)
}
# --- sintesis-economica ---
SINT_D <- INTERVALOS[INTERVALOS$Tipo == "D" & INTERVALOS$Variante == "W01" &
                       abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
SINT_N <- INTERVALOS[INTERVALOS$Tipo == "N" & INTERVALOS$Variante == "W01" &
                       abs(INTERVALOS$Tau - 0.99) < 1e-12 & INTERVALOS$Fuente %in% FX, ]
SINT_R <- do.call(rbind, lapply(split(SINT_N, SINT_N$Receptor), function(z) {
  m <- z$Receptor[1L]
  d <- SINT_D[SINT_D$Receptor == m, ]
  p <- TRAD[TRAD$Receptor == m, ]
  data.frame(
    Clave = m,
    Receptor = unname(ETIQUETA[m]), Unidad = unname(UNIDAD[m]),
    Delta_mediano = stats::median(d$Estimacion, na.rm = TRUE),
    RIC_del_receptor = unname(RIC_RECEPTOR[[m]]),
    Normalizado_medio = mean(z$Estimacion, na.rm = TRUE),
    Pesos_por_millon = stats::median(p$Pesos, na.rm = TRUE),
    Cruces_con_signo_positivo = sum(d$Estimacion > 0, na.rm = TRUE),
    stringsAsFactors = FALSE)
}))
row.names(SINT_R) <- NULL
SINT_R <- SINT_R[order(-abs(SINT_R$Normalizado_medio)), ]
guardar_tabla(SINT_R[setdiff(names(SINT_R), "Clave")],
      paste0("Resumen económico del canal cambiario al uno por ciento (W01, ",
             "dirección cambiario a mercado). Delta mediano en la unidad natural ",
             "del receptor; normalizado medio por su rango intercuartílico, que se ",
             "reporta al lado; y traducción a pesos por millón con las convenciones de ",
             "la sección 4.4 del acta."),
      digits = 3, cuerpo = "\\scriptsize",
      nota = paste("Para el Bono M la columna en pesos es una SENSIBILIDAD por año de",
                   "duración modificada, no la valuación de una posición. Para la TIIE es",
                   "costo de fondeo a 28 días, base 360. Las cifras son descriptivas si su",
                   "combinación no superó la calibración del remuestreo.",
                   "RIC_del_receptor es el divisor de la columna normalizada y se incluye",
                   "porque el ordenamiento de esa columna depende de el tanto como del",
                   "efecto estimado: el cuadro de escala de la sección de W01 documenta",
                   "cuántos pasos mínimos de cada serie cabe en su propio RIC."))
# --- sintesis-magnitud ---
SINT_POS <- SINT_R[SINT_R$Delta_mediano > 0, , drop = FALSE]
SINT_NEG <- SINT_R[SINT_R$Delta_mediano < 0, , drop = FALSE]
# P-R4. La version anterior abria con el receptor que encabeza la metrica
# NORMALIZADA, cuyo divisor no es homogeneo entre receptores. Abrir la sintesis
# economica con un ordenamiento que depende del divisor es heredar el artefacto
# al capitulo. Ahora se enuncian los tres receptores con su mediana firmada y su
# equivalente en pesos, sin privilegiar a ninguno.
LINEA_REC <- paste0(SINT_R$Receptor, ", ", fnum(SINT_R$Delta_mediano, 3), " ",
                    SINT_R$Unidad, " (", fnum(SINT_R$Pesos_por_millon, 1),
                    " pesos por millón)")
if (nrow(SINT_NEG)) {
  # P-R5. El signo negativo NO se presenta como hallazgo: se documenta su
  # estabilidad antes de interpretarlo. Se comprueba en las otras variantes
  # registradas, en el otro cuantil y contra la precision de sus propias celdas.
  signos_de <- function(clave, variante, tau) {
    z <- INTERVALOS[INTERVALOS$Tipo == "D" & INTERVALOS$Variante == variante &
                      abs(INTERVALOS$Tau - tau) < 1e-12 & INTERVALOS$Fuente %in% FX &
                      INTERVALOS$Receptor == clave & is.finite(INTERVALOS$Estimacion), ]
    c(pos = sum(z$Estimacion > 0), neg = sum(z$Estimacion < 0), n = nrow(z))
  }
  EVIDENCIA_SIGNO <- paste(vapply(SINT_NEG$Clave, function(cl) {
    s95 <- signos_de(cl, "W01", 0.95)
    s02 <- signos_de(cl, "W02", 0.99)
    pr <- range(SINT_D$p_boot[SINT_D$Receptor == cl], na.rm = TRUE)
    cob <- if (exists("PLACEBO") && any(PLACEBO$Valido & PLACEBO$Receptor == cl))
      mean(PLACEBO$Cubre[PLACEBO$Valido & PLACEBO$Receptor == cl]) else NA_real_
    w4 <- if (exists("W04") && is.finite(TAU_ORDEN))
      W04[abs(W04$Tau - TAU_ORDEN) < 1e-12 & W04$Direccion == "FX->MX" &
            W04$Receptor == cl & !W04$En_maximo & is.finite(W04$Delta), ] else NULL
    paste0("en ", unname(ETIQUETA[cl]), ", de las ", s95["n"],
           " celdas de W01 en $\\tau=0.95$ hay ", s95["pos"], " con signo positivo; ",
           "en W02 al uno por ciento, ", s02["pos"], " de ", s02["n"],
           if (!is.null(w4) && nrow(w4))
             paste0("; por excedencia en $\\tau=", fp(TAU_ORDEN, 2), "$, ",
                    sum(w4$Delta > 0), " de ", nrow(w4))
           else "",
           "; y sus valores $p$ de remuestreo al uno por ciento van de ",
           fnum(pr[1L], 3), " a ", fnum(pr[2L], 3),
           if (is.finite(cob)) paste0(", con cobertura del placebo de ", fp(cob, 3)) else "")
  }, character(1)), collapse = "; ")
  # Los diagnosticos que desaconsejan apoyarse en ese nodo se COMPRUEBAN, no se
  # afirman: cada uno entra en la frase solo si esta corrida lo sostiene.
  DIAG_CONTRA <- character()
  if (any(SINT_NEG$Receptor %in% RIC_ESTRECHO$Receptor))
    DIAG_CONTRA <- c(DIAG_CONTRA,
      paste0("su rango intercuartílico equivale a unos pocos pasos mínimos de su propia ",
             "serie, de modo que su métrica normalizada no es comparable con la de los ",
             "demás receptores"))
  if (exists("PLACEBO")) {
    cob_rec <- vapply(split(PLACEBO$Cubre[PLACEBO$Valido], PLACEBO$Receptor[PLACEBO$Valido]),
                      mean, numeric(1))
    if (length(cob_rec) && all(SINT_NEG$Clave %in% names(cob_rec)) &&
        any(SINT_NEG$Clave == names(cob_rec)[which.max(cob_rec)]))
      DIAG_CONTRA <- c(DIAG_CONTRA,
        paste0("el placebo de E06 le asigna la cobertura más alta de la familia (",
               fp(max(cob_rec), 3), "), es decir los intervalos menos informativos"))
  }
  if (exists("RETRO") && nrow(RETRO[RETRO$Receptor %in% SINT_NEG$Clave, , drop = FALSE])) {
    rr <- RETRO[RETRO$Receptor %in% SINT_NEG$Clave, , drop = FALSE]
    if (all(rr$Rechaza_uc))
      DIAG_CONTRA <- c(DIAG_CONTRA,
        paste0("el retrocontraste rechaza la cobertura de sus ", nrow(rr),
               " trayectorias móviles, todas"))
  }
}
# P-R12. La versión anterior afirmaba que los receptores de signo positivo
# "mantienen el signo entre variantes, entre cuantiles y entre capas". Es cierto
# del IPC en todas las celdas, pero no del Bono M al cinco por ciento. Se
# cuenta, receptor por receptor, en W01 a W03 y en los dos cuantiles.
ESTAB_POS <- if (nrow(SINT_POS)) do.call(rbind, lapply(SINT_POS$Clave, function(cl) {
  d <- INTERVALOS[INTERVALOS$Tipo == "D" & INTERVALOS$Variante %in% c("W01", "W02", "W03") &
                    INTERVALOS$Fuente %in% FX & INTERVALOS$Receptor == cl &
                    is.finite(INTERVALOS$Estimacion), ]
  e99 <- abs(d$Tau - 0.99) < 1e-12; e95 <- abs(d$Tau - 0.95) < 1e-12
  data.frame(Clave = cl, Receptor = unname(ETIQUETA[cl]),
             Pos99 = sum(d$Estimacion[e99] > 0), N99 = sum(e99),
             Pos95 = sum(d$Estimacion[e95] > 0), N95 = sum(e95), stringsAsFactors = FALSE)
})) else NULL
if (nrow(SINT_POS)) {
  PLENOS <- ESTAB_POS$Receptor[ESTAB_POS$Pos99 == ESTAB_POS$N99 &
                                 ESTAB_POS$Pos95 == ESTAB_POS$N95]
  SOLO99 <- ESTAB_POS$Receptor[ESTAB_POS$Pos99 == ESTAB_POS$N99 &
                                 ESTAB_POS$Pos95 < ESTAB_POS$N95]
}
# --- sintesis-factores ---
SINT_IDIO <- ROBUSTEZ[grepl("idiosincr", ROBUSTEZ$Capa), , drop = FALSE]
SINT_BASE <- ROBUSTEZ[grepl("^Base", ROBUSTEZ$Capa), , drop = FALSE]
# --- sintesis-sistema ---
FM <- DIN_ESTADO$Fecha_maximo[DIN_ESTADO$Variante == "W01"]
PICOS_TOTAL <- sum(!is.na(FM))
PICOS_EN_EPISODIO <- sum(vapply(seq_along(FM), function(i)
  !is.na(FM[i]) && any(FM[i] >= EPISODIOS$Inicio & FM[i] <= EPISODIOS$Fin), logical(1)))
# --- anexo-universo ---
RESUMEN_UNIVERSO <- data.frame(
  Objeto = c("W01--W03 estáticas", "W04 por excedencia",
             "Conectividad cuantílica estática", "Conectividad cuantílica móvil",
             "ΔCoVaR móvil", "Predicción un día adelante",
             "Apreciaciones (pendiente asimétrica)", "Capas de robustez"),
  Universo = c(
    paste0(UNIVERSO_ESTATICO, " celdas (24 direcciones x 3 variantes x 2 cuantiles)"),
    paste0(W04_UNIVERSO_N, " celdas (12 direcciones de fuente cambiaria x 2 cuantiles)"),
    paste0(nrow(TCI_TODOS), " ajustes (S1 y S3 x 3 cuantiles)"),
    paste0(nrow(QM_ESTADO), " series (", length(CFG24$taus_qvar_movil), " cuantiles)"),
    paste0(TRAYECTORIAS_ESPERADAS, " trayectorias (24 direcciones x W01 y W03)"),
    paste0(TRAYECTORIAS_ESPERADAS, " series de predicción"),
    paste0(nrow(APRECIACION), " celdas (3 receptores x 2 cuantiles)"),
    paste0(nrow(ROBUSTEZ), " capas x ", nrow(PARES), " pares")),
  Estimado = c(
    paste0(sum(CELDAS$Estado == "ok"), " celdas"),
    paste0(sum(is.finite(W04_EN_UNIVERSO$Delta)), " celdas"),
    paste0(sum(is.finite(TCI_TODOS$TCI)), " ajustes"),
    paste0(sum(QM_ESTADO$Finitas), " ventanas"),
    paste0(nrow(DIN_ESTADO), " trayectorias"),
    paste0(ifelse(is.null(COB_FUERA), 0L, nrow(COB_FUERA)), " series"),
    paste0(sum(APRECIACION$Estado == "ok"), " celdas"),
    paste0(sum(ROBUSTEZ$Pares_finitos), " estimaciones")),
  Mostrado_en_PDF = c(
    "W01 y W02 en tau=0.99 ambas direcciones y tau=0.95 FX->MX; W03 en tau=0.99",
    "todas las celdas del universo",
    "las seis matrices y el resumen de índices",
    "la figura y el cuadro de estado",
    "la figura de 12 paneles (W01, FX->MX) y el cuadro de estado completo",
    "el cuadro completo",
    "el cuadro completo",
    "el cuadro completo"),
  stringsAsFactors = FALSE)
guardar_tabla(RESUMEN_UNIVERSO,
      paste0("Qué se estimó, qué se muestra en este PDF y dónde está el resto. ",
             "Toda celda estimada, se muestre o no, queda en los CSV de la corrida ",
             "y en el paquete firmado; ninguna se calcula y se descarta."),
      digits = 0, cuerpo = "\\scriptsize",
      align = c("p{3.2cm}", "p{4.0cm}", "p{2.6cm}", "p{5.2cm}"))
# --- anexo-celdas ---
FALLOS <- CELDAS[CELDAS$Estado != "ok", , drop = FALSE]
if (nrow(FALLOS)) {
  guardar_tabla(FALLOS[c("Panel", "Variante", "Tau", "Fuente", "Receptor", "Estado",
                 "Rango", "Columnas", "N")],
        "Celdas estáticas no estimadas, con el motivo declarado.",
        digits = 0, cuerpo = "\\scriptsize")
} else {
}
# El apéndice del documento original citaba cifras de la Fase 0 sobre el yuan
# (descomposición de la varianza, matriz de decisión del panel y propiedades del
# CNY/USD); no se estiman en esta etapa y están en output/fase0/cuadros/.

# ---- Entrega para el artículo 3 ----
saveRDS(mget(c("PARES_ORD", "PUNTO", "CELDAS", "INTERVALOS", "CALIBRACION", "CALIBRACION_ANCHO", "BLOQUE_REGISTRO",
               "BLOQUE_USO", "COBERTURA_CELDA", "COBERTURA_FAMILIA", "E06_VALIDA", "E06_REG", "E06_POR_K", "HOLM_E06",
               "RIC_RECEPTOR", "ESCALA_RECEPTOR", "PROF", "H25", "W04", "IQR_RECEPTOR", "COMP_USD", "DIAG_TIIE",
               "FRAC_MOVIO", "FRAC_COND", "TASA_BASE_POLITICA", "QVAR_EST", "QVAR_EST_S3", "TCI_TODOS", "QVAR_ESTABLE",
               "SIMETRIA_COLAS", "TCI_CEN_95", "TCI_CEN_50", "QVAR_MOV", "BRECHA", "DIN", "RETRO", "RETRO_POR_VARIANTE",
               "TRAD", "BONO", "ROBUSTEZ", "APRECIACION", "HIPOTESIS", "SINT_D", "SINT_N", "SINT_R",
               "SEMEJANZA", "rho_mag", "RHO_DENTRO")),
        here::here("data", "processed", "fase2", "etapa24.rds"))
