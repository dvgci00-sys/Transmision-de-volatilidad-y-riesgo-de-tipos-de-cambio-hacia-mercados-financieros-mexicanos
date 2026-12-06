# =============================================================================
# Fase 2 | Etapa 2.3. Conectividad estática y dinámica
#
# Índices de conectividad de Diebold y Yilmaz (GFEVD de un VAR, horizonte de
# diez días) entre los cuatro cruces del peso y los mercados mexicanos en los
# sistemas de volatilidad (log sigma), de riesgo (log del ES al 1 por ciento,
# por valores extremos y por simulación histórica filtrada) y de cambios
# diarios; intervalos por bootstrap de bloques móviles con la calibración de
# la longitud de bloque de la Enmienda E04.1; dos órdenes extremos de
# Cholesky (D2.5); conectividad móvil con ventana de 250 observaciones;
# hipótesis H2.1, H2.2, H2.3, H2.7 y H2.10 y decisiones D2.4 a D2.6, con sus
# robusteces registradas.
#
# El código conserva el de la etapa original; los cuadros siguen la
# numeración de su documento (el Cuadro 1, de procedencia, no se reproduce).
# Las estimaciones y réplicas se guardan en data/processed/fase2/etapa23/.
# =============================================================================

iniciar_fase("fase2/etapa2_3_conectividad", CFG)
options(tesis.cuadro = 1L)
MODO <- match.arg(Sys.getenv("FASE2_MODO", "completo"), c("completo", "piloto"))   # piloto: prueba rápida, no reproduce la tesis
TRABAJADORES <- as.integer(Sys.getenv("FASE2_TRABAJADORES", max(1L, parallel::detectCores() - 1L)))
parrafo <- function(...) invisible(NULL)
fnum <- function(x, d = 2L) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "NE")
fp <- function(x, d = 4L) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "NE")
fsi_no <- function(x) ifelse(is.na(x), "NE", ifelse(x, "Sí", "No"))

E20 <- readRDS(here::here("data", "processed", "fase2", "etapa20.rds"))
E21 <- readRDS(here::here("data", "processed", "fase2", "etapa21.rds"))
E22 <- readRDS(here::here("data", "processed", "fase2", "etapa22.rds"))
asegurar(is.null(E21$panel_alternativo),
         "D2.2 no está cerrada sin tercer panel; no se puede fijar el universo de robustez.")
# La caché depende del contenido de los insumos: si cambian los paneles de la
# Etapa 2.2 o los sistemas de la 2.0, todo se reestima.
FIRMA_ENTRADAS <- hash_e22(list(E20$datos$sistemas, E20$calendario$episodios, E22$paneles,
                                E22$decision$nodos_con_cola, E21$decision$D2_2))
DIR_CACHE23 <- here::here("data", "processed", "fase2", "etapa23")

# --- Funciones propias de la etapa (usan los objetos del flujo) ---------------------------------
# E04.1(a). Un remuestreo por sistema y por longitud de bloque de la rejilla. La
# firma de caché incluye la longitud, de modo que las réplicas ya calculadas con
# 18 se reutilizan sin recalcular.
correr_boot <- function(nm, l) {
  z <- PLAN_BOOT[[nm]]; p <- P_SELECCIONADOS[[nm]]
  firma <- hash_e22(list(FIRMA_ENTRADAS, "MBB", nm, p, CFG23$h, CFG23$B, l,
                     CFG23$nivel, CFG23$semilla, z$d[c("Fecha", z$nodos)]))
  cache_obj(file.path(DIR_CACHE23, "bootstrap",
                      paste0(nm, "_B", CFG23$B, "_l", l, ".rds")), firma,
            function() bootstrap_mbb(z$d, z$nodos, p, CFG23$h, CFG23$B, l,
                                     CFG23$semilla, TRABAJADORES))
}

# E04.1(b). Prueba de calibración, definida sobre el índice total y solo sobre
# él: sesgo de mediana acotado en puntos porcentuales y fracción de réplicas por
# debajo de la estimación muestral dentro de la franja declarada.
calibracion <- function(nm, l) {
  b <- BOOT_REJILLA[[nm]][[as.character(l)]]$muestras[, "TCI"]
  e <- ESTATICOS[[nm]]$metricas$TCI
  b <- b[is.finite(b)]
  sesgo <- stats::median(b) - e
  frac <- mean(b < e)
  data.frame(
    Sistema = nm, Bloque = l, TCI = e,
    Mediana = stats::median(b), Sesgo = sesgo, Fraccion_bajo = frac,
    Calibrado = abs(sesgo) <= CFG23$tolerancia_centrado_pp &&
      frac >= CFG23$franja_centrado[1] && frac <= CFG23$franja_centrado[2],
    stringsAsFactors = FALSE
  )
}

comparar_h27 <- function(est_sigma, est_riesgo, din_sigma, din_riesgo, etiqueta_riesgo,
                         fuente_dinamica = "S3T") {
  nodos <- intersect(rownames(est_sigma$theta), rownames(est_riesgo$theta))
  a <- est_sigma$theta[nodos, nodos, drop = FALSE]
  b <- est_riesgo$theta[nodos, nodos, drop = FALSE]
  dm <- merge(din_sigma$tci, din_riesgo$tci, by = "Fecha", suffixes = c("_sigma", "_riesgo"))
  data.frame(
    Riesgo = etiqueta_riesgo,
    Fuente_dinamica = fuente_dinamica,
    Nodos_comunes = length(nodos),
    Diferencia_estatica_max_pp = max(abs(a - b)),
    Correlacion_TCI = stats::cor(dm$TCI_sigma, dm$TCI_riesgo),
    Ventanas_comunes = nrow(dm),
    Cumple_estatica = max(abs(a - b)) < 5,
    Cumple_dinamica = stats::cor(dm$TCI_sigma, dm$TCI_riesgo) > 0.95,
    stringsAsFactors = FALSE
  )
}

# Cuánto de la correlación alta es persistencia compartida: correlación de las
# primeras diferencias del índice móvil.
cor_diferencias <- function(a, b) {
  dm <- merge(a$tci, b$tci, by = "Fecha", suffixes = c("_s", "_r"))
  dm <- dm[order(dm$Fecha), ]
  stats::cor(diff(dm$TCI_s), diff(dm$TCI_r))
}

h27_mostrar <- function(x) {
  z <- x[c("Alineacion", "Riesgo", "Fuente_dinamica", "Nodos_comunes",
           "Diferencia_estatica_max_pp", "Correlacion_TCI", "Ventanas_comunes",
           "Cumple_estatica", "Cumple_dinamica")]
  names(z) <- c("Alin.", "Riesgo", "Dinámica", "Nodos", "Dif. máx. (pp)", "Corr. TCI",
                "Ventanas", "Estática", "Dinámica ok")
  z
}

post <- function(x) x[x$Fecha > as.Date("2024-12-31"), , drop = FALSE]

# Resumen anual del índice para situar 2025 y 2026 frente a la historia.
resumen_anual <- function(nm) {
  z <- DIN[[nm]]$tci
  z$Anio <- as.integer(format(z$Fecha, "%Y"))
  a <- aggregate(TCI ~ Anio, z, function(x) c(Media = mean(x), Maximo = max(x), N = length(x)))
  v <- a$TCI; if (!is.matrix(v)) v <- do.call(rbind, v)
  data.frame(Sistema = nm, Anio = a$Anio, Media = v[, 1], Maximo = v[, 2],
             Ventanas = v[, 3], stringsAsFactors = FALSE)
}

comparar_d26 <- function(nodo) {
  a <- DIN$S3_Delta_A$nodos
  b <- DIN$S3T_Delta_A$nodos
  a <- a[a$Nodo == nodo, c("Fecha", "NET")]
  b <- b[b$Nodo == nodo, c("Fecha", "NET")]
  z <- merge(a, b, by = "Fecha", suffixes = c("_S3", "_S3T"))
  z <- z[z$Fecha > as.Date("2024-12-31"), , drop = FALSE]
  int <- BOOT_INT$S1_Delta_A[BOOT_INT$S1_Delta_A$Metrica == paste0("NET__", nodo), ]
  semi <- (int$LS - int$LI) / 2
  data.frame(
    Nodo = nodo, Ventanas_post_2024 = nrow(z),
    Mediana_diferencia_abs_NET = stats::median(abs(z$NET_S3 - z$NET_S3T)),
    Semiamplitud_bootstrap_S1 = semi,
    Activa = stats::median(abs(z$NET_S3 - z$NET_S3T)) > semi,
    stringsAsFactors = FALSE
  )
}

resumen_est <- function(nombre, est, orden, sistema, robustez, filas = NA_integer_) data.frame(
  Orden = orden, Sistema = sistema, Robustez = robustez, Filas = filas,
  TCI = est$metricas$TCI, NET_FX = est$metricas$NET_FX,
  Mayor_receptor_MX = if (length(est$metricas$FROM_FX_MX))
    unname(ETIQUETA_CORTA[names(which.max(est$metricas$FROM_FX_MX))]) else NA_character_,
  Menor_receptor_MX = if (length(est$metricas$FROM_FX_MX))
    unname(ETIQUETA_CORTA[names(which.min(est$metricas$FROM_FX_MX))]) else NA_character_,
  stringsAsFactors = FALSE
)

# Perfil de horizonte: cuánto de la conectividad es contemporánea y cuánto se
# acumula con el horizonte de pronóstico.
corte_rob <- function(etiqueta, sufijo) {
  z <- ROB_ESTATICAS[ROB_ESTATICAS$Robustez == etiqueta, c("Sistema", "TCI", "NET_FX")]
  names(z)[2:3] <- paste0(c("TCI", "NET_FX"), "_", sufijo)
  z
}

p_uno <- function(x) (1 + sum(x <= 0)) / (length(x) + 1)

saltos_sistema <- function(nm) {
  z <- DIN[[nm]]$tci
  z <- z[order(z$Fecha), ]
  d <- abs(diff(z$TCI))
  i <- which.max(d)
  data.frame(Sistema = nm, Nodos = length(PLAN_DIN[[nm]]$nodos),
             Con_TIIE = "TIIE" %in% PLAN_DIN[[nm]]$nodos,
             Salto_mediano = stats::median(d),
             Salto_p99 = unname(stats::quantile(d, 0.99)),
             Salto_maximo = max(d), Fecha_salto_maximo = z$Fecha[i + 1L],
             Saltos_mayores_10pp = sum(d > 10),
             stringsAsFactors = FALSE)
}

# --- configuracion ---
CFG23 <- list(
  p_max = 5L,
  h = 10L,
  h_sens = c(5L, 22L),
  ventana = 250L,
  ventana_sens = 500L,
  bloque = 18L,
  # E04.1: rejilla de longitud de bloque y criterio de calibración. El criterio
  # se evalúa sobre el índice total, que no interviene en la regla numérica de
  # ninguna hipótesis ni decisión, de modo que la elección de la longitud no
  # puede responder al valor de la métrica que se contrasta.
  bloques = if (MODO == "completo") c(18L, 60L, 120L, 250L) else c(18L, 60L),
  tolerancia_centrado_pp = 1,
  franja_centrado = c(0.25, 0.75),
  B = if (MODO == "completo") 500L else 49L,
  nivel = 0.95,
  semilla = as.integer(E20$protocolo$semillas$bootstrap),
  tolerancia_paquete_pp = 0.06,
  episodio_excluir_inicio = as.Date("2020-03-01"),
  episodio_excluir_fin = as.Date("2020-04-30"),
  quiebre_tiie = as.Date("2025-01-02")
)
asegurar(CFG23$bloque == 18L && CFG23$nivel == 0.95 && CFG23$semilla == 20260915L,
         "Las constantes de bootstrap no reproducen las precisiones firmadas PR05--PR06.")
asegurar(CFG23$bloque == min(CFG23$bloques) && !is.unsorted(CFG23$bloques) &&
           !anyDuplicated(CFG23$bloques),
         "La rejilla de longitud de bloque de E04.1 debe estar ordenada, sin repeticiones, y empezar en la longitud originalmente ejecutada.")
asegurar(MODO != "completo" || identical(CFG23$bloques, c(18L, 60L, 120L, 250L)),
         "En modo completo la rejilla de E04.1 es 18, 60, 120 y 250.")
TOL_E20_PAQUETE <- E20$validacion$gfevd$Tolerancia[
  grepl("Reimplementación frente al paquete", E20$validacion$gfevd$Prueba, fixed = TRUE)
]
asegurar(length(TOL_E20_PAQUETE) == 1L &&
           identical(as.numeric(TOL_E20_PAQUETE), CFG23$tolerancia_paquete_pp),
         "La tolerancia paquete--reimplementación no coincide con D2.1.")
FX <- c("MXN_USD", "MXN_EUR", "MXN_GBP", "MXN_JPY")
MX3 <- c("IPC", "TIIE", "Bono_M")
RIESGO_MX <- as.character(E22$decision$nodos_con_cola)
NODOS_RIESGO <- c(FX, RIESGO_MX)
NODOS_COMUNES <- NODOS_RIESGO
asegurar(identical(RIESGO_MX, c("IPC", "Bono_M")),
         "E03 no produjo el conjunto esperado IPC--Bono M; revise la Etapa 2.2 antes de continuar.")
ETIQUETA <- c(
  MXN_USD = "MXN/USD", MXN_EUR = "MXN/EUR", MXN_GBP = "MXN/GBP",
  MXN_JPY = "MXN/JPY", IPC = "IPC", TIIE = "TIIE a 28 días",
  Bono_M = "Bono M de 7 a 10 años"
)
# Etiquetas cortas solo para composición de cuadros anchos. El diccionario
# completo se imprime una vez como nota al pie de la primera tabla que las usa.
ETIQUETA_CORTA <- c(
  MXN_USD = "USD", MXN_EUR = "EUR", MXN_GBP = "GBP", MXN_JPY = "JPY",
  IPC = "IPC", TIIE = "TIIE", Bono_M = "Bono M"
)
LEYENDA_NODOS <- paste(
  "Nodos: USD, EUR, GBP y JPY son los cruces MXN/USD, MXN/EUR, MXN/GBP y MXN/JPY;",
  "IPC es el S\\&P/BMV IPC; TIIE es la TIIE a 28 días refechada según la Enmienda E02;",
  "Bono M es el Bono M de 7 a 10 años. Cifras en porcentaje de la varianza del error",
  "de pronóstico a diez días. La celda FROM de la fila TO contiene el índice total TCI."
)
PANEL_COLUMNAS_META <- c("Fecha", "Fecha_FX", "Ventana_cola_IPC", "Ventana_cola_TIIE",
                         "Ventana_cola_Bono_M", "Horizonte_multiple",
                         "Horizonte_multiple_FX", "Fila_completa", "Regimen_TIIE")
P <- E22$paneles
S1_SIG_A <- preparar_panel(P$S1_log_sigma_A, c(FX, MX3))
S1_SIG_B <- preparar_panel(P$S1_log_sigma_B, c(FX, MX3))
S1_EVT_A <- preparar_panel(P$S1_log_ES_A, NODOS_RIESGO)
S1_EVT_B <- preparar_panel(P$S1_log_ES_B, NODOS_RIESGO)
S1_FHS_A <- preparar_panel(log_fhs(P$S1_ES_FHS_A, NODOS_RIESGO), NODOS_RIESGO)
S1_FHS_B <- preparar_panel(log_fhs(P$S1_ES_FHS_B, NODOS_RIESGO), NODOS_RIESGO)
S3T_SIG_A <- preparar_panel(P$S3T_log_sigma_A, NODOS_COMUNES)
S3T_SIG_B <- preparar_panel(P$S3T_log_sigma_B, NODOS_COMUNES)
S3T_EVT_A <- preparar_panel(P$S3T_log_ES_A, NODOS_RIESGO)
S3T_EVT_B <- preparar_panel(P$S3T_log_ES_B, NODOS_RIESGO)
S3T_FHS_A <- preparar_panel(log_fhs(P$S3T_ES_FHS_A, NODOS_RIESGO), NODOS_RIESGO)
S3T_FHS_B <- preparar_panel(log_fhs(P$S3T_ES_FHS_B, NODOS_RIESGO), NODOS_RIESGO)
S1_SIG_COMUN_A <- preparar_panel(S1_SIG_A, NODOS_COMUNES)
S1_SIG_COMUN_B <- preparar_panel(S1_SIG_B, NODOS_COMUNES)
S1D_A <- preparar_panel(E20$datos$sistemas$S1D_A, c(FX, MX3))
S1D_B <- preparar_panel(E20$datos$sistemas$S1D_B, c(FX, MX3))
S3D_A <- preparar_panel(E20$datos$sistemas$S3D_A, c(FX, MX3))
S3D_B <- preparar_panel(E20$datos$sistemas$S3D_B, c(FX, MX3))
S3TD_A <- preparar_panel(E20$datos$sistemas$S3TD_A, NODOS_COMUNES)
S3TD_B <- preparar_panel(E20$datos$sistemas$S3TD_B, NODOS_COMUNES)
S1I_SIG_A <- componentes_idiosincraticos(S1_SIG_A, c(FX, MX3))
S1I_EVT_A <- componentes_idiosincraticos(S1_EVT_A, NODOS_RIESGO)
EPISODIOS <- E20$calendario$episodios
EPISODIOS$Inicio <- normalizar_fecha(EPISODIOS$Inicio)
EPISODIOS$Fin <- normalizar_fecha(EPISODIOS$Fin)
asegurar(nrow(EPISODIOS) == 7L && identical(EPISODIOS$ID, paste0("EP0", 1:7)),
         "La lista de episodios no reproduce E01.")
# --- plan-estatico ---
PLAN_ESTATICO <- list(
  S1_sigma_A = list(d = S1_SIG_A, nodos = c(FX, MX3), obligatorio = TRUE),
  S1_sigma_B = list(d = S1_SIG_B, nodos = c(FX, MX3), obligatorio = TRUE),
  S1_EVT_A = list(d = S1_EVT_A, nodos = NODOS_RIESGO, obligatorio = TRUE),
  S1_EVT_B = list(d = S1_EVT_B, nodos = NODOS_RIESGO, obligatorio = TRUE),
  S1_FHS_A = list(d = S1_FHS_A, nodos = NODOS_RIESGO, obligatorio = TRUE),
  S1_FHS_B = list(d = S1_FHS_B, nodos = NODOS_RIESGO, obligatorio = TRUE),
  S1_sigma_comun_A = list(d = S1_SIG_COMUN_A, nodos = NODOS_COMUNES, obligatorio = TRUE),
  S1_sigma_comun_B = list(d = S1_SIG_COMUN_B, nodos = NODOS_COMUNES, obligatorio = TRUE),
  S1_Delta_A = list(d = S1D_A, nodos = c(FX, MX3), obligatorio = TRUE),
  S3_Delta_A = list(d = S3D_A, nodos = c(FX, MX3), obligatorio = TRUE),
  S3T_Delta_A = list(d = S3TD_A, nodos = NODOS_COMUNES, obligatorio = TRUE),
  S3T_sigma_A = list(d = S3T_SIG_A, nodos = NODOS_COMUNES, obligatorio = TRUE),
  S3T_EVT_A = list(d = S3T_EVT_A, nodos = NODOS_RIESGO, obligatorio = TRUE),
  S3T_FHS_A = list(d = S3T_FHS_A, nodos = NODOS_RIESGO, obligatorio = TRUE)
)
P_SELECCIONADOS <- vapply(PLAN_ESTATICO, function(z) seleccionar_p(z$d, z$nodos), integer(1))
ESTATICOS <- lapply(names(PLAN_ESTATICO), function(nm) {
  z <- PLAN_ESTATICO[[nm]]; p <- P_SELECCIONADOS[[nm]]
  firma <- hash_e22(list(FIRMA_ENTRADAS, nm, p, CFG23$h, z$d[c("Fecha", z$nodos)]))
  cache_obj(file.path(DIR_CACHE23, "estaticos", paste0(nm, ".rds")), firma,
            function() estimar_estatico(z$d, z$nodos, p = p, h = CFG23$h))
})
names(ESTATICOS) <- names(PLAN_ESTATICO)
PLAN_RESUMEN <- do.call(rbind, lapply(names(PLAN_ESTATICO), function(nm) {
  z <- PLAN_ESTATICO[[nm]]
  data.frame(Sistema = nm, Nodos = length(z$nodos), Filas = nrow(z$d),
             Desde = min(z$d$Fecha), Hasta = max(z$d$Fecha),
             p_BIC = P_SELECCIONADOS[[nm]], H = CFG23$h,
             stringsAsFactors = FALSE)
}))
VALIDACION_PAQUETE <- data.frame(
  Sistema = names(ESTATICOS),
  Diferencia_maxima_pp = vapply(ESTATICOS, `[[`, numeric(1), "diferencia_manual_paquete"),
  Cumple = vapply(ESTATICOS, function(z)
    z$diferencia_manual_paquete <= CFG23$tolerancia_paquete_pp, logical(1)),
  stringsAsFactors = FALSE
)
# --- cuadro-plan ---
guardar_tabla(PLAN_RESUMEN, "Sistemas estáticos, tamaños, periodos y orden VAR elegido por BIC.", digits = 0)
guardar_tabla(VALIDACION_PAQUETE, "Validación de la ruta de ConnectednessApproach contra la GFEVD manual.", digits = 8)
# --- cuadro-sistemas ---
CUADRO_SISTEMAS <- do.call(rbind, lapply(names(PLAN_ESTATICO), function(nm) {
  z <- PLAN_ESTATICO[[nm]]
  mx <- setdiff(z$nodos, FX)
  data.frame(
    Sistema = nm,
    Medida = if (grepl("_sigma", nm)) "Volatilidad" else
      if (grepl("_EVT", nm)) "Riesgo VE" else
        if (grepl("_FHS", nm)) "Riesgo FHS" else "Cambios",
    Nodos = length(z$nodos),
    Mexicanos = paste(ETIQUETA_CORTA[mx], collapse = ", "),
    TIIE = "TIIE" %in% mx,
    Filas = nrow(z$d),
    stringsAsFactors = FALSE
  )
}))
N_SIG_A <- CUADRO_SISTEMAS$Nodos[CUADRO_SISTEMAS$Sistema == "S1_sigma_A"]
N_EVT_A <- CUADRO_SISTEMAS$Nodos[CUADRO_SISTEMAS$Sistema == "S1_EVT_A"]
N_COMUN <- length(NODOS_COMUNES)
# --- tabla-sistemas ---
guardar_tabla(CUADRO_SISTEMAS,
      "Composición de cada sistema estimado: qué se mide, cuántos nodos entran y cuáles son los receptores mexicanos.",
      digits = 0, cuerpo = "\\scriptsize",
      align = c("l", "l", "c", "p{3.8cm}", "c", "r"),
      nota = paste("Los cuatro cruces del peso (USD, EUR, GBP y JPY) entran en todos los sistemas;",
                   "la columna de receptores mexicanos es la que varía.", LEYENDA_NODOS))
# --- funciones-bootstrap ---
PLAN_BOOT <- PLAN_ESTATICO[c(
  "S1_sigma_A", "S1_sigma_B", "S1_EVT_A", "S1_EVT_B", "S1_FHS_A", "S1_FHS_B",
  "S1_Delta_A", "S3_Delta_A", "S3T_Delta_A", "S3T_sigma_A", "S3T_EVT_A", "S3T_FHS_A"
)]
BOOT_REJILLA <- lapply(names(PLAN_BOOT), function(nm) {
  out <- lapply(CFG23$bloques, function(l) correr_boot(nm, l))
  names(out) <- as.character(CFG23$bloques)
  out
})
names(BOOT_REJILLA) <- names(PLAN_BOOT)
CALIBRACION <- do.call(rbind, lapply(names(PLAN_BOOT), function(nm)
  do.call(rbind, lapply(CFG23$bloques, function(l) calibracion(nm, l)))))
# E04.1(c). Longitud de registro: la menor de la rejilla que pasa la prueba. Si
# ninguna la pasa, el sistema se declara no calibrado y sus intervalos quedan
# como descriptivos; para poder reportarlos se usa la longitud mayor.
BLOQUE_REGISTRO <- vapply(names(PLAN_BOOT), function(nm) {
  z <- CALIBRACION[CALIBRACION$Sistema == nm, ]
  ok <- z$Bloque[z$Calibrado]
  if (length(ok)) min(ok) else NA_integer_
}, integer(1))
SIN_CALIBRAR <- names(BLOQUE_REGISTRO)[is.na(BLOQUE_REGISTRO)]
BLOQUE_USADO <- ifelse(is.na(BLOQUE_REGISTRO), max(CFG23$bloques), BLOQUE_REGISTRO)
names(BLOQUE_USADO) <- names(BLOQUE_REGISTRO)
BOOT <- lapply(names(PLAN_BOOT), function(nm)
  BOOT_REJILLA[[nm]][[as.character(BLOQUE_USADO[[nm]])]])
names(BOOT) <- names(PLAN_BOOT)
BOOT_INT <- lapply(names(BOOT), function(nm) intervalos_boot(ESTATICOS[[nm]], BOOT[[nm]]))
names(BOOT_INT) <- names(BOOT)
BOOT_ESTADO <- data.frame(
  Sistema = names(BOOT),
  Solicitadas = CFG23$B,
  Validas = vapply(BOOT, `[[`, integer(1), "validos"),
  Completas = vapply(BOOT, function(z) identical(z$validos, z$B), logical(1)),
  Bloque_registro = as.integer(BLOQUE_REGISTRO),
  Calibrado = !is.na(BLOQUE_REGISTRO),
  stringsAsFactors = FALSE
)
CALIBRACION_ANCHO <- do.call(rbind, lapply(names(PLAN_BOOT), function(nm) {
  z <- CALIBRACION[CALIBRACION$Sistema == nm, ]
  fila <- data.frame(Sistema = nm, TCI = z$TCI[1], stringsAsFactors = FALSE)
  for (l in CFG23$bloques) {
    i <- which(z$Bloque == l)
    fila[[paste0("Sesgo_l", l)]] <- z$Sesgo[i]
    fila[[paste0("Frac_l", l)]] <- z$Fraccion_bajo[i]
  }
  fila$Bloque_registro <- if (is.na(BLOQUE_REGISTRO[[nm]])) "ninguno" else
    as.character(BLOQUE_REGISTRO[[nm]])
  fila
}))
# --- estado-bootstrap ---
guardar_tabla(BOOT_ESTADO, "Estado del bootstrap de bloques móviles y longitud de bloque de registro (E04.1).",
      digits = 0)
guardar_tabla(CALIBRACION,
      "Prueba de calibración de E04.1 por sistema y longitud de bloque: sesgo de mediana del índice total, en puntos porcentuales, y fracción de réplicas por debajo de la estimación muestral.",
      digits = 3, cuerpo = "\\scriptsize", longtable = TRUE,
      nota = paste0("Un remuestreo está calibrado si el sesgo no pasa de ",
                    fnum(CFG23$tolerancia_centrado_pp, 1), " pp y la fracción cae entre ",
                    fnum(CFG23$franja_centrado[1], 2), " y ", fnum(CFG23$franja_centrado[2], 2),
                    ". La longitud de registro es la menor de la rejilla que lo consigue."))
# --- diagnostico-boot ---
DIAG_BOOT <- do.call(rbind, lapply(names(BOOT_INT), function(nm) {
  z <- BOOT_INT[[nm]]
  zc <- z[z$Metrica %in% c("TCI", "NET_FX"), ]
  data.frame(Sistema = nm,
             Metrica = zc$Metrica,
             Estimacion = zc$Estimacion,
             Mediana = zc$Mediana_boot,
             Sesgo = zc$Sesgo_boot,
             IC_percentil = paste0("[", fnum(zc$LI, 1), ", ", fnum(zc$LS, 1), "]"),
             IC_basico = paste0("[", fnum(zc$LI_basico, 1), ", ", fnum(zc$LS_basico, 1), "]"),
             Centrado = zc$Punto_dentro_percentil,
             Bloque = BLOQUE_USADO[[nm]],
             stringsAsFactors = FALSE)
}))
N_FUERA <- sum(!DIAG_BOOT$Centrado)
SESGO_TCI <- DIAG_BOOT$Sesgo[DIAG_BOOT$Metrica == "TCI"]
# Trayectoria del sesgo del índice total a lo largo de la rejilla, separada por
# tipo de panel. Es la evidencia sobre el mecanismo: si el sesgo cae con la
# longitud en los paneles persistentes y es nulo en los de cambios, la causa es
# la memoria destruida en los empalmes y no otra cosa.
TRAY <- do.call(rbind, lapply(CFG23$bloques, function(l) {
  z <- CALIBRACION[CALIBRACION$Bloque == l, ]
  per <- z[!grepl("Delta", z$Sistema), ]; del <- z[grepl("Delta", z$Sistema), ]
  data.frame(Bloque = l,
             Sesgo_persistentes_min = min(per$Sesgo), Sesgo_persistentes_max = max(per$Sesgo),
             Sesgo_cambios_min = min(del$Sesgo), Sesgo_cambios_max = max(del$Sesgo),
             Fraccion_persistentes = mean(per$Fraccion_bajo),
             Calibrados = sum(z$Calibrado), stringsAsFactors = FALSE)
}))
# Elasticidad aparente del sesgo respecto de la longitud en los paneles
# persistentes, estimada por regresión log-log sobre la rejilla, y longitud que
# se necesitaría para bajar de la tolerancia si esa pendiente se mantuviera.
SESGO_MED_PER <- vapply(CFG23$bloques, function(l)
  stats::median(CALIBRACION$Sesgo[CALIBRACION$Bloque == l & !grepl("Delta", CALIBRACION$Sistema)]),
  numeric(1))
ELAST <- if (all(SESGO_MED_PER > 0)) unname(stats::coef(stats::lm(log(SESGO_MED_PER) ~ log(CFG23$bloques)))[2]) else NA_real_
L_NECESARIA <- if (is.finite(ELAST) && ELAST < 0)
  max(CFG23$bloques) * (SESGO_MED_PER[length(SESGO_MED_PER)] / CFG23$tolerancia_centrado_pp)^(1 / (-ELAST)) else NA_real_
BLOQUES_POR_REPLICA <- if (is.finite(L_NECESARIA)) nrow(PLAN_BOOT$S1_sigma_A$d) / L_NECESARIA else NA_real_
z_h21 <- BOOT_INT$S1_sigma_A[BOOT_INT$S1_sigma_A$Metrica == "NET_FX", ]
H21_PERCENTIL <- z_h21$LI > 0
H21_BASICO <- z_h21$LI_basico > 0
# E04.1(e). H2.1 solo se declara cumplida si el veredicto coincide bajo el
# intervalo percentil, que es la construcción de registro, y bajo el básico, y
# si el remuestreo de S1 sigma A quedó calibrado. Si alguna condición falla, la
# hipótesis queda NO EVALUABLE: el valor NA es ese estado y se propaga a todos
# los cuadros, a los controles y al dictamen.
H21_SIGNO <- ESTATICOS$S1_sigma_A$metricas$NET_FX > 0
H21_CALIBRADO <- !is.na(BLOQUE_REGISTRO[["S1_sigma_A"]])
H21_COINCIDEN <- identical(H21_PERCENTIL, H21_BASICO)
H21_CUMPLE <- if (!H21_CALIBRADO || !H21_COINCIDEN) NA else H21_SIGNO && H21_PERCENTIL
H21_ESTADO <- if (is.na(H21_CUMPLE)) "No evaluable" else if (H21_CUMPLE) "Sí" else "No"
H21_MOTIVO <- if (!H21_CALIBRADO)
  paste0("el remuestreo de S1 sigma A no pasa la prueba de calibración de E04.1 en ninguna ",
         "longitud de la rejilla") else
  if (!H21_COINCIDEN)
    "el intervalo percentil y el básico discrepan sobre la exclusión del cero" else
    "el veredicto es invariante a la construcción del intervalo"
z_h21b <- BOOT_INT$S1_sigma_B[BOOT_INT$S1_sigma_B$Metrica == "NET_FX", ]
H21B_PERCENTIL <- z_h21b$LI > 0
H21B_BASICO <- z_h21b$LI_basico > 0
# --- tabla-diagnostico-boot ---
guardar_tabla(DIAG_BOOT, "Centrado de la distribución bootstrap con la longitud de bloque usada: estimación muestral, mediana de réplicas, sesgo e intervalos percentil y básico.",
      digits = 2, cuerpo = "\\scriptsize",
      align = c("l", "l", "r", "r", "r", "c", "c", "c", "c"))
# --- tabla-trayectoria ---
TRAY_MOSTRAR <- TRAY
names(TRAY_MOSTRAR) <- c("Bloque", "Persist. min", "Persist. max", "Cambios min", "Cambios max",
                         "Frac. persist.", "Calibrados")
guardar_tabla(TRAY_MOSTRAR,
      "Trayectoria del sesgo de mediana del índice total a lo largo de la rejilla de E04.1, por tipo de panel.",
      digits = 3,
      nota = paste("Persistentes: sistemas de volatilidad y de riesgo. Cambios: sistemas de rendimientos.",
                   "Frac. persist. es la fracción media de réplicas por debajo de la estimación en los persistentes.",
                   "Calibrados cuenta los sistemas, de los", length(BLOQUE_REGISTRO), "con bootstrap, que pasan la prueba con esa longitud."))
# --- lectura-guiada ---
th_guia <- ESTATICOS$S1_sigma_A$theta
m_guia <- ESTATICOS$S1_sigma_A$metricas
rec_guia <- "IPC"
fila_guia <- th_guia[rec_guia, ]
propia_guia <- fila_guia[[rec_guia]]
mayor_ext <- names(sort(fila_guia[setdiff(names(fila_guia), rec_guia)], decreasing = TRUE))[1]
# --- objetos-matriz ---
# Paleta fija por nodo: las figuras de serie comparten colores para que el
# lector no tenga que releer la leyenda en cada una.
PALETA_NODOS <- stats::setNames(
  c("#17365D", "#B22222", "#2E7D32", "#E08A00", "#7B1FA2", "#00838F", "#5D4037"),
  unname(ETIQUETA_CORTA[c(FX, MX3)]))
MATRIZ_LARGA <- matriz_larga(ESTATICOS$S1_sigma_A)
G_MATRIZ <- ggplot2::ggplot(MATRIZ_LARGA, ggplot2::aes(Emisor, Receptor, fill = Cruzada)) +
  ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
  ggplot2::geom_text(ggplot2::aes(label = formatC(Valor, format = "f", digits = 1),
                                  colour = Tinta), size = 2.0, show.legend = FALSE) +
  ggplot2::scale_fill_gradient(low = "#F7FAFD", high = "#2F5B8C", na.value = "#EFEFEF",
                               name = "% de la varianza") +
  ggplot2::scale_colour_manual(values = c(clara = "#FFFFFF", oscura = "#1A1A1A",
                                          propia = "#767676")) +
  ggplot2::labs(
    x = "Emisor del choque", y = "Receptor",
    title = "Matriz de derrames de volatilidad, S1 alineación A",
    subtitle = "Cada fila suma 100; la diagonal es la participación propia y va sin color") +
  ggplot2::theme_minimal(base_size = 8) +
  ggplot2::theme(panel.grid = ggplot2::element_blank(),
                 legend.key.width = ggplot2::unit(0.30, "cm"))
NETO_NODOS <- data.frame(
  Nodo = names(ESTATICOS$S1_sigma_A$metricas$NET),
  NET = as.numeric(ESTATICOS$S1_sigma_A$metricas$NET), stringsAsFactors = FALSE)
NETO_NODOS$Bloque <- ifelse(NETO_NODOS$Nodo %in% FX, "Cruces del peso", "Mercados mexicanos")
NETO_NODOS$Etiqueta <- factor(
  unname(ETIQUETA_CORTA[NETO_NODOS$Nodo]),
  levels = unname(ETIQUETA_CORTA[NETO_NODOS$Nodo[order(NETO_NODOS$NET)]]))
G_NETO <- ggplot2::ggplot(NETO_NODOS, ggplot2::aes(Etiqueta, NET, fill = Bloque)) +
  ggplot2::geom_col(width = 0.65) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, colour = "#404040") +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c("Cruces del peso" = "#17365D",
                                        "Mercados mexicanos" = "#B22222"), name = NULL) +
  ggplot2::labs(x = NULL, y = "Derrame neto: TO menos FROM, en puntos porcentuales",
                title = "Saldo neto de cada nodo en el sistema de volatilidad",
                subtitle = "Positivo: transmite más de lo que recibe. La suma de los saldos es cero") +
  ggplot2::theme_minimal(base_size = 8) +
  ggplot2::theme(legend.position = "bottom")
# --- tablas-s1-sigma ---
guardar_tabla(tabla_dy(ESTATICOS$S1_sigma_A, corto = TRUE),
      "Conectividad estática de volatilidad, S1, alineación A (porcentajes).", digits = 3,
      nota = LEYENDA_NODOS)
guardar_tabla(tabla_dy(ESTATICOS$S1_sigma_B, corto = TRUE),
      "Conectividad estática de volatilidad, S1, alineación B (porcentajes).", digits = 3)
sel_sigma <- BOOT_INT$S1_sigma_A[grepl("^(TCI|NET_FX|NET__|FROM_FX__)",
                                       BOOT_INT$S1_sigma_A$Metrica), ]
sel_sigma$Metrica <- sub("FROM_FX__", "Recibido_desde_FX__", sel_sigma$Metrica)
guardar_tabla(sel_sigma[c("Metrica", "Estimacion", "LI", "LS", "LI_basico", "LS_basico", "p_boot_dos_colas")],
      "Intervalos bootstrap de las métricas direccionales principales, S1 sigma A.", digits = 3)
# --- lectura-s1-sigma ---
mA <- ESTATICOS$S1_sigma_A$metricas
mB <- ESTATICOS$S1_sigma_B$metricas
th_A <- ESTATICOS$S1_sigma_A$theta
th_B <- ESTATICOS$S1_sigma_B$theta
propio_tiie_A <- th_A["TIIE", "TIIE"]
propio_ipc_A <- th_A["IPC", "IPC"]
propio_bono_A <- th_A["Bono_M", "Bono_M"]
propio_usd_A <- th_A["MXN_USD", "MXN_USD"]
mx_a_fx_A <- sum(th_A[FX, MX3])
mx_a_fx_B <- sum(th_B[FX, MX3])
# --- figura-matriz ---
guardar_figura(G_MATRIZ, "figura_matriz", alto = 3.6, ancho = 6.6)
# --- figura-neto ---
guardar_figura(G_NETO, "figura_neto", alto = 3.6, ancho = 6.6)
# --- lectura-matriz ---
th_g <- ESTATICOS$S1_sigma_A$theta
m_g <- ESTATICOS$S1_sigma_A$metricas
fuera <- th_g; diag(fuera) <- NA
celda_max <- which(fuera == max(fuera, na.rm = TRUE), arr.ind = TRUE)[1, ]
emisor_max <- colnames(th_g)[celda_max[["col"]]]
receptor_max <- rownames(th_g)[celda_max[["row"]]]
bloque_fx <- sum(fuera[FX, FX], na.rm = TRUE)
fx_a_mx <- sum(fuera[intersect(MX3, rownames(th_g)), FX], na.rm = TRUE)
mx_a_fx <- sum(fuera[FX, intersect(MX3, colnames(th_g))], na.rm = TRUE)
bloque_mx <- sum(fuera[intersect(MX3, rownames(th_g)), intersect(MX3, colnames(th_g))], na.rm = TRUE)
# --- tablas-s1-riesgo ---
guardar_tabla(tabla_dy(ESTATICOS$S1_EVT_A, corto = TRUE),
      "Conectividad estática del riesgo EVT, S1, alineación A, seis nodos admitidos por E03.", digits = 3)
guardar_tabla(tabla_dy(ESTATICOS$S1_EVT_B, corto = TRUE),
      "Conectividad estática del riesgo EVT, S1, alineación B, seis nodos admitidos por E03.", digits = 3)
guardar_tabla(tabla_dy(ESTATICOS$S1_FHS_A, corto = TRUE),
      "Robustez R03: conectividad estática del riesgo FHS, S1, alineación A.", digits = 3)
# --- lectura-s1-riesgo ---
mE <- ESTATICOS$S1_EVT_A$metricas
mF <- ESTATICOS$S1_FHS_A$metricas
# --- tablas-s3 ---
guardar_tabla(tabla_dy(ESTATICOS$S3_Delta_A, corto = TRUE),
      "Conectividad estática de cambios, S3 con TIIE, alineación A.", digits = 3)
guardar_tabla(tabla_dy(ESTATICOS$S3T_Delta_A, corto = TRUE),
      "Conectividad estática de cambios, S3T sin TIIE, alineación A.", digits = 3)
guardar_tabla(tabla_dy(ESTATICOS$S3T_sigma_A, corto = TRUE),
      "Conectividad estática de volatilidad, S3T, alineación A.", digits = 3)
guardar_tabla(tabla_dy(ESTATICOS$S3T_EVT_A, corto = TRUE),
      "Conectividad estática de riesgo EVT, S3T, alineación A.", digits = 3)
# --- lectura-s3 ---
mD <- ESTATICOS$S3_Delta_A$metricas
mTD <- ESTATICOS$S3T_Delta_A$metricas
mTS <- ESTATICOS$S3T_sigma_A$metricas
# --- cholesky ---
CHOL_SIG <- calcular_chol(S1_SIG_A, c(FX, MX3), P_SELECCIONADOS[["S1_sigma_A"]])
CHOL_EVT <- calcular_chol(S1_EVT_A, NODOS_RIESGO, P_SELECCIONADOS[["S1_EVT_A"]])
SENS_CHOL <- do.call(rbind, lapply(c("GFEVD", "FX primero", "México primero"), function(met) {
  e_sig <- switch(met, GFEVD = ESTATICOS$S1_sigma_A,
                  `FX primero` = CHOL_SIG$FX_primero, `México primero` = CHOL_SIG$MX_primero)
  e_evt <- switch(met, GFEVD = ESTATICOS$S1_EVT_A,
                  `FX primero` = CHOL_EVT$FX_primero, `México primero` = CHOL_EVT$MX_primero)
  rbind(
    data.frame(Sistema = "Volatilidad", Metodo = met, TCI = e_sig$metricas$TCI,
               NET_FX = e_sig$metricas$NET_FX),
    data.frame(Sistema = "Riesgo_EVT", Metodo = met, TCI = e_evt$metricas$TCI,
               NET_FX = e_evt$metricas$NET_FX)
  )
}))
RANGO_CHOL_SIG <- diff(range(c(CHOL_SIG$FX_primero$metricas$NET_FX,
                               CHOL_SIG$MX_primero$metricas$NET_FX)))
RANGO_CHOL_EVT <- diff(range(c(CHOL_EVT$FX_primero$metricas$NET_FX,
                               CHOL_EVT$MX_primero$metricas$NET_FX)))
D25_ACTIVA <- RANGO_CHOL_SIG > 10
D25 <- data.frame(
  Sistema = c("Volatilidad", "Riesgo_EVT"),
  Rango_NET_FX_pp = c(RANGO_CHOL_SIG, RANGO_CHOL_EVT),
  Supera_10_pp = c(RANGO_CHOL_SIG, RANGO_CHOL_EVT) > 10,
  stringsAsFactors = FALSE
)
# --- tablas-cholesky ---
guardar_tabla(SENS_CHOL, "GFEVD y dos órdenes extremos de Cholesky en S1 A.", digits = 4)
guardar_tabla(D25, "Resolución numérica de D2.5; dos órdenes son un rango de sensibilidad, no una cota.", digits = 4)
# --- lectura-cholesky ---
chol_fx <- CHOL_SIG$FX_primero$metricas$NET_FX
chol_mx <- CHOL_SIG$MX_primero$metricas$NET_FX
# --- funciones-dinamicas ---
PLAN_DIN <- list(
  S1_sigma_A = list(d = S1_SIG_A, nodos = c(FX, MX3), p = P_SELECCIONADOS[["S1_sigma_A"]]),
  S1_sigma_B = list(d = S1_SIG_B, nodos = c(FX, MX3), p = P_SELECCIONADOS[["S1_sigma_B"]]),
  S1_sigma_comun_A = list(d = S1_SIG_COMUN_A, nodos = NODOS_COMUNES, p = P_SELECCIONADOS[["S1_sigma_comun_A"]]),
  S1_sigma_comun_B = list(d = S1_SIG_COMUN_B, nodos = NODOS_COMUNES, p = P_SELECCIONADOS[["S1_sigma_comun_B"]]),
  S1_EVT_A = list(d = S1_EVT_A, nodos = NODOS_RIESGO, p = P_SELECCIONADOS[["S1_EVT_A"]]),
  S1_EVT_B = list(d = S1_EVT_B, nodos = NODOS_RIESGO, p = P_SELECCIONADOS[["S1_EVT_B"]]),
  S1_FHS_A = list(d = S1_FHS_A, nodos = NODOS_RIESGO, p = P_SELECCIONADOS[["S1_FHS_A"]]),
  S1_FHS_B = list(d = S1_FHS_B, nodos = NODOS_RIESGO, p = P_SELECCIONADOS[["S1_FHS_B"]]),
  S3T_sigma_A = list(d = S3T_SIG_A, nodos = NODOS_COMUNES, p = P_SELECCIONADOS[["S3T_sigma_A"]]),
  S3T_sigma_B = list(d = S3T_SIG_B, nodos = NODOS_COMUNES, p = seleccionar_p(S3T_SIG_B, NODOS_COMUNES)),
  S3T_EVT_A = list(d = S3T_EVT_A, nodos = NODOS_RIESGO, p = P_SELECCIONADOS[["S3T_EVT_A"]]),
  S3T_EVT_B = list(d = S3T_EVT_B, nodos = NODOS_RIESGO, p = seleccionar_p(S3T_EVT_B, NODOS_RIESGO)),
  S3T_FHS_A = list(d = S3T_FHS_A, nodos = NODOS_RIESGO, p = P_SELECCIONADOS[["S3T_FHS_A"]]),
  S3T_FHS_B = list(d = S3T_FHS_B, nodos = NODOS_RIESGO, p = seleccionar_p(S3T_FHS_B, NODOS_RIESGO)),
  S3_Delta_A = list(d = S3D_A, nodos = c(FX, MX3), p = P_SELECCIONADOS[["S3_Delta_A"]]),
  S3_Delta_B = list(d = S3D_B, nodos = c(FX, MX3), p = seleccionar_p(S3D_B, c(FX, MX3))),
  S3T_Delta_A = list(d = S3TD_A, nodos = NODOS_COMUNES, p = P_SELECCIONADOS[["S3T_Delta_A"]]),
  S3T_Delta_B = list(d = S3TD_B, nodos = NODOS_COMUNES, p = seleccionar_p(S3TD_B, NODOS_COMUNES))
)
DIN <- lapply(names(PLAN_DIN), function(nm) {
  z <- PLAN_DIN[[nm]]
  firma <- hash_e22(list(FIRMA_ENTRADAS, "dinamica", nm, z$p, CFG23$h, CFG23$ventana,
                     z$d[c("Fecha", z$nodos)]))
  cache_obj(file.path(DIR_CACHE23, "dinamica", paste0(nm, "_W", CFG23$ventana, ".rds")), firma,
            function() dinamica_ca(z$d, z$nodos, z$p, CFG23$h, CFG23$ventana))
})
names(DIN) <- names(PLAN_DIN)
DIN_ESTADO <- do.call(rbind, lapply(names(DIN), function(nm) {
  z <- DIN[[nm]]
  n <- if (is.null(z$n_filas)) nrow(PLAN_DIN[[nm]]$d) else z$n_filas
  data.frame(
    Sistema = nm, p = z$p, Ventana = z$ventana,
    Ventanas = z$n_ventanas,
    Esperadas_W = n - CFG23$ventana + 1L,
    Esperadas_W_mas_p = n - (CFG23$ventana + z$p) + 1L,
    Desde = z$primera_fecha, Hasta = z$ultima_fecha,
    Sin_huecos = all(is.finite(z$tci$TCI)) &&
      all(vapply(z$nodos[c("FROM", "TO", "NET")], function(x) all(is.finite(x)), logical(1))),
    stringsAsFactors = FALSE)
}))
# E04.3: la convención de registro es N_v = n - W + 1, con tramo de W observaciones
# por ventana y conteo independiente de p. La otra identidad se conserva solo como
# contraste para que el control N02 pueda distinguirlas.
DIN_ESTADO$Convencion <- ifelse(
  DIN_ESTADO$Ventanas == DIN_ESTADO$Esperadas_W, "W filas por ventana",
  ifelse(DIN_ESTADO$Ventanas == DIN_ESTADO$Esperadas_W_mas_p, "W ecuaciones por ventana", "sin identificar"))
DIN_ESTADO$Cumple_E04_3 <- DIN_ESTADO$Ventanas == DIN_ESTADO$Esperadas_W
CONVENCION_UNICA <- length(unique(DIN_ESTADO$Convencion)) == 1L
CONVENCION_OBS <- DIN_ESTADO$Convencion[1]
ECUACIONES_EFECTIVAS <- if (identical(CONVENCION_OBS, "W filas por ventana"))
  CFG23$ventana - max(DIN_ESTADO$p) else CFG23$ventana
# La identidad no depende de p: sistemas con p distinto y n que difiere en una
# observación deben dar conteos que difieren en una ventana.
INDEP_P <- {
  z <- DIN_ESTADO[, c("Sistema", "p", "Ventanas", "Esperadas_W")]
  all(z$Ventanas - z$Esperadas_W == 0L) && length(unique(z$p)) > 1L
}
# --- estado-dinamico ---
DIN_MOSTRAR <- DIN_ESTADO[c("Sistema", "p", "Ventana", "Ventanas", "Esperadas_W",
                            "Cumple_E04_3", "Desde", "Hasta", "Sin_huecos")]
names(DIN_MOSTRAR) <- c("Sistema", "p", "W", "Ventanas", "n-W+1", "E04.3", "Desde", "Hasta", "Finitos")
guardar_tabla(DIN_MOSTRAR,
      "Corridas móviles principales y de robustez obligatoria; verificación de la convención de ventana de E04.3.",
      digits = 0, cuerpo = "\\scriptsize",
      nota = paste("E04.3 verifica que el número de ventanas es exactamente n - W + 1. Finitos verifica que",
                   "todos los TCI, TO, FROM y NET de la corrida son finitos."))
# --- h23 ---
TCI_S1 <- DIN$S1_sigma_A$tci
UMBRAL_TCI <- stats::median(TCI_S1$TCI) + stats::sd(TCI_S1$TCI)
EP_RESULTADOS <- do.call(rbind, lapply(seq_len(nrow(EPISODIOS)), function(i) {
  e <- EPISODIOS[i, ]
  z <- TCI_S1[TCI_S1$Fecha >= e$Inicio & TCI_S1$Fecha <= e$Fin, , drop = FALSE]
  media <- mean(z$TCI)
  data.frame(
    ID = e$ID, Episodio = e$Episodio, Inicio = e$Inicio, Fin = e$Fin,
    Ventanas = nrow(z), TCI_promedio = media, Umbral = UMBRAL_TCI,
    Supera = is.finite(media) && media > UMBRAL_TCI,
    stringsAsFactors = FALSE
  )
}))
N_EP_SUPERA <- sum(EP_RESULTADOS$Supera)
H23_CUMPLE <- N_EP_SUPERA >= 4L
# Diagnóstico de la regla: máximo dentro del episodio, fracción de ventanas que
# superan el umbral y comparación dentro/fuera de episodio. No altera el veredicto.
DIAG_H23 <- do.call(rbind, lapply(seq_len(nrow(EPISODIOS)), function(i) {
  e <- EPISODIOS[i, ]
  z <- TCI_S1$TCI[TCI_S1$Fecha >= e$Inicio & TCI_S1$Fecha <= e$Fin]
  data.frame(ID = e$ID, Ventanas = length(z), TCI_promedio = mean(z),
             TCI_maximo = max(z), Fraccion_sobre_umbral = mean(z > UMBRAL_TCI),
             stringsAsFactors = FALSE)
}))
EN_EPISODIO <- Reduce(`|`, lapply(seq_len(nrow(EPISODIOS)), function(i)
  TCI_S1$Fecha >= EPISODIOS$Inicio[i] & TCI_S1$Fecha <= EPISODIOS$Fin[i]))
MEDIA_DENTRO <- mean(TCI_S1$TCI[EN_EPISODIO])
MEDIA_FUERA <- mean(TCI_S1$TCI[!EN_EPISODIO])
COBERTURA_EP <- mean(EN_EPISODIO)
COR_LONGITUD <- suppressWarnings(stats::cor(DIAG_H23$Ventanas, DIAG_H23$TCI_promedio,
                                            method = "spearman"))
G_EPISODIOS <- ggplot2::ggplot(TCI_S1, ggplot2::aes(Fecha, TCI)) +
  ggplot2::geom_rect(data = EPISODIOS,
                     ggplot2::aes(xmin = Inicio, xmax = Fin, ymin = -Inf, ymax = Inf,
                                  fill = Episodio),
                     inherit.aes = FALSE, alpha = 0.13, show.legend = FALSE) +
  ggplot2::geom_hline(yintercept = UMBRAL_TCI, linetype = 2, colour = "#B22222") +
  ggplot2::geom_line(linewidth = 0.30, colour = "#17365D") +
  ggplot2::labs(x = NULL, y = "TCI (%)",
                title = "Conectividad móvil de la volatilidad en S1",
                subtitle = "Alineación A, ventana de 250; sombreado: episodios cerrados de E01") +
  ggplot2::theme_minimal(base_size = 8)
# --- figura-episodios ---
guardar_figura(G_EPISODIOS, "figura_episodios", alto = 3.6, ancho = 6.6)
# --- tabla-episodios ---
guardar_tabla(EP_RESULTADOS, "H2.3: TCI promedio por episodio frente al umbral muestral.", digits = 3,
      align = c("l", "p{3.6cm}", "l", "l", "r", "r", "r", "c"))
guardar_tabla(DIAG_H23, "Diagnóstico de la regla de H2.3: longitud del episodio, máximo y fracción de ventanas sobre el umbral.",
      digits = 3)
# --- lectura-h23 ---
ep_cortos <- DIAG_H23$ID[order(DIAG_H23$Ventanas)][1:2]
# --- objetos-rodantes ---
# Saldo neto por nodo en ventana móvil. Es la misma cantidad de la figura de
# barras estática, pero calculada dentro de cada ventana de 250 días, de modo
# que se ve si el papel de emisor o receptor de cada nodo es estable.
NODOS_MOVILES <- DIN$S1_sigma_A$nodos
NODOS_MOVILES$Bloque <- ifelse(NODOS_MOVILES$Nodo %in% FX,
                               "Cruces del peso", "Mercados mexicanos")
NODOS_MOVILES$Etiqueta <- unname(ETIQUETA_CORTA[NODOS_MOVILES$Nodo])
G_NETO_MOVIL <- ggplot2::ggplot(
  NODOS_MOVILES, ggplot2::aes(Fecha, NET, colour = Etiqueta)) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.25, colour = "#909090") +
  ggplot2::geom_line(linewidth = 0.25) +
  ggplot2::facet_wrap(~ Bloque, ncol = 1, scales = "free_y") +
  ggplot2::scale_colour_manual(values = PALETA_NODOS) +
  ggplot2::labs(x = NULL, y = "Derrame neto (pp)", colour = NULL,
                title = "Saldo neto de cada nodo en ventana móvil, S1 volatilidad",
                subtitle = "Alineación A, ventana de 250 días; por encima de cero el nodo transmite") +
  ggplot2::theme_minimal(base_size = 7) +
  ggplot2::theme(legend.position = "bottom",
                 legend.key.width = ggplot2::unit(0.45, "cm"))
# Derrame neto por par: theta del mercado hacia el cruce menos el del cruce
# hacia el mercado, dentro de cada ventana. Positivo significa que el cruce
# entrega más riesgo al mercado del que recibe de él.
PARES_MOVILES <- DIN$S1_sigma_A$pares
PARES_MOVILES$Cruce <- unname(ETIQUETA_CORTA[PARES_MOVILES$FX])
PARES_MOVILES$Receptor <- factor(unname(ETIQUETA_CORTA[PARES_MOVILES$Mercado]),
                                 levels = unname(ETIQUETA_CORTA[MX3]))
G_PARES_MOVIL <- ggplot2::ggplot(
  PARES_MOVILES, ggplot2::aes(Fecha, Neto_FX_a_MX, colour = Cruce)) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.25, colour = "#909090") +
  ggplot2::geom_line(linewidth = 0.25) +
  ggplot2::facet_wrap(~ Receptor, ncol = 1, scales = "free_y") +
  ggplot2::scale_colour_manual(values = PALETA_NODOS[unname(ETIQUETA_CORTA[FX])]) +
  ggplot2::labs(x = NULL, y = "Derrame neto del cruce hacia el mercado (pp)", colour = NULL,
                title = "Derrame neto por par cruce-mercado en ventana móvil",
                subtitle = "S1 volatilidad, alineación A; por encima de cero el cruce entrega riesgo al mercado") +
  ggplot2::theme_minimal(base_size = 7) +
  ggplot2::theme(legend.position = "bottom",
                 legend.key.width = ggplot2::unit(0.45, "cm"))
# Cifras que usa la lectura: estabilidad del signo por nodo y por par.
SIGNO_NODO <- stats::aggregate(NET ~ Nodo, NODOS_MOVILES, function(x) mean(x > 0))
SIGNO_NODO$Fraccion <- SIGNO_NODO$NET
SIGNO_PAR <- stats::aggregate(Neto_FX_a_MX ~ FX + Mercado, PARES_MOVILES,
                              function(x) mean(x > 0))
PAR_MAS_ESTABLE <- SIGNO_PAR[which.max(SIGNO_PAR$Neto_FX_a_MX), ]
PAR_MENOS_ESTABLE <- SIGNO_PAR[which.min(SIGNO_PAR$Neto_FX_a_MX), ]
# Estabilidad del papel de cada nodo: fracción de ventanas en que es emisor
# (NET > 0). Se reporta el mínimo y el máximo por bloque en vez de afirmar que
# el signo nunca se invierte, porque el saldo neto de un cruce individual sí
# puede cambiar de signo dentro de la muestra.
FRAC_FX <- SIGNO_NODO$Fraccion[SIGNO_NODO$Nodo %in% FX]
names(FRAC_FX) <- SIGNO_NODO$Nodo[SIGNO_NODO$Nodo %in% FX]
FRAC_MX_REC <- 1 - SIGNO_NODO$Fraccion[!SIGNO_NODO$Nodo %in% FX]
names(FRAC_MX_REC) <- SIGNO_NODO$Nodo[!SIGNO_NODO$Nodo %in% FX]
MX_SIEMPRE_RECEPTOR <- sum(FRAC_MX_REC == 1)
FX_SIEMPRE_EMISOR <- sum(FRAC_FX == 1)
FX_MENOS_ESTABLE <- names(FRAC_FX)[which.min(FRAC_FX)]
# Cuadro de estabilidad: para cada nodo, la fracción de ventanas en que su saldo
# neto tiene el signo que la tabla estática le asigna. Se tabula porque el papel
# de cada nodo resultó dominante pero no absoluto, y una cifra por nodo es más
# informativa que cualquier resumen en prosa.
ESTABILIDAD <- data.frame(
  Nodo = unname(ETIQUETA_CORTA[SIGNO_NODO$Nodo]),
  Bloque = ifelse(SIGNO_NODO$Nodo %in% FX, "Cruce", "Mercado mexicano"),
  NET_estatico = as.numeric(ESTATICOS$S1_sigma_A$metricas$NET[SIGNO_NODO$Nodo]),
  Frac_emisor = SIGNO_NODO$Fraccion,
  stringsAsFactors = FALSE)
ESTABILIDAD$Papel_estatico <- ifelse(ESTABILIDAD$NET_estatico > 0, "Emisor", "Receptor")
ESTABILIDAD$Frac_en_su_papel <- ifelse(ESTABILIDAD$NET_estatico > 0,
                                       ESTABILIDAD$Frac_emisor, 1 - ESTABILIDAD$Frac_emisor)
ESTABILIDAD <- ESTABILIDAD[order(-ESTABILIDAD$Frac_en_su_papel), ]
FRAC_PAPEL <- ESTABILIDAD$Frac_en_su_papel
N_MUY_ESTABLES <- sum(FRAC_PAPEL >= 0.90)
NODO_MAS_ESTABLE <- ESTABILIDAD$Nodo[1]
NODO_MENOS_ESTABLE <- ESTABILIDAD$Nodo[nrow(ESTABILIDAD)]
# Amplitud del saldo neto dentro y fuera de los episodios cerrados de E01: la
# afirmación de que el canal se ensancha en el estrés se mide, no se supone.
EP_MOVIL <- Reduce(`|`, lapply(seq_len(nrow(EPISODIOS)), function(i)
  NODOS_MOVILES$Fecha >= EPISODIOS$Inicio[i] & NODOS_MOVILES$Fecha <= EPISODIOS$Fin[i]))
AMPL_DENTRO <- stats::median(abs(NODOS_MOVILES$NET[EP_MOVIL]))
AMPL_FUERA <- stats::median(abs(NODOS_MOVILES$NET[!EP_MOVIL]))
RAZON_AMPL <- AMPL_DENTRO / AMPL_FUERA
# --- figura-neto-movil ---
guardar_figura(G_NETO_MOVIL, "figura_neto_movil", alto = 3.6, ancho = 6.6)
# --- figura-pares-movil ---
guardar_figura(G_PARES_MOVIL, "figura_pares_movil", alto = 3.6, ancho = 6.6)
# --- tabla-estabilidad ---
EST_MOSTRAR <- ESTABILIDAD[c("Nodo", "Bloque", "NET_estatico", "Papel_estatico", "Frac_en_su_papel")]
names(EST_MOSTRAR) <- c("Nodo", "Bloque", "NET estático", "Papel", "Fracción en su papel")
guardar_tabla(EST_MOSTRAR,
      "Estabilidad del papel de cada nodo: fracción de ventanas móviles en que su saldo neto conserva el signo de la tabla estática.",
      digits = 3,
      nota = paste("El papel estático se toma del saldo neto de la tabla de S1 volatilidad en alineación A.",
                   "Una fracción de 0.5 significaría que el nodo cambia de papel tan a menudo como lo conserva.",
                   LEYENDA_NODOS))
# --- h27 ---
H27_A <- rbind(
  comparar_h27(ESTATICOS$S1_sigma_comun_A, ESTATICOS$S1_EVT_A,
               DIN$S3T_sigma_A, DIN$S3T_EVT_A, "EVT (principal)"),
  comparar_h27(ESTATICOS$S1_sigma_comun_A, ESTATICOS$S1_FHS_A,
               DIN$S3T_sigma_A, DIN$S3T_FHS_A, "FHS (R03)")
)
H27_B <- rbind(
  comparar_h27(ESTATICOS$S1_sigma_comun_B, ESTATICOS$S1_EVT_B,
               DIN$S3T_sigma_B, DIN$S3T_EVT_B, "EVT (principal)"),
  comparar_h27(ESTATICOS$S1_sigma_comun_B, ESTATICOS$S1_FHS_B,
               DIN$S3T_sigma_B, DIN$S3T_FHS_B, "FHS (R03)")
)
H27_A$Alineacion <- "A"; H27_B$Alineacion <- "B"
H27 <- rbind(H27_A, H27_B)
H27_CUMPLE <- with(H27[H27$Riesgo == "EVT (principal)" & H27$Alineacion == "A", ],
                   Cumple_estatica && Cumple_dinamica)
D24 <- if (H27_CUMPLE)
  "Presentar un sistema con dos unidades: volatilidad y riesgo" else
  "Presentar dos hallazgos y explicar su diferencia"
# Complemento: la parte dinámica de H2.7 sobre el mismo sistema S1 que produce la
# parte estática, para que ambas mitades se refieran a la misma muestra.
H27_S1 <- rbind(
  comparar_h27(ESTATICOS$S1_sigma_comun_A, ESTATICOS$S1_EVT_A,
               DIN$S1_sigma_comun_A, DIN$S1_EVT_A, "EVT (principal)", "S1"),
  comparar_h27(ESTATICOS$S1_sigma_comun_A, ESTATICOS$S1_FHS_A,
               DIN$S1_sigma_comun_A, DIN$S1_FHS_A, "FHS (R03)", "S1")
)
H27_S1$Alineacion <- "A"
COR_NIVEL <- H27$Correlacion_TCI[H27$Riesgo == "EVT (principal)" & H27$Alineacion == "A"]
COR_DIF <- cor_diferencias(DIN$S3T_sigma_A, DIN$S3T_EVT_A)
tci_h27 <- rbind(
  transform(DIN$S3T_sigma_A$tci, Serie = "Volatilidad común"),
  transform(DIN$S3T_EVT_A$tci, Serie = "Riesgo EVT"),
  transform(DIN$S3T_FHS_A$tci, Serie = "Riesgo FHS")
)
G_H27 <- ggplot2::ggplot(tci_h27, ggplot2::aes(Fecha, TCI, colour = Serie)) +
  ggplot2::geom_line(linewidth = 0.30) +
  ggplot2::scale_colour_manual(values = c("Volatilidad común" = "#17365D",
                                          "Riesgo EVT" = "#B22222",
                                          "Riesgo FHS" = "#4F772D")) +
  ggplot2::labs(x = NULL, y = "TCI (%)", colour = NULL,
                title = "H2.7 sobre seis nodos comunes",
                subtitle = "S1 estático y S3T dinámico; alineación A, ventana de 250") +
  ggplot2::theme_minimal(base_size = 8) +
  ggplot2::theme(legend.position = "bottom")
# --- figura-h27 ---
guardar_figura(G_H27, "figura_h27", alto = 3.6, ancho = 6.6)
# --- tabla-h27 ---
NOTA_H27 <- paste("Dif. máx. es la máxima diferencia absoluta entre las dos matrices estáticas sobre los",
                  "nodos comunes; Corr. TCI es la correlación de los dos índices móviles. Estática y",
                  "Dinámica ok indican si cada parte cumple su umbral (5 pp y 0.95).")
guardar_tabla(h27_mostrar(H27),
      "H2.7: semejanza estática y dinámica sobre los nodos comunes (regla registrada).",
      digits = 4, cuerpo = "\\scriptsize", nota = NOTA_H27)
guardar_tabla(h27_mostrar(H27_S1),
      "Complemento de H2.7 con la parte dinámica estimada sobre S1, la misma muestra de la parte estática.",
      digits = 4, cuerpo = "\\scriptsize")
# --- lectura-2026 ---
VENT_PUENTE <- E20$calendario$ventanas_puente_tiie
VENT_PUENTE[] <- lapply(VENT_PUENTE, normalizar_fecha)
PUENTE_INICIO <- VENT_PUENTE$Inicio_ventanas_afectadas[1]
PUENTE_FIN <- VENT_PUENTE$Fin_ventanas_afectadas[1]
PUENTE_LIMPIA <- VENT_PUENTE$Primera_ventana_no_afectada[1]
tci_2026 <- rbind(
  transform(DIN$S3T_sigma_A$tci, Sistema = "Volatilidad S3T"),
  transform(DIN$S3T_EVT_A$tci, Sistema = "Riesgo EVT S3T"),
  transform(DIN$S3T_FHS_A$tci, Sistema = "Riesgo FHS S3T")
)
G_2026 <- ggplot2::ggplot(tci_2026, ggplot2::aes(Fecha, TCI, colour = Sistema)) +
  ggplot2::geom_line(linewidth = 0.28) +
  ggplot2::geom_vline(xintercept = as.Date("2025-01-02"), linetype = 3,
                      colour = "grey35") +
  ggplot2::labs(x = NULL, y = "TCI (%)", colour = NULL,
                title = "Conectividad de seis nodos hasta agosto de 2026",
                subtitle = "S3T, alineación A, ventana de 250") +
  ggplot2::theme_minimal(base_size = 8) +
  ggplot2::theme(legend.position = "bottom")
PICOS_2025_26 <- do.call(rbind, lapply(c("S3T_sigma_A", "S3T_EVT_A", "S3T_FHS_A"), function(nm) {
  z <- post(DIN[[nm]]$tci)
  z <- z[order(z$TCI, decreasing = TRUE), ][seq_len(min(10L, nrow(z))), ]
  transform(z, Sistema = nm)
}))
ANUAL_S3T <- resumen_anual("S3T_sigma_A")
ANIO_MAX <- ANUAL_S3T$Anio[which.max(ANUAL_S3T$Media)]
MEDIA_2025 <- ANUAL_S3T$Media[ANUAL_S3T$Anio == 2025]
MEDIA_2026 <- ANUAL_S3T$Media[ANUAL_S3T$Anio == 2026]
MEDIA_MAX <- max(ANUAL_S3T$Media)
PARES_RESUMEN <- do.call(rbind, lapply(c("S1_sigma_A", "S1_EVT_A", "S3T_sigma_A", "S3T_EVT_A"), function(nm) {
  z <- DIN[[nm]]$pares
  a <- aggregate(Neto_FX_a_MX ~ FX + Mercado, z,
                 function(x) c(Mediana = stats::median(x),
                                P05 = unname(stats::quantile(x, 0.05)),
                                P95 = unname(stats::quantile(x, 0.95)),
                                Positivo = mean(x > 0)))
  v <- a$Neto_FX_a_MX
  if (!is.matrix(v)) v <- do.call(rbind, v)
  asegurar(ncol(v) == 4L,
           paste0("El resumen de pares de ", nm, " no devolvió cuatro estadísticas."))
  colnames(v) <- c("Mediana", "P05", "P95", "Positivo")
  data.frame(FX = a$FX, Mercado = a$Mercado,
             Mediana = v[, "Mediana"], P05 = v[, "P05"], P95 = v[, "P95"],
             Fraccion_positiva = v[, "Positivo"], Sistema = nm,
             stringsAsFactors = FALSE)
}))
PAR_USD_IPC <- PARES_RESUMEN[PARES_RESUMEN$Sistema == "S1_sigma_A" &
                               PARES_RESUMEN$FX == "MXN_USD" & PARES_RESUMEN$Mercado == "IPC", ]
PAR_USD_BONO <- PARES_RESUMEN[PARES_RESUMEN$Sistema == "S1_sigma_A" &
                                PARES_RESUMEN$FX == "MXN_USD" & PARES_RESUMEN$Mercado == "Bono_M", ]
MIN_FRACCION <- min(PARES_RESUMEN$Fraccion_positiva)
# --- figura-2026 ---
guardar_figura(G_2026, "figura_2026", alto = 3.6, ancho = 6.6)
# --- tablas-2026 ---
guardar_tabla(ANUAL_S3T, "Índice total de S3T por año: media, máximo y número de ventanas.", digits = 2)
guardar_tabla(PICOS_2025_26, "Diez máximos del TCI por sistema después de 2024.", digits = 3)
guardar_tabla(PARES_RESUMEN, "Derrames netos móviles por par FX--mercado mexicano.", digits = 3)
# --- d26 ---
D26 <- do.call(rbind, lapply(NODOS_COMUNES, comparar_d26))
D26_ACTIVA <- any(D26$Activa)
D26_LECTURA <- if (D26_ACTIVA)
  "La lectura de 2025 y 2026 se apoya en S3T; la TIIE se reporta aparte." else
  "S3 completo es la referencia para 2025 y 2026; S3T queda como sensibilidad."
RAZON_MAX_D26 <- max(D26$Mediana_diferencia_abs_NET / D26$Semiamplitud_bootstrap_S1)
net_post <- rbind(
  transform(DIN$S3_Delta_A$nodos[DIN$S3_Delta_A$nodos$Fecha > as.Date("2024-12-31") &
                                   DIN$S3_Delta_A$nodos$Nodo %in% NODOS_COMUNES, ], Sistema = "S3"),
  transform(DIN$S3T_Delta_A$nodos[DIN$S3T_Delta_A$nodos$Fecha > as.Date("2024-12-31"), ],
            Sistema = "S3T")
)
net_post$Nodo_etiqueta <- ETIQUETA[net_post$Nodo]
G_D26 <- ggplot2::ggplot(net_post, ggplot2::aes(Fecha, NET, colour = Sistema)) +
  ggplot2::annotate("rect", xmin = PUENTE_INICIO, xmax = PUENTE_FIN,
                    ymin = -Inf, ymax = Inf, alpha = 0.10, fill = "grey40") +
  ggplot2::geom_line(linewidth = 0.28) +
  ggplot2::facet_wrap(~ Nodo_etiqueta, scales = "free_y", ncol = 2) +
  ggplot2::labs(x = NULL, y = "NET (pp)", colour = NULL,
                title = "D2.6: índices netos con y sin TIIE después de 2024",
                subtitle = "La franja gris contiene el puente metodológico y no se interpreta como episodio") +
  ggplot2::theme_minimal(base_size = 7) +
  ggplot2::theme(legend.position = "bottom")
# --- figura-d26 ---
guardar_figura(G_D26, "figura_d26", alto = 3.6, ancho = 6.6)
# --- tabla-d26 ---
D26_MOSTRAR <- transform(D26, Nodo = ETIQUETA_CORTA[Nodo])
names(D26_MOSTRAR) <- c("Nodo", "Ventanas post-2024", "Mediana dif. NET", "Semiamp. boot. S1", "Activa")
guardar_tabla(D26_MOSTRAR,
      "D2.6: diferencia de NET entre S3 y S3T frente a la incertidumbre estática de S1.", digits = 4,
      nota = paste("Mediana dif. NET es la mediana de la diferencia absoluta del índice neto del nodo entre S3 y S3T",
                   "sobre las ventanas posteriores a 2024. Semiamp. boot. S1 es la mitad del ancho del intervalo",
                   "bootstrap de ese mismo índice en la tabla estática de cambios de S1. D2.6 se activa si la primera supera",
                   "a la segunda.", LEYENDA_NODOS))
# --- robustez ---
BASES_ROB <- list(
  S1_sigma_A = list(d = S1_SIG_A, nodos = c(FX, MX3), est = ESTATICOS$S1_sigma_A),
  S1_EVT_A = list(d = S1_EVT_A, nodos = NODOS_RIESGO, est = ESTATICOS$S1_EVT_A),
  S3_Delta_A = list(d = S3D_A, nodos = c(FX, MX3), est = ESTATICOS$S3_Delta_A),
  S3T_Delta_A = list(d = S3TD_A, nodos = NODOS_COMUNES, est = ESTATICOS$S3T_Delta_A),
  S3T_sigma_A = list(d = S3T_SIG_A, nodos = NODOS_COMUNES, est = ESTATICOS$S3T_sigma_A),
  S3T_EVT_A = list(d = S3T_EVT_A, nodos = NODOS_RIESGO, est = ESTATICOS$S3T_EVT_A)
)
ROB_ESTATICAS <- list()
ROB_FILAS <- list()
for (nm in names(BASES_ROB)) {
  z <- BASES_ROB[[nm]]
  p0 <- z$est$p
  sin2020 <- z$d[!(z$d$Fecha >= CFG23$episodio_excluir_inicio & z$d$Fecha <= CFG23$episodio_excluir_fin), ]
  multi <- rep(FALSE, nrow(z$d))
  if ("Horizonte_multiple" %in% names(z$d)) multi <- multi | z$d$Horizonte_multiple
  if ("Horizonte_multiple_FX" %in% names(z$d)) multi <- multi | z$d$Horizonte_multiple_FX
  sinmulti <- z$d[!multi, ]
  idio <- componentes_idiosincraticos(z$d, z$nodos)
  ROB_FILAS[[nm]] <- data.frame(
    Sistema = nm, Filas_principal = nrow(z$d),
    Filas_sin_2020 = nrow(sin2020), Retiradas_2020 = nrow(z$d) - nrow(sin2020),
    Filas_sin_multiple = nrow(sinmulti), Retiradas_multiple = nrow(z$d) - nrow(sinmulti),
    stringsAsFactors = FALSE)
  variantes <- list(
    list(orden = 0L, nombre = "Principal", est = z$est, filas = nrow(z$d)),
    list(orden = 1L, nombre = "Componentes idiosincráticos", est = estimar_estatico(idio, z$nodos, p0, CFG23$h), filas = nrow(idio)),
    list(orden = 2L, nombre = "Sin marzo--abril de 2020", est = estimar_estatico(sin2020, z$nodos, p0, CFG23$h), filas = nrow(sin2020)),
    list(orden = 3L, nombre = "Sin horizontes múltiples", est = estimar_estatico(sinmulti, z$nodos, p0, CFG23$h), filas = nrow(sinmulti)),
    list(orden = 5L, nombre = paste0("p + 2 = ", p0 + 2L), est = estimar_estatico(z$d, z$nodos, p0 + 2L, CFG23$h), filas = nrow(z$d)),
    list(orden = 6L, nombre = "H = 5", est = estimar_estatico(z$d, z$nodos, p0, 5L), filas = nrow(z$d)),
    list(orden = 6L, nombre = "H = 22", est = estimar_estatico(z$d, z$nodos, p0, 22L), filas = nrow(z$d))
  )
  ROB_ESTATICAS[[nm]] <- do.call(rbind, lapply(variantes, function(v)
    resumen_est(nm, v$est, v$orden, nm, v$nombre, v$filas)))
}
ROB_ESTATICAS <- do.call(rbind, ROB_ESTATICAS)
ROB_FILAS <- do.call(rbind, ROB_FILAS)
ROBUSTEZ_NO_VACIA <- all(ROB_FILAS$Retiradas_2020 > 0) && all(ROB_FILAS$Retiradas_multiple > 0)
PLAN_W500 <- BASES_ROB
DIN_W500 <- lapply(names(PLAN_W500), function(nm) {
  z <- PLAN_W500[[nm]]; p <- z$est$p
  firma <- hash_e22(list(FIRMA_ENTRADAS, "W500", nm, p, CFG23$h, z$d[c("Fecha", z$nodos)]))
  cache_obj(file.path(DIR_CACHE23, "dinamica", paste0(nm, "_W500.rds")), firma,
            function() dinamica_ca(z$d, z$nodos, p, CFG23$h, CFG23$ventana_sens))
})
names(DIN_W500) <- names(PLAN_W500)
ROB_W500 <- do.call(rbind, lapply(names(DIN_W500), function(nm) data.frame(
  Orden = 4L, Sistema = nm, Robustez = "Ventana de 500",
  TCI_mediana = stats::median(DIN_W500[[nm]]$tci$TCI),
  TCI_maximo = max(DIN_W500[[nm]]$tci$TCI),
  Ventanas = nrow(DIN_W500[[nm]]$tci), stringsAsFactors = FALSE
)))
ROB_DECISION <- data.frame(
  Orden = c(7L, 8L),
  Robustez = c("Panel de riesgo de 2.1", "R03: FHS"),
  Estado = c(as.character(E21$decision$D2_2),
             "Ejecutada en S1 A/B y S3T A/B; no es el panel condicionado por D2.2"),
  stringsAsFactors = FALSE
)
R2_IDIO <- data.frame(
  Serie = unname(ETIQUETA[names(attr(S1I_SIG_A, "R2_factor_USD"))]),
  R2_sigma = as.numeric(attr(S1I_SIG_A, "R2_factor_USD")),
  R2_EVT = as.numeric(attr(S1I_EVT_A, "R2_factor_USD")),
  stringsAsFactors = FALSE
)
PERFIL_ANCHO <- Reduce(function(a, b) merge(a, b, by = "Sistema", sort = FALSE),
                       list(corte_rob("H = 5", "H5"), corte_rob("Principal", "H10"),
                            corte_rob("H = 22", "H22")))
PERFIL_ANCHO$Rango_NET_FX <- PERFIL_ANCHO$NET_FX_H22 - PERFIL_ANCHO$NET_FX_H5
PERFIL_ANCHO$Contemporaneo <- abs(PERFIL_ANCHO$Rango_NET_FX) < 1e-6
IDIO_ANCHO <- merge(corte_rob("Principal", "principal"),
                    corte_rob("Componentes idiosincráticos", "idiosincratico"),
                    by = "Sistema", sort = FALSE)
IDIO_ANCHO$Caida_TCI_pp <- IDIO_ANCHO$TCI_principal - IDIO_ANCHO$TCI_idiosincratico
IDIO_ANCHO$Caida_NET_FX_pp <- IDIO_ANCHO$NET_FX_principal - IDIO_ANCHO$NET_FX_idiosincratico
IDIO_ANCHO$Cambia_signo <- sign(IDIO_ANCHO$NET_FX_principal) != sign(IDIO_ANCHO$NET_FX_idiosincratico)
N_SIGNO <- sum(IDIO_ANCHO$Cambia_signo)
RETENCION_MEDIA <- 100 * mean(IDIO_ANCHO$NET_FX_idiosincratico / IDIO_ANCHO$NET_FX_principal)
# --- tablas-robustez ---
guardar_tabla(R2_IDIO, "Varianza retirada por la proyección sobre el factor MXN/USD en S1 A.", digits = 4)
guardar_tabla(ROB_FILAS, "Filas efectivamente retiradas por cada robustez de exclusión.", digits = 0)
guardar_tabla(ROB_ESTATICAS, "Robusteces estáticas, en el orden registrado; las cifras son métricas de resumen.",
      digits = 3, align = c("c", "l", "p{3.4cm}", "r", "r", "r", "c", "c"),
      nota = paste("Mayor y menor receptor se identifican con las etiquetas cortas de la leyenda de nodos.",
                   "La columna Filas permite comprobar que cada robustez de exclusión no es vacía."))
guardar_tabla(ROB_W500, "Robustez dinámica con ventana de 500 observaciones.", digits = 3)
guardar_tabla(ROB_DECISION, "Cierre de las robusteces de riesgo potencialmente ambiguas.", digits = 0,
      align = c("c", "l", "p{8cm}"))
# --- lectura-robustez ---
# Qué sobrevive y qué no, leído sobre el cuadro de robusteces estáticas del
# sistema de volatilidad de S1 en alineación A, que es el que contrasta H2.1 y H2.2.
rb <- ROB_ESTATICAS[ROB_ESTATICAS$Sistema == "S1_sigma_A", ]
rb_ppal <- rb[rb$Robustez == "Principal", ]
rb_2020 <- rb[grepl("2020", rb$Robustez), ]
rb_mult <- rb[grepl("múltiples", rb$Robustez), ]
rb_p2 <- rb[grepl("^p\\+2", rb$Robustez), ]
rb_idio <- rb[grepl("idiosincr", rb$Robustez), ]
signo_ok <- rb$Robustez[rb$NET_FX > 0]
signo_no <- rb$Robustez[rb$NET_FX <= 0]
w500 <- ROB_W500[ROB_W500$Sistema == "S1_sigma_A", ]
tci_med_250 <- stats::median(DIN$S1_sigma_A$tci$TCI)
# --- tabla-idio ---
IDIO_MOSTRAR <- IDIO_ANCHO[c("Sistema", "TCI_principal", "NET_FX_principal", "TCI_idiosincratico",
                             "NET_FX_idiosincratico", "Caida_TCI_pp", "Caida_NET_FX_pp", "Cambia_signo")]
names(IDIO_MOSTRAR) <- c("Sistema", "TCI", "NET_FX", "TCI idio.", "NET_FX idio.",
                         "Caída TCI", "Caída NET_FX", "Cambia signo")
guardar_tabla(IDIO_MOSTRAR, "Efecto de sustituir EUR, GBP y JPY por sus componentes ortogonales a MXN/USD.",
      digits = 3, cuerpo = "\\scriptsize",
      nota = paste("Idio. es el sistema con los tres cruces sustituidos por sus residuos frente a MXN/USD.",
                   "Caída es principal menos idiosincrático, en puntos porcentuales."))
# --- tabla-perfil ---
PERFIL_MOSTRAR <- PERFIL_ANCHO[c("Sistema", "TCI_H5", "TCI_H10", "TCI_H22",
                                 "NET_FX_H5", "NET_FX_H10", "NET_FX_H22", "Rango_NET_FX", "Contemporaneo")]
names(PERFIL_MOSTRAR) <- c("Sistema", "TCI H5", "TCI H10", "TCI H22", "NET H5", "NET H10", "NET H22",
                           "Rango NET", "Contemp.")
guardar_tabla(PERFIL_MOSTRAR, "Perfil de horizonte del índice total y del derrame neto cambiario.",
      digits = 3, cuerpo = "\\scriptsize",
      nota = paste("NET es el derrame neto cambiario. Rango NET es su diferencia entre H=22 y H=5.",
                   "Contemp. es verdadero cuando los tres horizontes dan el mismo valor: la conectividad es",
                   "comovimiento contemporáneo y no transmisión con rezago."))
# --- hipotesis ---
int_nfx_A <- BOOT_INT$S1_sigma_A[BOOT_INT$S1_sigma_A$Metrica == "NET_FX", ]
M_SIG_A <- ESTATICOS$S1_sigma_A$metricas
M_SIG_B <- ESTATICOS$S1_sigma_B$metricas
ORDEN_A <- names(sort(M_SIG_A$FROM_FX_MX, decreasing = TRUE))
ORDEN_B <- names(sort(M_SIG_B$FROM_FX_MX, decreasing = TRUE))
# El veredicto de H2.1 bajo E04.1(e) se resuelve en la sección de diagnóstico del
# bootstrap, que es donde se dispone de las dos construcciones del intervalo.
H22_CUMPLE <- identical(ORDEN_A, c("Bono_M", "IPC", "TIIE"))
# E04.2. La segunda cláusula de H2.10 pide invariancia del orden entre las
# alineaciones A y B, cualquiera que sea ese orden, y no reproducción del orden
# esperado por H2.2. H2.2 conserva su regla y su veredicto sin cambio.
H210_C1 <- M_SIG_B$NET_FX > 0 && sign(M_SIG_B$NET_FX) == sign(M_SIG_A$NET_FX)
H210_C2 <- identical(ORDEN_A, ORDEN_B)
H210_C3 <- !D25_ACTIVA
H210_CUMPLE <- H210_C1 && H210_C2 && H210_C3
# Descomposición de H2.10 en las tres cláusulas de E04.2. Las tres primeras
# filas son la regla; la cuarta se reporta solo como información y no entra en
# el veredicto, porque bajo E04.2 la cláusula de orden pide invariancia entre
# alineaciones y no reproducción del orden esperado por H2.2.
H210_COMPONENTES <- data.frame(
  Clausula = c("1. Signo de NET_FX se mantiene de A a B",
               "2. Orden de FROM_FX invariante entre A y B",
               "3. Rango de sensibilidad de Cholesky no supera 10 pp",
               "(informativa) Orden en B coincide con el esperado por H2.2"),
  Resultado = c(paste0("NET_FX = ", fp(M_SIG_A$NET_FX, 3), " en A y ",
                       fp(M_SIG_B$NET_FX, 3), " en B"),
                paste0(paste(ETIQUETA_CORTA[ORDEN_A], collapse = " > "), " en A y ",
                       paste(ETIQUETA_CORTA[ORDEN_B], collapse = " > "), " en B"),
                paste0("rango = ", fp(RANGO_CHOL_SIG, 3), " pp"),
                paste0("esperado Bono M > IPC > TIIE; observado ",
                       paste(ETIQUETA_CORTA[ORDEN_B], collapse = " > "))),
  En_la_regla = c(TRUE, TRUE, TRUE, FALSE),
  Cumple = c(H210_C1, H210_C2, H210_C3,
             identical(ORDEN_B, c("Bono_M", "IPC", "TIIE"))),
  stringsAsFactors = FALSE
)
# Valores p bootstrap auxiliares para los tres contrastes direccionales de la
# familia de conectividad. No sustituyen las reglas de umbral registradas.
bA <- BOOT$S1_sigma_A$muestras
RESOLUCION_P <- 1 / (nrow(bA) + 1)
p_h21 <- p_uno(bA[, "NET_FX"])
p_bono <- p_uno(bA[, "FROM_FX__Bono_M"] - bA[, "FROM_FX__IPC"])
p_tiie <- p_uno(bA[, "FROM_FX__IPC"] - bA[, "FROM_FX__TIIE"])
HOLM_CONECTIVIDAD <- data.frame(
  Componente = c("H2.1: NET del bloque FX > 0", "H2.2: Bono M > IPC",
                 "H2.2: IPC > TIIE"),
  p_boot_unilateral = c(p_h21, p_bono, p_tiie), stringsAsFactors = FALSE
)
HOLM_CONECTIVIDAD$p_Holm <- stats::p.adjust(HOLM_CONECTIVIDAD$p_boot_unilateral, method = "holm")
HOLM_CONECTIVIDAD$En_resolucion_minima <-
  abs(HOLM_CONECTIVIDAD$p_boot_unilateral - RESOLUCION_P) < 1e-12
# E04.1(c): los tres contrastes se calculan sobre las réplicas de S1 sigma A. Si
# ese remuestreo no está calibrado, los valores p heredan el defecto y quedan
# rotulados como descriptivos: el ajuste de Holm corrige la multiplicidad, no el
# procedimiento que genera los valores p.
HOLM_CONECTIVIDAD$Sistema <- "S1_sigma_A"
HOLM_CONECTIVIDAD$Calibrado <- !is.na(BLOQUE_REGISTRO[["S1_sigma_A"]])
HOLM_CONECTIVIDAD$Uso <- ifelse(HOLM_CONECTIVIDAD$Calibrado, "Inferencial", "Descriptivo")
HOLM_DESCRIPTIVO <- any(HOLM_CONECTIVIDAD$Uso == "Descriptivo")
FROM_FX_A <- M_SIG_A$FROM_FX_MX
BRECHA_IPC_BONO <- unname(FROM_FX_A["IPC"] - FROM_FX_A["Bono_M"])
HIPOTESIS <- data.frame(
  ID = c("H2.1", "H2.2", "H2.3", "H2.7", "H2.10"),
  Regla = c(
    "NET del bloque FX positivo; IC bootstrap A excluye cero bajo percentil y bajo básico (E04.1e)",
    "Bono M mayor receptor desde FX y TIIE menor en S1 sigma A",
    "TCI promedio supera mediana + DE en al menos 4 de 7 episodios",
    "Máxima diferencia estática < 5 pp y correlación de TCI > 0.95 sobre nodos comunes",
    "Signo se mantiene de A a B; orden invariante entre A y B (E04.2); rango Cholesky <= 10 pp"
  ),
  Resultado = c(
    paste0("NET_FX=", fp(M_SIG_A$NET_FX), "; percentil [", fp(int_nfx_A$LI), ", ", fp(int_nfx_A$LS),
           "]; básico [", fp(int_nfx_A$LI_basico), ", ", fp(int_nfx_A$LS_basico), "]"),
    paste(ETIQUETA[ORDEN_A], collapse = " > "),
    paste0(N_EP_SUPERA, " de 7"),
    paste0("máx=", fp(H27$Diferencia_estatica_max_pp[H27$Riesgo == "EVT (principal)" & H27$Alineacion == "A"]),
           " pp; rho=", fp(H27$Correlacion_TCI[H27$Riesgo == "EVT (principal)" & H27$Alineacion == "A"])),
    paste0("NET_FX=", fp(M_SIG_A$NET_FX), " en A y ", fp(M_SIG_B$NET_FX), " en B; orden ",
           if (H210_C2) "invariante" else "distinto", " (", paste(ETIQUETA_CORTA[ORDEN_B], collapse = " > "),
           " en B); rango Cholesky=", fp(RANGO_CHOL_SIG), " pp")
  ),
  Cumple = c(H21_CUMPLE, H22_CUMPLE, H23_CUMPLE, H27_CUMPLE, H210_CUMPLE),
  Estado = fsi_no(c(H21_CUMPLE, H22_CUMPLE, H23_CUMPLE, H27_CUMPLE, H210_CUMPLE)),
  Expectativa = E20$protocolo$hipotesis$Expectativa[
    match(c("H2.1", "H2.2", "H2.3", "H2.7", "H2.10"), E20$protocolo$hipotesis$ID)
  ], stringsAsFactors = FALSE
)
HIPOTESIS$Estado[HIPOTESIS$ID == "H2.1"] <- H21_ESTADO
DECISIONES <- data.frame(
  ID = c("D2.4", "D2.5", "D2.6"),
  Resultado = c(D24,
                if (D25_ACTIVA) "Dirección contemporánea solo como rango; lectura apoyada en B" else
                  "Rango no supera 10 pp; se conserva GFEVD y se reporta la sensibilidad",
                D26_LECTURA),
  Activada = c(!H27_CUMPLE, D25_ACTIVA, D26_ACTIVA),
  stringsAsFactors = FALSE
)
# --- tablas-hipotesis ---
guardar_tabla(HOLM_CONECTIVIDAD[c("Componente", "p_boot_unilateral", "p_Holm",
                          "En_resolucion_minima", "Uso")],
      "Ajuste de Holm de los contrastes bootstrap auxiliares de la familia de conectividad.",
      digits = 5, align = c("p{4.6cm}", "r", "r", "c", "c"),
      nota = paste("Los tres contrastes se calculan sobre las réplicas de S1 sigma A.",
                   if (HOLM_DESCRIPTIVO)
                     paste("Ese remuestreo no pasa la prueba de calibración de E04.1(b), de modo que",
                           "los valores p se reportan como DESCRIPTIVOS y no sostienen ninguna",
                           "conclusión inferencial: el ajuste de Holm corrige la multiplicidad, no el",
                           "procedimiento que los genera.")
                   else "Ese remuestreo está calibrado, de modo que los valores p son inferenciales."))
guardar_tabla(HIPOTESIS, "Veredictos de la Etapa 2.3 junto a las expectativas registradas.", digits = 4,
      align = c("l", "p{3.2cm}", "p{3.8cm}", "c", "c", "p{3.0cm}"),
      nota = paste("El estado NE significa no evaluable: bajo E04.1(e) una hipótesis que depende de un intervalo",
                   "bootstrap solo se declara cumplida si el veredicto coincide bajo la construcción percentil y bajo la básica."))
guardar_tabla(H210_COMPONENTES, "Descomposición de H2.10 en las tres cláusulas de E04.2; la cuarta fila es informativa y no entra en el veredicto.",
      digits = 3, align = c("p{5.2cm}", "p{5.8cm}", "c", "c"))
guardar_tabla(DECISIONES, "Resolución de D2.4, D2.5 y D2.6.", digits = 0,
      align = c("l", "p{10cm}", "c"))
# --- diagnostico-saltos ---
DIAG_SALTOS <- do.call(rbind, lapply(names(DIN), saltos_sistema))
SALTO_MAX_GLOBAL <- max(DIAG_SALTOS$Salto_maximo)
SIST_SALTO <- DIAG_SALTOS$Sistema[which.max(DIAG_SALTOS$Salto_maximo)]
FECHA_SALTO <- DIAG_SALTOS$Fecha_salto_maximo[which.max(DIAG_SALTOS$Salto_maximo)]
SALTO_CON_TIIE <- max(DIAG_SALTOS$Salto_maximo[DIAG_SALTOS$Con_TIIE])
SALTO_SIN_TIIE <- max(DIAG_SALTOS$Salto_maximo[!DIAG_SALTOS$Con_TIIE])
RAZON_SALTO <- SALTO_MAX_GLOBAL / stats::median(DIAG_SALTOS$Salto_mediano)
SALTOS_OK <- SALTO_SIN_TIIE < 25
# --- tabla-saltos ---
SALTOS_MOSTRAR <- DIAG_SALTOS
names(SALTOS_MOSTRAR) <- sub("^Con_TIIE$", "TIIE", names(SALTOS_MOSTRAR))
names(SALTOS_MOSTRAR) <- sub("^Salto_mediano$", "Mediano", names(SALTOS_MOSTRAR))
names(SALTOS_MOSTRAR) <- sub("^Salto_p99$", "p99", names(SALTOS_MOSTRAR))
names(SALTOS_MOSTRAR) <- sub("^Salto_maximo$", "Máximo", names(SALTOS_MOSTRAR))
names(SALTOS_MOSTRAR) <- sub("^Fecha_salto_maximo$", "Fecha máx.", names(SALTOS_MOSTRAR))
names(SALTOS_MOSTRAR) <- sub("^Saltos_mayores_10pp$", "N > 10 pp", names(SALTOS_MOSTRAR))
guardar_tabla(SALTOS_MOSTRAR, "Cambio diario del índice total por sistema: mediana, percentil 99, máximo y fecha.",
      digits = 3, cuerpo = "\\scriptsize",
      nota = "Todas las cifras de salto están en puntos porcentuales del índice total de un día al siguiente.")

# ---- Entrega a la Etapa 2.4 y al artículo 2 ----
saveRDS(list(sistemas = PLAN_RESUMEN, ordenes_var = P_SELECCIONADOS, estaticos = ESTATICOS, intervalos = BOOT_INT, bloque_usado = BLOQUE_USADO,
             cholesky = list(sigma = CHOL_SIG, evt = CHOL_EVT, sensibilidad = SENS_CHOL, d25 = D25),
             dinamicos = lapply(DIN, function(z) z[c("tci", "nodos", "p", "ventana", "n_ventanas")]),
             paneles_dinamicos = lapply(PLAN_DIN, function(z) z$d[c("Fecha", z$nodos)]),
             robustez = list(estatica = ROB_ESTATICAS, filas = ROB_FILAS, w500 = ROB_W500, perfil = PERFIL_ANCHO,
                             factor_usd = IDIO_ANCHO),
             diagnosticos = list(factor_usd_r2 = R2_IDIO, h210_componentes = H210_COMPONENTES, h23 = DIAG_H23,
                                 bloque_registro = BLOQUE_REGISTRO, calibracion = CALIBRACION, saltos = DIAG_SALTOS,
                                 estabilidad = ESTABILIDAD, umbral_tci = UMBRAL_TCI),
             resultados = list(episodios = EP_RESULTADOS, h27 = H27, h27_s1 = H27_S1, d25 = D25, d26 = D26,
                               holm = HOLM_CONECTIVIDAD, hipotesis = HIPOTESIS, decisiones = DECISIONES,
                               h210_componentes = H210_COMPONENTES)),
        here::here("data", "processed", "fase2", "etapa23.rds"))
