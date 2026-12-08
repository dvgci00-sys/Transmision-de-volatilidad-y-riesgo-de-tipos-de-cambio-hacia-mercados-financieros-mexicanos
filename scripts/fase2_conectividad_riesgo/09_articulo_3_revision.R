# =============================================================================
# Fase 2 | Artículo 3: cálculos adicionales pedidos en el dictamen de la revista
#
# Revisión de diciembre de 2026 de "Riesgo de cola condicional entre tipos de
# cambio y los mercados financieros mexicanos" (EconoQuantum). No reestima los
# filtros ni ninguna etapa: reconstruye las matrices de la Etapa 2.4 con los
# paneles de las Etapas 2.0 y 2.2 y comprueba que reproducen sus estimaciones
# antes de usarlas.
#
#   1. Escenario fijo del emisor (dictaminador 1, punto 1). Los ΔCoVaR de los
#      cuantiles 0.95 y 0.99 del receptor se evalúan con el mismo escenario del
#      emisor (su percentil 99 frente a su mediana), de modo que la comparación
#      solo cambia el cuantil del receptor. Como ΔCoVaR = beta (q_s - q_0.50),
#      basta la pendiente de cada cuantil y la distancia del emisor.
#   2. Filtrado separado (punto 2). Dos variantes en 0.99 con los controles de
#      la principal: solo el emisor filtrado (emisor estandarizado y pérdida del
#      receptor) y solo el receptor filtrado (pérdida del emisor y receptor
#      estandarizado). Las diferencias del ΔCoVaR normalizado respecto de las
#      pérdidas llevan intervalos de un remuestreo de bloques móviles pareado:
#      las cuatro matrices comparten filas y cada réplica usa los mismos índices
#      en las cuatro, con las semillas de la Etapa 2.4. La longitud de bloque
#      sale de la rejilla y la salvaguarda de centrado registradas (E05.1): la
#      menor que cumplen las cuatro variantes; si ninguna la cumple, se usan
#      bloques de 250 y los intervalos se rotulan como descriptivos.
#   3. Conectividad cuantílica con la matriz no centrada (M) y la centrada (S)
#      (punto 3): sistemas estáticos y las mismas ventanas móviles de la Etapa
#      2.4 (250 observaciones con paso de 5), con los mismos coeficientes en
#      cada comparación, y lo que los cuatro cruces aportan por separado al
#      IPC, al Bono M y a la TIIE. Sensibilidad con la configuración de
#      Chatziantoniou, Gabauer y Stenfors (2021): ventanas de 200 y horizonte
#      de 20 observaciones.
#   4. Figuras 1 y 2 del artículo revisado, al ancho de la caja de texto.
#
# Uso, desde la raíz del proyecto y con la Fase 2 ya ejecutada:
#   source("R/utilidades.R", encoding = "UTF-8"); cargar_proyecto(); CFG <- leer_config()
#   source("scripts/fase2_conectividad_riesgo/09_articulo_3_revision.R", encoding = "UTF-8")
# Con Sys.setenv(ARTICULO3_PRUEBA = "1") antes de correrlo, el remuestreo usa
# 49 réplicas y dos longitudes: sirve para probar el script en unos minutos y
# sus cifras no son las del artículo. El remuestreo usa FASE2_TRABAJADORES
# procesos (por omisión, núcleos menos uno). Lo costoso queda en caché en
# data/processed/fase2/articulo3_revision/, de modo que una segunda corrida
# tarda poco. Los cuadros se guardan en output/fase2/articulo_3/ con el
# prefijo revision_ y no sustituyen a los que arma 07_articulo_3.R.
# =============================================================================

iniciar_fase("fase2/articulo_3", CFG)
inicio_r3 <- Sys.time()
PRUEBA <- identical(Sys.getenv("ARTICULO3_PRUEBA"), "1")
TRABAJADORES <- as.integer(Sys.getenv("FASE2_TRABAJADORES", max(1L, parallel::detectCores() - 1L)))
E20 <- readRDS(here::here("data", "processed", "fase2", "etapa20.rds"))
E22 <- readRDS(here::here("data", "processed", "fase2", "etapa22.rds"))
E24 <- readRDS(here::here("data", "processed", "fase2", "etapa24.rds"))
DIR_R3 <- here::here("data", "processed", "fase2", "articulo3_revision")
if (PRUEBA) message("Modo de prueba: 49 réplicas y bloques de 60 y 250. Las cifras no son las del artículo.")

FX <- unlist(CFG$fase2$nodos_fx)
MX3 <- c("IPC", "TIIE", "Bono_M")
NODOS <- c(FX, MX3)                                   # orden de la Etapa 2.4
MX <- c("IPC", "Bono_M", "TIIE")                      # orden de las tablas del artículo
SIGNO_PERDIDA <- c(MXN_USD = 1, MXN_EUR = 1, MXN_GBP = 1, MXN_JPY = 1, IPC = -1, TIIE = 1, Bono_M = 1)
ETQ <- c(MXN_USD = "MXN/USD", MXN_EUR = "MXN/EUR", MXN_GBP = "MXN/GBP", MXN_JPY = "MXN/JPY",
         IPC = "IPC", TIIE = "TIIE", Bono_M = "Bono M")
fp <- function(x, d = 4L) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "NE")
CFG24 <- list(
  h = 10L, nivel = 0.95, minimo_filas_rq = 500L, tolerancia_residuo = 1e-7,
  taus_qvar = c(0.95, 0.50, 0.05), ventana_qvar = 250L, paso_qvar = 5L,
  bloques = if (PRUEBA) c(60L, 250L) else c(18L, 60L, 120L, 250L),
  B = if (PRUEBA) 49L else 500L,
  minimo_replicas = if (PRUEBA) 40L else 450L,
  tolerancia_relativa = 0.025, franja_centrado = c(0.25, 0.75),
  semilla = as.integer(E20$protocolo$semillas$bootstrap)
)
asegurar(identical(CFG24$semilla, 20260915L), "La semilla de remuestreo no es la de la Etapa 2.4.")
cifras <- list()
cifra <- function(bloque, descripcion, valor) cifras[[length(cifras) + 1L]] <<-
  data.frame(Bloque = bloque, Cifra = descripcion, Valor = as.character(valor), check.names = FALSE)
rango <- function(x, d = 3) paste(formatC(range(x, na.rm = TRUE), format = "f", digits = d), collapse = " a ")
f4 <- function(x) formatC(x, format = "f", digits = 4)

# --- Matrices de la Etapa 2.4 ------------------------------------------------------------------------
D_A <- preparar_panel_e24(E20$datos$sistemas$S1D_A, NODOS)
L_A <- a_perdida_e24(D_A, NODOS)
SIG_A <- preparar_panel_e24(E22$paneles$S1_log_sigma_A, NODOS)
Z_A <- preparar_panel_e24(E22$paneles$S1_z_A, NODOS)          # ya orientado a pérdida
PANEL_VIX <- E20$datos$base_s1
VIX_A <- data.frame(Fecha = normalizar_fecha(PANEL_VIX$Fecha),
                    log_VIX = if ("Log_VIX" %in% names(PANEL_VIX)) as.numeric(PANEL_VIX$Log_VIX) else
                      log(as.numeric(PANEL_VIX$VIX)))
VIX_A <- VIX_A[is.finite(VIX_A$log_VIX), , drop = FALSE]
VIX_A <- VIX_A[order(VIX_A$Fecha), , drop = FALSE]
ESTADO_BONO <- data.frame(Fecha = L_A$Fecha, estado_dy_bono = L_A$Bono_M)
FECHAS_COMUN <- Reduce(intersect, list(as.character(L_A$Fecha), as.character(Z_A$Fecha),
                                       as.character(SIG_A$Fecha), as.character(VIX_A$Fecha),
                                       as.character(ESTADO_BONO$Fecha)))
FECHAS_COMUN <- normalizar_fecha(sort(FECHAS_COMUN))
M_L <- construir_maestro_e24(L_A, SIG_A, VIX_A, contemporaneo = FALSE,
                             ESTADO_BONO = ESTADO_BONO, fechas = FECHAS_COMUN)
M_Z <- construir_maestro_e24(Z_A, SIG_A, VIX_A, contemporaneo = FALSE,
                             ESTADO_BONO = ESTADO_BONO, fechas = FECHAS_COMUN)
asegurar(nrow(M_L) == nrow(M_Z) && identical(M_L$Fecha, M_Z$Fecha) && identical(M_L$Fecha_x, M_Z$Fecha_x),
         "Las matrices de pérdidas y de residuos no comparten filas.")
CONTROLES <- c(paste0("s_", NODOS), "v_VIX", "estado_dy_bono")
asegurar(all(vapply(CONTROLES, function(cn) isTRUE(all.equal(M_L[[cn]], M_Z[[cn]])), logical(1))),
         "Los controles de las matrices de pérdidas y de residuos no coinciden.")
COL_X <- paste0("x_", NODOS)
COL_Y <- paste0("y_", NODOS)
M_E <- M_L; M_E[COL_X] <- M_Z[COL_X]                 # solo el emisor filtrado
M_R <- M_L; M_R[COL_Y] <- M_Z[COL_Y]                 # solo el receptor filtrado
MATRICES <- list(W01 = M_L, W03 = M_Z, SE = M_E, SR = M_R)
NOMBRE_VARIANTE <- c(W01 = "Pérdidas", W03 = "Emisor y receptor filtrados",
                     SE = "Solo el emisor filtrado", SR = "Solo el receptor filtrado")
PARES <- expand.grid(Fuente = FX, Receptor = MX3, stringsAsFactors = FALSE)
ORDEN <- expand.grid(Fuente = FX, Receptor = MX, stringsAsFactors = FALSE)

# Comprobación: las matrices reconstruidas reproducen los ΔCoVaR de la Etapa 2.4.
CEL <- E24$CELDAS
dif_reconstruccion <- function(M, panel, variante, tau) {
  ref <- CEL[CEL$Panel == panel & CEL$Variante == variante & abs(CEL$Tau - tau) < 1e-9 &
               CEL$Fuente %in% FX & CEL$Receptor %in% MX3, , drop = FALSE]
  if (!nrow(ref)) return(NA_real_)
  est <- vapply(seq_len(nrow(ref)), function(k)
    covar_par_e24(M, ref$Fuente[k], ref$Receptor[k], tau, variante)$delta, numeric(1))
  max(abs(est - ref$Delta))
}
DIF_REC <- c(W01_099 = dif_reconstruccion(M_L, "L", "W01", 0.99),
             W01_095 = dif_reconstruccion(M_L, "L", "W01", 0.95),
             W03_099 = dif_reconstruccion(M_Z, "Z", "W03", 0.99),
             W03_095 = dif_reconstruccion(M_Z, "Z", "W03", 0.95))
print(DIF_REC)
asegurar(all(is.finite(DIF_REC)) && max(DIF_REC) < 1e-6, paste0(
  "Las matrices reconstruidas no reproducen los ΔCoVaR de la Etapa 2.4 (diferencia máxima ",
  formatC(max(DIF_REC), format = "g"), "). Revise que etapa24.rds sea de la misma corrida."))
cifra("Comprobación", "Diferencia máxima con los ΔCoVaR de la Etapa 2.4", formatC(max(DIF_REC), format = "g"))

# --- 1. Escenario fijo del emisor -----------------------------------------------------------------------
escenario_fijo <- function(M, f, m, variante) {
  z99 <- covar_par_e24(M, f, m, 0.99, variante)
  z95 <- covar_par_e24(M, f, m, 0.95, variante)
  est <- estados_de_e24(f, m, variante)
  d <- data.frame(y = M[[paste0("y_", m)]], x = M[[paste0("x_", f)]])
  if (length(est)) d <- cbind(d, M[est])
  d <- d[stats::complete.cases(d), , drop = FALSE]               # la muestra de covar_par_e24
  q <- stats::quantile(d$x, c(0.99, 0.95, 0.50), type = 6, names = FALSE)
  data.frame(Cruce = ETQ[[f]], Receptor = ETQ[[m]], Variante = variante,
             Datos = if (variante == "W03") "Residuos" else "Pérdidas",
             Delta_099 = z99$delta, Delta_095_escenario_099 = z95$beta * (q[1L] - q[3L]),
             Delta_095_escenario_095 = z95$delta, Delta_099_escenario_095 = z99$beta * (q[2L] - q[3L]),
             Beta_099 = z99$beta, Beta_095 = z95$beta,
             Distancia_099 = q[1L] - q[3L], Distancia_095 = q[2L] - q[3L],
             CoVaR_mediano_099 = z99$covar_med, CoVaR_mediano_095 = z95$covar_med,
             stringsAsFactors = FALSE)
}
ESC <- rbind(
  do.call(rbind, lapply(seq_len(nrow(ORDEN)), function(k)
    escenario_fijo(M_L, ORDEN$Fuente[k], ORDEN$Receptor[k], "W01"))),
  do.call(rbind, lapply(seq_len(nrow(ORDEN)), function(k)
    escenario_fijo(M_Z, ORDEN$Fuente[k], ORDEN$Receptor[k], "W03"))))
asegurar(max(abs(ESC$Delta_099 - ESC$Beta_099 * ESC$Distancia_099)) < 1e-10,
         "El ΔCoVaR en 0.99 no coincide con la pendiente por la distancia del emisor.")
guardar_cuadro(ESC, "revision_escenario_fijo", decimales = 4)
E1 <- ESC[ESC$Variante == "W01", ]
for (m in c("IPC", "Bono M", "TIIE")) {
  z <- E1[E1$Receptor == m, ]
  cifra("Escenario fijo", paste0("ΔCoVaR en 0.99, ", m, " (mínimo a máximo)"), rango(z$Delta_099))
  cifra("Escenario fijo", paste0("ΔCoVaR en 0.95 con el emisor en su percentil 99, ", m, " (mínimo a máximo)"),
        rango(z$Delta_095_escenario_099))
  cifra("Escenario fijo", paste0("ΔCoVaR en 0.95 con el emisor en su percentil 95, ", m, " (mínimo a máximo)"),
        rango(z$Delta_095_escenario_095))
  cifra("Escenario fijo", paste0("Razón 0.95 (escenario 99) entre 0.99, ", m, " (mínimo a máximo)"),
        rango(z$Delta_095_escenario_099 / z$Delta_099, 2))
  if (m != "TIIE") cifra("Escenario fijo", paste0("Aumento del cuantil 0.95 respecto de su nivel mediano, ", m,
                                                  " (%, mínimo a máximo)"),
                         rango(100 * z$Delta_095_escenario_099 / z$CoVaR_mediano_095, 1))
}
cifra("Escenario fijo", "Distancia del emisor, percentil 99 entre percentil 95 (mínimo a máximo entre cruces)",
      rango(E1$Distancia_099 / E1$Distancia_095, 2))

# --- 3. Conectividad cuantílica con las matrices M y S (va antes que el remuestreo, que es lo más lento) ---
direccional <- function(th) {
  desde <- rowSums(th) - diag(th)
  hacia <- colSums(th) - diag(th)
  c(TCI = sum(th[row(th) != col(th)]) / nrow(th),
    Hacia_IPC = sum(th["IPC", FX]), Hacia_Bono_M = sum(th["Bono_M", FX]), Hacia_TIIE = sum(th["TIIE", FX]),
    NET_FX = sum((hacia - desde)[FX]))
}
estatico_MS <- function(lista, muestra, configuracion) do.call(rbind, lapply(names(lista), function(nm) {
  z <- lista[[nm]]
  rbind(data.frame(Configuracion = configuracion, Muestra = muestra, Cuantil = as.numeric(nm), Matriz = "M",
                   t(direccional(z$theta)), Media_residual_max = max(abs(z$media_residual))),
        data.frame(Configuracion = configuracion, Muestra = muestra, Cuantil = as.numeric(nm), Matriz = "S",
                   t(direccional(z$theta_centrada)), Media_residual_max = max(abs(z$media_residual))))
}))
P_QVAR <- as.integer(E24$QVAR_EST[["0.95"]]$p)
QVAR_H20 <- lapply(CFG24$taus_qvar, function(tau) qvar_estatico_e24(L_A, NODOS, P_QVAR, tau, h = 20L))
names(QVAR_H20) <- fp(CFG24$taus_qvar, 2)
EST <- rbind(estatico_MS(E24$QVAR_EST, "2003-2024", "Principal (H = 10)"),
             estatico_MS(E24$QVAR_EST_S3, "2003-2026", "Principal (H = 10)"),
             estatico_MS(QVAR_H20, "2003-2024", "Chatziantoniou et al. (H = 20)"))
EST$TCI_ajustado <- EST$TCI * length(NODOS) / (length(NODOS) - 1L)   # TCI / (k - 1), como en esa referencia
TT <- E24$TCI_TODOS
dif_tci <- vapply(seq_len(nrow(TT)), function(i) {
  muestra <- if (TT$Sistema[i] == "S1") "2003-2024" else "2003-2026"
  e <- EST[EST$Configuracion == "Principal (H = 10)" & EST$Muestra == muestra & abs(EST$Cuantil - TT$Tau[i]) < 1e-9, ]
  max(abs(e$TCI[e$Matriz == "M"] - TT$TCI[i]), abs(e$TCI[e$Matriz == "S"] - TT$TCI_centrada[i]))
}, numeric(1))
asegurar(all(is.finite(dif_tci)) && max(dif_tci) < 1e-6,
         "Los índices estáticos no reproducen los de la Etapa 2.4.")
guardar_cuadro(EST, "revision_conectividad_estatica", decimales = 3)

movil_MS <- function(W, h, paso, configuracion) {
  x <- as.matrix(L_A[NODOS]); n <- nrow(x)
  fin_todas <- W:n
  fin <- sort(unique(c(fin_todas[seq(1L, length(fin_todas), by = paso)], n)))
  filas <- list()
  for (tau in CFG24$taus_qvar) {
    message(sprintf("QVAR móvil (%s), cuantil %.2f: %d ventanas | %s", configuracion, tau, length(fin),
                    format(Sys.time(), "%H:%M")))
    for (k in seq_along(fin)) {
      idx <- (fin[k] - W + 1L):fin[k]
      aj <- tryCatch(ajustar_qvar_e24(x[idx, , drop = FALSE], P_QVAR, tau), error = function(e) NULL)
      if (is.null(aj)) next
      ajc <- aj; ajc$Sigma <- aj$Sigma_centrada          # mismos coeficientes, matriz centrada
      thM <- tryCatch(gfevd_manual_e24(aj, h), error = function(e) NULL)
      thS <- tryCatch(gfevd_manual_e24(ajc, h), error = function(e) NULL)
      if (is.null(thM) || is.null(thS)) next
      filas[[length(filas) + 1L]] <- rbind(
        data.frame(Fecha = L_A$Fecha[fin[k]], Cuantil = tau, Matriz = "M", t(direccional(thM))),
        data.frame(Fecha = L_A$Fecha[fin[k]], Cuantil = tau, Matriz = "S", t(direccional(thS))))
    }
  }
  z <- do.call(rbind, filas)
  z$Configuracion <- configuracion
  z$Ventana <- W
  z$Horizonte <- h
  z
}
FIRMA_QVAR <- hash_e22(list(hash_e22(L_A), P_QVAR, CFG24$taus_qvar,
                            readLines(here::here("R", "fase2_cola.R"), encoding = "UTF-8"), deparse(movil_MS),
                            deparse(direccional)))
MOVIL <- cache_obj(file.path(DIR_R3, "qvar_movil_W250_h10.rds"),
                   hash_e22(list(FIRMA_QVAR, 250L, 10L, CFG24$paso_qvar)),
                   function() movil_MS(250L, 10L, CFG24$paso_qvar, "Principal (W = 250, H = 10)"))
MOVIL_CGS <- cache_obj(file.path(DIR_R3, "qvar_movil_W200_h20.rds"),
                       hash_e22(list(FIRMA_QVAR, 200L, 20L, CFG24$paso_qvar)),
                       function() movil_MS(200L, 20L, CFG24$paso_qvar, "Chatziantoniou et al. (W = 200, H = 20)"))
# Comprobación: con la matriz M se reproducen los índices móviles de la Etapa 2.4 (mismas ventanas).
QM24 <- E24$QVAR_MOV[is.finite(E24$QVAR_MOV$TCI), ]
CHK_MOV <- merge(MOVIL[MOVIL$Matriz == "M", c("Fecha", "Cuantil", "TCI")],
                 data.frame(Fecha = QM24$Fecha, Cuantil = QM24$Tau, TCI_24 = QM24$TCI), by = c("Fecha", "Cuantil"))
DIF_MOV <- if (nrow(CHK_MOV)) max(abs(CHK_MOV$TCI - CHK_MOV$TCI_24)) else NA_real_
asegurar(nrow(CHK_MOV) == nrow(QM24) && is.finite(DIF_MOV) && DIF_MOV < 1e-6, paste0(
  "Las ventanas móviles no reproducen las de la Etapa 2.4 (", nrow(CHK_MOV), " de ", nrow(QM24),
  " ventanas; diferencia máxima ", formatC(DIF_MOV, format = "g"), ")."))
cifra("Comprobación", "Ventanas móviles por cuantil y diferencia máxima con la Etapa 2.4 (matriz M)",
      paste(nrow(CHK_MOV) / length(CFG24$taus_qvar), formatC(DIF_MOV, format = "g")))
guardar_cuadro(MOVIL, "revision_conectividad_movil", decimales = 4)

MEDIDAS <- c("TCI", "Hacia_IPC", "Hacia_Bono_M", "Hacia_TIIE")
de_cuantil <- function(z, mt, tau, me) {
  u <- z[z$Matriz == mt & abs(z$Cuantil - tau) < 1e-9, c("Fecha", me)]
  names(u)[2L] <- "v"
  u
}
brechas_movil <- function(z) do.call(rbind, lapply(c("M", "S"), function(mt) do.call(rbind, lapply(MEDIDAS, function(me) {
  w <- merge(merge(de_cuantil(z, mt, 0.95, me), de_cuantil(z, mt, 0.50, me), by = "Fecha",
                   suffixes = c("_95", "_50")), de_cuantil(z, mt, 0.05, me), by = "Fecha")
  adversa <- w$v_95 - w$v_50
  favorable <- w$v - w$v_50
  data.frame(Configuracion = z$Configuracion[1L], Matriz = mt, Medida = me, Ventanas = nrow(w),
             Nivel_095_mediana = stats::median(w$v_95), Nivel_050_mediana = stats::median(w$v_50),
             Nivel_005_mediana = stats::median(w$v),
             Brecha_adversa_mediana = stats::median(adversa), Brecha_adversa_minima = min(adversa),
             Brecha_adversa_maxima = max(adversa), Fraccion_adversa_positiva = mean(adversa > 0),
             Brecha_favorable_mediana = stats::median(favorable), Fraccion_favorable_positiva = mean(favorable > 0),
             Diferencia_entre_colas_mediana = stats::median(w$v_95 - w$v),
             stringsAsFactors = FALSE)
}))))
BRECHAS <- rbind(brechas_movil(MOVIL), brechas_movil(MOVIL_CGS))
guardar_cuadro(BRECHAS, "revision_conectividad_movil_brechas", decimales = 3)
# En la mediana las dos matrices casi coinciden: se reporta cuánto difieren.
m50 <- merge(MOVIL[MOVIL$Matriz == "M" & abs(MOVIL$Cuantil - 0.50) < 1e-9, c("Fecha", MEDIDAS)],
             MOVIL[MOVIL$Matriz == "S" & abs(MOVIL$Cuantil - 0.50) < 1e-9, c("Fecha", MEDIDAS)],
             by = "Fecha", suffixes = c("_M", "_S"))
cifra("Conectividad", "Diferencia máxima entre M y S en la mediana, ventanas móviles (pp)",
      f4(max(vapply(MEDIDAS, function(me) max(abs(m50[[paste0(me, "_M")]] - m50[[paste0(me, "_S")]])), numeric(1)))))
for (i in seq_len(nrow(EST))) if (EST$Muestra[i] == "2003-2024")
  cifra("Conectividad estática", sprintf("%s, cuantil %.2f, matriz %s: TCI; hacia IPC, Bono M y TIIE",
                                         EST$Configuracion[i], EST$Cuantil[i], EST$Matriz[i]),
        sprintf("%.2f; %.2f, %.2f, %.2f", EST$TCI[i], EST$Hacia_IPC[i], EST$Hacia_Bono_M[i], EST$Hacia_TIIE[i]))

# --- 2. Filtrado separado del emisor y del receptor ------------------------------------------------------
escala_g <- function(M) vapply(MX3, function(m) {
  q <- stats::quantile(M[[paste0("y_", m)]], c(0.95, 0.50), type = 6, names = FALSE)
  d <- q[1L] - q[2L]
  if (is.finite(d) && d > 0) d else NA_real_
}, numeric(1))
# ΔCoVaR en 0.99 normalizado por el percentil 95 menos la mediana de su propia variable dependiente
# (la escala de H2), su promedio absoluto (estadístico de la salvaguarda) y los cambios respecto de
# las pérdidas, con signo (DS) y en valor absoluto (DA).
vector_filtrado <- function(MS) {
  clave <- paste(PARES$Fuente, PARES$Receptor, sep = "__")
  G <- lapply(names(MS), function(v) {
    M <- MS[[v]]; esc <- escala_g(M)
    vapply(seq_len(nrow(PARES)), function(k)
      covar_par_e24(M, PARES$Fuente[k], PARES$Receptor[k], 0.99, if (v == "W03") "W03" else "W01")$delta /
        esc[[PARES$Receptor[k]]], numeric(1))
  })
  names(G) <- names(MS)
  out <- numeric()
  for (v in names(MS)) out <- c(out, stats::setNames(G[[v]], paste("G", v, clave, sep = "__")),
                                stats::setNames(mean(abs(G[[v]])), paste("DIAG", v, sep = "__")))
  for (v in setdiff(names(MS), "W01")) out <- c(out,
    stats::setNames(G[[v]] - G[["W01"]], paste("DS", v, clave, sep = "__")),
    stats::setNames(abs(G[[v]]) - abs(G[["W01"]]), paste("DA", v, clave, sep = "__")))
  out
}
replica_filtrado <- function(b, l, semilla) {
  set.seed(semilla + b)                                # la misma semilla por réplica que la Etapa 2.4
  idx <- indices_mbb_e24(nrow(MATRICES[[1L]]), l)
  tryCatch(vector_filtrado(lapply(MATRICES, function(M) M[idx, , drop = FALSE])), error = function(e) NULL)
}
boot_filtrado <- function(l) {
  firma <- hash_e22(list("FILTRADO_SEPARADO", lapply(MATRICES, huella_matriz_e24), PARES, CFG24$B, l,
                         CFG24$semilla, readLines(here::here("R", "fase2_cola.R"), encoding = "UTF-8"),
                         deparse(vector_filtrado)))
  cache_obj(file.path(DIR_R3, paste0("filtrado_B", CFG24$B, "_l", l, ".rds")), firma, function() {
    message(sprintf("Remuestreo pareado, bloques de %d: %d réplicas con %d procesos | %s", l, CFG24$B,
                    TRABAJADORES, format(Sys.time(), "%H:%M")))
    ids <- seq_len(CFG24$B)
    if (TRABAJADORES > 1L) {
      cl <- parallel::makePSOCKcluster(min(TRABAJADORES, CFG24$B))
      on.exit(parallel::stopCluster(cl), add = TRUE)
      parallel::clusterExport(cl, c("indices_mbb_e24", "covar_par_e24", "estados_de_e24", "rq_seguro_e24",
                                    "escala_g", "vector_filtrado", "replica_filtrado", "MATRICES", "PARES",
                                    "NODOS", "FX", "MX3", "CFG24"), envir = globalenv())
      ans <- parallel::parLapplyLB(cl, ids, replica_filtrado, l = l, semilla = CFG24$semilla)
    } else {
      ans <- lapply(ids, replica_filtrado, l = l, semilla = CFG24$semilla)
    }
    ok <- !vapply(ans, is.null, logical(1))
    R <- if (any(ok)) do.call(rbind, ans[ok]) else matrix(numeric(), 0L, 0L)
    completas <- if (nrow(R)) apply(R, 1L, function(r) all(is.finite(r))) else logical()
    list(muestras = R[completas, , drop = FALSE], utilizables = sum(completas), no_nulas = sum(ok),
         B = CFG24$B, bloque = l)
  })
}
PUNTO_F <- vector_filtrado(MATRICES)
# Comprobación: el normalizado de pérdidas y de residuos es el de H2 en la Etapa 2.4.
H25 <- E24$H25
k25 <- match(paste(PARES$Fuente, PARES$Receptor), paste(H25$Fuente, H25$Receptor))
DIF_H25 <- max(abs(c(PUNTO_F[paste("G", "W01", PARES$Fuente, PARES$Receptor, sep = "__")] - H25$Estimacion_W01[k25],
                     PUNTO_F[paste("G", "W03", PARES$Fuente, PARES$Receptor, sep = "__")] - H25$Estimacion_W03[k25])))
asegurar(is.finite(DIF_H25) && DIF_H25 < 1e-6, "El normalizado reconstruido no reproduce el de H2 en la Etapa 2.4.")
cifra("Comprobación", "Diferencia máxima con el normalizado de H2 de la Etapa 2.4", formatC(DIF_H25, format = "g"))
BOOT_F <- lapply(CFG24$bloques, boot_filtrado)
names(BOOT_F) <- as.character(CFG24$bloques)
SALV <- do.call(rbind, lapply(CFG24$bloques, function(l) {
  bo <- BOOT_F[[as.character(l)]]
  do.call(rbind, lapply(names(MATRICES), function(v) {
    clave <- paste("DIAG", v, sep = "__")
    est <- unname(PUNTO_F[clave])
    b <- if (nrow(bo$muestras)) bo$muestras[, clave] else numeric()
    ok <- is.finite(est) && abs(est) > 0 && length(b) >= CFG24$minimo_replicas
    med <- if (ok) stats::median(b) else NA_real_
    frac <- if (ok) mean(b < est) else NA_real_
    rel <- if (ok) abs(med - est) / abs(est) else NA_real_
    data.frame(Variante = NOMBRE_VARIANTE[[v]], Bloque = l, Diagnostico = est, Mediana_replicas = med,
               Desplazamiento_relativo = rel, Fraccion_debajo = frac, Replicas = length(b),
               Pasa = isTRUE(is.finite(rel) && rel <= CFG24$tolerancia_relativa &&
                               frac >= CFG24$franja_centrado[1L] && frac <= CFG24$franja_centrado[2L]),
               stringsAsFactors = FALSE)
  }))
}))
guardar_cuadro(SALV, "revision_salvaguarda_filtrado_separado", decimales = 4)
PASAN <- vapply(CFG24$bloques, function(l) all(SALV$Pasa[SALV$Bloque == l]), logical(1))
BLOQUE_F <- if (any(PASAN)) min(CFG24$bloques[PASAN]) else max(CFG24$bloques)
USO_F <- if (any(PASAN)) "Registro" else "Descriptivo"
cifra("Filtrado separado", "Longitud de bloque de los intervalos y uso", paste(BLOQUE_F, USO_F))
for (l in CFG24$bloques) {
  z <- SALV[SALV$Bloque == l, ]
  cifra("Filtrado separado", sprintf("Salvaguarda con bloques de %d: desplazamiento relativo (mínimo a máximo) y variantes que la cumplen", l),
        paste0(rango(100 * z$Desplazamiento_relativo, 1), "%; ", sum(z$Pasa), " de ", nrow(z)))
}
INT_F <- intervalos_covar_e24(PUNTO_F[grepl("^(G|DS|DA)__", names(PUNTO_F))], BOOT_F[[as.character(BLOQUE_F)]])
PARTES <- do.call(rbind, strsplit(INT_F$Metrica, "__", fixed = TRUE))
INT_F$Tipo <- PARTES[, 1L]; INT_F$Codigo <- PARTES[, 2L]; INT_F$Fuente <- PARTES[, 3L]; INT_F$Receptor <- PARTES[, 4L]
fila_int <- function(tipo, v, f, m) INT_F[INT_F$Tipo == tipo & INT_F$Codigo == v & INT_F$Fuente == f &
                                            INT_F$Receptor == m, , drop = FALSE]
FILT <- do.call(rbind, lapply(seq_len(nrow(ORDEN)), function(k) {
  f <- ORDEN$Fuente[k]; m <- ORDEN$Receptor[k]
  do.call(rbind, lapply(c("W03", "SE", "SR"), function(v) {
    g0 <- fila_int("G", "W01", f, m); g1 <- fila_int("G", v, f, m)
    da <- fila_int("DA", v, f, m); ds <- fila_int("DS", v, f, m)
    data.frame(Cruce = ETQ[[f]], Receptor = ETQ[[m]], Codigo = v, Filtrado = NOMBRE_VARIANTE[[v]],
               N_perdidas = g0$Estimacion, N_filtrado = g1$Estimacion,
               Cambio_magnitud = da$Estimacion, CM_percentil_inf = da$LI, CM_percentil_sup = da$LS,
               CM_basico_inf = da$LI_basico, CM_basico_sup = da$LS_basico,
               Cambio_con_signo = ds$Estimacion, CS_percentil_inf = ds$LI, CS_percentil_sup = ds$LS,
               CS_basico_inf = ds$LI_basico, CS_basico_sup = ds$LS_basico,
               Replicas = da$B_utilizables, Bloque = BLOQUE_F, Uso = USO_F, stringsAsFactors = FALSE)
  }))
}))
guardar_cuadro(FILT, "revision_filtrado_separado", decimales = 4)
excluye <- function(li_p, ls_p, li_b, ls_b) (li_p > 0 & li_b > 0) | (ls_p < 0 & ls_b < 0)
for (v in c("W03", "SE", "SR")) {
  z <- FILT[FILT$Codigo == v, ]
  cifra("Filtrado separado", paste0(NOMBRE_VARIANTE[[v]], ": pares con menor magnitud normalizada que en pérdidas"),
        sprintf("%d de %d (IPC %d, Bono M %d, TIIE %d)", sum(z$Cambio_magnitud < 0), nrow(z),
                sum(z$Cambio_magnitud[z$Receptor == "IPC"] < 0), sum(z$Cambio_magnitud[z$Receptor == "Bono M"] < 0),
                sum(z$Cambio_magnitud[z$Receptor == "TIIE"] < 0)))
  cifra("Filtrado separado", paste0(NOMBRE_VARIANTE[[v]], ": pares cuyo cambio de magnitud excluye el cero con ambas construcciones"),
        sum(excluye(z$CM_percentil_inf, z$CM_percentil_sup, z$CM_basico_inf, z$CM_basico_sup), na.rm = TRUE))
  for (m in c("IPC", "Bono M")) {
    zz <- z[z$Receptor == m, ]
    cifra("Filtrado separado", paste0(NOMBRE_VARIANTE[[v]], ": magnitud filtrada entre magnitud en pérdidas, ", m,
                                      " (mínimo a máximo)"), rango(abs(zz$N_filtrado) / abs(zz$N_perdidas), 2))
  }
}
# Diagnóstico: con las mismas semillas, los intervalos de pérdidas (bloques de 250) y de residuos
# (bloques de 60) deben parecerse a los de la Etapa 2.4; difieren solo si cambian las réplicas utilizables.
comparar_intervalos <- function(v, l) {
  if (!as.character(l) %in% names(BOOT_F)) return(NA_real_)
  I24 <- E24$INTERVALOS
  ref <- I24[I24$Tipo == "G" & I24$Variante == v & abs(I24$Tau - 0.99) < 1e-9 & I24$Fuente %in% FX &
               I24$Receptor %in% MX3 & I24$Bloque == l, , drop = FALSE]
  if (!nrow(ref)) return(NA_real_)
  z <- intervalos_covar_e24(PUNTO_F[paste("G", v, ref$Fuente, ref$Receptor, sep = "__")], BOOT_F[[as.character(l)]])
  max(abs(c(z$LI - ref$LI, z$LS - ref$LS)))
}
cifra("Comprobación", "Diferencia máxima con los intervalos de H2 de la Etapa 2.4 (pérdidas con 250; residuos con 60)",
      paste(formatC(tryCatch(comparar_intervalos("W01", 250L), error = function(e) NA_real_), format = "g"),
            formatC(tryCatch(comparar_intervalos("W03", 60L), error = function(e) NA_real_), format = "g"), sep = "; "))

# --- 4. Figuras del artículo revisado (6.5 pulgadas, el ancho de la caja de texto) -------------------------
tema_articulo <- function() ggplot2::theme_classic(base_size = 9) + ggplot2::theme(
  legend.position = "top", legend.title = ggplot2::element_blank(),
  legend.text = ggplot2::element_text(size = 8), legend.key.width = grid::unit(1.8, "lines"),
  legend.margin = ggplot2::margin(0, 0, 0, 0),
  strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(hjust = 0, size = 9),
  axis.title = ggplot2::element_text(size = 9), axis.text = ggplot2::element_text(size = 8, colour = "grey15"),
  panel.grid.major.y = ggplot2::element_line(colour = "grey90", linewidth = 0.25),
  plot.margin = ggplot2::margin(4, 10, 4, 4))
COLOR_CRUCE <- c("MXN/USD" = "#1A1A1A", "MXN/EUR" = "#1F6F9F", "MXN/GBP" = "#A3501E", "MXN/JPY" = "#5B7F4F")
LINEA_CRUCE <- c("MXN/USD" = "solid", "MXN/EUR" = "dashed", "MXN/GBP" = "dotdash", "MXN/JPY" = "dotted")
D1 <- E24$DIN[E24$DIN$Variante == "W01" & E24$DIN$Direccion == "FX->MX" &
                E24$DIN$Receptor %in% c("IPC", "Bono_M") & is.finite(E24$DIN$Delta),
              c("Fecha_fin_ajuste", "Fuente", "Receptor", "Delta")]
guardar_cuadro(transform(D1, Fuente = unname(ETQ[Fuente]), Receptor = unname(ETQ[Receptor])),
               "revision_covar_movil_series", decimales = 5)
D1$Cruce <- factor(unname(ETQ[D1$Fuente]), levels = unname(ETQ[FX]))
D1$Panel <- factor(ifelse(D1$Receptor == "IPC", "(a) IPC, en puntos porcentuales", "(b) Bono M, en puntos base"),
                   levels = c("(a) IPC, en puntos porcentuales", "(b) Bono M, en puntos base"))
G1 <- ggplot2::ggplot(D1, ggplot2::aes(x = Fecha_fin_ajuste, y = Delta, colour = Cruce, linetype = Cruce)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
  ggplot2::geom_line(linewidth = 0.3) +
  ggplot2::facet_wrap(~ Panel, ncol = 1, scales = "free_y") +
  ggplot2::scale_colour_manual(values = COLOR_CRUCE) +
  ggplot2::scale_linetype_manual(values = LINEA_CRUCE) +
  ggplot2::labs(x = "Fecha de cierre de la ventana", y = "ΔCoVaR en el cuantil 0.95") +
  tema_articulo()
guardar_figura(G1, "figura1_covar_movil_revision", alto = 4.6, ancho = 6.5)

PANELES <- c(TCI = "(a) Conectividad total del sistema", Hacia_IPC = "(b) De los cruces hacia el IPC",
             Hacia_Bono_M = "(c) De los cruces hacia el Bono M", Hacia_TIIE = "(d) De los cruces hacia la TIIE")
SERIES <- c("Cola adversa (0.95), matriz M", "Cola adversa (0.95), matriz S", "Mediana (0.50)")
F2 <- MOVIL[abs(MOVIL$Cuantil - 0.95) < 1e-9 | (abs(MOVIL$Cuantil - 0.50) < 1e-9 & MOVIL$Matriz == "S"), ]
F2$Serie <- factor(ifelse(abs(F2$Cuantil - 0.50) < 1e-9, SERIES[3L],
                          ifelse(F2$Matriz == "M", SERIES[1L], SERIES[2L])), levels = SERIES)
L2 <- do.call(rbind, lapply(names(PANELES), function(me)
  data.frame(Fecha = F2$Fecha, Serie = F2$Serie, Panel = PANELES[[me]], Valor = F2[[me]], stringsAsFactors = FALSE)))
L2$Panel <- factor(L2$Panel, levels = unname(PANELES))
G2 <- ggplot2::ggplot(L2, ggplot2::aes(x = Fecha, y = Valor, colour = Serie, linetype = Serie)) +
  ggplot2::geom_line(linewidth = 0.3) +
  ggplot2::facet_wrap(~ Panel, ncol = 2, scales = "free_y") +
  ggplot2::scale_colour_manual(values = stats::setNames(c("#C9802B", "#1B3A5C", "grey45"), SERIES)) +
  ggplot2::scale_linetype_manual(values = stats::setNames(c("solid", "solid", "dashed"), SERIES)) +
  ggplot2::labs(x = "Fecha de cierre de la ventana", y = "Porcentaje") +
  tema_articulo()
guardar_figura(G2, "figura2_conectividad_cuantilica_M_y_S", alto = 5.2, ancho = 6.5)

# --- Cifras del texto ------------------------------------------------------------------------------------------
CIFRAS_R3 <- do.call(rbind, cifras)
guardar_cuadro(CIFRAS_R3, "revision_cifras_del_texto", decimales = NULL)
message(sprintf("Artículo 3, revisión: listo en %.1f minutos. Bloque de los intervalos del filtrado separado: %d (%s).",
                as.numeric(difftime(Sys.time(), inicio_r3, units = "mins")), BLOQUE_F, USO_F))
print(CIFRAS_R3, right = FALSE, row.names = FALSE)
