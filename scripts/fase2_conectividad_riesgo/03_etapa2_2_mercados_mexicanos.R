# =============================================================================
# Fase 2 | Etapa 2.2. Volatilidad y riesgo de los mercados mexicanos
#
# Para el IPC, la TIIE a 28 días y el Bono M de 7 a 10 años: diagnósticos que
# activan la tabla de decisión D2.7 (asimetría por Engle y Ng y memoria larga
# por GPH y Whittle local) antes de mirar cualquier pérdida fuera de muestra;
# comparación fuera de muestra de los dos candidatos de D2.7 con QLIKE y
# Diebold y Mariano sobre la partición de la Fase 1; ajuste del canónico de
# muestra completa; riesgo de cola histórico y retrocontrastado (GARCH-EVT,
# t sesgada y simulación histórica filtrada); regla de evaluabilidad de la
# cola (Enmienda E03); cronología de quiebres de varianza, y paneles de
# volatilidad, déficit esperado y residuos para las Etapas 2.3 y 2.4.
#
# Lo costoso (bloques fuera de muestra, bootstrap del BDS, Bai y Perron y
# Acerbi y Székely) se guarda en data/processed/fase2/etapa22/ y se reutiliza.
# =============================================================================

iniciar_fase("fase2/etapa2_2_mercados_mexicanos", CFG)
M <- CFG$fase2$mercados
num <- function(x) as.numeric(unlist(x))
FX <- unlist(CFG$fase2$nodos_fx)
ETIQ_FX <- c(MXN_USD = "MXN/USD", MXN_EUR = "MXN/EUR", MXN_GBP = "MXN/GBP", MXN_JPY = "MXN/JPY")
MERCADOS <- data.frame(Nodo = c("IPC", "TIIE", "Bono_M"), Etiqueta = c("IPC", "TIIE a 28 días", "Bono M de 7 a 10 años"),
                       Columna = c("R_IPC", "D_TIIE_pb_f2", "D_YTM_pb_f2"), Signo_perdida = c(-1, 1, 1),
                       Unidad = c("por ciento", "puntos base", "puntos base"))
NODOS <- MERCADOS$Nodo
etiqueta <- function(s) MERCADOS$Etiqueta[match(s, MERCADOS$Nodo)]
MODELOS22 <- data.frame(ID = sprintf("V%02d", 1:6),
  Familia = c("GARCH(1,1)", "GJR-GARCH(1,1)", "EGARCH(1,1)", "FIAPARCH(1,d,1)", "FIEGARCH(1,d,1)", "Desviación móvil de 22 días"),
  Motor = c("rugarch", "rugarch", "rugarch", "fEGarch", "fEGarch", "descriptivo"),
  Asimetrico = c(NA, "gamma1", "alpha1", "gamma", "kappa", NA), Signo_que_amplifica_adverso = c(NA, 1, -1, 1, -1, NA))
familia <- function(id) MODELOS22$Familia[match(id, MODELOS22$ID)]
CFG_EST <- list(corte = as.Date(CFG$fase1$corte_estimacion), fin_tiie = as.Date(CFG$fase2$fin_s1),
                inicio_muestra = as.Date("1900-01-01"), bloques = 1:83, d_lim = num(M$d_lim), d_frontera = M$d_frontera,
                forma_frontera_inf = num(M$forma_frontera)[1], forma_frontera_sup = num(M$forma_frontera)[2],
                sesgo_frontera = num(M$sesgo_frontera), solvers_rugarch = unlist(M$solvers_rugarch),
                control_ampliado = lapply(M$control_ampliado, as.numeric))
CFG_COLA <- list(niveles = num(M$cola$niveles), inicio_retro = as.Date(CFG$fase2$distribucion$inicio_retrocontraste),
                 ventana = as.integer(M$cola$ventana), paso = as.integer(M$cola$paso), fraccion_minima = M$cola$fraccion_minima)
CFG_INF <- list(alpha = M$inferencia$alpha, hac = as.integer(M$inferencia$hac), lb = as.integer(M$inferencia$lb),
                arch = as.integer(M$inferencia$arch), B_es = as.integer(M$inferencia$B_es),
                min_exc_es = as.integer(M$inferencia$min_exc_es), medio_pb = M$inferencia$medio_pb)
CFG_MEM <- list(bandw = num(M$memoria$anchos), principal = M$memoria$principal, alpha = M$memoria$alpha,
                frontera = M$memoria$frontera)
CFG_BDS <- list(B_inicial = as.integer(M$bds$B_inicial), B_final = as.integer(M$bds$B_final), radios = num(M$bds$radios),
                m = as.integer(M$bds$m), recorte = as.integer(M$bds$recorte), quemado = as.integer(M$bds$quemado),
                error_MC = M$bds$error_MC, alpha = M$bds$alpha, validos_min = M$bds$validos_min, lote = as.integer(M$bds$lote))
CFG_QUI <- list(h = M$quiebres$h, max_quiebres = as.integer(M$quiebres$max_quiebres), tol = as.integer(M$quiebres$tol),
                B_azar = as.integer(M$quiebres$B_azar), critico_k2 = M$quiebres$critico_k2)
SEMILLA <- as.integer(M$semilla)
COTA_MEDIA_E22 <- M$cota_media_rugarch          # NULL: procedimiento de la tesis
TRABAJADORES <- as.integer(Sys.getenv("FASE2_TRABAJADORES", max(1L, parallel::detectCores() - 1L)))

# La caché depende de todo lo que cambia un ajuste (incluida la cota de la media)
FIRMA_EST <- hash_e22(list(CFG_EST = CFG_EST, MODELOS = MODELOS22[c("ID", "Motor")], cota = COTA_MEDIA_E22,
  codigo = lapply(c("spec_rugarch_e22", "convertir_inicio_e22", "validar_e22", "ajustar_e22", "pronosticar_e22"),
                  function(n) deparse(get(n))),
  versiones = c(as.character(utils::packageVersion("rugarch")), as.character(utils::packageVersion("fEGarch")))))
FIRMA_EST_FE <- hash_e22(list(CFG_EST = CFG_EST, MODELOS = MODELOS22[c("ID", "Motor")],
  codigo = lapply(c("convertir_inicio_e22", "validar_e22", "pronosticar_e22"), function(n) deparse(get(n))),
  version = as.character(utils::packageVersion("fEGarch"))))
DIR_BASE22 <- here::here("data", "processed", "fase2", "etapa22")
DIR_CACHE22 <- file.path(DIR_BASE22, paste0(if (is.null(COTA_MEDIA_E22)) "tesis_" else "corregida_", substr(FIRMA_EST, 1, 12)))
DIR_CACHE22_FE <- file.path(DIR_BASE22, paste0("fegarch_", substr(FIRMA_EST_FE, 1, 12)))
CONTEXTO22 <- list(CFG_EST = CFG_EST, MODELOS22 = MODELOS22, COTA_MEDIA_E22 = COTA_MEDIA_E22, FIRMA_EST = FIRMA_EST,
                   FIRMA_EST_FE = FIRMA_EST_FE, DIR_CACHE22 = DIR_CACHE22, DIR_CACHE22_FE = DIR_CACHE22_FE,
                   CFG_BDS = CFG_BDS, CFG_INF = CFG_INF)
con_contexto <- function(jobs, funcion) lapply(jobs, function(j) c(j, list(contexto = CONTEXTO22, funcion = funcion)))

# --- Insumos --------------------------------------------------------------------------------
E20 <- readRDS(here::here("data", "processed", "fase2", "etapa20.rds"))
H1 <- ENTREGA$historia_completa
BASE <- E20$datos$base_s3
MAESTRO <- E20$calendario$maestro_h10
EPISODIOS <- E20$calendario$episodios
CAL <- calendario_oos_fase2(H1, FX, CFG_EST$corte, CFG$fase1$reestimacion_cada)$calendario
stopifnot(nrow(CAL) == 1655L, max(CAL$Bloque) == 83L)

# Las funciones de cola de la Etapa 7 reproducen el déficit esperado heredado
reproducir_f7 <- function(s) {
  o <- H1[H1$Serie == s, ]; o <- o[order(o$Fecha), ]
  mv <- cola_movil_e22(o$z); es <- esf <- rep(NA_real_, nrow(o))
  for (k in seq_along(mv$fits)) { ii <- which(mv$idx == k); if (!length(ii)) next; f <- mv$fits[[k]]
    q <- stats::quantile(f$z, 0.99, type = 8, names = FALSE)
    es[ii] <- o$mu[ii] + o$sigma[ii] * deficit_semiparametrico(0.99, f, "Superior")
    esf[ii] <- o$mu[ii] + o$sigma[ii] * mean(f$z[f$z > q]) }
  data.frame(Serie = s, Observaciones = nrow(o), `Diferencia máxima ES EVT` = max(abs(es - o$ES_sup_0.01)),
             `Diferencia máxima ES FHS` = max(abs(esf - o$ES_FHS_sup_0.01)), check.names = FALSE)
}
REPRO_F7 <- do.call(rbind, lapply(FX, reproducir_f7))
guardar_cuadro(REPRO_F7, "cuadro04_reproduccion_del_deficit_esperado_heredado", decimales = 10)
stopifnot(all(REPRO_F7[[3]] < 1e-6), all(REPRO_F7[[4]] < 1e-6))

construir_datos <- function(s) {
  i <- match(s, MERCADOS$Nodo); x <- BASE[[MERCADOS$Columna[i]]]
  ok <- is.finite(x) & BASE$Fecha >= CFG_EST$inicio_muestra
  if (s == "TIIE") ok <- ok & BASE$Fecha <= CFG_EST$fin_tiie
  d <- data.frame(Fecha = BASE$Fecha[ok], x = x[ok])
  d$L <- MERCADOS$Signo_perdida[i] * d$x; d$y <- -d$L
  d$Pasos <- BASE$Pasos_maestro[ok]; d$Multiple <- BASE$Horizonte_multiple[ok] %in% TRUE
  d$Bloque <- CAL$Bloque[match(d$Fecha, CAL$Fecha)]
  d <- d[d$Fecha <= CFG_EST$corte | d$Bloque %in% CFG_EST$bloques, , drop = FALSE]
  asegurar(!anyNA(d$Bloque[d$Fecha > CFG_EST$corte]), paste("Hay fechas fuera de muestra de", s, "fuera de la partición."))
  d$Tramo <- ifelse(d$Fecha <= CFG_EST$corte, "Estimación", "Evaluación"); rownames(d) <- NULL; d
}
DATOS <- stats::setNames(lapply(NODOS, construir_datos), NODOS)
# Serie observada completa, incluida la TIIE posterior a 2024: solo caracteriza
SERIE_OBS <- stats::setNames(lapply(NODOS, function(s) { x <- BASE[[MERCADOS$Columna[match(s, MERCADOS$Nodo)]]]
  ok <- is.finite(x) & BASE$Fecha >= CFG_EST$inicio_muestra; data.frame(Fecha = BASE$Fecha[ok], x = x[ok]) }), NODOS)
guardar_cuadro(unir(lapply(NODOS, function(s) { d <- DATOS[[s]]; ev <- d$Tramo == "Evaluación"
  data.frame(Mercado = etiqueta(s), Desde = min(d$Fecha), Hasta = max(d$Fecha), N = nrow(d), Estimacion = sum(!ev),
             Evaluacion = sum(ev), Bloques = length(unique(d$Bloque[ev])),
             Previos_al_retrocontraste = sum(ev & d$Fecha < CFG_COLA$inicio_retro), Horizonte_multiple = sum(d$Multiple),
             Ceros = sum(abs(d$x) < 1e-10), Observada_hasta = max(SERIE_OBS[[s]]$Fecha)) })),
  "cuadro05_muestras_de_los_receptores")

# Fracción de la varianza en fechas de cambio efectivo de la tasa objetivo (E02)
EV <- E20$datos$eventos_politica
fraccion_politica <- function(col, desde, hasta) {
  ok <- is.finite(BASE[[col]]) & BASE$Fecha >= desde & BASE$Fecha <= hasta
  x <- BASE[[col]][ok]; xc <- x - mean(x); en <- BASE$Fecha[ok] %in% EV$Fecha_asignada
  sum(xc[en]^2) / sum(xc^2)
}
INI_POL <- as.Date(CFG$fase2$inicio_politica)
FRACCION_TIIE <- fraccion_politica("D_TIIE_pb_f2", INI_POL, CFG_EST$fin_tiie)
POLITICA <- data.frame(Serie = c("TIIE en fecha de determinación (E02)", "TIIE en fecha del SIE", "Bono M"),
                       Fraccion = c(FRACCION_TIIE, fraccion_politica("D_TIIE_pb_SIE_v15", INI_POL, CFG_EST$fin_tiie),
                                    fraccion_politica("D_YTM_pb_f2", INI_POL, CFG_EST$fin_tiie)))
SALTOS_POLITICA <- isTRUE(FRACCION_TIIE > 0.5)

# --- Pruebas de las funciones estadísticas ----------------------------------------------------
set.seed(SEMILLA)
I_T <- rep(c(rep(0L, 30), rep(1L, 6), rep(0L, 40), 1L, 0L, 1L), 10); ct <- cc22(I_T, 0.05)
lr_log <- 2 * as.numeric(stats::logLik(stats::glm(I_T[-1] ~ I_T[-length(I_T)], family = stats::binomial())) -
  stats::logLik(stats::glm(I_T[-1] ~ 1, family = stats::binomial())))
k_t <- 20; n_t <- 1000
lr_k <- 2 * (k_t * log(k_t / n_t) + (n_t - k_t) * log(1 - k_t / n_t) - k_t * log(0.01) - (n_t - k_t) * log(0.99))
arf <- as.numeric(fracdiff::fracdiff.sim(4000, d = 0.3)$series); d_t <- gph_lw(arf, 0.6)
ic_t <- icss_k2(c(stats::rnorm(1500), 2.2 * stats::rnorm(1500))); ic_0 <- icss_k2(stats::rnorm(3000))
pit_t <- diagnostico_pit(stats::runif(2000))
p_t <- c(.001, .01, .05, .5, .95, .99, .999)
zz_t <- rugarch::rdist("sstd", 400000, mu = 0, sigma = 1, skew = 0.9, shape = 5)
PRUEBAS <- data.frame(Prueba = c("Christoffersen igual a la razón de verosimilitudes de una logística",
    "Kupiec igual a su fórmula cerrada", "GPH recupera d = 0.3 en un ARFIMA simulado",
    "Whittle local recupera d = 0.3 en el mismo ARFIMA", "ICSS con kappa2 localiza un cambio de varianza a mitad de muestra",
    "ICSS con kappa2 no detecta cambios en ruido blanco", "KS no rechaza al 1 por ciento una muestra uniforme",
    "Diebold y Mariano vale cero con pérdidas idénticas", "Cuantil de la t sesgada igual a qdist de rugarch",
    "Hill recupera alfa = 3 en una Pareto simulada", "ES de la t sesgada por integración igual al de simulación (1 por ciento)"),
  Discrepancia = c(abs(ct[["LRind"]] - lr_log), abs(cc22(c(rep(1L, k_t), rep(0L, n_t - k_t)), 0.01)[["LRuc"]] - lr_k),
    abs(d_t$d[1] - 0.3), abs(d_t$d[2] - 0.3), if (length(ic_t) == 1L) abs(ic_t - 1500) else Inf, length(ic_0),
    as.numeric(pit_t[["p_KS"]] <= 0.01), abs(dm22(rep(1, 50), rep(1, 50))[["DM"]]),
    max(abs(q_sstd(p_t, 5.5, 0.87) - rugarch::qdist("sstd", p = p_t, mu = 0, sigma = 1, skew = 0.87, shape = 5.5))),
    abs(hill(c((1 - stats::runif(20000))^(-1 / 3), -abs(stats::rnorm(100))))$Indice[1] - 3),
    abs(es_t(0.01, 5, 0.9) - mean(sort(-zz_t, decreasing = TRUE)[1:4000])) / es_t(0.01, 5, 0.9)),
  Tolerancia = c(1e-6, 1e-8, 0.1, 0.1, 60, 0, 0, 1e-12, 1e-6, 0.5, 0.03))
PRUEBAS$Cumple <- PRUEBAS$Discrepancia <= PRUEBAS$Tolerancia
guardar_cuadro(PRUEBAS, "cuadro08_pruebas_de_las_funciones_estadisticas", decimales = 6)
rm(zz_t)

# --- Descriptivos y diagnósticos que activan D2.7 ---------------------------------------------
describir <- function(z, mercado, periodo) { m <- mean(z); c2 <- mean((z - m)^2)
  data.frame(Mercado = etiqueta(mercado), Periodo = periodo, N = length(z), Media = m, DE = stats::sd(z),
    Asimetria = mean((z - m)^3) / c2^1.5, Curtosis = mean((z - m)^4) / c2^2, Minimo = min(z),
    P01 = stats::quantile(z, 0.01, names = FALSE), P99 = stats::quantile(z, 0.99, names = FALSE), Maximo = max(z),
    Ceros = mean(abs(z) < 1e-10)) }
guardar_cuadro(unir(lapply(NODOS, function(s) unir(list(
  describir(DATOS[[s]]$x[DATOS[[s]]$Tramo == "Estimación"], s, "Estimación"), describir(DATOS[[s]]$x, s, "Muestra del modelo"),
  describir(SERIE_OBS[[s]]$x, s, "Observada completa"))))), "cuadro09_10_descriptivos_del_cambio_diario")
CEROS <- unir(lapply(NODOS, function(s) { o <- SERIE_OBS[[s]]; o$Anio <- as.integer(format(o$Fecha, "%Y"))
  unir(lapply(split(o, o$Anio), function(g) data.frame(Mercado = etiqueta(s), Anio = g$Anio[1], N = nrow(g),
    Ceros = sum(abs(g$x) < 1e-10), Proporcion = mean(abs(g$x) < 1e-10),
    Uso = if (s == "TIIE" && g$Anio[1] > 2024) "Solo caracterización" else "Modelo"))) }))
guardar_cuadro(CEROS[CEROS$Mercado == etiqueta("TIIE") | CEROS$Ceros > 0, ], "cuadro11_cambios_nulos_por_anio")
guardar_cuadro(unir(lapply(NODOS, function(s) data.frame(Mercado = etiqueta(s),
  t(arch_lm_e22(DATOS[[s]]$y[DATOS[[s]]$Tramo == "Estimación"]))))), "cuadro12_arch_lm_del_cambio_diario")

REF <- list(); EN <- list(); PUENTE <- list(); MEM <- list(); VEREDICTOS <- list(); PLAN <- list()
for (s in NODOS) {
  d <- DATOS[[s]]; ye <- d$y[d$Tramo == "Estimación"]
  REF[[s]] <- cache_e22(file.path(DIR_CACHE22, "diagnosticos", paste0(s, "_V01.rds")), hash_e22(list(FIRMA_EST, s, "referencia", ye)),
                        function() ajustar_e22(ye, "V01", detalles = TRUE))
  MEM[[s]] <- transform(memoria(ye), Mercado = etiqueta(s))
  a <- REF[[s]]
  if (!isTRUE(a$ok)) { VEREDICTOS[[s]] <- data.frame(Mercado = etiqueta(s), Evaluable = FALSE); PLAN[[s]] <- character(); next }
  en <- engle_ng_e22(a$z, a$z * a$sigma); EN[[s]] <- data.frame(Mercado = etiqueta(s), t(en), check.names = FALSE)
  nativo <- rugarch::signbias(a$fit)
  filas <- c("Sign Bias", "Negative Sign Bias", "Positive Sign Bias", "Joint Effect")
  dp <- max(abs(en[c("p_signo", "p_neg", "p_pos", "p_conjunto")] - as.numeric(nativo[filas, "prob"])))
  dt <- max(abs(abs(en[c("t_signo", "t_neg", "t_pos")]) - abs(as.numeric(nativo[filas[1:3], "t-value"]))))
  dw <- abs(en[["Wald"]] - as.numeric(nativo["Joint Effect", "t-value"]))
  PUENTE[[s]] <- data.frame(Mercado = etiqueta(s), Dif_p = dp, Dif_t = dt, Dif_Wald = dw,
                            Cumple = max(dp, dt, dw / (1 + abs(en[["Wald"]]))) < 1e-6)
  asim <- en[["p_conjunto"]] < 0.05 && en[["b_neg"]] < 0
  domina <- asim && en[["p_signo"]] < 0.05 && abs(en[["t_signo"]]) > max(abs(en[["t_neg"]]), abs(en[["t_pos"]]))
  mm <- MEM[[s]]; mm <- mm[abs(mm$Exponente - CFG_MEM$principal) < 1e-10, ]
  larga <- nrow(mm) == 4L && all(mm$Significativo)
  ids <- if (larga && asim) c("V04", "V02") else if (larga) c("V05", "V01") else if (asim) c("V02", if (domina) "V03") else "V01"
  PLAN[[s]] <- ids
  VEREDICTOS[[s]] <- data.frame(Mercado = etiqueta(s), Evaluable = TRUE, Asimetria = asim, Domina_signo = domina,
    Memoria_larga = larga, Principal = ids[1], Segundo = if (length(ids) > 1) ids[2] else "Ninguno",
    Fila_D27 = if (larga && asim) "Memoria larga con asimetría" else if (larga) "Memoria larga sin asimetría" else
      if (asim) "Asimetría sin memoria larga" else "Ni asimetría ni memoria larga")
}
EN <- unir(EN); MEM <- unir(MEM); PUENTE <- unir(PUENTE); VEREDICTOS <- unir(VEREDICTOS)
guardar_cuadro(PUENTE, "cuadro13_engle_y_ng_frente_a_rugarch_signbias", decimales = 10)
guardar_cuadro(EN[c("Mercado", "b_signo", "b_neg", "b_pos", "t_signo", "t_neg", "t_pos", "Wald", "p_conjunto")],
               "cuadro14_engle_y_ng_sobre_los_residuos_de_v01")
guardar_cuadro(MEM[abs(MEM$Exponente - CFG_MEM$principal) < 1e-10,
                   c("Mercado", "Transformacion", "Estimador", "m", "d", "EE", "p_unilateral", "Significativo", "Borde")],
               "cuadro15_memoria_larga_ancho_principal")
guardar_cuadro(MEM[abs(MEM$Exponente - CFG_MEM$principal) > 1e-10,
                   c("Mercado", "Transformacion", "Exponente", "Estimador", "d", "p_unilateral", "Significativo")],
               "cuadro16_memoria_larga_otros_anchos")
guardar_cuadro(VEREDICTOS, "cuadro17_activacion_de_d2_7")

# --- Diagnósticos que no gobiernan la selección ------------------------------------------------
HILL <- unir(lapply(NODOS, function(s) transform(hill(DATOS[[s]]$L), Mercado = etiqueta(s))))
HILL <- HILL[c("Mercado", "Cola", "Fraccion", "k", "Indice", "EE", "Momentos")]
guardar_cuadro(HILL, "cuadro18_indice_de_cola_de_hill")

# BDS sobre los residuos del V01 de referencia, con bootstrap paramétrico reestimado
bds_ejecutar <- function(Bmax, mercados = NODOS) {
  jobs <- list()
  for (s in mercados) { a <- REF[[s]]; if (!isTRUE(a$ok)) next
    for (l in split(seq_len(Bmax), ceiling(seq_len(Bmax) / CFG_BDS$lote)))
      jobs[[length(jobs) + 1L]] <- list(s = s, ref = a[c("par")], n = a$n, quemado = CFG_BDS$quemado, indices = l,
        semilla = SEMILLA + 1000L * match(s, NODOS), clave = hash_e22(list(FIRMA_EST, "bds", s, l, a$par)),
        archivo = file.path(DIR_CACHE22, "bds", s, sprintf("r%04d_%04d.rds", min(l), max(l)))) }
  res <- aplicar_en_paralelo(con_contexto(jobs, "bds_lote_e22"), ejecutar_con_contexto_e22, TRABAJADORES)
  stats::setNames(lapply(NODOS, function(s) { ii <- which(vapply(jobs, function(j) j$s, "") == s)
    unlist(lapply(res[ii], function(x) if (inherits(x, "fallo_tarea")) list(list(ok = FALSE, motivo = x$mensaje)) else x),
           recursive = FALSE) }), NODOS)
}
BDS_OBS <- unir(lapply(NODOS, function(s) if (isTRUE(REF[[s]]$ok)) transform(bds_estadisticos_e22(REF[[s]]$z), Mercado = etiqueta(s))))
REP1 <- bds_ejecutar(CFG_BDS$B_inicial)
BDS <- unir(lapply(NODOS, function(s) transform(bds_resumen_e22(BDS_OBS[BDS_OBS$Mercado == etiqueta(s), ], REP1[[s]], CFG_BDS$B_inicial),
                                                 Mercado = etiqueta(s))))
if (any(BDS$Estado == "INCONCLUSO_MC")) {
  REP2 <- bds_ejecutar(CFG_BDS$B_final, NODOS[etiqueta(NODOS) %in% BDS$Mercado[BDS$Estado == "INCONCLUSO_MC"]])
  BDS <- unir(lapply(NODOS, function(s) {
    B <- if (any(BDS$Estado[BDS$Mercado == etiqueta(s)] == "INCONCLUSO_MC")) CFG_BDS$B_final else CFG_BDS$B_inicial
    transform(bds_resumen_e22(BDS_OBS[BDS_OBS$Mercado == etiqueta(s), ], if (B == CFG_BDS$B_final) REP2[[s]] else REP1[[s]], B),
              Mercado = etiqueta(s)) }))
}
guardar_cuadro(BDS_OBS[c("Mercado", "Dimension", "Radio", "Estadistico", "p_asintotico", "N")], "cuadro19_bds_observado")
guardar_cuadro(BDS[c("Mercado", setdiff(names(BDS), "Mercado"))], "cuadro20_21_bds_con_bootstrap_parametrico")
guardar_cuadro(POLITICA, "cuadro22_fraccion_de_varianza_en_cambios_de_politica")

# --- Selección fuera de muestra entre los dos candidatos de D2.7 ---------------------------------
JOBS <- unlist(lapply(NODOS, function(s) lapply(PLAN[[s]], function(id) list(s = s, id = id, d = DATOS[[s]]))), recursive = FALSE)
OOS_R <- aplicar_en_paralelo(con_contexto(JOBS, "tarea_oos_e22"), ejecutar_con_contexto_e22, TRABAJADORES)
OOS_LISTA <- list()
for (j in seq_along(JOBS)) {
  nm <- paste(JOBS[[j]]$s, JOBS[[j]]$id, sep = "_")
  if (inherits(OOS_R[[j]], "fallo_tarea")) stop("Falló la tarea fuera de muestra ", nm, ": ", OOS_R[[j]]$mensaje, call. = FALSE)
  OOS_LISTA[[nm]] <- OOS_R[[j]]
}
ESTADO_OOS <- unir(lapply(OOS_LISTA, function(o) { b <- o$bloques
  ok <- vapply(b, function(z) isTRUE(z$ok), logical(1))
  cl <- vapply(b, function(z) if (isTRUE(z$ok)) z$datos$Clase[1] else "F", character(1))
  fr <- vapply(b, function(z) if (isTRUE(z$ok)) isTRUE(z$datos$Frontera[1]) else NA, logical(1))
  data.frame(Mercado = etiqueta(o$Mercado), ID = o$ID, Familia = familia(o$ID), Bloques = length(b), Utilizables = sum(ok),
             Clase_A = sum(cl == "A"), Clase_B = sum(cl == "B"), Con_frontera = sum(fr, na.rm = TRUE), Completo = isTRUE(o$completo)) }))
guardar_cuadro(ESTADO_OOS, "cuadro23_24_estado_de_las_trayectorias_fuera_de_muestra")
DM <- unir(lapply(NODOS, function(s) { ids <- PLAN[[s]]; if (length(ids) != 2L) return(NULL)
  a <- OOS_LISTA[[paste(s, ids[1], sep = "_")]]; b <- OOS_LISTA[[paste(s, ids[2], sep = "_")]]
  completo <- isTRUE(a$completo) && isTRUE(b$completo)
  met <- c(N = NA, QLIKE_A = NA, QLIKE_B = NA, Delta = NA, DM = NA, p = NA)
  if (completo) { asegurar(identical(a$datos$Fecha, b$datos$Fecha), "QLIKE sin fechas idénticas."); met <- dm22(a$datos$QLIKE, b$datos$QLIKE) }
  data.frame(Mercado = etiqueta(s), A = ids[1], B = ids[2], Completos = completo, t(met)) }))
if (nrow(DM)) DM$p_Holm_informativo <- stats::p.adjust(DM$p, "holm")
guardar_cuadro(DM, "cuadro25_26_diebold_y_mariano_sobre_qlike")
CANON <- unir(lapply(NODOS, function(s) {
  ids <- PLAN[[s]]
  completos <- ids[vapply(ids, function(id) isTRUE(OOS_LISTA[[paste(s, id, sep = "_")]]$completo), logical(1))]
  if (!length(completos)) return(data.frame(Nodo = s, Mercado = etiqueta(s), ID = if (s == "TIIE") "V06" else NA_character_,
    Motivo = if (s == "TIIE") "Ningún candidato completa los bloques con clase utilizable: se activa D2.3" else "Ningún candidato utilizable"))
  if (length(ids) == 1L) return(data.frame(Nodo = s, Mercado = etiqueta(s), ID = ids, Motivo = "Único candidato de D2.7"))
  if (length(completos) == 1L) return(data.frame(Nodo = s, Mercado = etiqueta(s), ID = completos, Motivo = "Único candidato con los bloques completos"))
  dm <- DM[DM$Mercado == etiqueta(s), ]; sig <- is.finite(dm$p) && dm$p < CFG_INF$alpha
  corto <- ids[!ids %in% c("V04", "V05")]; corto <- if (length(corto)) corto[1] else ids[1]
  elegido <- if (sig) { if (dm$Delta < 0) ids[1] else ids[2] } else if (any(ids %in% c("V04", "V05"))) corto else "V02"
  data.frame(Nodo = s, Mercado = etiqueta(s), ID = elegido,
             Motivo = if (sig) "Menor QLIKE con Diebold y Mariano significativo al 5 por ciento" else
               "Diebold y Mariano no concluyente: se conserva la memoria corta")
}))
QL <- unir(lapply(NODOS, function(s) { ids <- PLAN[[s]]; if (length(ids) != 2L) return(NULL)
  a <- OOS_LISTA[[paste(s, ids[1], sep = "_")]]$datos; b <- OOS_LISTA[[paste(s, ids[2], sep = "_")]]$datos
  data.frame(Mercado = etiqueta(s), Comparacion = paste(ids[1], "menos", ids[2]), Fecha = a$Fecha, Suma = cumsum(a$QLIKE - b$QLIKE)) }))
if (nrow(QL)) guardar_figura(ggplot(QL, aes(Fecha, Suma)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(linewidth = 0.3, colour = "#1B3A5C") + facet_wrap(~ Mercado + Comparacion, scales = "free_y", ncol = 1) +
  labs(x = NULL, y = "Diferencia acumulada de QLIKE"), "figura01_diferencia_acumulada_de_qlike", alto = 6)

# --- Canónico de muestra completa (arranque cálido desde el último bloque) -----------------------
COMPLETOS <- list()
for (s in NODOS) { id <- CANON$ID[CANON$Nodo == s]; if (is.na(id) || id == "V06") next
  ult <- OOS_LISTA[[paste(s, id, sep = "_")]]$bloques; ult <- if (length(ult)) ult[[length(ult)]]$par else NULL
  COMPLETOS[[s]] <- cache_e22(file.path(DIR_CACHE22, "completos", paste0(s, "_", id, ".rds")),
                              hash_e22(list(FIRMA_EST, s, id, DATOS[[s]]$y, "completo")),
                              function() ajustar_e22(DATOS[[s]]$y, id, 0L, inicio = ult, detalles = TRUE, guardar_objeto = TRUE))
  if (!isTRUE(COMPLETOS[[s]]$ok)) { CANON$ID[CANON$Nodo == s] <- if (s == "TIIE") "V06" else NA_character_
    CANON$Motivo[CANON$Nodo == s] <- paste0("El ajuste de muestra completa de ", id, " no es utilizable", if (s == "TIIE") ": se activa D2.3" else "") }
}
guardar_cuadro(CANON[c("Mercado", "ID", "Motivo")], "cuadro27_modelo_canonico_por_mercado")
D23_ACTIVADA <- isTRUE(CANON$ID[CANON$Nodo == "TIIE"] == "V06")
NODOS_RIESGO <- CANON$Nodo[!is.na(CANON$ID) & CANON$ID != "V06"]
guardar_cuadro(unir(lapply(names(COMPLETOS), function(s) { a <- COMPLETOS[[s]]
  data.frame(Mercado = etiqueta(s), ID = a$id, Utilizable = isTRUE(a$ok), Clase = a$clase, Frontera_d = isTRUE(a$frontera_d),
             Frontera_nu = isTRUE(a$frontera_forma), Frontera_sesgo = isTRUE(a$frontera_sesgo), EE_validos = isTRUE(a$ee_validos),
             Intentos = nrow(a$intentos), Arranque = utils::tail(a$intentos$Arranque, 1)) })),
  "cuadro28_29_convergencia_del_ajuste_de_muestra_completa")
guardar_cuadro(unir(lapply(names(COMPLETOS), function(s) { a <- COMPLETOS[[s]]
  se <- if (length(a$se) == length(a$par)) a$se else rep(NA_real_, length(a$par))
  data.frame(Mercado = etiqueta(s), ID = a$id, Parametro = names(a$par), Estimacion = as.numeric(a$par), EE = se,
             t = as.numeric(a$par) / se) })), "cuadro30_parametros_del_canonico", decimales = NULL)
RESUMEN_CANON <- unir(lapply(names(COMPLETOS), function(s) { a <- COMPLETOS[[s]]
  pers <- if (a$id %in% c("V01", "V02", "V03")) a$persistencia else NA_real_
  data.frame(Mercado = etiqueta(s), ID = a$id, Clase = a$clase, N = a$n, LogVerosimilitud = a$ll, nu = a$forma, sesgo = a$sesgo,
             d = a$d, Persistencia = pers, Vida_media_dias = if (is.finite(pers) && pers > 0 && pers < 1) log(0.5) / log(pers) else NA_real_,
             Sigma_mediana = stats::median(a$sigma), Sigma_p95 = stats::quantile(a$sigma, 0.95, names = FALSE),
             Sigma_maxima = max(a$sigma), Fecha_maxima = DATOS[[s]]$Fecha[which.max(a$sigma)]) }))
guardar_cuadro(RESUMEN_CANON, "cuadro31_32_rasgos_economicos_del_canonico")

# Verificación de signo del término asimétrico: respuesta de la varianza a dos
# choques de igual tamaño y signo contrario filtrados con los parámetros fijos
SIGNO <- unir(lapply(names(COMPLETOS), function(s) { a <- COMPLETOS[[s]]
  ref <- MODELOS22[MODELOS22$ID == a$id, ]; v <- VEREDICTOS[VEREDICTOS$Mercado == etiqueta(s), ]
  if (is.na(ref$Asimetrico)) return(data.frame(Mercado = etiqueta(s), ID = a$id, Termino = "sin término asimétrico",
    Verificado = TRUE))
  val <- unname(a$par[[ref$Asimetrico]]); s0 <- 2 * stats::sd(a$yy)
  r <- cache_e22(file.path(DIR_CACHE22, "signo", paste0(s, "_", a$id, ".rds")), hash_e22(list(FIRMA_EST, s, a$id, a$par, "signo")),
                 function() respuesta_choque_e22(a, c(-s0, s0)))
  rel <- (r[1] - r[2]) / mean(r)
  amp_f <- if (abs(rel) < 1e-8) NA else rel > 0; amp_p <- if (abs(val) < 1e-12) NA else sign(val) * ref$Signo_que_amplifica_adverso > 0
  concuerda <- if (isTRUE(v$Asimetria)) isTRUE(amp_f) else TRUE
  data.frame(Mercado = etiqueta(s), ID = a$id, Termino = ref$Asimetrico, Valor = val, Respuesta_adverso = r[1],
             Respuesta_favorable = r[2], Amplifica_segun_parametro = amp_p, Amplifica_segun_filtro = amp_f,
             Verificado = identical(amp_f, amp_p) && concuerda) }))
guardar_cuadro(SIGNO, "cuadro33_34_verificacion_de_signo")
NIC <- unir(lapply(names(COMPLETOS), function(s) { a <- COMPLETOS[[s]]
  g <- seq(-4, 4, by = 0.5) * stats::sd(a$yy)
  r <- cache_e22(file.path(DIR_CACHE22, "signo", paste0(s, "_", a$id, "_nic.rds")), hash_e22(list(FIRMA_EST, s, a$id, a$par, g, "nic")),
                 function() respuesta_choque_e22(a, g, pasos = 1L))
  data.frame(Mercado = etiqueta(s), Choque_en_DE = g / stats::sd(a$yy), Sigma2_siguiente = r) }))
guardar_figura(ggplot(NIC, aes(Choque_en_DE, Sigma2_siguiente)) + geom_line(colour = "#1B3A5C") + geom_point(size = 0.8) +
                 facet_wrap(~ Mercado, scales = "free_y", nrow = 1) +
                 labs(x = "Choque (desviaciones estándar)", y = "Varianza del día siguiente"),
               "figura02_curva_de_impacto_de_noticias", alto = 3.4)

guardar_cuadro(unir(lapply(names(COMPLETOS), function(s) { a <- COMPLETOS[[s]]
  en <- engle_ng_e22(a$z, a$z * a$sigma); ar <- arch_lm_e22(a$z); lb <- ljung_box_e22(a$z); lb2 <- ljung_box_e22(a$z^2)
  data.frame(Mercado = etiqueta(s), ID = a$id, ARCH_LM = ar[["LM"]], p_ARCH = ar[["p"]], p_LB_z = lb[["p"]], p_LB_z2 = lb2[["p"]],
             Wald_Engle_Ng = en[["Wald"]], p_Engle_Ng = en[["p_conjunto"]]) })), "cuadro35_diagnosticos_de_los_residuos")
guardar_cuadro(unir(lapply(names(COMPLETOS), function(s) { a <- COMPLETOS[[s]]; L <- DATOS[[s]]$L; muL <- -a$mu
  unir(lapply(CFG_COLA$niveles, function(al) { q <- muL + a$sigma * qloss(1 - al, a$forma, a$sesgo)
    data.frame(Mercado = etiqueta(s), Nivel = al, t(cc22(L > q, al))) })) }))[c("Mercado", "Nivel", "n", "Excepciones",
  "Esperadas", "p_uc", "p_ind", "p_cc")], "cuadro36_cobertura_dentro_de_muestra_de_la_t_sesgada")
MULTIPLE <- unir(lapply(names(COMPLETOS), function(s) { a <- COMPLETOS[[s]]; m <- DATOS[[s]]$Multiple; z2 <- a$z^2
  tt <- if (sum(m) > 2) capturar(stats::t.test(z2[m], z2[!m]))$valor else NULL
  data.frame(Mercado = etiqueta(s), Fechas_multiples = sum(m), Pasos_medios = if (sum(m)) mean(DATOS[[s]]$Pasos[m]) else NA_real_,
             z2_multiples = if (sum(m)) mean(z2[m]) else NA_real_, z2_simples = mean(z2[!m]),
             p_Welch = if (is.list(tt) && !is.null(tt$p.value)) tt$p.value else NA_real_) }))
guardar_cuadro(MULTIPLE, "cuadro37_residuos_en_fechas_de_horizonte_multiple")
guardar_cuadro(unir(lapply(intersect(names(COMPLETOS), c("TIIE", "Bono_M")), function(s) { a <- COMPLETOS[[s]]
  c0 <- CFG_INF$medio_pb; y <- DATOS[[s]]$y; muy <- a$mu
  pr <- rugarch::pdist("sstd", q = (c0 - muy) / a$sigma, mu = 0, sigma = 1, skew = a$sesgo, shape = a$forma) -
    rugarch::pdist("sstd", q = (-c0 - muy) / a$sigma, mu = 0, sigma = 1, skew = a$sesgo, shape = a$forma)
  data.frame(Mercado = etiqueta(s), Umbral_pb = c0, Observados = sum(abs(y) < c0), Esperados_modelo = sum(pr),
             Razon = sum(abs(y) < c0) / sum(pr), Ceros_exactos = sum(abs(y) < 1e-10)) })),
  "cuadro38_masa_de_cambios_menores_a_medio_punto_base")
if (isTRUE(!is.null(COMPLETOS$TIIE) && COMPLETOS$TIIE$ok)) guardar_cuadro(local({
  a <- COMPLETOS$TIIE; d <- DATOS$TIIE; keep <- abs(d$x) > 1e-10
  b <- cache_e22(file.path(DIR_CACHE22, "sensibilidad", paste0("TIIE_", a$id, "_sin_ceros.rds")),
                 hash_e22(list(FIRMA_EST, a$id, d$y[keep], "sin ceros")),
                 function() ajustar_e22(d$y[keep], a$id, 0L, inicio = a$par, detalles = FALSE, guardar_objeto = FALSE))
  data.frame(Muestra = c("Todos los días", "Sin días de cambio nulo"), N = c(a$n, sum(keep)), Utilizable = c(TRUE, isTRUE(b$ok)),
             nu = c(a$forma, b$forma %||% NA_real_), sesgo = c(a$sesgo, b$sesgo %||% NA_real_), d = c(a$d, b$d %||% NA_real_))
}), "cuadro39_sensibilidad_de_la_tiie_a_los_dias_sin_cambio")

# --- Riesgo de cola de los receptores --------------------------------------------------------------
HISTORIA <- list(); RIESGO_HIST <- list(); RIESGO_OOS <- list()
FIRMA_RIESGO <- hash_e22(list(FIRMA_EST, PLAN, CANON$ID, CFG_COLA, CFG_INF[c("B_es", "min_exc_es")]))
for (s in NODOS) { id <- CANON$ID[CANON$Nodo == s]; if (is.na(id)) next; d <- DATOS[[s]]
  if (id == "V06") { sg <- vapply(seq_len(nrow(d)), function(i) if (i >= 22L) stats::sd(d$x[(i - 21L):i]) else NA_real_, numeric(1))
    HISTORIA[[s]] <- data.frame(Nodo = s, ID = id, Fecha = d$Fecha, x = d$x, L = d$L, muL = NA_real_, sigma = sg,
      log_sigma = ifelse(is.finite(sg) & sg > 0, log(sg), NA_real_), zL = NA_real_, Descriptivo = TRUE); next }
  RIESGO_HIST[[s]] <- cache_e22(file.path(DIR_CACHE22, "riesgo", paste0(s, "_historico.rds")), hash_e22(list(FIRMA_RIESGO, s, "hist")),
                                function() riesgo_historico(s))
  HISTORIA[[s]] <- data.frame(Nodo = s, ID = id, x = d$x, RIESGO_HIST[[s]]$datos, Descriptivo = FALSE)
  RIESGO_OOS[[s]] <- cache_e22(file.path(DIR_CACHE22, "riesgo", paste0(s, "_oos.rds")), hash_e22(list(FIRMA_RIESGO, s, "oos")),
                               function() riesgo_oos(s))
}
guardar_cuadro(unir(lapply(names(RIESGO_HIST), function(s) { r <- RIESGO_HIST[[s]]$registro
  data.frame(Mercado = etiqueta(s), Fronteras = nrow(r), Con_cuantil = sum(r$Valida_cuantil), Con_ES = sum(r$Valida_ES),
             xi_mediana = stats::median(r$xi, na.rm = TRUE), xi_min = min(r$xi, na.rm = TRUE), xi_max = max(r$xi, na.rm = TRUE),
             Fraccion_xi_positivo_significativo = mean(r$xi - 1.96 * r$EE_xi > 0, na.rm = TRUE),
             Filas_iniciales = sum(RIESGO_HIST[[s]]$datos$Ventana_cola == "inicial")) })), "cuadro40_cola_de_pareto_historica")
COMP_HIST <- unir(lapply(names(RIESGO_HIST), function(s) { h <- RIESGO_HIST[[s]]$datos
  ok <- is.finite(h$ES_EVT_1) & h$Ventana_cola == "movil"
  if (!any(ok)) return(data.frame(Mercado = etiqueta(s), Dias = 0L))
  data.frame(Mercado = etiqueta(s), Dias = sum(ok), ES_EVT_1_medio = mean(h$ES_EVT_1[ok]), ES_t_1_medio = mean(h$ES_t_1[ok]),
             ES_FHS_1_medio = mean(h$ES_FHS_1[ok]), Fraccion_EVT_mayor_t = mean(h$ES_EVT_1[ok] > h$ES_t_1[ok]),
             k_EVT_mediano = stats::median(h$k_EVT_1[ok]),
             Correlacion_logES_logsigma = stats::cor(log(h$ES_EVT_1[ok]), h$log_sigma[ok])) }))
guardar_cuadro(COMP_HIST, "cuadro41_panel_historico_de_riesgo")

# Enmienda E03: un receptor entra al sistema de riesgo solo si su cola superior
# admite déficit esperado (xi < 1) en al menos el 95 % de las fronteras de la
# ventana móvil y en todos los bloques del retrocontraste
EVALUABILIDAD <- unir(lapply(NODOS_RIESGO, function(s) {
  rh <- RIESGO_HIST[[s]]$registro; ro <- RIESGO_OOS[[s]]$registro
  hh <- HILL[HILL$Mercado == etiqueta(s) & HILL$Cola == "Adversa" & abs(HILL$Fraccion - 0.05) < 1e-9, ]
  fr <- mean(rh$Valida_ES); bl <- if (nrow(ro)) mean(ro$Valida_ES) else NA_real_
  adm <- is.finite(fr) && fr >= CFG_COLA$fraccion_minima && isTRUE(bl == 1)
  data.frame(Nodo = s, Mercado = etiqueta(s), Fronteras = nrow(rh), Fronteras_con_ES = sum(rh$Valida_ES), Fraccion_con_ES = fr,
             Bloques = nrow(ro), Bloques_con_ES = sum(ro$Valida_ES), xi_mediana = stats::median(rh$xi, na.rm = TRUE),
             Hill_adversa = if (nrow(hh)) hh$Indice[1] else NA_real_, Admitido = adm) }))
guardar_cuadro(EVALUABILIDAD[setdiff(names(EVALUABILIDAD), "Nodo")], "cuadro42_43_evaluabilidad_de_la_cola")
NODOS_COLA <- EVALUABILIDAD$Nodo[EVALUABILIDAD$Admitido]
NODOS_SIN_COLA <- setdiff(NODOS_RIESGO, NODOS_COLA)
guardar_cuadro(unir(lapply(names(RIESGO_OOS), function(s) { r <- RIESGO_OOS[[s]]$registro
  data.frame(Mercado = etiqueta(s), Bloques = nrow(r), Con_cuantil = sum(r$Valida_cuantil), Con_ES = sum(r$Valida_ES),
             Desde = min(r$Desde), Hasta = max(r$Hasta), Historia_inicial = r$Historia[1], Historia_final = utils::tail(r$Historia, 1),
             Excesos_minimos = min(r$Excesos, na.rm = TRUE), xi_mediana = stats::median(r$xi, na.rm = TRUE)) })),
  "cuadro44_45_cola_de_pareto_del_retrocontraste")

BACKTEST <- list(); AS <- list(); PIT_DIAG <- list(); COMPARACION <- list()
for (s in names(RIESGO_OOS)) { rr <- RIESGO_OOS[[s]]; d <- rr$datos
  for (met in c("EVT", "t_sesgada", "FHS")) for (al in CFG_COLA$niveles) {
    g <- d[d$Metodo == met & d$Nivel == al, ]; g <- g[order(g$Fecha), ]; completo <- nrow(g) > 0 && all(is.finite(g$VaR))
    BACKTEST[[paste(s, met, al)]] <- data.frame(Mercado = etiqueta(s), Metodo = met, Nivel = al, Completo = completo,
      t(if (completo) cc22(g$L > g$VaR, al) else cc22(rep(NA_integer_, nrow(g)), al)))
    semilla <- SEMILLA + 100L * match(s, NODOS) + 10L * match(met, c("EVT", "t_sesgada", "FHS")) + match(al, CFG_COLA$niveles)
    aa <- cache_e22(file.path(DIR_CACHE22, "riesgo", paste0(s, "_AS_", met, "_", al, ".rds")),
                    hash_e22(list(FIRMA_RIESGO, s, met, al, "AS")), function() acerbi_szekely(g, met, al, rr, semilla))
    AS[[paste(s, met, al)]] <- data.frame(Mercado = etiqueta(s), Metodo = met, Nivel = al, t(aa))
  }
  for (met in c("EVT", "t_sesgada")) { u <- rr$pit[[if (met == "EVT") "u_EVT" else "u_t"]]
    PIT_DIAG[[paste(s, met)]] <- data.frame(Mercado = etiqueta(s), Metodo = met, t(diagnostico_pit(u))) }
  for (al in CFG_COLA$niveles) { a <- d[d$Metodo == "EVT" & d$Nivel == al, ]; b <- d[d$Metodo == "t_sesgada" & d$Nivel == al, ]
    b <- b[match(a$Fecha, b$Fecha), ]; ok <- is.finite(a$ES) & is.finite(b$ES)
    COMPARACION[[paste(s, al)]] <- data.frame(Mercado = etiqueta(s), Nivel = al, Dias = sum(ok), ES_EVT_medio = mean(a$ES[ok]),
      ES_t_medio = mean(b$ES[ok]), Diferencia_media = mean(a$ES[ok] - b$ES[ok]), Diferencia_relativa = mean(a$ES[ok] / b$ES[ok] - 1),
      Fraccion_EVT_mayor = mean(a$ES[ok] > b$ES[ok])) }
}
BACKTEST <- unir(BACKTEST); AS <- unir(AS); PIT_DIAG <- unir(PIT_DIAG); COMPARACION <- unir(COMPARACION)
sistema22 <- function(m) ifelse(m %in% etiqueta(NODOS_COLA), "Riesgo", "Descriptivo (E03)")
BACKTEST$Sistema <- sistema22(BACKTEST$Mercado); AS$Sistema <- sistema22(AS$Mercado)
BACKTEST$p_cc_Holm_informativo <- stats::ave(BACKTEST$p_cc, BACKTEST$Metodo, FUN = function(p) stats::p.adjust(p, "holm"))
AS$p_Holm_informativo <- stats::ave(AS$p, AS$Metodo, FUN = function(p) stats::p.adjust(p, "holm"))
guardar_cuadro(BACKTEST[c("Mercado", "Sistema", "Metodo", "Nivel", "n", "Excepciones", "Esperadas", "p_uc", "p_ind", "p_cc",
                          "p_cc_Holm_informativo")], "cuadro46_47_kupiec_y_christoffersen_desde_2021")
guardar_cuadro(AS[c("Mercado", "Sistema", "Metodo", "Nivel", "Excepciones", "Z2", "p", "EE_MC", "p_Holm_informativo")],
               "cuadro48_acerbi_y_szekely")
guardar_cuadro(PIT_DIAG, "cuadro49_50_transformada_integral_fuera_de_muestra")
guardar_cuadro(COMPARACION, "cuadro51_es_por_valores_extremos_frente_a_t_sesgada")
hh <- do.call(rbind, lapply(Filter(function(h) !isTRUE(h$Descriptivo[1]), HISTORIA), function(h)
  data.frame(Mercado = etiqueta(h$Nodo[1]), Fecha = h$Fecha, Serie = rep(c("Volatilidad condicional", "ES al 1 % (EVT)"), each = nrow(h)),
             Valor = c(h$sigma, h$ES_EVT_1))))
guardar_figura(ggplot(hh[is.finite(hh$Valor) & hh$Valor > 0, ], aes(Fecha, Valor, colour = Serie)) + geom_line(linewidth = 0.25) +
                 scale_y_log10() + facet_wrap(~ Mercado, ncol = 1, scales = "free_y") +
                 scale_colour_manual(values = c("#345995", "#D55E00")) + labs(x = NULL, y = NULL, colour = NULL),
               "figura03_volatilidad_y_deficit_esperado", alto = 6.6)

# --- Cronología de quiebres de varianza (caracterización ex post) -----------------------------------
FX29 <- data.frame(Serie = rep(FX, each = 5L),
  Quiebre = as.Date(c("2004-03-31", "2008-08-27", "2012-08-07", "2015-07-29", "2021-03-11", "2004-04-08", "2008-02-26", "2010-11-30",
    "2015-04-28", "2021-03-18", "2004-06-01", "2008-02-26", "2010-11-24", "2015-07-29", "2021-03-11", "2004-05-19", "2007-07-19",
    "2010-07-16", "2015-08-18", "2020-07-27")))
posicion <- function(f) { p <- match(as.Date(f), MAESTRO); i <- is.na(p); if (any(i)) p[i] <- findInterval(as.numeric(as.Date(f)[i]), as.numeric(MAESTRO)); p }
coincidencias <- function(a, b) if (!length(a) || !length(b)) 0L else sum(vapply(a, function(z) any(abs(z - b) <= CFG_QUI$tol), logical(1)))
quiebres_mercado <- function(s) {
  o <- SERIE_OBS[[s]]; x <- o$x; a <- x - mean(x); n <- length(x)
  ic <- icss_k2(a); bp <- bai_perron(x)
  de <- function(pts) { cp <- c(0L, pts, n); vapply(seq_along(pts), function(j) c(stats::sd(x[(cp[j] + 1L):cp[j + 1L]]),
                                                                              stats::sd(x[(cp[j + 1L] + 1L):cp[j + 2L]])), numeric(2)) }
  tab_ic <- if (length(ic)) { dd <- de(ic); data.frame(Mercado = etiqueta(s), Metodo = "ICSS kappa2", Fecha = o$Fecha[ic],
    IC_inferior = as.Date(NA), IC_superior = as.Date(NA), DE_previa = dd[1, ], DE_posterior = dd[2, ], Razon = dd[2, ] / dd[1, ]) } else NULL
  tab_bp <- if (length(bp$puntos)) { dd <- de(bp$puntos)
    li <- suppressWarnings(as.integer(bp$ic[, 1])); ls <- suppressWarnings(as.integer(bp$ic[, ncol(bp$ic)]))
    okl <- is.finite(li) & li >= 1 & li <= n; oks <- is.finite(ls) & ls >= 1 & ls <= n
    data.frame(Mercado = etiqueta(s), Metodo = "Bai y Perron", Fecha = o$Fecha[bp$puntos],
      IC_inferior = as.Date(ifelse(okl, as.numeric(o$Fecha[pmax(1, pmin(n, li))]), NA), origin = "1970-01-01"),
      IC_superior = as.Date(ifelse(oks, as.numeric(o$Fecha[pmax(1, pmin(n, ls))]), NA), origin = "1970-01-01"),
      DE_previa = dd[1, ], DE_posterior = dd[2, ], Razon = dd[2, ] / dd[1, ]) } else NULL
  # Referencia de azar: fechas del receptor reasignadas respetando el segmento mínimo
  set.seed(SEMILLA + 500L * match(s, NODOS))
  pos_r <- posicion(o$Fecha[bp$puntos]); m <- length(bp$puntos)
  simul <- replicate(CFG_QUI$B_azar, posicion(o$Fecha[sortear_quiebres(n, m, bp$h)]), simplify = FALSE)
  referencias <- c(stats::setNames(lapply(FX, function(f) posicion(FX29$Quiebre[FX29$Serie == f])), ETIQ_FX[FX]),
                   list(`Cuatro cruces` = posicion(FX29$Quiebre)))
  cot <- unir(lapply(names(referencias), function(r) { obs <- coincidencias(pos_r, referencias[[r]])
    nul <- vapply(simul, function(p) coincidencias(p, referencias[[r]]), numeric(1))
    data.frame(Mercado = etiqueta(s), Referencia = r, Quiebres_receptor = m, Coincidencias = obs, Media_azar = mean(nul),
               P95_azar = stats::quantile(nul, 0.95, type = 1, names = FALSE), p_azar = (1 + sum(nul >= obs)) / (1 + length(nul)),
               Evento_comun = m > 0 && obs > mean(nul)) }))
  list(tabla = unir(list(tab_ic, tab_bp)), seleccion = transform(bp$seleccion, Mercado = etiqueta(s)), cotejo = cot,
       m_bic = bp$m_bic, m_lwz = bp$m_lwz, n = n, desde = min(o$Fecha), hasta = max(o$Fecha), ic_ok = bp$ic_ok)
}
# strucchange calcula el triángulo de sumas de cuadrados (orden T^2): cada
# mercado tarda de diez a veinte minutos; el resultado queda en caché.
FIRMA_QUI <- hash_e22(list(deparse(quiebres_mercado), deparse(bai_perron), deparse(icss_k2), CFG_QUI, FX29, SEMILLA))
QUIEBRES_L <- stats::setNames(lapply(NODOS, function(s) cache_e22(file.path(DIR_BASE22, "quiebres", paste0(s, ".rds")),
  hash_e22(list(FIRMA_QUI, s, SERIE_OBS[[s]])), function() quiebres_mercado(s))), NODOS)
# Validación: Bai y Perron sobre el MXN/USD devuelve las cinco fechas del Cuadro 29 de la Fase 0
VALID_BP <- cache_e22(file.path(DIR_BASE22, "quiebres", "validacion_mxn_usd.rds"), hash_e22(list(FIRMA_QUI, "validacion MXN_USD")), function() {
  ou <- H1[H1$Serie == "MXN_USD", ]; ou <- ou[order(ou$Fecha), ]; bq <- bai_perron(ou$r); fe <- ou$Fecha[bq$puntos]
  ref <- FX29$Quiebre[FX29$Serie == "MXN_USD"]
  data.frame(Serie = "MXN/USD", Quiebres_obtenidos = paste(format(fe), collapse = ", "), Quiebres_Cuadro_29 = paste(format(ref), collapse = ", "),
             m_BIC = bq$m_bic, m_LWZ = bq$m_lwz, Reproduce = length(fe) == length(ref) && all(fe == ref)) })
guardar_cuadro(VALID_BP, "cuadro53_validacion_de_bai_y_perron")
QUIEBRES <- unir(lapply(QUIEBRES_L, `[[`, "tabla"))
QUIEBRES$Episodio_declarado <- vapply(seq_len(nrow(QUIEBRES)), function(i) {
  e <- EPISODIOS[QUIEBRES$Fecha[i] >= EPISODIOS$Inicio - 30 & QUIEBRES$Fecha[i] <= EPISODIOS$Fin + 30, ]
  if (nrow(e)) paste(e$Episodio, collapse = "; ") else "" }, character(1))
guardar_cuadro(unir(lapply(NODOS, function(s) { q <- QUIEBRES_L[[s]]
  data.frame(Mercado = etiqueta(s), N = q$n, Desde = q$desde, Hasta = q$hasta, Quiebres_BIC = q$m_bic, Quiebres_LWZ = q$m_lwz,
             Quiebres_ICSS = sum(QUIEBRES$Mercado == etiqueta(s) & QUIEBRES$Metodo == "ICSS kappa2"), Intervalos = q$ic_ok) })),
  "cuadro54_resumen_de_la_cronologia_de_quiebres")
guardar_cuadro(unir(lapply(QUIEBRES_L, `[[`, "seleccion"))[c("Mercado", "m", "RSS", "BIC", "LWZ", "Elige_BIC", "Elige_LWZ")],
               "cuadro55_seleccion_del_numero_de_quiebres")
guardar_cuadro(QUIEBRES, "cuadro56_cronologia_de_quiebres_de_varianza")
guardar_cuadro(unir(lapply(QUIEBRES_L, `[[`, "cotejo")), "cuadro57_cotejo_con_la_cronologia_cambiaria")

# --- Paneles para las Etapas 2.3 y 2.4 ------------------------------------------------------------------
FXH <- E20$datos$fx_heredado
FX_AL <- list(); VALID_AL <- list()
igual_fx <- function(a, b) is.data.frame(a) && is.data.frame(b) && nrow(a) == nrow(b) &&
  identical(as.numeric(as.Date(a$Fecha)), as.numeric(as.Date(b$Fecha))) &&
  identical(as.numeric(as.Date(a$Fecha_FX)), as.numeric(as.Date(b$Fecha_FX))) &&
  isTRUE(all.equal(as.matrix(a[FX]), as.matrix(b[FX]), check.attributes = FALSE, tolerance = 0))
for (al in c("A", "B")) {
  es3 <- alinear_panel_fx(ENTREGA$riesgo$es_evt_sup_1pc, BASE$Fecha, FX, al)
  z3 <- alinear_panel_fx(ENTREGA$residuos$z, BASE$Fecha, FX, al)
  f3 <- alinear_panel_fx(ENTREGA$riesgo$es_fhs_sup_1pc, BASE$Fecha, FX, al)
  VALID_AL[[al]] <- data.frame(Alineacion = al, Reproduce_S3T_ES = igual_fx(es3, FXH[[paste0("S3T_ES_", al)]]),
    Reproduce_S1_ES = igual_fx(recortar_s1(es3, CFG_EST$fin_tiie), FXH[[paste0("S1_ES_", al)]]),
    Reproduce_S1_z = igual_fx(recortar_s1(z3, CFG_EST$fin_tiie), FXH[[paste0("S1_z_", al)]]))
  for (m in c("log_sigma", "ES")) for (sis in c("S1", "S3T")) FX_AL[[paste0(sis, "_", m, "_", al)]] <- FXH[[paste0(sis, "_", m, "_", al)]]
  FX_AL[[paste0("S1_ES_FHS_", al)]] <- recortar_s1(f3, CFG_EST$fin_tiie); FX_AL[[paste0("S3T_ES_FHS_", al)]] <- f3
  FX_AL[[paste0("S1_z_", al)]] <- FXH[[paste0("S1_z_", al)]]; FX_AL[[paste0("S3T_z_", al)]] <- z3
}
VALID_AL <- unir(VALID_AL)
guardar_cuadro(VALID_AL, "cuadro58_validacion_de_la_regla_de_alineacion")
COLUMNA <- c(log_sigma = "log_sigma", ES = "ES_EVT_1", ES_FHS = "ES_FHS_1", z = "zL")
armar_panel <- function(sistema, al, metrica) {
  sis <- E20$datos$sistemas[[paste0(sistema, "D_", al)]]
  base_met <- if (metrica == "log_ES") "ES" else metrica
  fx <- FX_AL[[paste0(sistema, "_", base_met, "_", al)]]
  rec <- if (sistema == "S1") NODOS else c("IPC", "Bono_M")
  # log sigma admite todo nodo con serie de volatilidad; los residuos exigen
  # modelo paramétrico; las medidas de cola exigen además la admisión por E03
  if (base_met == "z") rec <- intersect(rec, NODOS_RIESGO)
  if (base_met %in% c("ES", "ES_FHS")) rec <- intersect(rec, NODOS_COLA)
  m <- match(sis$Fecha, fx$Fecha)
  out <- data.frame(Fecha = sis$Fecha, Fecha_FX = sis$Fecha_FX)
  for (cc in FX) out[[cc]] <- fx[[cc]][m]
  for (s in rec) { h <- HISTORIA[[s]]; j <- match(out$Fecha, h$Fecha)
    out[[s]] <- h[[COLUMNA[[base_met]]]][j]
    if ("Ventana_cola" %in% names(h)) out[[paste0("Ventana_cola_", s)]] <- h$Ventana_cola[j] }
  if (metrica == "log_ES") for (cc in c(FX, rec)) out[[cc]] <- ifelse(is.finite(out[[cc]]) & out[[cc]] > 0, log(out[[cc]]), NA_real_)
  out$Horizonte_multiple <- sis$Horizonte_multiple; out$Horizonte_multiple_FX <- sis$Horizonte_multiple_FX
  vals <- as.matrix(out[c(FX, rec)]); comp <- rowSums(!is.finite(vals)) == 0
  if (base_met %in% c("ES", "ES_FHS") && metrica != "log_ES") comp <- comp & rowSums(vals <= 0, na.rm = TRUE) == 0
  out$Fila_completa <- comp
  list(panel = out, auditoria = data.frame(Panel = paste(sistema, metrica, al, sep = "_"), Nodos = length(FX) + length(rec),
       Filas = nrow(out), Fechas_FX_coinciden = !anyNA(m) && identical(as.numeric(fx$Fecha_FX[m]), as.numeric(sis$Fecha_FX)),
       Completas = sum(comp), Desde = min(out$Fecha), Hasta = max(out$Fecha)))
}
PANELES <- list(); AUD_PANEL <- list()
for (sistema in c("S1", "S3T")) for (al in c("A", "B")) for (met in c("log_sigma", "ES", "log_ES", "ES_FHS", "z")) {
  p <- armar_panel(sistema, al, met); nm <- paste(sistema, met, al, sep = "_"); PANELES[[nm]] <- p$panel; AUD_PANEL[[nm]] <- p$auditoria }
AUD_PANEL <- unir(AUD_PANEL)
guardar_cuadro(AUD_PANEL, "cuadro59_60_inventario_de_los_paneles")

# --- Lectura económica: picos de volatilidad del canónico ------------------------------------------------
guardar_cuadro(unir(lapply(names(HISTORIA), function(s) { h <- HISTORIA[[s]]; sg <- h$sigma; ok <- is.finite(sg) & sg > 0
  med <- stats::median(sg[ok]); i <- utils::head(order(sg, decreasing = TRUE), 3)
  data.frame(Mercado = etiqueta(s), ID = h$ID[1], Sigma_mediana = med, Sigma_maxima = max(sg[ok]), Razon_maxima = max(sg[ok]) / med,
             Dias_10_veces = sum(sg[ok] > 10 * med), Dias_50_veces = sum(sg[ok] > 50 * med),
             Fechas_de_los_tres_picos = paste(format(h$Fecha[i]), collapse = "; ")) })), "cuadro62_picos_de_volatilidad_del_canonico")

saveRDS(list(paneles = PANELES, historia = HISTORIA,
             decision = list(D2_7 = VEREDICTOS, plan = PLAN, diebold_mariano = DM, canonicos = CANON, D2_3_activada = D23_ACTIVADA,
                             nodos_riesgo = NODOS_RIESGO, evaluabilidad_cola = EVALUABILIDAD, nodos_con_cola = NODOS_COLA,
                             nodos_sin_cola = NODOS_SIN_COLA, saltos_politica = SALTOS_POLITICA, fraccion_tiie = FRACCION_TIIE,
                             varianza_en_politica = POLITICA),
             completos = lapply(COMPLETOS, function(a) a[c("id", "par", "se", "sigma", "mu", "z", "centro", "ll", "forma", "sesgo", "d",
                                                          "clase", "persistencia", "n")]),
             cota_media = COTA_MEDIA_E22),
        here::here("data", "processed", "fase2", "etapa22.rds"))
