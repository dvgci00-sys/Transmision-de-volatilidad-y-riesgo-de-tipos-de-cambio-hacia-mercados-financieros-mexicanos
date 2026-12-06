# =============================================================================
# Fase 2 | Etapa 2.1. Falsificación distribucional acotada (H2.8 y D2.2)
#
# Intenta falsar la distribución condicional heredada de la Fase 1: conserva
# las dinámicas E14 y E15, la partición y la reestimación cada 20 días, y solo
# sustituye la distribución de las innovaciones (P01, Laplace promedio
# sesgada; P02, error generalizado sesgado) frente a la t sesgada reestimada
# con el mismo motor (REF). Paso 1, muestra completa: criterio bayesiano en
# tres de cuatro series sin perder cobertura al 1 por ciento en
# depreciaciones. Paso 2, fuera de muestra: Amisano y Giacomini ponderado en
# colas y cobertura condicional, con Holm. Si una alternativa supera ambos
# pasos produce un tercer panel de riesgo, solo para robustez (D2.2).
#
# Son 1 008 ajustes de fEGarch (4 series, 3 distribuciones, muestra completa y
# 83 bloques). Cada ajuste se guarda en data/processed/fase2/etapa21/, de modo
# que una ejecución interrumpida se reanuda; FASE2_TRABAJADORES fija los
# procesos en paralelo.
# =============================================================================

iniciar_fase("fase2/etapa2_1_distribucion", CFG)
D <- CFG$fase2$distribucion
MAPA <- data.frame(Serie = names(D$especificacion), Especificacion = unlist(D$especificacion, use.names = FALSE))
MODELOS <- data.frame(Modelo = names(D$distribuciones), Distribucion = unlist(D$distribuciones, use.names = FALSE))
ALTERNATIVAS <- setdiff(MODELOS$Modelo, "REF")
ALFA <- D$alfa
AJUSTE21 <- list(drange_E14 = as.numeric(unlist(D$rango_d_E14)), drange_E15 = as.numeric(unlist(D$rango_d_E15)),
                 Prange = as.numeric(unlist(D$rango_P)), control_ampliado = lapply(D$control_ampliado, as.numeric))
TRABAJADORES <- as.integer(Sys.getenv("FASE2_TRABAJADORES", max(1L, parallel::detectCores() - 1L)))
DIR21 <- here::here("data", "processed", "fase2", "etapa21")

# --- Datos y partición ---------------------------------------------------------------------
CORTE <- as.Date(CFG$fase1$corte_estimacion)
PART <- calendario_oos_fase2(ENTREGA$historia_completa, MAPA$Serie, CORTE, CFG$fase1$reestimacion_cada)
FECHAS_COMUNES <- PART$fechas_comunes
CAL21 <- PART$calendario
H <- ENTREGA$historia_completa
DATOS21 <- lapply(stats::setNames(MAPA$Serie, MAPA$Serie), function(s) {
  g <- H[H$Serie == s & is.finite(H$r), ]
  data.frame(Fecha = FECHAS_COMUNES, r = g$r[match(FECHAS_COMUNES, g$Fecha)])
})
INICIO_RETRO <- as.Date(D$inicio_retrocontraste)

# --- Estimación (con caché) ------------------------------------------------------------------
TAREAS21 <- list()
for (s in MAPA$Serie) for (m in MODELOS$Modelo) {
  base <- list(serie = s, modelo = m, dist = MODELOS$Distribucion[MODELOS$Modelo == m],
               especificacion = MAPA$Especificacion[MAPA$Serie == s], Fecha = DATOS21[[s]]$Fecha,
               r = DATOS21[[s]]$r, ajuste = AJUSTE21, cal = CAL21, dir = file.path(DIR21, paste0(s, "_", m)))
  TAREAS21[[length(TAREAS21) + 1L]] <- c(base, list(tipo = "completo"))
  TAREAS21[[length(TAREAS21) + 1L]] <- c(base, list(tipo = "oos"))
}
# Las tareas más costosas primero (sald explora la rejilla de P; FIEGARCH es más lento)
costo <- vapply(TAREAS21, function(t) (if (t$dist == "sald") 5 else 1) * (if (t$especificacion == "E15") 2.5 else 1) *
                  (if (t$tipo == "oos") max(CAL21$Bloque) else 1.3), numeric(1))
errores <- unlist(aplicar_en_paralelo(TAREAS21[order(-costo)], ejecutar_tarea_e21, TRABAJADORES))
if (any(!is.na(errores))) stop("Fallaron tareas de la Etapa 2.1: ", paste(stats::na.omit(errores), collapse = "; "),
                               call. = FALSE)

# --- Medidas predictivas desde los ajustes guardados ------------------------------------------
evaluar <- function(it, dist) {
  if (!is.list(it) || isTRUE(it$error) || is.null(it$parametros)) return(NULL)
  tryCatch(medidas_predictivas(it$r, it$mu, it$sigma, dist, unname(it$parametros[[forma_nombre(dist)]]),
                               unname(it$parametros[["skew"]])), error = function(e) NULL)
}
FULL <- list(); OOS <- list(); PAR_OOS <- list(); RESUMEN <- list()
for (s in MAPA$Serie) for (m in MODELOS$Modelo) {
  dist <- MODELOS$Distribucion[MODELOS$Modelo == m]; dir <- file.path(DIR21, paste0(s, "_", m))
  it <- readRDS(file.path(dir, "completo.rds")); pred <- evaluar(it, dist)
  FULL[[paste(s, m, sep = "|")]] <- list(Serie = s, Modelo = m, Distribucion = dist,
    Especificacion = MAPA$Especificacion[MAPA$Serie == s], n = length(it$r), evaluable = !is.null(pred),
    convergencia = isTRUE(it$convergencia) && !isTRUE(it$error), llhood = it$llhood, bic = it$bic,
    parametros = it$parametros, pred = if (is.null(pred)) NULL else cbind(data.frame(Fecha = it$Fecha), pred))
  bloques <- lapply(seq_len(max(CAL21$Bloque)), function(b) {
    ib <- readRDS(file.path(dir, sprintf("bloque_%03d.rds", b))); pr <- evaluar(ib, dist)
    if (is.null(pr)) { pr <- as.data.frame(matrix(NA_real_, length(ib$Fecha), 11)); names(pr) <- c("r", "mu", "sigma",
      "eta", "PIT", "log_dens", "VaR_sup_005", "VaR_inf_005", "VaR_sup_01", "VaR_inf_01", "ES_sup_01"); pr$r <- ib$r }
    if (!is.null(ib$parametros)) PAR_OOS[[length(PAR_OOS) + 1L]] <<- data.frame(Serie = s, Modelo = m, Bloque = b,
      Parametro = names(ib$parametros), Valor = as.numeric(ib$parametros))
    data.frame(Serie = s, Modelo = m, Bloque = b, Fecha = ib$Fecha, pr,
               Convergencia = isTRUE(ib$convergencia) && !isTRUE(ib$error),
               Evaluable = all(is.finite(pr$log_dens)) && all(is.finite(pr$VaR_sup_01)),
               Reintento = !is.null(ib$registro) && nrow(ib$registro) > 1L)
  })
  OOS[[paste(s, m)]] <- do.call(rbind, bloques)
  b <- OOS[[paste(s, m)]][!duplicated(OOS[[paste(s, m)]]$Bloque), ]
  RESUMEN[[length(RESUMEN) + 1L]] <- data.frame(Serie = s, Modelo = m,
    `Convergencia muestra completa` = FULL[[paste(s, m, sep = "|")]]$convergencia, `Bloques` = nrow(b),
    `Bloques convergidos` = sum(b$Convergencia), `Bloques con reintento` = sum(b$Reintento), check.names = FALSE)
}
OOS <- do.call(rbind, OOS); rownames(OOS) <- NULL
PAR_OOS <- do.call(rbind, PAR_OOS)
guardar_cuadro(do.call(rbind, RESUMEN), "cuadro06_resumen_de_la_estimacion")
serie_oos <- function(s, m) { d <- OOS[OOS$Serie == s & OOS$Modelo == m, ]; d[order(d$Fecha), ] }
completo_oos <- function(s, m) all(serie_oos(s, m)$Evaluable)
convergido_oos <- function(s, m) all(serie_oos(s, m)$Convergencia)

# --- Verificaciones de las densidades y reproducción de la Fase 1 -------------------------------
guardar_cuadro(do.call(rbind, lapply(FULL, function(x) {
  ll <- if (x$evaluable) sum(x$pred$log_dens) else NA_real_
  data.frame(Serie = x$Serie, Modelo = x$Modelo, Distribucion = x$Distribucion, `LogLik del motor` = x$llhood,
             `LogLik de las densidades` = ll, Diferencia = ll - x$llhood, Cumple = isTRUE(abs(ll - x$llhood) <= 1e-6),
             check.names = FALSE)
})), "cuadro07_verosimilitud_del_motor_y_de_las_densidades", decimales = 8)
guardar_cuadro(do.call(rbind, lapply(FULL, function(x) {
  forma <- unname(x$parametros[[forma_nombre(x$Distribucion)]]); sesgo <- unname(x$parametros[["skew"]])
  v <- unname(tryCatch(verificar_distribucion(x$Distribucion, forma, sesgo), error = function(e) rep(NA_real_, 6)))
  err_es <- abs(v[5] - v[6]) / abs(v[5])
  data.frame(Serie = x$Serie, Modelo = x$Modelo, Forma = forma, Sesgo = sesgo, Masa = v[1], Media = v[2], Varianza = v[3],
             `Error del cuantil` = v[4], `Error relativo del ES` = err_es,
             Cumple = isTRUE(abs(v[1] - 1) <= 1e-5 && abs(v[2]) <= 1e-5 && abs(v[3] - 1) <= 1e-5 && v[4] <= 1e-5 &&
                               err_es <= 1e-4), check.names = FALSE)
})), "cuadro08_integridad_de_las_distribuciones", decimales = 8)

LOG_SIGMA_F1 <- ENTREGA$volatilidad$log_sigma
REPRODUCCION21 <- do.call(rbind, lapply(MAPA$Serie, function(s) {
  x <- FULL[[paste(s, "REF", sep = "|")]]
  k <- match(as.numeric(x$pred$Fecha), as.numeric(as.Date(LOG_SIGMA_F1$Fecha)))
  dif <- log(x$pred$sigma) - LOG_SIGMA_F1[[s]][k]; ok <- is.finite(dif); tras <- ok & seq_along(dif) > 250L
  data.frame(Serie = s, N = sum(ok), `Máximo total` = max(abs(dif[ok])), `Máximo tras 250` = max(abs(dif[tras])),
             Mediana = stats::median(abs(dif[ok])), Correlacion = stats::cor(log(x$pred$sigma)[ok], LOG_SIGMA_F1[[s]][k][ok]),
             Nivel = if (max(abs(dif[tras])) <= 1e-6) "Exacta" else if (max(abs(dif[tras])) <= 0.05) "Tolerable" else "No reproduce",
             check.names = FALSE)
}))
guardar_cuadro(REPRODUCCION21, "cuadro09_reproduccion_del_log_sigma_de_la_fase_1", decimales = 8)

# --- Paso 1: muestra completa ---------------------------------------------------------------------
BIC_FULL <- do.call(rbind, lapply(FULL, function(x) data.frame(Serie = x$Serie, Especificacion = x$Especificacion,
  Modelo = x$Modelo, LogLik = x$llhood, BIC = x$bic, Convergencia = x$convergencia)))
ref_bic <- BIC_FULL[BIC_FULL$Modelo == "REF", c("Serie", "BIC", "Convergencia")]
names(ref_bic) <- c("Serie", "BIC_REF", "Convergencia_REF")
BIC_FULL <- merge(BIC_FULL, ref_bic, by = "Serie", sort = FALSE)
BIC_FULL$Delta_BIC <- BIC_FULL$BIC - BIC_FULL$BIC_REF
BIC_FULL$Mejora_BIC <- BIC_FULL$Modelo != "REF" & BIC_FULL$Convergencia & BIC_FULL$Convergencia_REF & BIC_FULL$Delta_BIC < 0
BIC_FULL <- BIC_FULL[order(match(BIC_FULL$Serie, MAPA$Serie), match(BIC_FULL$Modelo, MODELOS$Modelo)), ]
guardar_cuadro(BIC_FULL[c("Serie", "Especificacion", "Modelo", "LogLik", "BIC", "Delta_BIC", "Convergencia", "Mejora_BIC")],
               "cuadro10_criterio_bayesiano_en_muestra_completa")

COB_FULL <- list(); BERK_FULL <- list()
for (x in FULL) {
  pr <- x$pred
  for (a in c(0.005, 0.01)) for (cola in c("Depreciación", "Apreciación")) {
    et <- if (a == 0.005) "005" else "01"
    exc <- if (cola == "Depreciación") pr$r > pr[[paste0("VaR_sup_", et)]] else pr$r < pr[[paste0("VaR_inf_", et)]]
    k <- lr_binomial(exc, a)
    COB_FULL[[length(COB_FULL) + 1L]] <- data.frame(Serie = x$Serie, Modelo = x$Modelo, Nivel = a, Cola = cola,
      n = length(exc), Esperados = round(a * length(exc), 1), Excesos = sum(exc), Tasa = k$Tasa, LRuc = k$LR, p = k$p)
  }
  bk <- berkowitz_lr3(pr$PIT)
  BERK_FULL[[length(BERK_FULL) + 1L]] <- data.frame(Serie = x$Serie, Modelo = x$Modelo, LR3 = bk$LR, p = bk$p,
                                                    Media = bk$Media, Rho = bk$Rho, Varianza = bk$Varianza)
}
COB_FULL <- do.call(rbind, COB_FULL); BERK_FULL <- do.call(rbind, BERK_FULL)
COB_FULL <- COB_FULL[order(match(COB_FULL$Serie, MAPA$Serie), match(COB_FULL$Modelo, MODELOS$Modelo), COB_FULL$Cola, COB_FULL$Nivel), ]
guardar_cuadro(COB_FULL, "cuadro11_kupiec_en_muestra_completa", decimales = 4)
guardar_cuadro(BERK_FULL, "cuadro12_berkowitz_en_muestra_completa", decimales = 4)

SALVAGUARDA <- do.call(rbind, lapply(MAPA$Serie, function(s) do.call(rbind, lapply(ALTERNATIVAS, function(m) {
  fila <- function(mod) COB_FULL[COB_FULL$Serie == s & COB_FULL$Modelo == mod & COB_FULL$Nivel == 0.01 &
                                   COB_FULL$Cola == "Depreciación", ]
  ref <- fila("REF"); alt <- fila(m); conv <- FULL[[paste(s, m, sep = "|")]]$convergencia
  data.frame(Serie = s, Modelo = m, `Excesos REF` = ref$Excesos, `p REF` = ref$p, `Rechaza REF` = ref$p < ALFA,
             `Excesos alternativa` = alt$Excesos, `p alternativa` = alt$p, `Rechaza alternativa` = alt$p < ALFA,
             `Convergencia alternativa` = conv,
             Perdida = (!(ref$p < ALFA) && alt$p < ALFA) || !isTRUE(conv) || !is.finite(alt$p), check.names = FALSE)
}))))
guardar_cuadro(SALVAGUARDA, "cuadro13_salvaguarda_de_cobertura_del_paso_1", decimales = 4)
GATE1 <- do.call(rbind, lapply(ALTERNATIVAS, function(m) {
  mejoras <- sum(BIC_FULL$Mejora_BIC[BIC_FULL$Modelo == m]); perdidas <- sum(SALVAGUARDA$Perdida[SALVAGUARDA$Modelo == m])
  data.frame(Modelo = m, `Mejoras del BIC` = mejoras, `BIC en 3 de 4` = mejoras >= 3L, `Pérdidas de cobertura` = perdidas,
             `Pasa el paso 1` = mejoras >= 3L && perdidas == 0L, check.names = FALSE)
}))
guardar_cuadro(GATE1, "cuadro14_compuerta_del_paso_1")

# --- Paso 2: comparación fuera de muestra ----------------------------------------------------------
AG <- do.call(rbind, lapply(MAPA$Serie, function(s) do.call(rbind, lapply(ALTERNATIVAS, function(m) {
  ref <- serie_oos(s, "REF"); alt <- serie_oos(s, m)
  if (!(completo_oos(s, "REF") && completo_oos(s, m)))
    return(data.frame(Serie = s, Modelo = m, n = nrow(alt), Diferencia_media = NA_real_, Error_HAC = NA_real_,
                      Estadistico = NA_real_, p_unilateral = 1, Evaluable = FALSE))
  w <- (2 * ref$PIT - 1)^2
  dif <- w * (alt$log_dens - ref$log_dens); se <- sqrt(nw_var_media(dif, D$rezago_hac)); est <- mean(dif) / se
  data.frame(Serie = s, Modelo = m, n = length(dif), Diferencia_media = mean(dif), Error_HAC = se, Estadistico = est,
             p_unilateral = stats::pnorm(est, lower.tail = FALSE), Evaluable = TRUE)
}))))
AG$p_Holm <- stats::p.adjust(AG$p_unilateral, method = "holm")
guardar_cuadro(AG, "cuadro15_amisano_y_giacomini_ponderado_en_colas")

cobertura_condicional <- function(desde = NULL) {
  out <- do.call(rbind, lapply(MAPA$Serie, function(s) do.call(rbind, lapply(MODELOS$Modelo, function(m) {
    d <- serie_oos(s, m); if (!is.null(desde)) d <- d[d$Fecha >= desde, ]
    if (!(nrow(d) > 1L && all(d$Evaluable)))
      return(data.frame(Serie = s, Modelo = m, n = nrow(d), Excesos = NA_integer_, Tasa = NA_real_, LRuc = NA_real_,
                        LRind = NA_real_, LRcc = NA_real_, p = 0, Evaluable = FALSE))
    exc <- d$r > d$VaR_sup_01; cc <- cc_test(exc, 0.01)
    data.frame(Serie = s, Modelo = m, n = length(exc), Excesos = sum(exc), Tasa = cc$Tasa, LRuc = cc$LRuc,
               LRind = cc$LRind, LRcc = cc$LRcc, p = cc$p, Evaluable = TRUE)
  }))))
  out$p_Holm <- stats::ave(out$p, out$Modelo, FUN = function(p) stats::p.adjust(p, method = "holm"))
  out
}
CC21 <- cobertura_condicional()
guardar_cuadro(CC21, "cuadro16_cobertura_condicional_fuera_de_muestra", decimales = 4)
guardar_cuadro(cobertura_condicional(INICIO_RETRO), "cuadro17_cobertura_condicional_desde_2021", decimales = 4)

VEREDICTOS <- do.call(rbind, lapply(seq_len(nrow(AG)), function(i) {
  s <- AG$Serie[i]; m <- AG$Modelo[i]; cc <- CC21[CC21$Serie == s & CC21$Modelo == m, ]
  conv <- convergido_oos(s, m)
  ag_fav <- isTRUE(AG$Evaluable[i]) && isTRUE(AG$Diferencia_media[i] > 0) && isTRUE(AG$p_Holm[i] < ALFA)
  cc_ok <- isTRUE(cc$Evaluable) && isTRUE(cc$p_Holm >= ALFA)
  data.frame(Serie = s, Modelo = m, `Diferencia media` = AG$Diferencia_media[i], `p Holm AG` = AG$p_Holm[i],
             `p Holm CC` = cc$p_Holm, `Convergencia fuera de muestra` = conv, `AG favorable` = ag_fav,
             `CC válida` = cc_ok, Veredicto = if (!isTRUE(AG$Evaluable[i]) || !isTRUE(cc$Evaluable)) "No evaluable" else
               if (ag_fav && cc_ok && conv) "Favorable" else "No favorable", check.names = FALSE)
}))
guardar_cuadro(VEREDICTOS, "cuadro18_veredicto_fuera_de_muestra")
DECISION21 <- do.call(rbind, lapply(ALTERNATIVAS, function(m) {
  v <- VEREDICTOS[VEREDICTOS$Modelo == m, ]; g <- GATE1[GATE1$Modelo == m, ]
  paso2 <- sum(v$Veredicto == "Favorable") >= 3L && sum(!v$`CC válida`) == 0L
  data.frame(Modelo = m, `Paso 1` = g$`Pasa el paso 1`, Favorables = sum(v$Veredicto == "Favorable"),
             `Fallas de CC` = sum(!v$`CC válida`), `Paso 2` = paso2, Compuerta = isTRUE(g$`Pasa el paso 1`) && paso2,
             check.names = FALSE)
}))
guardar_cuadro(DECISION21, "cuadro19_decision_sobre_h2_8")
candidatos <- DECISION21$Modelo[DECISION21$Compuerta]
GANADOR <- if (!length(candidatos)) NA_character_ else if (length(candidatos) == 1L) candidatos else {
  ord <- data.frame(Modelo = candidatos,
                    Favorables = vapply(candidatos, function(m) sum(VEREDICTOS$Modelo == m & VEREDICTOS$Veredicto == "Favorable"), numeric(1)),
                    AG_media = vapply(candidatos, function(m) mean(AG$Diferencia_media[AG$Modelo == m], na.rm = TRUE), numeric(1)),
                    BIC_suma = vapply(candidatos, function(m) sum(BIC_FULL$BIC[BIC_FULL$Modelo == m]), numeric(1)))
  ord$Modelo[order(-ord$Favorables, -ord$AG_media, ord$BIC_suma, ord$Modelo)][1]
}

# --- Notas posteriores al resultado (sin poder de decisión) --------------------------------------
# Holm dentro de cada alternativa en lugar de la familia de ocho contrastes
SENS_HOLM <- data.frame(Serie = AG$Serie, Modelo = AG$Modelo, `Diferencia media` = AG$Diferencia_media,
                        `p unilateral` = AG$p_unilateral, `p Holm registrado` = AG$p_Holm,
                        `p Holm por alternativa` = stats::ave(AG$p_unilateral, AG$Modelo, FUN = function(p) stats::p.adjust(p, method = "holm")),
                        `Veredicto registrado` = VEREDICTOS$Veredicto, check.names = FALSE)
SENS_HOLM$`Favorable por alternativa` <- AG$Evaluable & AG$Diferencia_media > 0 & SENS_HOLM$`p Holm por alternativa` < ALFA &
  VEREDICTOS$`CC válida` & VEREDICTOS$`Convergencia fuera de muestra`
SENS_HOLM$Cambia <- SENS_HOLM$`Favorable por alternativa` != (SENS_HOLM$`Veredicto registrado` == "Favorable")
guardar_cuadro(SENS_HOLM, "cuadro22_sensibilidad_a_la_familia_de_holm")
# Dirección en que inclina la puntuación ponderada (no es propia)
masa_ponderada <- function(s, m) {
  pr <- FULL[[paste(s, "REF", sep = "|")]]$parametros; pa <- FULL[[paste(s, m, sep = "|")]]$parametros
  da <- MODELOS$Distribucion[MODELOS$Modelo == m]
  g <- function(x) (2 * cdf_std(x, "sstd", pr[["df"]], pr[["skew"]]) - 1)^2 * pdf_std(x, da, pa[[forma_nombre(da)]], pa[["skew"]])
  tryCatch(stats::integrate(g, -Inf, Inf, subdivisions = 2000L, rel.tol = 1e-9)$value, error = function(e) NA_real_)
}
guardar_cuadro(do.call(rbind, lapply(seq_len(nrow(AG)), function(i) {
  s <- AG$Serie[i]; m <- AG$Modelo[i]; ref <- serie_oos(s, "REF"); alt <- serie_oos(s, m)
  w <- (2 * ref$PIT - 1)^2; d0 <- alt$log_dens - ref$log_dens; masa <- masa_ponderada(s, m)
  data.frame(Serie = s, Modelo = m, `Masa ponderada REF` = 1 / 3, `Masa ponderada alternativa` = masa,
             `Inclina hacia` = if (is.na(masa)) NA_character_ else if (masa > 1 / 3) "Alternativa" else "REF",
             `Promedio ponderado` = sum(w * d0) / sum(w), `Promedio sin peso` = mean(d0), check.names = FALSE)
})), "cuadro23_inclinacion_de_la_puntuacion_ponderada")
# Parámetro d y rejilla de P en las cotas de estimación
guardar_cuadro(do.call(rbind, lapply(TAREAS21, function(t) {
  archivos <- if (t$tipo == "completo") file.path(t$dir, "completo.rds") else
    file.path(t$dir, sprintf("bloque_%03d.rds", seq_len(max(CAL21$Bloque))))
  pars <- Filter(Negate(is.null), lapply(archivos, function(a) { i <- readRDS(a); if (!isTRUE(i$error)) i$parametros }))
  cotas <- if (t$especificacion == "E14") AJUSTE21$drange_E14 else AJUSTE21$drange_E15
  d <- vapply(pars, function(p) if ("d" %in% names(p)) unname(p[["d"]]) else NA_real_, numeric(1))
  P <- if (t$dist == "sald") vapply(pars, function(p) unname(p[["P"]]), numeric(1)) else numeric()
  data.frame(Serie = t$serie, Modelo = t$modelo, Tipo = if (t$tipo == "completo") "Completa" else "Fuera de muestra",
             Ajustes = length(pars), `d mínimo` = min(d, na.rm = TRUE), `d máximo` = max(d, na.rm = TRUE),
             `En la cota inferior` = sum(abs(d - cotas[1]) <= 1e-4, na.rm = TRUE),
             `En la cota superior` = sum(abs(d - cotas[2]) <= 1e-4, na.rm = TRUE),
             `P en un extremo` = if (t$dist == "sald") sum(P %in% AJUSTE21$Prange) else NA_integer_, check.names = FALSE)
})), "cuadro24_parametros_en_las_cotas")

# --- Panel alternativo (solo si una alternativa supera la compuerta) --------------------------------
PANEL_ALT <- NULL
if (!is.na(GANADOR)) {
  ES_F1 <- ENTREGA$riesgo$es_evt_sup_1pc
  ancho <- data.frame(Fecha = as.Date(ES_F1$Fecha))
  for (s in MAPA$Serie) { pr <- FULL[[paste(s, GANADOR, sep = "|")]]$pred; ancho[[s]] <- pr$ES_sup_01[match(ancho$Fecha, pr$Fecha)] }
  E20 <- readRDS(here::here("data", "processed", "fase2", "etapa20.rds"))
  PANEL_ALT <- list(modelo = GANADOR, ancho_es = ancho,
                    fx_alternativo = lapply(E20$datos$fx_heredado[c("S1_ES_A", "S1_ES_B", "S3T_ES_A", "S3T_ES_B")], function(o) {
                      out <- data.frame(Fecha = o$Fecha, Fecha_FX = o$Fecha_FX)
                      for (s in MAPA$Serie) out[[s]] <- ancho[[s]][match(o$Fecha_FX, ancho$Fecha)]
                      out }))
}

saveRDS(list(decision = list(H2_8 = if (is.na(GANADOR)) "No se rechaza H2.8" else paste("Se rechaza H2.8:", GANADOR),
                             D2_2 = if (is.na(GANADOR)) "Cerrada: no se construye un tercer panel" else paste("Abierta: tercer panel con", GANADOR),
                             ganador = GANADOR, panel_principal = "EVT de la Fase 1"),
             particion = list(corte = CORTE, calendario_oos = CAL21), panel_alternativo = PANEL_ALT,
             version_fEGarch = as.character(utils::packageVersion("fEGarch"))),
        here::here("data", "processed", "fase2", "etapa21.rds"))
