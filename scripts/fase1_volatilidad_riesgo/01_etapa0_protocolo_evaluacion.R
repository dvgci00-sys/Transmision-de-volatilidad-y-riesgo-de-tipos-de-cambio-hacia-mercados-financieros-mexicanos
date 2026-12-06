# =============================================================================
# Fase 1 | Etapa 0. Partición fuera de muestra y protocolo de evaluación
#
# Fija la partición entre estimación y evaluación y el calendario de
# reestimación, y valida por simulación, antes de estimar cualquier modelo, las
# herramientas con las que se compararán los pronósticos: las funciones de
# pérdida (QLIKE y MSE frente al proxy ruidoso r^2), el conjunto de confianza
# de modelos, el contraste de Diebold y Mariano y los retrocontrastes de VaR y
# de déficit esperado. Cuadros 7 y 9 a 19 y figura 1 del documento de la etapa.
#
# Los bloques de simulación fijan su propia semilla, como en el documento, de
# modo que sus cifras no dependen del orden en que se ejecuten.
# =============================================================================

iniciar_fase("fase1/etapa0_protocolo", CFG)
F1 <- CFG$fase1
CORTE <- as.Date(F1$corte_estimacion)
CADA <- as.integer(F1$reestimacion_cada)
val <- F1$validacion

# --- Cuadro 7 y figura 1. Partición fuera de muestra ----------------------------
part <- particion_fase1(ret$fecha, CORTE)
particion_tab <- data.frame(
  Subconjunto = c("Estimación", "Evaluación", "Total"),
  Inicio = c(format(min(part$fechas_estimacion)), format(min(part$fechas_evaluacion)),
             format(min(ret$fecha))),
  Fin = c(format(max(part$fechas_estimacion)), format(max(part$fechas_evaluacion)),
          format(max(ret$fecha))),
  Observaciones = c(length(part$fechas_estimacion), length(part$fechas_evaluacion), nrow(ret)))
guardar_cuadro(particion_tab, "cuadro07_particion_fuera_de_muestra")

fig_part <- ggplot(ret, aes(fecha, MXN_USD)) +
  geom_line(linewidth = 0.25, colour = unname(PALETA_SERIES["MXN/USD"])) +
  geom_vline(xintercept = CORTE, colour = "#D55E00", linetype = 2, linewidth = 0.5) +
  labs(x = NULL, y = "Rendimiento (%)")
guardar_figura(fig_part, "figura01_particion_mxn_usd", alto = 3.5)

# --- Cuadro 19. Calendario de reestimación --------------------------------------
calendario <- calendario_reestimacion(ret$fecha, CORTE, CADA)
stopifnot(sum(calendario$N_pronosticos) == length(part$fechas_evaluacion),
          calendario$N_entrenamiento[1] == length(part$fechas_estimacion),
          all(calendario$Fecha_ajuste < calendario$Primer_pronostico))
cal_tab <- calendario
cal_tab[c("Fecha_ajuste", "Primer_pronostico", "Ultimo_pronostico")] <-
  lapply(cal_tab[c("Fecha_ajuste", "Primer_pronostico", "Ultimo_pronostico")], format)
names(cal_tab) <- c("Bloque", "Fecha de ajuste", "Primer pronóstico", "Último pronóstico",
                    "Pronósticos", "Observaciones de entrenamiento")
guardar_cuadro(cal_tab, "cuadro19_calendario_de_reestimacion")

# --- Proceso de referencia de la validación: GARCH(1,1) con t(7) ----------------
OMEGA <- 0.02; ALFA <- 0.08; BETA <- 0.90; GL <- 7; N_SIM <- 2000L
candidatos <- function(r, h_verdadera) {
  n <- length(r)
  cbind(Verdadero = h_verdadera,
        Cercano = filtro_garch(r, 0.025, 0.075, 0.895),
        EWMA = filtro_ewma(r, 0.94),
        Constante = rep(stats::var(r), n),
        Malo = filtro_garch(r, 0.20, 0.30, 0.40))
}

# --- Cuadro 9. Recuperación del modelo verdadero con el proxy ruidoso -----------
set.seed(CFG$semilla)
recupera <- t(replicate(val$replicas, {
  d <- simular_garch(N_SIM, OMEGA, ALFA, BETA, GL)
  px <- d$r^2
  H <- candidatos(d$r, d$h)
  q <- colMeans(apply(H, 2, function(hh) qlike(hh, px)))
  m <- colMeans(apply(H, 2, function(hh) mse_vol(hh, px)))
  a <- colMeans(apply(H, 2, function(hh) mae_vol(hh, px)))
  malos <- c("EWMA", "Constante", "Malo")
  c(q_todos = names(which.min(q)) == "Verdadero", m_todos = names(which.min(m)) == "Verdadero",
    a_todos = names(which.min(a)) == "Verdadero",
    q_claros = all(q["Verdadero"] < q[malos]), m_claros = all(m["Verdadero"] < m[malos]),
    a_claros = all(a["Verdadero"] < a[malos]))
}))
tasa <- colMeans(recupera)
recuperacion_tab <- data.frame(
  `Función de pérdida` = c("QLIKE (primaria)", "MSE (secundaria)", "MAE (no robusta)"),
  `Recupera frente a los mal especificados` = unname(tasa[c("q_claros", "m_claros", "a_claros")]),
  `Recupera también frente al rival casi idéntico` = unname(tasa[c("q_todos", "m_todos", "a_todos")]),
  check.names = FALSE)
guardar_cuadro(recuperacion_tab, "cuadro09_recuperacion_del_modelo_verdadero", decimales = 3)
if (!(tasa["q_claros"] > 0.95 && tasa["m_claros"] > 0.90 &&
      tasa["q_todos"] > tasa["m_todos"] && tasa["a_claros"] < 0.50))
  stop("La validación por simulación de las funciones de pérdida no se satisface.")

# --- Cuadro 10. El proxy ruidoso conserva el ordenamiento -----------------------
set.seed(CFG$semilla + 1L)
d <- simular_garch(3000L, OMEGA, ALFA, BETA, GL); r <- d$r
H <- candidatos(r, d$h)
L_ruidoso <- colMeans(apply(H, 2, function(hh) qlike(hh, r^2)))
L_perfecto <- colMeans(apply(H, 2, function(hh) qlike(hh, d$h)))
orden_tab <- data.frame(
  Proxy = c("Rendimiento al cuadrado (disponible)", "Varianza condicional verdadera (no observable)"),
  `Ordenamiento por QLIKE` = c(paste(names(sort(L_ruidoso)), collapse = " < "),
                               paste(names(sort(L_perfecto)), collapse = " < ")),
  `Correlación de rangos` = stats::cor(rank(L_ruidoso), rank(L_perfecto), method = "spearman"),
  check.names = FALSE)
guardar_cuadro(orden_tab, "cuadro10_ordenamiento_bajo_el_proxy", decimales = 3)

# --- Cuadros 11 y 12. Conjunto de confianza de modelos ---------------------------
# Validación con la versión del MCS con la que se registró el protocolo
# (denominador bootstrap y corte al 90 por ciento).
set.seed(CFG$semilla)
Lq <- apply(H, 2, function(hh) qlike(hh, r^2))
m1 <- mcs(Lq, B = val$mcs_B, long_bloque = CADA, varianza = "bootstrap", alpha = 0.10)
m1$En_MCS90 <- m1$En_conjunto
guardar_cuadro(m1[, c("Modelo", "Perdida_media", "p_MCS", "En_MCS90")],
               "cuadro11_mcs_cinco_candidatos")
stopifnot(m1$En_MCS90[m1$Modelo == "Verdadero"], !m1$En_MCS90[m1$Modelo == "Malo"])

Hs <- cbind(A = filtro_garch(r, OMEGA, ALFA, BETA),
            B = filtro_garch(r, OMEGA * 1.01, ALFA, BETA),
            C = filtro_garch(r, 0.20, 0.30, 0.40))
m2 <- mcs(apply(Hs, 2, function(hh) qlike(hh, r^2)), B = val$mcs_B, long_bloque = CADA,
          varianza = "bootstrap", alpha = 0.10)
m2$En_MCS90 <- m2$En_conjunto
guardar_cuadro(m2[, c("Modelo", "Perdida_media", "p_MCS", "En_MCS90")],
               "cuadro12_mcs_modelos_casi_identicos")

# --- Cuadros 13 y 14. Diebold y Mariano ------------------------------------------
dm_mal <- dm_test(Lq[, "Verdadero"], Lq[, "Malo"], rezagos = 20L)
guardar_cuadro(dm_mal, "cuadro13_diebold_mariano_verdadero_vs_malo")

set.seed(CFG$semilla + 2L)
n_ev <- length(part$fechas_evaluacion)
tam_dm <- sapply(c(0L, 20L), function(lg) mean(replicate(val$replicas, {
  dd <- simular_garch(n_ev, OMEGA, ALFA, BETA, GL)
  LA <- qlike(filtro_garch(dd$r, OMEGA, ALFA, BETA), dd$r^2)
  LB <- qlike(filtro_garch(dd$r, OMEGA * 1.0005, ALFA * 1.0005, BETA * 0.9999), dd$r^2)
  dm_test(LA, LB, rezagos = lg)$p_valor < 0.05
}), na.rm = TRUE))
guardar_cuadro(data.frame(`Rezagos de Bartlett` = c(0L, 20L), `Tasa de rechazo bajo H0` = tam_dm,
                          Nominal = 0.05, check.names = FALSE),
               "cuadro14_tamano_diebold_mariano", decimales = 3)

# --- Cuadro 15. Tamaño y potencia de los retrocontrastes de VaR -----------------
q_t_std <- function(p, gl) stats::qt(p, gl) / sqrt(gl / (gl - 2))
es_t_std <- function(p, gl) {
  q <- stats::qt(p, gl)
  (stats::dt(q, gl) * (gl + q^2) / ((gl - 1) * p)) / sqrt(gl / (gl - 2))
}
evalua <- function(var_de) do.call(rbind, lapply(c(0.01, 0.05), function(al) {
  rech <- t(replicate(val$replicas, {
    d <- simular_garch(n_ev, OMEGA, ALFA, BETA, GL); Y <- -d$r
    q <- var_de(d, al); v <- as.integer(Y > q)
    c(Kupiec = kupiec(v, al)$p_valor < 0.05,
      Christoffersen = christoffersen(v, al)$p_cc < 0.05,
      DQ = dq_test(v, q, al)$p_valor < 0.05)
  }))
  data.frame(alpha = al, t(colMeans(rech, na.rm = TRUE)))
}))
set.seed(CFG$semilla)
esc_A <- evalua(function(d, al) sqrt(d$h) * abs(q_t_std(al, GL)))
esc_B <- evalua(function(d, al) sqrt(d$h) * abs(stats::qnorm(al)))
esc_C <- evalua(function(d, al) rep(stats::sd(d$r), length(d$r)) * abs(q_t_std(al, GL)))
retro_tab <- cbind(Escenario = rep(c("A. Modelo correcto (tamaño)", "B. Distribución equivocada",
                                     "C. Dinámica equivocada"), each = 2),
                   rbind(esc_A, esc_B, esc_C))
guardar_cuadro(retro_tab, "cuadro15_retrocontrastes_tamano_y_potencia", decimales = 3)

# --- Cuadro 16. Retrocontraste del déficit esperado (Acerbi y Székely) -----------
set.seed(CFG$semilla)
al <- 0.01
d <- simular_garch(5000L, OMEGA, ALFA, BETA, GL); sg <- sqrt(d$h); Y <- -d$r
z_ok <- as_test(Y, sg * abs(q_t_std(al, GL)), sg * es_t_std(al, GL), al, sigma = sg,
                r_sim = function(n) -stats::rt(n, GL) / sqrt(GL / (GL - 2)), M = val$as_M,
                semilla = CFG$semilla)
z_no <- as_test(Y, sg * abs(stats::qnorm(al)), sg * stats::dnorm(stats::qnorm(al)) / al, al,
                sigma = sg, r_sim = function(n) -stats::rnorm(n), M = val$as_M, semilla = CFG$semilla)
as_tab <- data.frame(`Distribución predictiva del modelo` = c("t de Student (correcta)", "Normal (incorrecta)"),
                     check.names = FALSE)
guardar_cuadro(cbind(as_tab, rbind(z_ok, z_no)), "cuadro16_acerbi_szekely")

# --- Cuadros 17 y 18. Prueba sobre las series reales con filtros fijos ----------
ev <- ret$fecha > CORTE
humo <- do.call(rbind, lapply(PANEL_FX, function(s) {
  rr <- ret[[s]]; v <- stats::var(rr[!ev])
  Hh <- cbind(`GARCH(1,1)` = filtro_garch(rr, v * 0.02, 0.08, 0.90),
              `EWMA 0.94` = filtro_ewma(rr, 0.94, v), Constante = rep(v, length(rr)))
  L <- apply(Hh[ev, , drop = FALSE], 2, function(hh) qlike(hh, rr[ev]^2))
  m <- mcs(L, B = val$mcs_B, long_bloque = CADA, varianza = "bootstrap", alpha = 0.10)
  cbind(Serie = unname(ETIQ[s]), m[, c("Modelo", "Perdida_media", "p_MCS")], En_MCS90 = m$En_conjunto)
}))
guardar_cuadro(humo, "cuadro17_mcs_series_reales_filtros_fijos")

humo_var <- do.call(rbind, lapply(PANEL_FX, function(s) {
  rr <- ret[[s]]; v <- stats::var(rr[!ev])
  sg2 <- sqrt(filtro_ewma(rr, 0.94, v)[ev]); Y2 <- -rr[ev]; a <- 0.05
  q2 <- sg2 * abs(stats::qnorm(a)); viol <- as.integer(Y2 > q2)
  k <- kupiec(viol, a)
  data.frame(Serie = unname(ETIQ[s]), Violaciones = k$violaciones, `Tasa observada` = k$tasa_obs,
             `p Kupiec` = k$p_valor, `p Christoffersen` = christoffersen(viol, a)$p_cc,
             `p DQ` = dq_test(viol, q2, a)$p_valor, check.names = FALSE)
}))
guardar_cuadro(humo_var, "cuadro18_var_series_reales_ewma")

CALENDARIO <- calendario   # lo usan las Etapas 6 y 7
