# =============================================================================
# Fase 0 | 07. Cambios estructurales en la varianza
#
# Detección por ICSS con los estadísticos de Inclán y Tiao y sus correcciones
# robustas, y datación formal por Bai y Perron sobre |e_t| con intervalos de
# confianza de Bai (1997). Incluye la segmentación del componente externo del
# yuan. Cuadros 27 a 32 y figura 7.
# =============================================================================

# --- Cuadro 27. Número de cambios en la varianza por estadístico ----------------
# Valor crítico al 5% del supremo del puente browniano: 1.358
icss_k2 <- lapply(SER, function(s) icss(resid_media[[s]], est_k2, cv = 1.358))
names(icss_k2) <- SER

icss_comp <- do.call(rbind, lapply(SER, function(s) {
  e <- resid_media[[s]]
  data.frame(Serie = unname(ETIQ[s]),
             `IT (sin corregir)` = length(icss(e, est_IT, cv = 1.358)),
             `kappa_1` = length(icss(e, est_k1, cv = 1.358)),
             `kappa_2` = length(icss_k2[[s]]),
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(icss_comp, "cuadro27_icss_numero_de_cambios")

# --- Cuadro 28. Fechas de cambio detectadas por kappa_2 (Bloque A) --------------
icss_fechas <- do.call(rbind, lapply(SER_A, function(s) {
  k <- icss_k2[[s]]; e <- resid_media[[s]]
  if (length(k) == 0)
    return(data.frame(Serie = unname(ETIQ[s]), Fecha = "Ninguno",
                      `D.E. previa` = NA_real_, `D.E. posterior` = NA_real_,
                      check.names = FALSE, row.names = NULL))
  sds <- de_por_segmento(e, k)
  data.frame(Serie = unname(ETIQ[s]), Fecha = format(ret$fecha[k]),
             `D.E. previa` = sds[-length(sds)], `D.E. posterior` = sds[-1],
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(icss_fechas, "cuadro28_icss_fechas")

# --- Cuadro 29. Bai y Perron sobre |e_t| con intervalos al 95% ------------------
# Recorte mínimo de segmento del 10%, máximo de cinco quiebres, número de
# quiebres por BIC; varianza de largo plazo de Newey-West para los intervalos.
t0 <- Sys.time()
bp_res <- lapply(SER_A, function(s)
  bp_constante(abs(resid_media[[s]]), h = 0.10, m_max = 5))
names(bp_res) <- SER_A
message(sprintf("  Bai y Perron: %.1f segundos",
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))

bp_tab <- do.call(rbind, lapply(SER_A, function(s) {
  bp <- bp_res[[s]]; e <- resid_media[[s]]; k <- bp$breakpoints
  if (all(is.na(k)))
    return(data.frame(Serie = unname(ETIQ[s]), Quiebre = "Ninguno",
                      `IC inferior` = NA_character_, `IC superior` = NA_character_,
                      `D.E. previa` = NA_real_, `D.E. posterior` = NA_real_,
                      `Razón` = NA_real_, check.names = FALSE, row.names = NULL))
  ci  <- ci_bai(abs(e), k)
  sds <- de_por_segmento(e, k)
  data.frame(Serie = unname(ETIQ[s]),
             Quiebre       = format(ret$fecha[k]),
             `IC inferior` = format(ret$fecha[ci$inf]),
             `IC superior` = format(ret$fecha[ci$sup]),
             `D.E. previa` = sds[-length(sds)],
             `D.E. posterior` = sds[-1],
             `Razón` = sds[-1] / sds[-length(sds)],
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(bp_tab, "cuadro29_bai_perron")

# --- Cuadro 30. Selección del número de quiebres (BIC y LWZ) --------------------
crit_bp <- do.call(rbind, lapply(SER_A, function(s) {
  d <- bp_res[[s]]$criterios
  d$`Selecciona BIC` <- ifelse(d$m == bp_res[[s]]$m_bic, "*", "")
  d$`Selecciona LWZ` <- ifelse(d$m == bp_res[[s]]$m_lwz, "*", "")
  cbind(Serie = unname(ETIQ[s]), d)
}))
guardar_cuadro(crit_bp, "cuadro30_criterios_numero_de_quiebres")

# --- Figura 7. Volatilidad móvil con las fechas de quiebre ---------------------
qb <- do.call(rbind, lapply(SER_A, function(s) {
  k <- bp_res[[s]]$breakpoints
  if (all(is.na(k))) return(NULL)
  data.frame(serie = unname(ETIQ[s]), fecha = ret$fecha[k])
}))
if (!is.null(qb)) qb$serie <- factor(qb$serie, levels = unname(ETIQ[SER_A]))

fig_qb <- ggplot(vm_l, aes(fecha, vol, colour = serie)) +
  geom_line(linewidth = 0.45, show.legend = FALSE) +
  scale_colour_manual(values = PALETA_SERIES, drop = FALSE) +
  facet_wrap(~ serie, ncol = 2, scales = "free_y") +
  labs(x = NULL, y = "Volatilidad anualizada (%)")
if (!is.null(qb))
  fig_qb <- fig_qb + geom_vline(data = qb, aes(xintercept = fecha), linetype = 2,
                                colour = "#D55E00", linewidth = 0.35)
guardar_figura(fig_qb, "figura07_quiebres_en_volatilidad", alto = 5.5)

# --- Cuadro 31. Fechas de quiebre y eventos históricos --------------------------
# Asociaciones cronológicas, no estimaciones causales
# (data/referencia/eventos_quiebres.csv)
ev <- bp_tab[, c("Serie", "Quiebre", "D.E. previa", "D.E. posterior")]
ev$`Razón de volatilidades` <- ev$`D.E. posterior` / ev$`D.E. previa`
eventos_qb <- utils::read.csv(here::here("data", "referencia", "eventos_quiebres.csv"),
                              stringsAsFactors = FALSE, fileEncoding = "UTF-8")
ev$Evento <- eventos_qb$evento[match(ev$Quiebre, eventos_qb$fecha)]
ev$Evento[is.na(ev$Evento)] <- paste(
  "No se localizó un evento económico puntual verificable; la fecha puede",
  "representar una transición gradual o incertidumbre de estimación.")
guardar_cuadro(ev, "cuadro31_quiebres_y_eventos")

# --- Cuadro 32. Segmentación endógena del componente externo del yuan ----------
# Recorte mínimo de segmento del 8%
bp_cny <- bp_constante(abs(ret$CNY_USD), h = 0.08, m_max = 5)
k_cny  <- bp_cny$breakpoints
if (all(is.na(k_cny))) k_cny <- integer(0)
seg    <- c(0, k_cny, nrow(ret))
sd_seg <- vapply(seq_len(length(seg) - 1),
                 function(i) sd(ret$CNY_USD[(seg[i] + 1):seg[i + 1]]), numeric(1))
pz_seg <- vapply(seq_len(length(seg) - 1),
                 function(i) 100 * mean(ret$CNY_USD[(seg[i] + 1):seg[i + 1]] == 0),
                 numeric(1))

cny_tab <- data.frame(
  Segmento = paste0(format(ret$fecha[seg[-length(seg)] + 1]), " a ",
                    format(ret$fecha[seg[-1]])),
  n = diff(seg), `D.E. (%)` = sd_seg,
  `D.E. anualizada (%)` = sd_seg * sqrt(CFG$fase0$dias_anuales),
  `Rendimientos nulos (%)` = pz_seg,
  check.names = FALSE)
guardar_cuadro(cny_tab, "cuadro32_segmentacion_cny")
