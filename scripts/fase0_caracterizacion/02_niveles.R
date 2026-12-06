# =============================================================================
# Fase 0 | 02. Análisis de las series en niveles
#
# Orden de integración (ADF, PP y KPSS), raíz unitaria con quiebre endógeno
# (Zivot y Andrews), Dickey-Fuller con el quiebre modelado y cointegración de
# Johansen sobre los componentes externos. Figura 2 y cuadros 9 a 12.
# =============================================================================

# --- Figura 2. Niveles de los bloques A y B -------------------------------------
niv_l <- tidyr::pivot_longer(niv, -fecha, names_to = "serie", values_to = "nivel")
niv_l$serie <- factor(unname(ETIQ[niv_l$serie]), levels = unname(ETIQ[SER]))

fig_niveles <- ggplot(niv_l, aes(fecha, nivel, colour = serie)) +
  geom_line(linewidth = 0.4, show.legend = FALSE) +
  scale_colour_manual(values = PALETA_SERIES, drop = FALSE) +
  facet_wrap(~ serie, scales = "free_y", ncol = 3) +
  labs(x = NULL, y = "Nivel")
guardar_figura(fig_niveles, "figura02_niveles", alto = 5.5)

# --- Cuadro 9. Raíz unitaria sobre niveles y rendimientos -----------------------
ru <- rbind(
  do.call(rbind, lapply(SER, function(s)
    cbind(Serie = unname(ETIQ[s]), Tipo = "Nivel (log)",
          prueba_ru(log(niv[[s]]), "nivel")))),
  do.call(rbind, lapply(SER, function(s)
    cbind(Serie = unname(ETIQ[s]), Tipo = "Rendimiento",
          prueba_ru(ret[[s]], "rendimiento")))))

ru$Conclusion <- with(ru,
  ifelse(ADF > ADF_5 & PP > PP_5 & KPSS > KPSS_5, "I(1)",
  ifelse(ADF < ADF_5 & PP < PP_5 & KPSS < KPSS_5, "I(0)", "Ambigua")))
names(ru) <- c("Serie", "Tipo", "ADF", "ADF 5%", "PP", "PP 5%",
               "KPSS", "KPSS 5%", "Conclusión")
guardar_cuadro(ru, "cuadro09_raiz_unitaria")

# --- Cuadro 10. Zivot y Andrews (quiebre en intercepto y tendencia) ------------
za_fit <- lapply(SER, function(s) urca::ur.za(log(niv[[s]]), model = "both", lag = 4))
names(za_fit) <- SER

za_res <- do.call(rbind, lapply(SER, function(s) {
  za <- za_fit[[s]]
  cv_5 <- as.numeric(za@cval[2])  # ur.za ordena los valores críticos: 1%, 5%, 10%
  data.frame(Serie = unname(ETIQ[s]),
             `Estadístico` = as.numeric(za@teststat),
             `Valor crítico 5%` = cv_5,
             `Fecha del quiebre` = format(niv$fecha[za@bpoint]),
             Rechaza = ifelse(za@teststat < cv_5, "Sí", "No"),
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(za_res, "cuadro10_zivot_andrews")

# --- Cuadro 11. ADF con el quiebre de Zivot y Andrews impuesto ------------------
# Valor crítico aproximado al 5% del estadístico de la raíz unitaria: -4.24
perr <- do.call(rbind, lapply(SER, function(s) {
  tb <- za_fit[[s]]@bpoint
  cbind(Serie = unname(ETIQ[s]),
        `Fecha impuesta` = format(niv$fecha[tb]),
        adf_con_quiebre(log(niv[[s]]), tb))
}))
guardar_cuadro(perr, "cuadro11_adf_con_quiebre")

# --- Cuadro 12. Cointegración de Johansen sobre el Bloque B ---------------------
Y  <- as.matrix(log(niv[, SER_B]))
p_var <- as.integer(vars::VARselect(Y, lag.max = 10, type = "const")$selection[["SC(n)"]])
p_var <- max(2, p_var)
jo <- urca::ca.jo(Y, type = "trace", ecdet = "const", K = p_var)
johansen <- data.frame(
  `Hipótesis nula` = paste0("r <= ", (length(SER_B) - 1):0),
  `Estadístico de la traza` = as.numeric(jo@teststat),
  `Crítico 10%` = jo@cval[, 1],
  `Crítico 5%`  = jo@cval[, 2],
  `Crítico 1%`  = jo@cval[, 3],
  `Rezagos (K)` = p_var,
  check.names = FALSE, row.names = NULL)
guardar_cuadro(johansen, "cuadro12_johansen_bloque_b")
