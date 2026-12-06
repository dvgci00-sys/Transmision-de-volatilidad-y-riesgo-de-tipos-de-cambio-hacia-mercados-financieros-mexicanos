# =============================================================================
# Fase 0 | 05. Dependencia en la media
#
# Portmanteau convencional y robusto ante heterocedasticidad, razón de
# varianzas con bootstrap salvaje, magnitud de la autocorrelación y selección
# del orden ARMA restringida a ajustes válidos. Los residuos del modelo de
# media (resid_media) alimentan los scripts 06 a 09. Cuadros 20 a 25.
# =============================================================================

# --- Cuadro 20. Ljung-Box convencional y robusto (Lobato, Nankervis y Savin) ----
med_tab <- do.call(rbind, lapply(SER, function(s) {
  x  <- ret[[s]]
  lb <- sapply(c(5, 10, 20), function(m) stats::Box.test(x, lag = m, type = "Ljung-Box")$p.value)
  rb <- lb_robusto(x, lags = c(5, 10, 20))
  data.frame(Serie = unname(ETIQ[s]),
             `LB p (5)` = lb[1], `LB p (10)` = lb[2], `LB p (20)` = lb[3],
             `LB rob. p (5)` = rb$p_valor[1], `LB rob. p (10)` = rb$p_valor[2],
             `LB rob. p (20)` = rb$p_valor[3],
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(med_tab, "cuadro20_portmanteau")

# --- Cuadro 21. Razón de varianzas automática con bootstrap salvaje -------------
# Hipótesis nula: diferencia de martingala. 300 réplicas bootstrap.
vr_tab <- do.call(rbind, lapply(SER, function(s) {
  x  <- ret[[s]]
  bo <- try(vrtest::AutoBoot.test(x, nboot = 300, wild = "Normal"), silent = TRUE)
  data.frame(Serie = unname(ETIQ[s]),
             `Razón de varianzas` = if (inherits(bo, "try-error")) NA_real_
                                    else as.numeric(bo$test.stat),
             `p (bootstrap)` = if (inherits(bo, "try-error")) NA_real_
                               else as.numeric(bo$pval),
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(vr_tab, "cuadro21_razon_de_varianzas")

# --- Cuadro 22. Magnitud de la dependencia lineal ------------------------------
mag <- do.call(rbind, lapply(SER, function(s) {
  x  <- ret[[s]]; n <- length(x)
  r1 <- as.numeric(stats::acf(x, lag.max = 1, plot = FALSE)$acf[2])
  data.frame(Serie = unname(ETIQ[s]), `rho_1` = r1,
             `E.E. bajo H0` = 1 / sqrt(n), `R2 de un AR(1)` = r1^2,
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(mag, "cuadro22_magnitud_dependencia")

# --- Cuadros 23 y 24. Orden ARMA por BIC entre los ajustes válidos ------------
# Se descartan los ajustes que no convergen, con raíces de módulo menor o igual
# a 1.01 o con cancelación entre los polinomios AR y MA (distancia menor a 0.10).
arma_sel <- lapply(SER, function(s) sel_arma(ret[[s]]))
names(arma_sel) <- SER

arma_tab <- do.call(rbind, lapply(SER, function(s) {
  a <- arma_sel[[s]]
  data.frame(Serie = unname(ETIQ[s]), p = a$p, q = a$q, BIC = a$bic,
             `Órdenes válidos` = paste0(a$n_val, " de ", a$n_tot),
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(arma_tab, "cuadro23_orden_arma")

rejilla <- do.call(rbind, lapply(SER, function(s)
  cbind(Serie = unname(ETIQ[s]), arma_sel[[s]]$rejilla)))
guardar_cuadro(rejilla, "cuadro24_rejilla_arma")

# --- Cuadro 25. Residuos del modelo de media ------------------------------------
resid_media <- lapply(SER, function(s) {
  a <- arma_sel[[s]]
  f <- ajusta_arma(ret[[s]], a$p, a$q)
  if (is.null(f$ajuste)) ret[[s]] - mean(ret[[s]])
  else as.numeric(stats::residuals(f$ajuste))
})
names(resid_media) <- SER

chk <- do.call(rbind, lapply(SER, function(s)
  data.frame(Serie = unname(ETIQ[s]), n = length(resid_media[[s]]),
             `Media de los residuos` = mean(resid_media[[s]]),
             `D.E. de los residuos` = sd(resid_media[[s]]),
             `Valores no finitos` = sum(!is.finite(resid_media[[s]])),
             check.names = FALSE, row.names = NULL)))
guardar_cuadro(chk, "cuadro25_residuos_modelo_media")
