# =============================================================================
# Fase 0 | 09. Asimetría y dependencia no lineal
#
# Filtro auxiliar GARCH(1,1)-t con la media ARMA seleccionada, contrastes de
# sesgo de signo de Engle y Ng y BDS sobre rendimientos en bruto y sobre
# residuos estandarizados. Bajo la convención MXN/USD un rendimiento positivo
# es una depreciación del peso. Cuadros 37 a 39.
# =============================================================================

# --- Cuadro 37. Convergencia del filtro auxiliar GARCH(1,1)-t -------------------
fits <- lapply(SER_A, function(s) {
  a <- arma_sel[[s]]
  spec <- rugarch::ugarchspec(
    variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
    mean.model     = list(armaOrder = c(a$p, a$q), include.mean = TRUE),
    distribution.model = "std")
  try(rugarch::ugarchfit(spec, ret[[s]], solver = "hybrid"), silent = TRUE)
})
names(fits) <- SER_A

conv <- data.frame(
  Serie = unname(ETIQ[SER_A]),
  Convergencia = sapply(SER_A, function(s) {
    f <- fits[[s]]
    if (inherits(f, "try-error")) "Fallo"
    else if (f@fit$convergence == 0) "Correcta" else "Fallo"
  }), row.names = NULL)
guardar_cuadro(conv, "cuadro37_convergencia_filtro_garch")

z_std <- lapply(SER_A, function(s) {
  f <- fits[[s]]
  if (inherits(f, "try-error")) as.numeric(scale(resid_media[[s]]))
  else as.numeric(rugarch::residuals(f, standardize = TRUE))
})
names(z_std) <- SER_A

# --- Cuadro 38. Sesgo de signo de Engle y Ng ------------------------------------
# El contraste conjunto se distribuye ji-cuadrada con tres grados de libertad
sb <- do.call(rbind, lapply(SER_A, function(s) {
  f <- fits[[s]]
  if (inherits(f, "try-error")) return(NULL)
  b <- rugarch::signbias(f)
  data.frame(Serie = unname(ETIQ[s]),
             `Sesgo de signo`  = b["Sign Bias", "t-value"],
             `p (signo)`       = b["Sign Bias", "prob"],
             `Tamaño negativo` = b["Negative Sign Bias", "t-value"],
             `p (negativo)`    = b["Negative Sign Bias", "prob"],
             `Tamaño positivo` = b["Positive Sign Bias", "t-value"],
             `p (positivo)`    = b["Positive Sign Bias", "prob"],
             `Conjunto`        = b["Joint Effect", "t-value"],
             `p (conjunto)`    = b["Joint Effect", "prob"],
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(sb, "cuadro38_sesgo_de_signo")

# --- Cuadro 39. BDS en bruto y sobre residuos estandarizados --------------------
# Radio igual a una desviación estándar de la serie respectiva
bds_tab <- do.call(rbind, lapply(SER_A, function(s) {
  b0 <- tseries::bds.test(ret[[s]],   m = 3, eps = sd(ret[[s]])   * c(0.5, 1, 1.5, 2))
  b1 <- tseries::bds.test(z_std[[s]], m = 3, eps = sd(z_std[[s]]) * c(0.5, 1, 1.5, 2))
  data.frame(Serie = unname(ETIQ[s]),
             `p bruto (m=2)`    = b0$p.value[1, 2],
             `p bruto (m=3)`    = b0$p.value[2, 2],
             `p filtrado (m=2)` = b1$p.value[1, 2],
             `p filtrado (m=3)` = b1$p.value[2, 2],
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(bds_tab, "cuadro39_bds")
