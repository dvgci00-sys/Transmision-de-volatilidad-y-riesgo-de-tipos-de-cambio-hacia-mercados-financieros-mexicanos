# =============================================================================
# Fase 0 | 06. Heterocedasticidad condicional
#
# ARCH-LM sobre los residuos del modelo de media y Ljung-Box sobre los residuos
# al cuadrado como complemento (su distribución asintótica se altera al
# aplicarse sobre residuos de un modelo ajustado). Cuadro 26.
# =============================================================================

arch_tab <- do.call(rbind, lapply(SER, function(s) {
  e   <- resid_media[[s]]
  lmp <- sapply(c(1, 5, 10, 20), function(q) FinTS::ArchTest(e, lags = q)$p.value)
  lb2 <- sapply(c(10, 20), function(m)
    as.numeric(stats::Box.test(e^2, lag = m, type = "Ljung-Box")$statistic))
  data.frame(Serie = unname(ETIQ[s]),
             `ARCH-LM p (1)` = lmp[1], `ARCH-LM p (5)` = lmp[2],
             `ARCH-LM p (10)` = lmp[3], `ARCH-LM p (20)` = lmp[4],
             `LB(e2) Q(10)` = lb2[1], `LB(e2) Q(20)` = lb2[2],
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(arch_tab, "cuadro26_efectos_arch")
