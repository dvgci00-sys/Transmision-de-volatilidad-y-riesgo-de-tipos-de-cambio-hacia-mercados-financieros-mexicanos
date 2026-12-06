# =============================================================================
# Fase 0 | 04. Distribución y comportamiento de colas
#
# Normalidad, índice de cola de Hill por cola y ajuste de las distribuciones
# candidatas para las innovaciones. Cuadros 17 a 19 y figuras 5 y 6.
# =============================================================================

# --- Cuadro 17. Contrastes de normalidad ---------------------------------------
norm_tab <- do.call(rbind, lapply(SER, function(s) {
  x  <- ret[[s]]
  jb <- tseries::jarque.bera.test(x)
  ad <- nortest::ad.test(x)
  ll <- nortest::lillie.test(x)
  data.frame(Serie = unname(ETIQ[s]),
             `Jarque-Bera` = as.numeric(jb$statistic), `p (JB)` = jb$p.value,
             `Anderson-Darling` = as.numeric(ad$statistic), `p (AD)` = ad$p.value,
             Lilliefors = as.numeric(ll$statistic), `p (LF)` = ll$p.value,
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(norm_tab, "cuadro17_normalidad")

# --- Figura 5. Gráficos cuantil-cuantil contra la normal ------------------------
qq <- do.call(rbind, lapply(SER, function(s) {
  x <- as.numeric(scale(ret[[s]]))
  q <- stats::qqnorm(x, plot.it = FALSE)
  data.frame(serie = unname(ETIQ[s]), teorico = q$x, muestral = q$y)
}))
qq$serie <- factor(qq$serie, levels = unname(ETIQ[SER]))
fig_qq <- ggplot(qq, aes(teorico, muestral, colour = serie)) +
  geom_point(size = 0.25, alpha = 0.5, show.legend = FALSE) +
  geom_abline(slope = 1, intercept = 0, colour = "#D55E00",
              linetype = 2, linewidth = 0.35) +
  scale_colour_manual(values = PALETA_SERIES, drop = FALSE) +
  facet_wrap(~ serie, ncol = 3) +
  labs(x = "Cuantiles teóricos", y = "Cuantiles muestrales estandarizados")
guardar_figura(fig_qq, "figura05_cuantil_cuantil", alto = 5)

# --- Cuadro 18. Índice de cola de Hill ------------------------------------------
# Error estándar asintótico alpha/sqrt(k). Un índice menor que 4 implica que la
# curtosis muestral no converge.
hill_tab <- do.call(rbind, lapply(SER, function(s) {
  x <- ret[[s]]; n <- length(x)
  k5 <- floor(0.05 * n); k10 <- floor(0.10 * n)
  ad5 <- hill_est(x[x > 0], k5); ai5 <- hill_est(-x[x < 0], k5)
  data.frame(Serie = unname(ETIQ[s]),
             `alpha der. (5%)`  = ad5,
             `E.E. der.` = ad5 / sqrt(k5),
             `alpha der. (10%)` = hill_est(x[x > 0], k10),
             `alpha izq. (5%)`  = ai5,
             `E.E. izq.` = ai5 / sqrt(k5),
             `alpha izq. (10%)` = hill_est(-x[x < 0], k10),
             `Cuarto momento` = ifelse(min(ad5, ai5) > 4, "Existe", "Dudoso"),
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(hill_tab, "cuadro18_indice_hill")

# --- Figura 6. Perfiles de Hill, Bloque A ---------------------------------------
perf <- do.call(rbind, lapply(SER_A, function(s) {
  rbind(cbind(serie = unname(ETIQ[s]), hill_perfil(ret[[s]], "derecha")),
        cbind(serie = unname(ETIQ[s]), hill_perfil(ret[[s]], "izquierda")))
}))
perf$serie <- factor(perf$serie, levels = unname(ETIQ[SER_A]))
fig_hill <- ggplot(perf, aes(k, alpha, colour = cola, linetype = cola)) +
  geom_line(linewidth = 0.5) +
  geom_hline(yintercept = 4, colour = "#B22222", linetype = 3, linewidth = 0.35) +
  scale_colour_manual(values = PALETA_COLAS[c("derecha", "izquierda")]) +
  scale_linetype_manual(values = c("derecha" = "solid", "izquierda" = "dashed")) +
  facet_wrap(~ serie, scales = "free_x", ncol = 3) +
  labs(x = "Número de estadísticos de orden (k)", y = expression(hat(alpha)))
guardar_figura(fig_hill, "figura06_perfiles_hill", alto = 4.5)

# --- Cuadro 19. Distribuciones incondicionales sobre rendimientos estandarizados
# Máxima verosimilitud acotada (nu > 2 en la familia t); Delta BIC respecto de
# la mejor especificación de cada serie, señalada con asterisco.
dist_tab <- do.call(rbind, lapply(SER_A, function(s) {
  d <- ajusta_dist(ret[[s]])
  if (is.null(d)) return(NULL)
  cbind(Serie = unname(ETIQ[s]), d)
}))
guardar_cuadro(dist_tab, "cuadro19_distribuciones_candidatas")
