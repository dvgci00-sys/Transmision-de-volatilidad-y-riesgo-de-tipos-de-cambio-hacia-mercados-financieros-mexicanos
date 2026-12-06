# =============================================================================
# Fase 0 | 10. Estructura multivariada y descomposición de varianza
#
# Descomposición exacta de la varianza de cada cruce entre el factor
# peso-dólar y su componente externo, correlaciones, condicionamiento de los
# paneles candidatos, dependencia de cola y contraste de correlación
# condicional constante. Cuadros 40 a 47 y figuras 8 a 10.
# =============================================================================

W <- CFG$fase0$ventana_movil

# --- Cuadro 40. Descomposición exacta de la varianza ----------------------------
# Las tres participaciones suman 100% por construcción
vu <- var(ret$MXN_USD)
desc_var <- do.call(rbind, lapply(names(MAPA), function(cr) {
  m  <- MAPA[[cr]]; ex <- m$ext; sg <- m$s
  vc <- var(ret[[cr]]); ve <- var(ret[[ex]])
  cv <- cov(ret$MXN_USD, ret[[ex]])
  data.frame(Cruce = unname(ETIQ[cr]), `Comp. externo` = unname(ETIQ[ex]),
             `D.E. cruce (%)` = sqrt(vc), `D.E. externo (%)` = sqrt(ve),
             `Corr(MXN/USD, ext.)` = cor(ret$MXN_USD, ret[[ex]]),
             `% por MXN/USD` = 100 * vu / vc,
             `% por comp. externo` = 100 * ve / vc,
             `% por covarianza` = 100 * 2 * sg * cv / vc,
             `R2 contra MXN/USD` = cor(ret[[cr]], ret$MXN_USD)^2,
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(desc_var, "cuadro40_descomposicion_varianza")

# --- Figura 8. Participación móvil del componente externo -----------------------
part <- do.call(rbind, lapply(names(MAPA), function(cr) {
  ex <- MAPA[[cr]]$ext
  ve <- zoo::rollapply(ret[[ex]], W, var, fill = NA, align = "right")
  vc <- zoo::rollapply(ret[[cr]], W, var, fill = NA, align = "right")
  data.frame(fecha = ret$fecha, serie = unname(ETIQ[cr]),
             part = 100 * as.numeric(ve) / as.numeric(vc))
}))
part <- stats::na.omit(part)
part$serie <- factor(part$serie, levels = unname(ETIQ[names(MAPA)]))
fig_part <- ggplot(part, aes(fecha, part, colour = serie)) +
  geom_line(linewidth = 0.45, show.legend = FALSE) +
  scale_colour_manual(values = PALETA_SERIES, drop = FALSE) +
  facet_wrap(~ serie, ncol = 2, scales = "free_y") +
  labs(x = NULL, y = "Participación del componente externo (%)")
guardar_figura(fig_part, "figura08_participacion_componente_externo", alto = 4)

# --- Cuadros 41 a 43. Matrices de correlación -----------------------------------
mat_cor <- function(cols, metodo) {
  M <- cor(ret[, cols], method = metodo)
  d <- as.data.frame(M)
  names(d) <- unname(ETIQ[cols])
  cbind(Serie = unname(ETIQ[cols]), d)
}
guardar_cuadro(mat_cor(SER_A, "pearson"),  "cuadro41_correlacion_pearson_bloque_a")
guardar_cuadro(mat_cor(SER_A, "spearman"), "cuadro42_correlacion_spearman_bloque_a")
guardar_cuadro(mat_cor(SER_B, "pearson"),  "cuadro43_correlacion_pearson_bloque_b")

# --- Cuadro 44. Condicionamiento por panel candidato ----------------------------
paneles_candidatos <- list(
  "USD, EUR, JPY"           = c("MXN_USD", "MXN_EUR", "MXN_JPY"),
  "USD, EUR, JPY, GBP"      = c("MXN_USD", "MXN_EUR", "MXN_JPY", "MXN_GBP"),
  "USD, EUR, JPY, CNY"      = c("MXN_USD", "MXN_EUR", "MXN_JPY", "MXN_CNY"),
  "USD, EUR, JPY, GBP, CNY" = c("MXN_USD", "MXN_EUR", "MXN_JPY", "MXN_GBP", "MXN_CNY"))

cond <- do.call(rbind, lapply(names(paneles_candidatos), function(nm) {
  ev <- eigen(cor(ret[, paneles_candidatos[[nm]]]), only.values = TRUE)$values
  data.frame(Panel = nm, k = length(ev),
             `Valor propio mínimo` = min(ev), `Valor propio máximo` = max(ev),
             `Número de condición` = max(ev) / min(ev),
             `Raíz del número de condición` = sqrt(max(ev) / min(ev)),
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(cond, "cuadro44_condicionamiento_paneles_candidatos")

# --- Figura 9. Correlación móvil de cada cruce contra MXN/USD ------------------
cm <- do.call(rbind, lapply(names(MAPA), function(cr) {
  z <- zoo::rollapply(cbind(ret$MXN_USD, ret[[cr]]), W,
                      function(m) cor(m[, 1], m[, 2]),
                      by.column = FALSE, fill = NA, align = "right")
  data.frame(fecha = ret$fecha, serie = unname(ETIQ[cr]), rho = as.numeric(z))
}))
cm <- stats::na.omit(cm)
cm$serie <- factor(cm$serie, levels = unname(ETIQ[names(MAPA)]))
fig_cm <- ggplot(cm, aes(fecha, rho, colour = serie, linetype = serie)) +
  geom_hline(yintercept = 0, colour = "#9FB3C2", linewidth = 0.25) +
  geom_line(linewidth = 0.5) +
  scale_colour_manual(values = PALETA_SERIES, drop = FALSE) +
  scale_linetype_manual(values = TIPOS_SERIES, drop = FALSE) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE), linetype = "none") +
  labs(x = NULL, y = "Correlación con MXN/USD")
guardar_figura(fig_cm, "figura09_correlacion_movil", alto = 3.8)

# --- Figura 10. Correlaciones de excedencia contra MXN/USD ----------------------
exc <- do.call(rbind, lapply(names(MAPA), function(cr) {
  e <- corr_excedencia(ret$MXN_USD, ret[[cr]])
  rbind(data.frame(serie = unname(ETIQ[cr]), umbral = e$umbral,
                   cola = "Superior", rho = e$rho_sup),
        data.frame(serie = unname(ETIQ[cr]), umbral = e$umbral,
                   cola = "Inferior", rho = e$rho_inf))
}))
exc <- stats::na.omit(exc)
exc$serie <- factor(exc$serie, levels = unname(ETIQ[names(MAPA)]))
fig_exc <- ggplot(exc, aes(umbral, rho, colour = cola, linetype = cola)) +
  geom_hline(yintercept = 0, colour = "#9FB3C2", linewidth = 0.25) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
  scale_colour_manual(values = PALETA_COLAS[c("Superior", "Inferior")]) +
  scale_linetype_manual(values = c("Superior" = "solid", "Inferior" = "dashed")) +
  facet_wrap(~ serie, ncol = 4) +
  labs(x = "Umbral (desviaciones estándar)", y = "Correlación condicionada")
guardar_figura(fig_exc, "figura10_correlacion_de_excedencia", alto = 3.4)

# --- Cuadro 45. Dependencia de cola con intervalos bootstrap al 95% ------------
# Estimación no paramétrica en el cuantil 0.95 con 500 réplicas
td <- do.call(rbind, lapply(names(MAPA), function(cr)
  cbind(Par = paste("MXN/USD -", unname(ETIQ[cr])),
        dep_cola(ret$MXN_USD, ret[[cr]], u = 0.95))))
names(td) <- c("Par", "lambda_U", "IC inf. U", "IC sup. U",
               "lambda_L", "IC inf. L", "IC sup. L")
guardar_cuadro(td, "cuadro45_dependencia_de_cola")

# --- Cuadro 46. Correlación condicional constante (implementación propia) -------
panel_es <- SER_A
es_tab <- do.call(rbind, lapply(c(2, 5, 10), function(s) {
  z <- test_ccc(ret[, panel_es], s = s)
  if (!isTRUE(z$ok))
    return(data.frame(`Rezagos` = s, `Estadístico` = NA_real_,
                      `Grados de libertad` = NA_real_, `Valor p` = NA_real_,
                      check.names = FALSE))
  data.frame(`Rezagos` = s, `Estadístico` = as.numeric(z$estadistico),
             `Grados de libertad` = as.numeric(z$gl), `Valor p` = as.numeric(z$p),
             check.names = FALSE)
}))
guardar_cuadro(es_tab, "cuadro46_correlacion_constante_engle_sheppard")

# --- Cuadro 47. Implementación de referencia (rmgarch::DCCtest) ----------------
# Las dos implementaciones difieren en el orden de rezago y en la
# estandarización, así que se comparan por el sentido de la decisión.
es_pkg <- try(rmgarch::DCCtest(as.matrix(ret[, panel_es]),
                               garchOrder = c(1, 1), n.lags = 1,
                               solver = "solnp"), silent = TRUE)
extrae_valor <- function(obj, patron) {
  if (inherits(obj, "try-error") || is.null(names(obj))) return(NA_real_)
  i <- grep(patron, names(obj), ignore.case = TRUE)
  if (!length(i)) return(NA_real_)
  v <- suppressWarnings(as.numeric(obj[[i[1]]]))
  if (!length(v)) NA_real_ else v[1]
}
guardar_cuadro(data.frame(
  `Estadístico`        = extrae_valor(es_pkg, "stat"),
  `Grados de libertad` = extrae_valor(es_pkg, "^d(of|f)|degree"),
  `Valor p`            = extrae_valor(es_pkg, "p\\.?val|pvalue"),
  check.names = FALSE), "cuadro47_correlacion_constante_rmgarch")
