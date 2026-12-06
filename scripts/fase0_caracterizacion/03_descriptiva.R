# =============================================================================
# Fase 0 | 03. Estadística descriptiva de los rendimientos
#
# Momentos, percentiles, volatilidad por episodio, volatilidad móvil y los ocho
# mayores movimientos de cada cruce con su cronología. Figuras 3 y 4 y cuadros
# 13 a 16. Los errores estándar de asimetría y curtosis son bootstrap.
# =============================================================================

W <- CFG$fase0$ventana_movil
A <- CFG$fase0$dias_anuales

# --- Figura 3. Rendimientos logarítmicos diarios --------------------------------
ret_l <- tidyr::pivot_longer(ret, -fecha, names_to = "serie", values_to = "r")
ret_l$serie <- factor(unname(ETIQ[ret_l$serie]), levels = unname(ETIQ[SER]))

fig_rend <- ggplot(ret_l, aes(fecha, r, colour = serie)) +
  geom_hline(yintercept = 0, colour = "#9FB3C2", linewidth = 0.2) +
  geom_line(linewidth = 0.25, show.legend = FALSE) +
  scale_colour_manual(values = PALETA_SERIES, drop = FALSE) +
  facet_wrap(~ serie, ncol = 3) +
  labs(x = NULL, y = "Rendimiento (%)")
guardar_figura(fig_rend, "figura03_rendimientos", alto = 5.5)

# --- Cuadro 13. Estadísticos descriptivos (curtosis en exceso) ------------------
# Primer uso de la secuencia aleatoria de la fase: 1,000 réplicas bootstrap
desc <- do.call(rbind, lapply(SER, function(s) {
  x <- ret[[s]]; n <- length(x)
  data.frame(
    Serie = unname(ETIQ[s]), n = n,
    Media = mean(x), `E.E. media` = sd(x) / sqrt(n),
    `t (mu=0)` = mean(x) / (sd(x) / sqrt(n)),
    `D.E.` = sd(x), `D.E. anual` = sd(x) * sqrt(A),
    Mediana = median(x), `Media rec. 5%` = mean(x, trim = 0.05),
    MAD = mad(x), `Mínimo` = min(x), `Máximo` = max(x),
    `Asimetría` = moments::skewness(x),
    `E.E. asim.` = ee_boot(x, moments::skewness),
    `Curtosis exc.` = moments::kurtosis(x) - 3,
    `E.E. curt.` = ee_boot(x, function(z) moments::kurtosis(z) - 3),
    check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(desc, "cuadro13_descriptivos_rendimientos")

# --- Cuadro 14. Percentiles -----------------------------------------------------
qs  <- c(.005, .01, .05, .25, .75, .95, .99, .995)
pct <- do.call(rbind, lapply(SER, function(s) {
  data.frame(Serie = unname(ETIQ[s]),
             as.list(stats::quantile(ret[[s]], qs)),
             check.names = FALSE, row.names = NULL)
}))
names(pct)[-1] <- paste0("P", format(100 * qs, trim = TRUE))
guardar_cuadro(pct, "cuadro14_percentiles")

# --- Cuadro 15. Volatilidad anualizada por episodio, Bloque A -------------------
episodios <- data.frame(
  nombre = c("Previo a la crisis (1999-2007)", "Crisis financiera global (2008-2009)",
             "Crisis del euro (2010-2012)", "Reversión monetaria de EE. UU. (2013)",
             "Petróleo y devaluación del yuan (2014-2016)",
             "Renegociación comercial (2017-2019)", "Pandemia (2020-2021)",
             "Ciclo restrictivo y crisis del gilt (2022-2023)",
             "Carry trade y reformas (2024-2026)"),
  ini = as.Date(c("1999-01-01", "2008-01-01", "2010-01-01", "2013-01-01", "2014-01-01",
                  "2017-01-01", "2020-01-01", "2022-01-01", "2024-01-01")),
  fin = as.Date(c("2007-12-31", "2009-12-31", "2012-12-31", "2013-12-31", "2016-12-31",
                  "2019-12-31", "2021-12-31", "2023-12-31", "2100-01-01")),
  stringsAsFactors = FALSE)

vol_ep <- do.call(rbind, lapply(seq_len(nrow(episodios)), function(i) {
  m <- ret$fecha >= episodios$ini[i] & ret$fecha <= episodios$fin[i]
  z <- data.frame(Episodio = episodios$nombre[i], n = sum(m), check.names = FALSE)
  for (s in SER_A) z[[unname(ETIQ[s])]] <- sd(ret[[s]][m]) * sqrt(A)
  z
}))
guardar_cuadro(vol_ep, "cuadro15_volatilidad_por_episodio")

# --- Figura 4. Volatilidad móvil anualizada, Bloque A ---------------------------
vm <- data.frame(fecha = ret$fecha)
for (s in SER_A)
  vm[[s]] <- as.numeric(zoo::rollapply(ret[[s]], W, sd, fill = NA,
                                       align = "right")) * sqrt(A)
vm_l <- stats::na.omit(tidyr::pivot_longer(vm, -fecha, names_to = "serie", values_to = "vol"))
vm_l$serie <- factor(unname(ETIQ[vm_l$serie]), levels = unname(ETIQ[SER_A]))

fig_vm <- ggplot(vm_l, aes(fecha, vol, colour = serie, linetype = serie)) +
  geom_line(linewidth = 0.5) +
  scale_colour_manual(values = PALETA_SERIES, drop = FALSE) +
  scale_linetype_manual(values = TIPOS_SERIES, drop = FALSE) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE), linetype = "none") +
  labs(x = NULL, y = "Volatilidad anualizada (%)")
guardar_figura(fig_vm, "figura04_volatilidad_movil", alto = 3.8)

# --- Cuadro 16. Ocho mayores movimientos absolutos por serie (Bloque A) --------
# La cronología (data/referencia/eventos_extremos.csv) documenta coincidencia
# temporal con fuentes oficiales; no constituye una prueba causal.
extremos <- do.call(rbind, lapply(SER_A, function(s) {
  o <- order(abs(ret[[s]]), decreasing = TRUE)[1:8]
  data.frame(Serie = unname(ETIQ[s]), Fecha = format(ret$fecha[o]),
             `Rendimiento (%)` = ret[[s]][o],
             check.names = FALSE, row.names = NULL)
}))
eventos_ext <- utils::read.csv(here::here("data", "referencia", "eventos_extremos.csv"),
                               stringsAsFactors = FALSE, fileEncoding = "UTF-8")
extremos$Evento <- eventos_ext$evento[match(extremos$Fecha, eventos_ext$fecha)]
extremos$Evento[is.na(extremos$Evento)] <- paste(
  "No se localizó un evento económico verificable para esta fecha;",
  "se recomienda comprobar el dato de origen.")
guardar_cuadro(extremos, "cuadro16_movimientos_extremos")
