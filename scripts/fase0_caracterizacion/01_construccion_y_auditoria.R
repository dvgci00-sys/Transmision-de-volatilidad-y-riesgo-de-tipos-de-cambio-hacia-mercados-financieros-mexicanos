# =============================================================================
# Fase 0 | 01. Construcción de las series y auditoría de datos
#
# Construye los cinco cruces del peso (Bloque A) y los cuatro componentes
# externos contra el dólar (Bloque B) a partir de la H.10, verifica las
# identidades de arbitraje triangular y audita cobertura, rendimientos nulos y
# plausibilidad. Aquí se documenta el régimen administrado del yuan.
# Cuadros 2 a 7 y figura 1.
# =============================================================================

fx  <- construir_tipos_cambio(leer_tipos_cambio(CFG), CFG$muestra$inicio, CFG$muestra$fin)
niv <- fx$niv
ret <- fx$ret
n_obs <- nrow(ret)

# --- Cuadro 2. Verificación de las identidades de construcción ----------------
verif <- do.call(rbind, lapply(names(MAPA), function(cr) {
  m   <- MAPA[[cr]]
  err <- max(abs(ret[[cr]] - (ret$MXN_USD + m$s * ret[[m$ext]])))
  data.frame(Identidad = paste0(ETIQ[cr], " = MXN/USD ",
                                ifelse(m$s > 0, "+ ", "- "), ETIQ[m$ext]),
             `Error máximo` = err, check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(verif, "cuadro02_identidades_triangulares", decimales = NULL)

# --- Cuadro 3. Cobertura de la muestra -----------------------------------------
cobertura <- data.frame(
  Concepto = c("Registros en el archivo de origen",
               "Fechas sin cotización en ninguna serie (feriados de EE. UU.)",
               "Fechas con cotización parcial (descartadas)",
               "Observaciones en niveles tras la intersección",
               "Rendimientos disponibles",
               "Fecha inicial", "Fecha final", "Años de cobertura"),
  Valor = c(format(fx$conteo$n_bruto, big.mark = ","),
            format(fx$conteo$n_feriado, big.mark = ","),
            format(fx$conteo$n_parcial, big.mark = ","),
            format(nrow(niv), big.mark = ","),
            format(n_obs, big.mark = ","),
            format(min(niv$fecha)), format(max(niv$fecha)),
            sprintf("%.2f", as.numeric(diff(range(niv$fecha))) / 365.25)),
  stringsAsFactors = FALSE)
guardar_cuadro(cobertura, "cuadro03_cobertura_muestra")

# --- Cuadro 4. Rendimientos disponibles por serie ------------------------------
cob_serie <- do.call(rbind, lapply(SER, function(s) {
  x <- ret[[s]]
  data.frame(Serie = unname(ETIQ[s]), Bloque = ifelse(s %in% SER_A, "A", "B"),
             n = length(x), `Media (%)` = mean(x), `D.E. (%)` = sd(x),
             `Mínimo` = min(x), `Máximo` = max(x),
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(cob_serie, "cuadro04_rendimientos_por_serie")

# --- Cuadro 5. Rendimientos exactamente nulos y rachas -------------------------
ceros <- do.call(rbind, lapply(SER, function(s) {
  x <- ret[[s]]
  data.frame(Serie = unname(ETIQ[s]), Bloque = ifelse(s %in% SER_A, "A", "B"),
             `Días con r = 0` = sum(x == 0),
             `Proporción (%)` = 100 * mean(x == 0),
             `Racha máxima` = racha_ceros(x),
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(ceros, "cuadro05_rendimientos_nulos")

# --- Cuadro 6. Componente externo del yuan por régimen cambiario ----------------
# Fijo hasta julio de 2005, flotación administrada hasta agosto de 2015 y después
cortes_cny <- as.Date(c("1999-01-01", CFG$fase0$cortes_cny, "2100-01-01"))
etiq_reg   <- c("Anterior a jul-2005", "Jul-2005 a ago-2015", "Posterior a ago-2015")

cny_sub <- do.call(rbind, lapply(1:3, function(i) {
  m <- ret$fecha >= cortes_cny[i] & ret$fecha < cortes_cny[i + 1]
  x <- ret$CNY_USD[m]
  data.frame(Periodo = etiq_reg[i], n = length(x), `D.E. (%)` = sd(x),
             `Días con r = 0` = sum(x == 0),
             `Proporción (%)` = 100 * mean(x == 0),
             `Racha máxima` = racha_ceros(x),
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(cny_sub, "cuadro06_cny_por_regimen")

# --- Figura 1. Componente externo del yuan: nivel y rendimientos ---------------
g1 <- ggplot(niv, aes(fecha, CNY_USD)) +
  geom_line(linewidth = 0.45, colour = unname(PALETA_SERIES["CNY/USD"])) +
  geom_vline(xintercept = cortes_cny[2:3], linetype = 2,
             colour = "#D55E00", linewidth = 0.35) +
  labs(x = NULL, y = "CNY por USD", title = "Nivel")
g2 <- ggplot(ret, aes(fecha, CNY_USD)) +
  geom_hline(yintercept = 0, colour = "#9FB3C2", linewidth = 0.25) +
  geom_line(linewidth = 0.35, colour = unname(PALETA_SERIES["CNY/USD"])) +
  geom_vline(xintercept = cortes_cny[2:3], linetype = 2,
             colour = "#D55E00", linewidth = 0.35) +
  labs(x = NULL, y = "Rendimiento (%)", title = "Rendimientos")
guardar_figura(gridExtra::arrangeGrob(g1, g2, ncol = 2),
               "figura01_cny_nivel_y_rendimientos", alto = 2.5)

# --- Cuadro 7. Volatilidad de los componentes externos -------------------------
plaus <- do.call(rbind, lapply(SER_B, function(s) {
  x <- ret[[s]]
  data.frame(`Componente externo` = unname(ETIQ[s]),
             `D.E. diaria (%)` = sd(x),
             `D.E. anualizada (%)` = sd(x) * sqrt(CFG$fase0$dias_anuales),
             `Curtosis en exceso` = moments::kurtosis(x) - 3,
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(plaus, "cuadro07_volatilidad_componentes_externos")

# Series de trabajo que heredan las fases siguientes
guardar_procesado(niv, "tipos_cambio_niveles")
guardar_procesado(ret, "tipos_cambio_rendimientos")
