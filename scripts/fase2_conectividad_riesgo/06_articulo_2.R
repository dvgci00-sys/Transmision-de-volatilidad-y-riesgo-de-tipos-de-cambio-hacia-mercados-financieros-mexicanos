# =============================================================================
# Fase 2 | Artículo 2 (Capítulo 4 de la tesis)
# "Conectividad de volatilidad y riesgo entre tipos de cambio y los mercados
# financieros mexicanos"
#
# Arma, con los objetos que dejan las Etapas 2.0 a 2.3, las tablas y la figura
# del artículo (numeradas como en la versión enviada a la revista) y un cuadro
# con las cifras que cita su texto. Incluye el diagnóstico de estabilidad de
# los VAR móviles (radio espectral de la matriz compañera), que el artículo
# añadió después del protocolo y que no forma parte de la Etapa 2.3. No
# reestima nada de las etapas. La Tabla 2 (reglas de decisión) es texto y está
# en docs/fase2.md.
# =============================================================================

iniciar_fase("fase2/articulo_2", CFG)
E22 <- readRDS(here::here("data", "processed", "fase2", "etapa22.rds"))
E23 <- readRDS(here::here("data", "processed", "fase2", "etapa23.rds"))
asegurar(!is.null(E23$paneles_dinamicos), "La entrega de la Etapa 2.3 es anterior a esta versión; vuelva a ejecutar 04_etapa2_3_conectividad.R.")
FX <- unlist(CFG$fase2$nodos_fx)
MX <- c("IPC", "TIIE", "Bono_M")
ETQ <- c(MXN_USD = "MXN/USD", MXN_EUR = "MXN/EUR", MXN_GBP = "MXN/GBP", MXN_JPY = "MXN/JPY",
         IPC = "IPC", TIIE = "TIIE", Bono_M = "Bono M")
EST <- E23$estaticos
DIN <- E23$dinamicos
cifras <- list()
cifra <- function(seccion, descripcion, valor) cifras[[length(cifras) + 1L]] <<-
  data.frame(Seccion = seccion, Cifra = descripcion, Valor = valor, check.names = FALSE)

# --- Tabla 1. Sistemas estimados -----------------------------------------------------------------
SIS <- E23$sistemas
tabla1 <- data.frame(
  Sistema = c("Volatilidad, muestra principal", "Déficit esperado, muestra principal",
              "Volatilidad y déficit esperado, muestra extendida", "Cambios, muestra principal",
              "Cambios, muestra extendida", "Cambios, extensión sin TIIE"),
  Codigo = c("S1_sigma_A", "S1_EVT_A", "S3T_sigma_A", "S1_Delta_A", "S3_Delta_A", "S3T_Delta_A"))
tabla1 <- cbind(tabla1, SIS[match(tabla1$Codigo, SIS$Sistema), c("Nodos", "Desde", "Hasta", "Filas", "p_BIC")])
guardar_cuadro(tabla1, "tabla1_sistemas", decimales = 0)

# --- Tabla 3. Matriz de conectividad estática de la volatilidad --------------------------------------
matriz_dy <- function(est) {
  th <- est$theta; m <- est$metricas; n <- rownames(th)
  z <- data.frame(Nodo = unname(ETQ[n]), round(th, 4), FROM = round(m$FROM[n], 4), check.names = FALSE, row.names = NULL)
  names(z)[seq_along(n) + 1L] <- unname(ETQ[n])
  rbind(z, setNames(data.frame("TO", t(round(m$TO[n], 4)), round(m$TCI, 4)), names(z)),
        setNames(data.frame("NET", t(round(m$NET[n], 4)), NA_real_), names(z)))
}
guardar_cuadro(matriz_dy(EST$S1_sigma_A), "tabla3_matriz_de_volatilidad", decimales = 4)
th <- EST$S1_sigma_A$theta; th_b <- EST$S1_sigma_B$theta
fuera <- function(m) sum(m) - sum(diag(m))
cifra("4.2", "TCI de volatilidad, siete nodos, alineación simultánea (%)", EST$S1_sigma_A$metricas$TCI)
cifra("4.2", "Participaciones cruzadas dentro del bloque cambiario (pp)", fuera(th[FX, FX]))
cifra("4.2", "Participaciones cruzadas entre mercados mexicanos (pp)", fuera(th[MX, MX]))
cifra("4.2", "Participaciones del bloque cambiario en los mercados mexicanos (pp)", sum(th[MX, FX]))
cifra("4.2", "Participaciones de los mercados mexicanos en los cruces (pp)", sum(th[FX, MX]))
cifra("4.2", "NET del bloque cambiario, alineación simultánea (pp)", EST$S1_sigma_A$metricas$NET_FX)
cifra("4.2", "NET del bloque cambiario, alineación secuencial (pp)", EST$S1_sigma_B$metricas$NET_FX)
cifra("4.2", "Participaciones del bloque cambiario en los mercados mexicanos, secuencial (pp)", sum(th_b[MX, FX]))
cifra("4.2", "Participaciones de los mercados mexicanos en los cruces, secuencial (pp)", sum(th_b[FX, MX]))
for (s in MX) cifra("4.2", paste("Recibido desde el bloque cambiario por", ETQ[[s]], "(pp)"), EST$S1_sigma_A$metricas$FROM_FX_MX[[s]])
for (s in intersect(MX, names(EST$S1_EVT_A$metricas$FROM_FX_MX)))
  cifra("4.2", paste("Recibido desde el bloque cambiario por", ETQ[[s]], "en el sistema de déficit esperado (pp)"),
        EST$S1_EVT_A$metricas$FROM_FX_MX[[s]])

# --- Tabla 4. Métricas direccionales con intervalos bootstrap ----------------------------------------
fila_int <- function(sistema, metrica, etiqueta) {
  z <- E23$intervalos[[sistema]]; z <- z[z$Metrica == metrica, ]
  data.frame(Sistema = sistema, Metrica = etiqueta, Estimacion = z$Estimacion, IC_percentil_inf = z$LI,
             IC_percentil_sup = z$LS, IC_basico_inf = z$LI_basico, IC_basico_sup = z$LS_basico,
             Bloque = E23$bloque_usado[[sistema]], Salvaguarda = !is.na(E23$diagnosticos$bloque_registro[[sistema]]))
}
tabla4 <- rbind(fila_int("S1_sigma_A", "TCI", "Índice total"), fila_int("S1_sigma_A", "NET_FX", "NET del bloque cambiario"),
                fila_int("S1_sigma_A", "FROM_FX__IPC", "Recibido por el IPC"),
                fila_int("S1_sigma_A", "FROM_FX__Bono_M", "Recibido por el Bono M"),
                fila_int("S1_sigma_A", "FROM_FX__TIIE", "Recibido por la TIIE"),
                fila_int("S1_sigma_B", "TCI", "Índice total"), fila_int("S1_sigma_B", "NET_FX", "NET del bloque cambiario"),
                fila_int("S1_Delta_A", "TCI", "Índice total"), fila_int("S1_Delta_A", "NET_FX", "NET del bloque cambiario"))
guardar_cuadro(tabla4, "tabla4_inferencia_de_las_metricas_direccionales", decimales = 2)
CAL <- E23$diagnosticos$calibracion
for (g in list(c("S1_sigma_A", "S1_sigma_B", "S1_EVT_A", "S1_EVT_B", "S3T_sigma_A", "S3T_EVT_A"),
               c("S1_Delta_A", "S3_Delta_A", "S3T_Delta_A"))) {
  for (l in range(CAL$Bloque)) {
    z <- CAL$Sesgo[CAL$Sistema %in% g & CAL$Bloque == l]
    cifra("4.2", sprintf("Sesgo de mediana del TCI bootstrap, bloques de %d, %s (mínimo y máximo, pp)", l,
                         if ("S1_Delta_A" %in% g) "paneles de cambios" else "paneles de volatilidad y riesgo"),
          paste(formatC(range(z), format = "f", digits = 2), collapse = " a "))
  }
}
HOLM <- E23$resultados$holm
for (i in seq_len(nrow(HOLM))) cifra("4.2", paste("Valor p de réplicas,", HOLM$Componente[i]), HOLM$p_boot_unilateral[i])

# --- Semejanza entre las redes de riesgo y de volatilidad (H5) ----------------------------------------
cifra("4.2", "TCI de déficit esperado, seis nodos (%)", EST$S1_EVT_A$metricas$TCI)
cifra("4.2", "TCI de volatilidad, seis nodos (%)", EST$S1_sigma_comun_A$metricas$TCI)
cifra("4.2", "TCI de déficit esperado por FHS, seis nodos (%)", EST$S1_FHS_A$metricas$TCI)
H27 <- rbind(E23$resultados$h27, E23$resultados$h27_s1)
guardar_cuadro(H27, "cuadro_semejanza_entre_riesgo_y_volatilidad", decimales = 4)
cifra("4.2", "Correlación de las primeras diferencias de los TCI móviles de volatilidad y de déficit esperado",
      stats::cor(diff(merge(DIN$S3T_sigma_A$tci, DIN$S3T_EVT_A$tci, by = "Fecha")$TCI.x),
                 diff(merge(DIN$S3T_sigma_A$tci, DIN$S3T_EVT_A$tci, by = "Fecha")$TCI.y)))

# --- Tabla 5. Horizonte, robustez y Cholesky -----------------------------------------------------------
ROB <- E23$robustez$estatica
rob <- function(sistema, variante) { z <- ROB[ROB$Sistema == sistema & ROB$Robustez == variante, ]
  if (nrow(z) == 1L) c(z$TCI, z$NET_FX) else c(NA_real_, NA_real_) }
chol <- function(clave, lado) { m <- E23$cholesky[[clave]][[lado]]$metricas; c(m$TCI, m$NET_FX) }
variantes <- c("Principal" = "Principal", "Horizonte de 5 observaciones" = "H = 5",
               "Horizonte de 22 observaciones" = "H = 22", "Dos rezagos adicionales" = "p + 2 = 4",
               "Sin marzo y abril de 2020" = "Sin marzo--abril de 2020",
               "Sin fechas de horizonte múltiple" = "Sin horizontes múltiples",
               "Cruces ortogonalizados respecto del MXN/USD" = "Componentes idiosincráticos")
tabla5 <- do.call(rbind, lapply(names(variantes), function(v) {
  a <- rob("S1_sigma_A", variantes[[v]]); b <- rob("S1_EVT_A", variantes[[v]])
  data.frame(Especificacion = v, TCI_vol = a[1], NET_FX_vol = a[2], TCI_ES = b[1], NET_FX_ES = b[2])
}))
tabla5 <- rbind(tabla5,
  data.frame(Especificacion = "Cholesky, bloque cambiario primero", TCI_vol = chol("sigma", "FX_primero")[1],
             NET_FX_vol = chol("sigma", "FX_primero")[2], TCI_ES = chol("evt", "FX_primero")[1], NET_FX_ES = chol("evt", "FX_primero")[2]),
  data.frame(Especificacion = "Cholesky, mercados mexicanos primero", TCI_vol = chol("sigma", "MX_primero")[1],
             NET_FX_vol = chol("sigma", "MX_primero")[2], TCI_ES = chol("evt", "MX_primero")[1], NET_FX_ES = chol("evt", "MX_primero")[2]))
asegurar(!anyNA(tabla5[-1]), "Falta una variante de robustez en la entrega de la Etapa 2.3.")
guardar_cuadro(tabla5, "tabla5_horizonte_robustez_y_cholesky", decimales = 2)
cifra("4.3", "Rango de Cholesky del NET cambiario, volatilidad (pp)", tabla5$NET_FX_vol[8] - tabla5$NET_FX_vol[9])
cifra("4.3", "Rango de Cholesky del NET cambiario, déficit esperado (pp)", tabla5$NET_FX_ES[8] - tabla5$NET_FX_ES[9])

# --- Conectividad dinámica: resumen del índice móvil y del saldo neto ---------------------------------
tci7 <- DIN$S1_sigma_A$tci
cifra("4.4", "Ventanas del sistema de siete nodos", nrow(tci7))
cifra("4.4", "Mediana del TCI móvil, siete nodos (%)", stats::median(tci7$TCI))
cifra("4.4", "Desviación estándar del TCI móvil, siete nodos (pp)", stats::sd(tci7$TCI))
cifra("4.4", "Mínimo del TCI móvil, siete nodos (%), fecha", sprintf("%.2f, %s", min(tci7$TCI), format(tci7$Fecha[which.min(tci7$TCI)])))
cifra("4.4", "Máximo del TCI móvil, siete nodos (%), fecha", sprintf("%.2f, %s", max(tci7$TCI), format(tci7$Fecha[which.max(tci7$TCI)])))
net_bloque <- function(din) { z <- din$nodos[din$nodos$Nodo %in% FX, ]
  stats::aggregate(NET ~ Fecha, z, sum) }
n7 <- net_bloque(DIN$S1_sigma_A); n6 <- net_bloque(DIN$S3T_sigma_A)
cifra("4.4", "Ventanas con NET cambiario positivo, siete nodos (%)", 100 * mean(n7$NET > 0))
cifra("4.4", "Mediana del NET cambiario móvil, siete nodos (pp)", stats::median(n7$NET))
cifra("4.4", "Ventanas con NET cambiario positivo, seis nodos, muestra extendida (%)", 100 * mean(n6$NET > 0))
r <- rle(n7$NET < 0); fin <- cumsum(r$lengths); ini <- fin - r$lengths + 1L
k <- which(r$values)[which.max(r$lengths[r$values])]
cifra("4.4", "Tramo negativo más largo del NET cambiario, siete nodos",
      sprintf("%s a %s (%d ventanas)", format(n7$Fecha[ini[k]]), format(n7$Fecha[fin[k]]), r$lengths[k]))
nd <- DIN$S1_sigma_A$nodos
cifra("4.4", "Ventanas con MXN/USD como transmisor neto (%)", 100 * mean(nd$NET[nd$Nodo == "MXN_USD"] > 0))
for (s in MX) cifra("4.4", paste("Ventanas con", ETQ[[s]], "como receptor neto (%)"), 100 * mean(nd$NET[nd$Nodo == s] < 0))
cambios <- abs(diff(tci7$TCI))
cifra("4.4", "Cambio diario mediano del TCI, siete nodos (pp)", stats::median(cambios))
cifra("4.4", "Cambio diario máximo del TCI, siete nodos (pp), fecha", sprintf("%.2f, %s", max(cambios), format(tci7$Fecha[-1][which.max(cambios)])))
anual <- function(din, desde, hasta) mean(din$tci$TCI[din$tci$Fecha >= as.Date(desde) & din$tci$Fecha <= as.Date(hasta)])
for (a in c(2017, 2025, 2026)) cifra("4.4", sprintf("Promedio del TCI de volatilidad, seis nodos, %d (%%)", a),
                                     anual(DIN$S3T_sigma_A, paste0(a, "-01-01"), paste0(a, "-12-31")))
cifra("4.4", "Promedio del TCI de volatilidad, seis nodos, 1 de julio al 31 de diciembre de 2025 (%)",
      anual(DIN$S3T_sigma_A, "2025-07-01", "2025-12-31"))

# --- Tabla 6. Episodios de estrés ------------------------------------------------------------------------
EP <- E23$resultados$episodios; DH <- E23$diagnosticos$h23
tabla6 <- data.frame(Episodio = EP$Episodio, Inicio = EP$Inicio, Fin = EP$Fin, Ventanas = EP$Ventanas,
                     TCI_promedio = EP$TCI_promedio)
tabla6$TCI_maximo <- DH$TCI_maximo[match(EP$ID, DH$ID)]
tabla6$Fraccion_sobre_umbral <- DH$Fraccion_sobre_umbral[match(EP$ID, DH$ID)]
tabla6$Supera <- EP$Supera
guardar_cuadro(tabla6, "tabla6_episodios", decimales = 3)
cifra("4.4", "Umbral de H4: mediana más una desviación estándar del TCI móvil (%)", E23$diagnosticos$umbral_tci)
dentro <- Reduce(`|`, lapply(seq_len(nrow(EP)), function(i) tci7$Fecha >= EP$Inicio[i] & tci7$Fecha <= EP$Fin[i]))
cifra("4.4", "TCI promedio en las ventanas dentro de los episodios (%)", mean(tci7$TCI[dentro]))
cifra("4.4", "TCI promedio en las ventanas fuera de los episodios (%)", mean(tci7$TCI[!dentro]))

# --- Tabla 7. Componente común del MXN/USD ---------------------------------------------------------------
IDIO <- E23$robustez$factor_usd
etq_sis <- c(S1_sigma_A = "Volatilidad, principal", S1_EVT_A = "Déficit esperado, principal",
             S3T_sigma_A = "Volatilidad, extendida", S3T_EVT_A = "Déficit esperado, extendida",
             S3_Delta_A = "Cambios, siete nodos, extendida", S3T_Delta_A = "Cambios, seis nodos, extendida")
tabla7 <- IDIO[IDIO$Sistema %in% names(etq_sis), ]
tabla7 <- tabla7[match(intersect(names(etq_sis), tabla7$Sistema), tabla7$Sistema), ]
tabla7 <- data.frame(Sistema = unname(etq_sis[tabla7$Sistema]), TCI_principal = tabla7$TCI_principal,
                     TCI_ortogonalizado = tabla7$TCI_idiosincratico, NET_FX_principal = tabla7$NET_FX_principal,
                     NET_FX_ortogonalizado = tabla7$NET_FX_idiosincratico, Cambia_signo = tabla7$Cambia_signo)
guardar_cuadro(tabla7, "tabla7_componente_comun_del_dolar", decimales = 2)
R2 <- E23$diagnosticos$factor_usd_r2
for (i in seq_len(nrow(R2))) {
  cifra("4.5", paste("R2 de la proyección del log de la volatilidad de", R2$Serie[i], "sobre MXN/USD"), R2$R2_sigma[i])
  cifra("4.5", paste("R2 de la proyección del log del ES de", R2$Serie[i], "sobre MXN/USD"), R2$R2_EVT[i])
}

# --- Diagnóstico de estabilidad de los VAR móviles (posterior al protocolo) -----------------------------
radio_espectral <- function(A) {
  k <- nrow(A[[1L]]); p <- length(A)
  C <- matrix(0, k * p, k * p); C[seq_len(k), ] <- do.call(cbind, A)
  if (p > 1L) C[(k + 1L):(k * p), seq_len(k * (p - 1L))] <- diag(k * (p - 1L))
  max(Mod(eigen(C, only.values = TRUE)$values))
}
radios_moviles <- function(nm, W = CFG$fase2$ventana_conectividad) {
  d <- E23$paneles_dinamicos[[nm]]; x <- as.matrix(d[setdiff(names(d), "Fecha")]); p <- DIN[[nm]]$p
  fin <- seq.int(W, nrow(x))
  data.frame(Sistema = nm, Fecha = d$Fecha[fin],
             Radio = vapply(fin, function(t) radio_espectral(ajustar_var(x[(t - W + 1L):t, , drop = FALSE], p)$A), numeric(1)))
}
RADIOS <- do.call(rbind, lapply(c("S1_sigma_A", "S3T_sigma_A", "S3T_EVT_A"), radios_moviles))
estab <- do.call(rbind, lapply(split(RADIOS, RADIOS$Sistema), function(z) {
  d <- E23$paneles_dinamicos[[z$Sistema[1]]]
  data.frame(Sistema = z$Sistema[1], Ventanas = nrow(z), Inestables = sum(z$Radio >= 1), Radio_maximo = max(z$Radio),
             Fecha_radio_maximo = z$Fecha[which.max(z$Radio)],
             Radio_VAR_estatico = radio_espectral(ajustar_var(as.matrix(d[setdiff(names(d), "Fecha")]), DIN[[z$Sistema[1]]]$p)$A))
}))
guardar_cuadro(estab, "cuadro_estabilidad_de_los_var_moviles", decimales = 4)
extremos <- as.Date(c("2013-03-11", "2013-03-12", "2015-06-17", "2024-03-26"))
z <- RADIOS[RADIOS$Sistema == "S1_sigma_A" & RADIOS$Fecha %in% extremos, ]
guardar_cuadro(data.frame(Fecha = z$Fecha, NET_FX = n7$NET[match(z$Fecha, n7$Fecha)], TCI = tci7$TCI[match(z$Fecha, tci7$Fecha)],
                          Radio = z$Radio, Estable = z$Radio < 1), "cuadro_ventanas_fuera_del_eje", decimales = 4)

# --- Sección 4.1: modelos marginales y composición de la red ------------------------------------------------
DM <- E22$decision$diebold_mariano
for (i in seq_len(nrow(DM))) cifra("4.1", paste("Valor p de Diebold y Mariano, FIEGARCH frente a GARCH(1,1),", DM$Mercado[i]), DM$p[i])
CAN <- E22$completos$TIIE
cifra("4.1", "TIIE: parámetro fraccional del canónico", CAN$d)
cifra("4.1", "TIIE: grados de libertad de la t sesgada del canónico", CAN$forma)
EV <- E22$decision$evaluabilidad_cola; ev <- EV[EV$Mercado == "TIIE a 28 días", ]
cifra("4.1", "TIIE: ventanas históricas con ES de Pareto definido", sprintf("%d de %d", ev$Fronteras_con_ES, ev$Fronteras))
cifra("4.1", "TIIE: bloques del retrocontraste con ES de Pareto definido", sprintf("%d de %d", ev$Bloques_con_ES, ev$Bloques))
cifra("4.1", "TIIE: exponente de Hill de la cola adversa", ev$Hill_adversa)
POL <- E22$decision$varianza_en_politica
for (i in seq_len(nrow(POL))) cifra("4.1", paste("Fracción de la varianza en ventanas de cambio de la tasa objetivo,", POL[i, 1]),
                                    POL[i, grep("Fraccion|Fracción", names(POL))[1]])

# --- Figura 1. Conectividad móvil ---------------------------------------------------------------------------
serie <- function(nm, etiqueta) transform(DIN[[nm]]$tci, Serie = etiqueta)
pa <- rbind(serie("S1_sigma_A", "Volatilidad, siete nodos, muestra principal"),
            serie("S3T_sigma_A", "Volatilidad, seis nodos, muestra extendida"),
            serie("S3T_EVT_A", "Déficit esperado, seis nodos, muestra extendida"))
pb <- rbind(transform(n7, Serie = "Volatilidad, siete nodos, muestra principal"),
            transform(n6, Serie = "Volatilidad, seis nodos, muestra extendida"))
# Bandas de los episodios en dos tonos alternados, para distinguir los contiguos
eps <- data.frame(Inicio = EP$Inicio, Fin = EP$Fin, Tono = factor(seq_len(nrow(EP)) %% 2L))
bandas <- list(geom_rect(data = eps, aes(xmin = Inicio, xmax = Fin, ymin = -Inf, ymax = Inf, fill = Tono), inherit.aes = FALSE,
                         show.legend = FALSE), scale_fill_manual(values = c("grey86", "grey92")))
col3 <- c("#9DB2BF", "#526D82", "#1B3A5C")
ga <- ggplot(pa, aes(Fecha, TCI, colour = Serie)) + bandas +
  geom_hline(yintercept = E23$diagnosticos$umbral_tci, linetype = "dashed", colour = "grey40") +
  geom_line(linewidth = 0.3) + scale_colour_manual(values = col3) +
  labs(x = NULL, y = "Índice de conectividad total (%)", colour = NULL, subtitle = "(a)")
# Las ventanas fuera del eje del panel (b) se marcan en el borde con su valor
LIM_B <- c(-40, 95)
fuera_eje <- pb[pb$NET < LIM_B[1] | pb$NET > LIM_B[2], ]
fuera_eje <- fuera_eje[order(fuera_eje$Fecha), ]
grupo <- cumsum(c(TRUE, diff(as.numeric(fuera_eje$Fecha)) > 10))       # ventanas contiguas, una sola etiqueta
fuera_eje <- do.call(rbind, lapply(split(fuera_eje, grupo), function(z) data.frame(
  Fecha = z$Fecha[1], NET = z$NET[1], y = pmin(pmax(z$NET[1], LIM_B[1]), LIM_B[2]),
  Etiqueta = paste(formatC(z$NET, format = "f", digits = 2), collapse = " y "))))
gb <- ggplot(pb, aes(Fecha, NET, colour = Serie)) + bandas +
  geom_hline(yintercept = 0, colour = "grey30") + geom_line(linewidth = 0.3) +
  geom_text(data = fuera_eje, aes(Fecha, y, label = Etiqueta), inherit.aes = FALSE,
            size = 2.4, vjust = ifelse(fuera_eje$NET > 0, 1.2, -0.4), colour = "grey20") +
  coord_cartesian(ylim = LIM_B) + scale_colour_manual(values = col3[c(2, 3)]) +
  labs(x = NULL, y = "NET del bloque cambiario (pp)", colour = NULL, subtitle = "(b)")
guardar_figura(gridExtra::arrangeGrob(ga + theme(legend.position = "top"), gb + theme(legend.position = "top"), ncol = 1),
               "figura1_conectividad_movil", alto = 7)

CIFRAS <- do.call(rbind, cifras)
CIFRAS$Valor <- ifelse(is.na(suppressWarnings(as.numeric(CIFRAS$Valor))), CIFRAS$Valor,
                       formatC(suppressWarnings(as.numeric(CIFRAS$Valor)), format = "f", digits = 4))
guardar_cuadro(CIFRAS, "cifras_del_texto")
