# =============================================================================
# Fase 2 | Artículo 3 (Capítulo 5 de la tesis)
# "Riesgo de cola condicional entre tipos de cambio y los mercados
# financieros mexicanos"
#
# Arma, con los objetos que deja la Etapa 2.4 (y la 2.3 para la comparación
# con la conectividad de volatilidad), las tablas y las figuras del artículo
# (numeradas como en la versión enviada a la revista) y un cuadro con las
# cifras que cita su texto. No reestima nada.
# =============================================================================

iniciar_fase("fase2/articulo_3", CFG)
E24 <- readRDS(here::here("data", "processed", "fase2", "etapa24.rds"))
FX <- unlist(CFG$fase2$nodos_fx)
MX <- c("IPC", "Bono_M", "TIIE")                                   # orden de las tablas del artículo
ETQ <- c(MXN_USD = "MXN/USD", MXN_EUR = "MXN/EUR", MXN_GBP = "MXN/GBP", MXN_JPY = "MXN/JPY",
         IPC = "IPC", TIIE = "TIIE", Bono_M = "Bono M")
UNIDAD <- c(IPC = "pp", Bono_M = "pb", TIIE = "pb")
cifras <- list()
cifra <- function(seccion, descripcion, valor) cifras[[length(cifras) + 1L]] <<-
  data.frame(Seccion = seccion, Cifra = descripcion, Valor = valor, check.names = FALSE)
rango <- function(x, d = 3) paste(formatC(range(x), format = "f", digits = d), collapse = " a ")
I <- E24$INTERVALOS
celdas <- function(tipo, variante, tau) {
  z <- I[I$Tipo == tipo & I$Variante == variante & abs(I$Tau - tau) < 1e-9 & I$Fuente %in% FX & I$Receptor %in% MX, ]
  z[order(match(z$Receptor, MX), match(z$Fuente, FX)), ]
}

# --- Tabla 1. Delta CoVaR principal (W01) en 0.99 con intervalos, y en 0.95 --------------------------
d99 <- celdas("D", "W01", 0.99); d95 <- celdas("D", "W01", 0.95)
tabla1 <- data.frame(Cruce = unname(ETQ[d99$Fuente]), Receptor = paste0(ETQ[d99$Receptor], " (", UNIDAD[d99$Receptor], ")"),
                     Delta_099 = d99$Estimacion, IC_percentil_inf = d99$LI, IC_percentil_sup = d99$LS,
                     IC_basico_inf = d99$LI_basico, IC_basico_sup = d99$LS_basico,
                     Delta_095 = d95$Estimacion[match(paste(d99$Fuente, d99$Receptor), paste(d95$Fuente, d95$Receptor))],
                     Bloque = d99$Bloque, Uso = d99$Uso)
guardar_cuadro(tabla1, "tabla1_covar_principal", decimales = 3)
for (m in MX) cifra("3.1", paste("Delta CoVaR principal en 0.99 hacia", ETQ[[m]], "(mínimo a máximo entre cruces)"),
                    rango(d99$Estimacion[d99$Receptor == m]))
cm <- celdas("CM", "W01", 0.99); ce <- celdas("CE", "W01", 0.99)
for (m in c("IPC", "Bono_M")) {
  cifra("3.1", paste("CoVaR mediano y de estrés promedio en 0.99,", ETQ[[m]]),
        sprintf("%.2f a %.2f", mean(cm$Estimacion[cm$Receptor == m]), mean(ce$Estimacion[ce$Receptor == m])))
  cifra("3.1", paste("Aumento del CoVaR respecto del mediano en 0.99,", ETQ[[m]], "(%, mínimo a máximo)"),
        rango(100 * (ce$Estimacion / cm$Estimacion - 1)[ce$Receptor == m], 1))
}
cifra("3.1", "Pares que excluyen el cero bajo ambas construcciones en 0.99", sum(d99$Distinto_de_cero))
cifra("3.1", "Pares que excluyen el cero solo con el intervalo básico en 0.99", sum(d99$Excluye_cero_basico & !d99$Excluye_cero_percentil))
CAL <- E24$CALIBRACION
for (k in seq_len(nrow(CAL))) cifra("3.1", sprintf("Salvaguarda de centrado, %s en %.2f, bloques de %d: sesgo relativo y fracción bajo la estimación",
                                                    CAL$Variante[k], CAL$Tau[k], CAL$Bloque[k]),
                                    sprintf("%.4f; %.3f; %s", CAL$Sesgo_relativo[k], CAL$Fraccion_debajo[k], if (CAL$Pasa[k]) "pasa" else "no pasa"))
cifra("3.1", "Ruta analítica: cobertura media de las rotaciones", E24$COBERTURA_FAMILIA)
for (k in seq_len(nrow(E24$COBERTURA_CELDA))) cifra("3.1", paste("Ruta analítica: cobertura de las rotaciones,", E24$COBERTURA_CELDA$Par[k]),
                                                   E24$COBERTURA_CELDA$Cobertura[k])
H6 <- E24$HOLM_E06
cifra("3.1", "Ruta analítica: menor valor p sin ajustar y su par", sprintf("%.4f (%s)", min(H6$p), H6$Componente[which.min(H6$p)]))
cifra("3.1", "Ruta analítica: rechazos tras Holm", sum(H6$Rechaza_05))
for (k in seq_len(nrow(E24$E06_POR_K))) cifra("3.1", sprintf("Ruta analítica con %d rezagos: cruces que cumplen la condición", E24$E06_POR_K$K[k]),
                                             E24$E06_POR_K$Cruces_que_cumplen[k])
cifra("3.1", "TIIE: fracción de días de estrés cambiario en que la TIIE cambió", E24$FRAC_MOVIO)
cifra("3.1", "TIIE: coincidencia promedio con una fecha de cambio de la tasa objetivo", E24$FRAC_COND)
cifra("3.1", "TIIE: proporción base de días de decisión", E24$TASA_BASE_POLITICA)
W4 <- E24$W04[E24$W04$Direccion == "FX->MX", ]
for (m in MX) cifra("3.1", paste("Delta por excedencia en 0.95 hacia", ETQ[[m]], "(mínimo a máximo)"),
                    rango(W4$Delta[W4$Receptor == m & abs(W4$Tau - 0.95) < 1e-9], 2))
cifra("3.1", "Celdas de excedencia en 0.99 en el máximo de su submuestra", sum(W4$En_maximo[abs(W4$Tau - 0.99) < 1e-9]))

# --- Tabla 2. Sensibilidades del Delta CoVaR principal ---------------------------------------------------
guardar_cuadro(E24$ROBUSTEZ, "tabla2_sensibilidades", decimales = 3)

# --- Tabla 3. Delta CoVaR sobre residuos estandarizados (W03) en 0.99 -------------------------------------
z99 <- celdas("D", "W03", 0.99)
guardar_cuadro(data.frame(Cruce = unname(ETQ[z99$Fuente]), Receptor = unname(ETQ[z99$Receptor]), Delta = z99$Estimacion,
                          IC_percentil_inf = z99$LI, IC_percentil_sup = z99$LS, IC_basico_inf = z99$LI_basico,
                          IC_basico_sup = z99$LS_basico, Bloque = z99$Bloque, Uso = z99$Uso),
               "tabla3_covar_sobre_residuos", decimales = 3)
zi <- I[I$Tipo == "D" & I$Variante == "W03" & abs(I$Tau - 0.99) < 1e-9 & I$Fuente %in% MX & I$Receptor %in% FX, ]
for (k in which(zi$Distinto_de_cero)) cifra("3.2", sprintf("Dirección inversa con intervalo que excluye el cero: %s hacia %s",
                                                           ETQ[[zi$Fuente[k]]], ETQ[[zi$Receptor[k]]]), zi$Estimacion[k])

# --- Tabla 4. Delta CoVaR normalizado sobre pérdidas y residuos (H2) ---------------------------------------
H25 <- E24$H25[order(match(E24$H25$Receptor, MX), match(E24$H25$Fuente, FX)), ]
guardar_cuadro(data.frame(Cruce = unname(ETQ[H25$Fuente]), Receptor = unname(ETQ[H25$Receptor]), N_perdidas = H25$Estimacion_W01,
                          N_residuos = H25$Estimacion_W03, Menor_con_signo = H25$Atenua, Menor_valor_absoluto = H25$Menor_magnitud),
               "tabla4_normalizado_perdidas_y_residuos", decimales = 3)
cifra("3.2", "Pares con el normalizado menor en residuos que en pérdidas (con signo)", sum(H25$Atenua))
cifra("3.2", "Pares con el normalizado menor en valor absoluto", sum(H25$Menor_magnitud))
for (m in c("IPC", "Bono_M")) cifra("3.2", paste("Razón residuos entre pérdidas del normalizado,", ETQ[[m]], "(mínimo a máximo)"),
                                    rango((H25$Estimacion_W03 / H25$Estimacion_W01)[H25$Receptor == m], 2))
cifra("3.2", "Rango intercuartílico de los receptores (IPC pp, TIIE pb, Bono M pb)",
      paste(formatC(E24$RIC_RECEPTOR, format = "f", digits = 3), collapse = "; "))

# --- Tabla 5. Conectividad cuantílica estática -----------------------------------------------------------------
TQ <- E24$TCI_TODOS
med <- function(s, col) TQ[[col]][TQ$Sistema == s & abs(TQ$Tau - 0.5) < 1e-9]
TQ$Brecha_M <- TQ$TCI - vapply(TQ$Sistema, med, numeric(1), col = "TCI")
TQ$Brecha_S <- TQ$TCI_centrada - vapply(TQ$Sistema, med, numeric(1), col = "TCI_centrada")
guardar_cuadro(data.frame(Muestra = ifelse(TQ$Sistema == "S1", "2003-2024", "2003-2026"), Cuantil = TQ$Tau, TCI_M = TQ$TCI,
                          TCI_S = TQ$TCI_centrada, Brecha_M = TQ$Brecha_M, Brecha_S = TQ$Brecha_S,
                          Media_residual_max = TQ$Media_residual_max, Modulo_companera = TQ$Modulo_companera),
               "tabla5_conectividad_cuantilica", decimales = 2)

# --- Tabla 6. Cobertura de la predicción móvil del cuantil 0.95 ---------------------------------------------------
R <- E24$RETRO
R$Grupo <- ifelse(R$Direccion == "FX->MX", paste("Cruce a", ETQ[R$Receptor]), "Mercado a cruce")
tabla6 <- do.call(rbind, lapply(split(R, list(R$Variante, R$Grupo), drop = TRUE), function(z) data.frame(
  Variante = ifelse(z$Variante[1] == "W01", "Pérdidas", "Residuos"), Direccion = z$Grupo[1], Trayectorias = nrow(z),
  Mediana = stats::median(z$Cobertura), Minimo = min(z$Cobertura), Maximo = max(z$Cobertura),
  Rechazos_UC = sum(z$Rechaza_uc), Rechazos_CC = sum(z$Rechaza_cc), Independencia_p_menor_005 = sum(z$p_ind < 0.05))))
tabla6 <- tabla6[order(tabla6$Variante, match(tabla6$Direccion, c("Cruce a IPC", "Cruce a Bono M", "Cruce a TIIE", "Mercado a cruce"))), ]
guardar_cuadro(tabla6, "tabla6_cobertura_de_la_prediccion_movil", decimales = 4)

# --- Tabla 7. Magnitudes económicas -------------------------------------------------------------------------------
TR <- E24$TRAD; BO <- E24$BONO
fila7 <- function(m, delta, pesos) data.frame(Receptor = paste0(ETQ[[m]], " (", UNIDAD[[m]], ")"), Delta_mediano = stats::median(delta),
  Delta_minimo = min(delta), Delta_maximo = max(delta), Pesos_medianos = stats::median(pesos), Pesos_minimos = min(pesos),
  Pesos_maximos = max(pesos))
tabla7 <- rbind(fila7("IPC", TR$Delta[TR$Receptor == "IPC"], TR$Pesos_exacta[TR$Receptor == "IPC"]),
                fila7("Bono_M", BO$Delta, BO$Pesos_total),
                fila7("TIIE", TR$Delta[TR$Receptor == "TIIE"], TR$Pesos[TR$Receptor == "TIIE"]))
guardar_cuadro(tabla7, "tabla7_magnitudes_economicas", decimales = 3)
cifra("3.5", "IPC: pesos medianos por millón con la aproximación lineal", stats::median(TR$Pesos[TR$Receptor == "IPC"]))
cifra("3.5", "Bono M: pesos medianos por millón y por año de duración modificada", stats::median(TR$Pesos[TR$Receptor == "Bono_M"]))
cifra("3.5", "Bono M: diferencia entre la aproximación por duración y la valuación con convexidad (mediana, pesos)",
      stats::median(BO$Pesos_duracion) - stats::median(BO$Pesos_total))
AP <- E24$APRECIACION
for (k in seq_len(nrow(AP))) cifra("3.5", sprintf("MXN/USD: razón apreciación entre depreciación del desplazamiento, %s en %.2f",
                                                  AP$Receptor[k], AP$Tau[k]), AP$Razon_intensidad[k])
cifra("3.5", "Correlación de rangos entre el NET bilateral de volatilidad y el Delta CoVaR normalizado (con signo)",
      E24$SEMEJANZA$Correlacion_de_rangos[1])
cifra("3.5", "Correlación de rangos con el valor absoluto del Delta CoVaR", E24$rho_mag)
for (k in names(E24$RHO_DENTRO)) cifra("3.5", paste("Correlación de rangos dentro del receptor", ETQ[[k]]), E24$RHO_DENTRO[[k]])

# --- Dinámica: Delta CoVaR móvil y conectividad cuantílica móvil -------------------------------------------------------
D <- E24$DIN[E24$DIN$Variante == "W01" & E24$DIN$Direccion == "FX->MX", ]
cifra("3.4", "Ventanas por trayectoria del Delta CoVaR móvil", max(table(paste(D$Fuente, D$Receptor))))
pos <- stats::aggregate(Delta ~ Fuente + Receptor, D, function(x) 100 * mean(x > 0))
for (m in c("IPC", "Bono_M")) {
  cifra("3.4", paste("Ventanas con Delta CoVaR positivo hacia", ETQ[[m]], "(%, mínimo a máximo entre cruces)"),
        rango(pos$Delta[pos$Receptor == m], 1))
  z <- D[D$Receptor == m, ]; k <- which.max(z$Delta)
  cifra("3.4", paste("Máximo del Delta CoVaR móvil hacia", ETQ[[m]]),
        sprintf("%.2f, %s, %s", z$Delta[k], ETQ[[z$Fuente[k]]], format(z$Fecha_fin_ajuste[k])))
}
QM <- E24$QVAR_MOV; BR <- E24$BRECHA
cifra("3.4", "TCI cuantílico móvil adverso: mediana y recorrido", sprintf("%.2f (%s)", stats::median(QM$TCI[QM$Tau == 0.95]), rango(QM$TCI[QM$Tau == 0.95], 2)))
cifra("3.4", "TCI cuantílico móvil en la mediana: mediana", stats::median(QM$TCI[QM$Tau == 0.5]))
cifra("3.4", "Ventanas con brecha adversa positiva", sprintf("%d de %d", sum(BR$Brecha > 0), nrow(BR)))
cifra("3.4", "Brecha adversa y favorable medianas", sprintf("%.2f; %.2f", stats::median(BR$Brecha), stats::median(BR$Brecha_favorable)))
cifra("3.4", "Diferencia entre las brechas de las dos colas (mínimo a máximo)", rango(BR$Dif_colas, 2))
SC <- E24$SIMETRIA_COLAS
cifra("3.3", "Brecha adversa con matriz no centrada y centrada (S1)", sprintf("%.2f; %.2f", SC$Brecha_adversa[SC$Sistema == "S1"],
                                                                             SC$Brecha_adversa_centrada[SC$Sistema == "S1"]))

col4 <- c(MXN_USD = "#1B3A5C", MXN_EUR = "#526D82", MXN_GBP = "#9DB2BF", MXN_JPY = "#C9802B")
g1 <- ggplot(transform(D[D$Receptor %in% c("IPC", "Bono_M") & abs(D$Delta) < Inf, ],
                       Panel = ifelse(Receptor == "IPC", "(a) IPC (pp)", "(b) Bono M (pb)"), Cruce = ETQ[Fuente]),
             aes(Fecha_fin_ajuste, Delta, colour = Cruce)) +
  geom_hline(yintercept = 0, colour = "grey40") + geom_line(linewidth = 0.25) +
  facet_wrap(~ Panel, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = stats::setNames(col4, ETQ[names(col4)]), breaks = unname(ETQ[names(col4)])) +
  labs(x = NULL, y = "Delta CoVaR en el cuantil 0.95", colour = NULL)
guardar_figura(g1 + theme(legend.position = "top"), "figura1_covar_movil", alto = 6)
qm <- transform(QM, Cuantil = factor(Tau, levels = c(0.95, 0.5, 0.05)))
br <- rbind(data.frame(Fecha = BR$Fecha, Brecha = BR$Brecha, Serie = "Cola adversa (0.95) menos mediana"),
            data.frame(Fecha = BR$Fecha, Brecha = BR$Brecha_favorable, Serie = "Cola favorable (0.05) menos mediana"))
ga <- ggplot(qm, aes(Fecha, TCI, colour = Cuantil)) + geom_line(linewidth = 0.3) +
  scale_colour_manual(values = c("#1B3A5C", "#9DB2BF", "#C9802B"), labels = c("0.95", "0.50", "0.05")) +
  labs(x = NULL, y = "Índice de conectividad total (%)", colour = "Cuantil", subtitle = "(a)")
gb <- ggplot(br, aes(Fecha, Brecha, colour = Serie)) + geom_hline(yintercept = 0, colour = "grey40") + geom_line(linewidth = 0.3) +
  scale_colour_manual(values = c("#1B3A5C", "#C9802B")) + labs(x = NULL, y = "Brecha (pp)", colour = NULL, subtitle = "(b)")
guardar_figura(gridExtra::arrangeGrob(ga + theme(legend.position = "top"), gb + theme(legend.position = "top"), ncol = 1),
               "figura2_conectividad_cuantilica_movil", alto = 6.4)

CIFRAS <- do.call(rbind, cifras)
num <- suppressWarnings(as.numeric(CIFRAS$Valor))
CIFRAS$Valor <- ifelse(is.na(num), CIFRAS$Valor, formatC(num, format = "f", digits = 4))
guardar_cuadro(CIFRAS, "cifras_del_texto")
