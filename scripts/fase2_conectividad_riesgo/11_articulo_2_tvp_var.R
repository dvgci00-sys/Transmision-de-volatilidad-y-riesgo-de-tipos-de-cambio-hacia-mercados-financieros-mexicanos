# =============================================================================
# Fase 2 | Artículo 2: conectividad con un VAR de parámetros variables (TVP-VAR)
#
# Revisión de "Conectividad de volatilidad y riesgo entre tipos de cambio y los
# mercados financieros mexicanos" (Revista Nicolaita de Estudios Económicos).
# Robustez de H4 a la ventana móvil. No reestima los modelos marginales: parte
# del panel principal de la Etapa 2.2 (logaritmo de la volatilidad condicional,
# siete nodos, alineación simultánea, 2003 a 2024) y comprueba que reproduce el
# VAR estático de la Etapa 2.3 antes de usarlo.
#
# La conectividad dinámica se estima con el TVP-VAR de Antonakakis,
# Chatziantoniou y Gabauer (2020), con las funciones de ConnectednessApproach
# (BayesPrior, TVPVAR y TimeConnectedness, las mismas que usa
# ConnectednessApproach(model = "TVP-VAR")). Los coeficientes y la covarianza
# cambian en cada fecha mediante un filtro de Kalman con un factor de olvido
# (kappa1) para los coeficientes y uno de decaimiento (kappa2) para la
# covarianza, de modo que no hay ventana móvil ni se pierden observaciones.
# El VAR tiene los mismos rezagos que el estático (p = 2), el horizonte es
# H = 10 y la descomposición es la generalizada.
#   Principal: kappa1 = 0.99 y kappa2 = 0.96, los de Antonakakis et al. (2020),
#     que los toman de Koop y Korobilis (2014), con una distribución previa de
#     MCO estimada con las primeras 250 observaciones (el ancho de la ventana
#     móvil principal), como la muestra inicial de ese artículo.
#   Sensibilidad: los valores por omisión del paquete (kappa2 = 0.99 y previa de
#     MCO con toda la muestra).
# Con cada especificación:
#   1. Regla de H4 sobre el TCI diario: promedio del TCI en los días de cada
#      episodio frente a la mediana más una desviación estándar del TCI, ambas
#      calculadas en las fechas de las ventanas móviles (desde la observación
#      250, para que la distribución previa no pese en la regla).
#   2. Criterio objetivo: TCI de los días en el decil superior del VIX (cierre
#      del mismo día) o de la volatilidad condicional del MXN/USD, frente al de
#      los demás días, con los cortes del guion 10.
#   3. NET del bloque cambiario: fracción de días con NET positivo y mediana, y
#      TCI y NET de la tabla promedio.
# Es descriptivo: el veredicto de H4 sigue siendo el de la ventana móvil.
#
# Uso, desde la raíz del proyecto y con la Fase 2 ya ejecutada:
#   source("R/utilidades.R", encoding = "UTF-8"); cargar_proyecto(); CFG <- leer_config()
#   source("scripts/fase2_conectividad_riesgo/11_articulo_2_tvp_var.R", encoding = "UTF-8")
# Tarda uno o dos minutos en total y usa alrededor de 1 GB de memoria. No usa
# números aleatorios.
# Los cuadros se guardan en output/fase2/articulo_2/cuadros/ con el prefijo
# revision_tvp_var_ y la figura en output/fase2/articulo_2/figuras/.
# =============================================================================

iniciar_fase("fase2/articulo_2", CFG)
inicio_r3 <- Sys.time()
asegurar(requireNamespace("ConnectednessApproach", quietly = TRUE), "Falta el paquete ConnectednessApproach.")
VERSION_CA <- as.character(utils::packageVersion("ConnectednessApproach"))
E20 <- readRDS(here::here("data", "processed", "fase2", "etapa20.rds"))
E22 <- readRDS(here::here("data", "processed", "fase2", "etapa22.rds"))
E23 <- readRDS(here::here("data", "processed", "fase2", "etapa23.rds"))

FX <- unlist(CFG$fase2$nodos_fx)
MX <- c("IPC", "TIIE", "Bono_M")
EST <- E23$estaticos$S1_sigma_A
NODOS <- colnames(EST$theta)
P <- EST$p
H <- EST$h
VENTANA <- 250L                       # ventana móvil principal de la Etapa 2.3
DECIL <- 0.9
cifras <- list()
cifra <- function(prueba, descripcion, valor) cifras[[length(cifras) + 1L]] <<-
  data.frame(Prueba = prueba, Cifra = descripcion, Valor = as.character(valor), check.names = FALSE)
f2 <- function(x) formatC(x, format = "f", digits = 2)

ESPECIFICACIONES <- list(
  list(Especificacion = "Principal", kappa1 = 0.99, kappa2 = 0.96, previa = VENTANA,
       Previa = "MCO con las primeras 250 observaciones"),
  list(Especificacion = "Valores por omisión del paquete", kappa1 = 0.99, kappa2 = 0.99, previa = NA_integer_,
       Previa = "MCO con toda la muestra"))

# --- Panel y comprobación del VAR estático --------------------------------------------------------
D <- preparar_panel(E22$paneles$S1_log_sigma_A, NODOS)
aj <- ajustar_var(as.matrix(D[NODOS]), P)
asegurar(max(abs(gfevd_manual(aj, H) - EST$theta[NODOS, NODOS])) < 1e-6,
         "El panel no reproduce el VAR estático de la Etapa 2.3.")
TCI_MOVIL <- E23$dinamicos$S1_sigma_A$tci
UMBRAL_MOVIL <- E23$diagnosticos$umbral_tci
FIN <- match(TCI_MOVIL$Fecha, D$Fecha)
asegurar(!anyNA(FIN) && all(diff(FIN) == 1L) && FIN[1L] == VENTANA && utils::tail(FIN, 1L) == nrow(D),
         "Las ventanas móviles no corresponden a ventanas de 250 observaciones del panel principal.")
EPISODIOS <- E20$calendario$episodios
VIX <- leer_vix(CFG)
VIX <- VIX[is.finite(VIX$VIX) & VIX$VIX > 0, ]
iv <- findInterval(as.numeric(D$Fecha), as.numeric(VIX$Fecha))
asegurar(all(iv >= 1L) && max(as.numeric(D$Fecha - VIX$Fecha[iv])) <= 5,
         "El VIX no cubre las fechas del panel principal.")
VIX_DIA <- VIX$VIX[iv]                            # cierre del mismo día o el último anterior
VOL_USD <- exp(D$MXN_USD)                         # volatilidad condicional del MXN/USD

# --- TVP-VAR ------------------------------------------------------------------------------------------
estimar_tvp <- function(esp) {
  x <- zoo::zoo(as.matrix(D[NODOS]), order.by = D$Fecha)
  tam <- if (is.na(esp$previa)) nrow(x) else esp$previa
  previa <- ConnectednessApproach::BayesPrior(x, size = tam, nlag = P)
  ajuste <- ConnectednessApproach::TVPVAR(x, configuration = list(l = c(esp$kappa1, esp$kappa2),
                                                                  nlag = P, prior = previa))
  dimnames(ajuste$Q_t)[[3L]] <- as.character(D$Fecha)       # como lo hace ConnectednessApproach()
  dca <- suppressMessages(ConnectednessApproach::TimeConnectedness(
    Phi = ajuste$B_t, Sigma = ajuste$Q_t, nfore = H, generalized = TRUE, corrected = FALSE))
  ct <- extraer_theta(dca, NODOS)                           # en porcentaje; fila = receptor
  met <- lapply(seq_len(dim(ct)[3L]), function(i) metricas_theta(ct[, , i], fx = FX))
  serie <- data.frame(
    Fecha = D$Fecha,
    TCI = vapply(met, `[[`, numeric(1), "TCI"),
    NET_bloque_cambiario = vapply(met, `[[`, numeric(1), "NET_FX"),
    Recibido_IPC = vapply(met, function(m) m$FROM_FX_MX[["IPC"]], numeric(1)),
    Recibido_TIIE = vapply(met, function(m) m$FROM_FX_MX[["TIIE"]], numeric(1)),
    Recibido_Bono_M = vapply(met, function(m) m$FROM_FX_MX[["Bono_M"]], numeric(1)))
  asegurar(max(abs(serie$TCI - as.numeric(dca$TCI))) < 1e-6,
           "El TCI calculado no coincide con el del paquete.")
  list(serie = serie, promedio = metricas_theta(apply(ct, 1:2, mean), fx = FX))
}

RES <- lapply(ESPECIFICACIONES, function(esp) {
  message("TVP-VAR | ", esp$Especificacion)
  r <- estimar_tvp(esp)
  gc()
  r
})
names(RES) <- vapply(ESPECIFICACIONES, `[[`, character(1), "Especificacion")

# --- 1. Regla de H4, 2. criterio objetivo y 3. NET del bloque ----------------------------------------
EVAL <- VENTANA:nrow(D)                          # fechas de las ventanas móviles
RESUMEN <- list(); EPIS <- list(); OBJ <- list()
for (k in seq_along(ESPECIFICACIONES)) {
  esp <- ESPECIFICACIONES[[k]]; s <- RES[[k]]$serie
  tci <- s$TCI[EVAL]; fechas <- s$Fecha[EVAL]
  umbral <- stats::median(tci) + stats::sd(tci)
  ep <- do.call(rbind, lapply(seq_len(nrow(EPISODIOS)), function(i) {
    dentro <- fechas >= EPISODIOS$Inicio[i] & fechas <= EPISODIOS$Fin[i]
    data.frame(Especificacion = esp$Especificacion, Episodio = EPISODIOS$Episodio[i],
               Inicio = EPISODIOS$Inicio[i], Fin = EPISODIOS$Fin[i], Dias = sum(dentro),
               TCI_promedio = mean(tci[dentro]), TCI_maximo = max(tci[dentro]),
               Fraccion_sobre_umbral = mean(tci[dentro] > umbral), Umbral = umbral,
               Supera = mean(tci[dentro]) > umbral, check.names = FALSE)
  }))
  en_episodio <- Reduce(`|`, lapply(seq_len(nrow(EPISODIOS)), function(i)
    fechas >= EPISODIOS$Inicio[i] & fechas <= EPISODIOS$Fin[i]))
  criterios <- list(
    list(Indicador = "VIX", valor = VIX_DIA, corte = unname(stats::quantile(VIX_DIA, DECIL, type = 7))),
    list(Indicador = "Volatilidad condicional del MXN/USD", valor = VOL_USD,
         corte = unname(stats::quantile(VOL_USD, DECIL, type = 7))))
  ob <- do.call(rbind, lapply(criterios, function(cr) {
    alto <- cr$valor[EVAL] >= cr$corte
    data.frame(Especificacion = esp$Especificacion, Indicador = cr$Indicador, Corte_decil_superior = cr$corte,
               Dias_decil_superior = sum(alto), Dias_resto = sum(!alto),
               TCI_promedio_decil_superior = mean(tci[alto]), TCI_promedio_resto = mean(tci[!alto]),
               Diferencia_pp = mean(tci[alto]) - mean(tci[!alto]), Umbral_H4 = umbral,
               Supera_umbral = mean(tci[alto]) > umbral, check.names = FALSE)
  }))
  comun <- match(TCI_MOVIL$Fecha, fechas)
  net <- s$NET_bloque_cambiario[EVAL]
  pr <- RES[[k]]$promedio
  RESUMEN[[k]] <- data.frame(
    Especificacion = esp$Especificacion, kappa1 = esp$kappa1, kappa2 = esp$kappa2, Previa = esp$Previa,
    Rezagos = P, Horizonte = H, Version_ConnectednessApproach = VERSION_CA,
    Primera_fecha_evaluada = min(fechas), Ultima_fecha_evaluada = max(fechas), Dias_evaluados = length(tci),
    TCI_mediana = stats::median(tci), TCI_desviacion = stats::sd(tci), TCI_minimo = min(tci), TCI_maximo = max(tci),
    Umbral_H4 = umbral, Episodios_sobre_el_umbral = sum(ep$Supera),
    Veredicto_regla_H4 = if (sum(ep$Supera) >= 4L) "Se cumple" else "No se cumple",
    TCI_dentro_de_episodios = mean(tci[en_episodio]), TCI_fuera_de_episodios = mean(tci[!en_episodio]),
    Correlacion_con_TCI_movil = stats::cor(tci[comun], TCI_MOVIL$TCI),
    Fraccion_NET_positivo = mean(net > 0), NET_mediana = stats::median(net),
    TCI_tabla_promedio = pr$TCI, NET_tabla_promedio = pr$NET_FX,
    Recibido_IPC_tabla_promedio = pr$FROM_FX_MX[["IPC"]], Recibido_TIIE_tabla_promedio = pr$FROM_FX_MX[["TIIE"]],
    Recibido_Bono_M_tabla_promedio = pr$FROM_FX_MX[["Bono_M"]], check.names = FALSE)
  EPIS[[k]] <- ep; OBJ[[k]] <- ob
}
RESUMEN <- do.call(rbind, RESUMEN); EPIS <- do.call(rbind, EPIS); OBJ <- do.call(rbind, OBJ)
guardar_cuadro(RESUMEN, "revision_tvp_var_resumen", decimales = 4)
guardar_cuadro(EPIS, "revision_tvp_var_episodios", decimales = 4)
guardar_cuadro(OBJ, "revision_tvp_var_criterio_objetivo", decimales = 4)
SERIE <- merge(RES[["Principal"]]$serie, stats::setNames(TCI_MOVIL, c("Fecha", "TCI_ventana_movil")),
               by = "Fecha", all.x = TRUE)
guardar_cuadro(SERIE, "revision_tvp_var_serie_diaria", decimales = 4)
# Promedios anuales de las dos series en las mismas fechas: muestran si los tramos
# elevados del TCI móvil (por ejemplo, 2017) aparecen también sin ventana.
comun_anual <- SERIE[!is.na(SERIE$TCI_ventana_movil), ]
ANUAL <- stats::aggregate(cbind(TCI_TVP_VAR = TCI, TCI_ventana_movil) ~ Anio,
                          data = transform(comun_anual, Anio = as.integer(format(Fecha, "%Y"))), FUN = mean)
ANUAL$Diferencia_pp <- ANUAL$TCI_ventana_movil - ANUAL$TCI_TVP_VAR
guardar_cuadro(ANUAL, "revision_tvp_var_promedios_anuales", decimales = 4)
for (a in c(2017L, 2020L, 2021L)) cifra("Principal", paste0("TCI promedio de ", a, ", TVP-VAR y ventana móvil (%)"),
                                        paste(f2(ANUAL$TCI_TVP_VAR[ANUAL$Anio == a]), "y",
                                              f2(ANUAL$TCI_ventana_movil[ANUAL$Anio == a])))

for (k in seq_len(nrow(RESUMEN))) {
  z <- RESUMEN[k, ]; e <- z$Especificacion
  cifra(e, "kappa1 y kappa2; distribución previa", paste0(z$kappa1, " y ", z$kappa2, "; ", z$Previa))
  cifra(e, "TCI mediano, desviación estándar y umbral de H4 (%)",
        paste(f2(z$TCI_mediana), f2(z$TCI_desviacion), f2(z$Umbral_H4), sep = "; "))
  cifra(e, "Episodios sobre el umbral y veredicto de la regla", paste0(z$Episodios_sobre_el_umbral, " de 7; ", z$Veredicto_regla_H4))
  cifra(e, "TCI dentro y fuera de los episodios (%)", paste(f2(z$TCI_dentro_de_episodios), "y", f2(z$TCI_fuera_de_episodios)))
  cifra(e, "Correlación con el TCI móvil", sprintf("%.3f", z$Correlacion_con_TCI_movil))
  cifra(e, "Días con NET del bloque positivo y NET mediano", sprintf("%.1f%%; %s pp", 100 * z$Fraccion_NET_positivo, f2(z$NET_mediana)))
  cifra(e, "TCI y NET del bloque de la tabla promedio", paste0(f2(z$TCI_tabla_promedio), "%; ", f2(z$NET_tabla_promedio), " pp"))
  ep <- EPIS[EPIS$Especificacion == e, ]
  for (i in seq_len(nrow(ep))) cifra(e, paste0("Episodio: ", ep$Episodio[i], " (TCI promedio, %)"),
                                    paste0(f2(ep$TCI_promedio[i]), if (ep$Supera[i]) " (supera)" else ""))
  ob <- OBJ[OBJ$Especificacion == e, ]
  for (i in seq_len(nrow(ob))) cifra(e, paste0("Decil superior de ", ob$Indicador[i], ": TCI en el decil y en los demás días (%)"),
                                    paste0(f2(ob$TCI_promedio_decil_superior[i]), " y ", f2(ob$TCI_promedio_resto[i]),
                                           if (ob$Supera_umbral[i]) " (supera el umbral)" else ""))
}
guardar_cuadro(do.call(rbind, cifras), "revision_tvp_var_cifras_del_texto", decimales = NULL)

# --- Figura: TCI del TVP-VAR frente al TCI de la ventana móvil ----------------------------------------
tryCatch({
  largo <- rbind(data.frame(Fecha = SERIE$Fecha, TCI = SERIE$TCI, Serie = "TVP-VAR"),
                 data.frame(Fecha = TCI_MOVIL$Fecha, TCI = TCI_MOVIL$TCI, Serie = "Ventana móvil de 250 observaciones"))
  largo <- largo[largo$Fecha >= D$Fecha[VENTANA], ]
  bandas <- data.frame(Inicio = EPISODIOS$Inicio, Fin = EPISODIOS$Fin)
  g <- ggplot2::ggplot(largo, ggplot2::aes(Fecha, TCI, linetype = Serie)) +
    ggplot2::geom_rect(data = bandas, inherit.aes = FALSE,
                       ggplot2::aes(xmin = Inicio, xmax = Fin, ymin = -Inf, ymax = Inf), fill = "grey88") +
    ggplot2::geom_line(linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = RESUMEN$Umbral_H4[1L], linetype = "dotted") +
    ggplot2::labs(x = NULL, y = "TCI (%)", linetype = NULL) +
    ggplot2::theme(legend.position = "top")
  guardar_figura(g, "figura_revision_tvp_var_tci", alto = 3.6, ancho = 6.6)
}, error = function(e) message("No se guardó la figura del TVP-VAR: ", conditionMessage(e)))

message(sprintf("Artículo 2 | TVP-VAR terminado en %.1f minutos",
                as.numeric(difftime(Sys.time(), inicio_r3, units = "mins"))))
