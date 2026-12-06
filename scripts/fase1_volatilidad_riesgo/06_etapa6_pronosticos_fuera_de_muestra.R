# =============================================================================
# Fase 1 | Etapa 6 (1 de 2). Pronósticos fuera de muestra
#
# Trece especificaciones (las nueve del conjunto principal y las cuatro
# auxiliares) en las cinco series, con ventana expansiva, pronóstico a un paso
# y reestimación cada 20 observaciones: 83 bloques y 1,655 pronósticos por
# serie y modelo desde el 2 de enero de 2020. Dentro de cada bloque los
# parámetros quedan fijos y la varianza se actualiza día a día con información
# hasta el día anterior; cada bloque arranca desde los parámetros del anterior.
#
# Cada combinación de serie y modelo se guarda bloque por bloque en
# data/processed/fase1/pronosticos/, de modo que una ejecución interrumpida se
# reanuda donde quedó. Es el paso más costoso del proyecto (véase el README).
# =============================================================================

iniciar_fase("fase1/etapa6_pronosticos", CFG)
F1 <- CFG$fase1
IDS_PRINCIPALES <- unlist(F1$modelos_principales)
IDS_AUXILIARES <- unlist(F1$modelos_auxiliares)
IDS_OOS <- c(IDS_PRINCIPALES, IDS_AUXILIARES)
DIR_PRONOSTICOS <- here::here("data", "processed", "fase1", "pronosticos")
TRABAJADORES <- as.integer(Sys.getenv("FASE1_TRABAJADORES", max(1L, parallel::detectCores() - 1L)))

ejecutar_pronosticos(ret, CFG, ids = IDS_OOS, series = SERIES_F1, dir = DIR_PRONOSTICOS,
                     trabajadores = TRABAJADORES, cota_media = F1$cota_media_rugarch, verificar = TRUE)

# --- Base de pronósticos y pérdidas ------------------------------------------------
# Objetivo primario: segundo momento q = h + mu^2 frente a r^2. Comprobación del
# objeto de varianza: h frente a (r - mu)^2.
BASE_OOS <- leer_pronosticos(DIR_PRONOSTICOS, IDS_OOS, SERIES_F1)
BASE_OOS$sigma <- sqrt(BASE_OOS$h)
BASE_OOS$z <- (BASE_OOS$r - BASE_OOS$mu) / BASE_OOS$sigma
BASE_OOS$L_QLIKE <- qlike(BASE_OOS$m2, BASE_OOS$proxy)
BASE_OOS$L_MSE <- mse_vol(BASE_OOS$m2, BASE_OOS$proxy)
BASE_OOS$L_QLIKE_h <- qlike(BASE_OOS$h, (BASE_OOS$r - BASE_OOS$mu)^2)
BASE_OOS$L_MSE_h <- mse_vol(BASE_OOS$h, (BASE_OOS$r - BASE_OOS$mu)^2)
# Indicador de rendimiento que abarca más de un día del calendario maestro de la
# Fase 0 (NA en las fechas que la muestra del núcleo no documenta)
nucleo <- utils::read.csv(here::here("data", "processed", "muestra_nucleo.csv"))
BASE_OOS$Multidia <- nucleo$Multidia[match(BASE_OOS$Fecha, as.Date(nucleo$Fecha))]
VENTANAS_OOS <- leer_ventanas(DIR_PRONOSTICOS, IDS_OOS, SERIES_F1, CALENDARIO)
PARAMETROS_OOS <- VENTANAS_OOS$parametros
FECHAS_EVALUACION <- sort(unique(BASE_OOS$Fecha))

# --- Cuadros 4 y 5. Cobertura por observaciones ------------------------------------
v <- VENTANAS_OOS$ventanas
cobertura <- do.call(rbind, lapply(split(v, list(v$Serie, v$ID), drop = TRUE), function(g) data.frame(
  Serie = g$Serie[1], ID = g$ID[1], Bloques = nrow(g), `Bloques válidos` = sum(g$Estado == "OK"),
  N = sum(g$N_valido), Esperados = sum(g$N_previsto), Cobertura = sum(g$N_valido) / sum(g$N_previsto),
  Fallos = sum(g$Estado == "FALLO"), Ausentes = sum(g$Estado == "AUSENTE"),
  `Arranque tibio (%)` = 100 * mean(g$Tibio, na.rm = TRUE),
  `Ventanas con aviso` = sum(g$Avisos > 0, na.rm = TRUE), check.names = FALSE)))
cobertura <- cobertura[order(match(cobertura$Serie, SERIES_F1), cobertura$ID), ]
cobertura$Serie <- unname(ETIQ[cobertura$Serie])
guardar_cuadro(cobertura, "cuadro04_05_cobertura_por_observaciones")
COBERTURA_OOS <- cobertura

# Tiempo de cómputo por motor (descriptivo; depende de la máquina)
guardar_cuadro(do.call(rbind, lapply(split(v[v$Estado == "OK", ], motor_de(v$ID[v$Estado == "OK"])), function(g)
  data.frame(Motor = motor_de(g$ID[1]), Ventanas = nrow(g), `Mediana de segundos` = stats::median(g$Segundos),
             `Máximo de segundos` = max(g$Segundos), check.names = FALSE))),
  "cuadro_costo_por_motor")

guardar_procesado(BASE_OOS, "fase1/pronosticos_fuera_de_muestra")
