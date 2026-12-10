# =============================================================================
# Fase 2: conectividad y transmisión del riesgo cambiario hacia los mercados
# financieros mexicanos
#
# Ejecuta en orden los scripts de esta carpeta en una misma sesión. Parte de
# las series de la Fase 0 y del objeto de entrega de la Fase 1
# (data/processed/), de modo que ambas fases deben haberse ejecutado antes.
#
#   01  Etapa 2.0  Calendario común, mercados mexicanos, sistemas y alineaciones
#   02  Etapa 2.1  Falsificación distribucional acotada (H2.8 y D2.2)
#   03  Etapa 2.2  Volatilidad y riesgo de cola del IPC, la TIIE y el Bono M
#   04  Etapa 2.3  Conectividad estática y dinámica (H2.1, H2.2, H2.3, H2.7 y H2.10)
#   05  Etapa 2.4  Transmisión del riesgo extremo: Delta CoVaR y QVAR (H2.4 y H2.5)
#   06  Artículo 2 Tablas, figura y cifras del artículo de conectividad (Capítulo 4)
#   07  Artículo 3 Tablas, figuras y cifras del artículo de riesgo de cola (Capítulo 5)
#   08  Artículo 2 Robustez adicional pedida en el dictamen de la revista
#   09  Artículo 3 Cálculos adicionales pedidos en el dictamen de la revista
#   10  Artículo 2 Cálculos adicionales de la revisión: remuestreo de residuos,
#              sistema sin la TIIE y episodios con un criterio objetivo
#   11  Artículo 2 Conectividad dinámica con un TVP-VAR, sin ventana móvil (H4)
#
# Las Etapas 2.1 a 2.4 tardan varias horas en conjunto. Lo costoso (ajustes por
# bloque, réplicas bootstrap, ventanas móviles) se guarda en
# data/processed/fase2/, así que una ejecución interrumpida se reanuda donde
# quedó. FASE2_TRABAJADORES fija el número de procesos en paralelo. Cada paso
# aleatorio fija su propia semilla (config.yml). Cada script lee de
# data/processed/fase2/ lo que necesita de los anteriores, de modo que el
# entorno se limpia entre scripts y cualquiera puede volver a ejecutarse solo.
#
# Uso, desde la raíz del proyecto:
#   source("scripts/fase2_conectividad_riesgo/00_ejecutar_fase2.R")
# =============================================================================

source(here::here("R", "utilidades.R"), encoding = "UTF-8")
cargar_proyecto()
CFG <- leer_config()

ruta_entrega <- here::here("data", "processed", "fase1", "entrega_fase1_a_fase2.rds")
if (!file.exists(ruta_entrega))
  stop("Falta la entrega de la Fase 1. Ejecute antes scripts/fase1_volatilidad_riesgo/00_ejecutar_fase1.R",
       call. = FALSE)
ENTREGA <- readRDS(ruta_entrega)

inicio_fase2 <- Sys.time()
scripts_fase2 <- list.files(here::here("scripts", "fase2_conectividad_riesgo"),
                            pattern = "^(0[1-9]|[1-9][0-9])_.*\\.R$", full.names = TRUE)
entorno_base <- c(ls(globalenv()), "entorno_base", "script_fase2")
for (script_fase2 in sort(scripts_fase2)) {
  message("Fase 2 | ", basename(script_fase2), " | ", format(Sys.time(), "%H:%M"))
  source(script_fase2, encoding = "UTF-8")
  rm(list = setdiff(ls(globalenv()), entorno_base), envir = globalenv())
  invisible(gc())
}

guardar_sesion("fase2")
message(sprintf("Fase 2 terminada en %.1f horas.",
                as.numeric(difftime(Sys.time(), inicio_fase2, units = "hours"))))
