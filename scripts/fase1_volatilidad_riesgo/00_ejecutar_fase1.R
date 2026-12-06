# =============================================================================
# Fase 1: modelos de volatilidad y riesgo de cola de los cruces del peso
#
# Ejecuta en orden los scripts 01 a 09 de esta carpeta en una misma sesión.
# Parte de las series que construye la Fase 0 (data/processed/), de modo que
# esa fase debe haberse ejecutado antes.
#
#   01  Etapa 0   Partición, calendario y validación del protocolo de evaluación
#   02  Etapa 1   Línea base simétrica: GARCH(1,1), (1,2), (2,1) e IGARCH(1,1)
#   03  Etapa 2   Asimetría: GJR-GARCH, EGARCH y APARCH
#   04  Etapa 3   Memoria larga: FIGARCH, FIAPARCH y FIEGARCH
#   05  Etapa 4   Cambio de régimen: MS-GARCH de dos y tres estados
#   06  Etapa 6   Pronósticos fuera de muestra (13 modelos, 5 series, 83 bloques)
#   07  Etapa 6   Selección: QLIKE, MCS, Diebold y Mariano, calibración y BDS
#   08  Etapa 7   Riesgo de cola: VaR y déficit esperado paramétricos, FHS y EVT
#   09  Etapa 10  Consolidación y series que hereda la Fase 2
#
# Los scripts 06 y 07 son los más costosos (varias horas en conjunto): guardan
# cada ventana estimada y cada réplica del bootstrap de la prueba BDS en
# data/processed/fase1/, así que una ejecución interrumpida se reanuda donde
# quedó. FASE1_TRABAJADORES fija el número de procesos en paralelo. Cada paso
# aleatorio fija su propia semilla a partir de config.yml.
#
# Uso, desde la raíz del proyecto:
#   source("scripts/fase1_volatilidad_riesgo/00_ejecutar_fase1.R")
# =============================================================================

source(here::here("R", "utilidades.R"), encoding = "UTF-8")
cargar_proyecto()
CFG <- leer_config()

# Insumos de la Fase 0
ruta_ret <- here::here("data", "processed", "tipos_cambio_rendimientos.csv")
if (!file.exists(ruta_ret))
  stop("Faltan las series de la Fase 0. Ejecute antes scripts/fase0_caracterizacion/00_ejecutar_fase0.R",
       call. = FALSE)
ret <- utils::read.csv(ruta_ret, stringsAsFactors = FALSE)
ret$fecha <- as.Date(ret$fecha)
PANEL_FX <- utils::read.csv(here::here("data", "processed", "panel_fx.csv"),
                            stringsAsFactors = FALSE)$serie
SERIES_F1 <- unlist(CFG$fase1$series)

suppressPackageStartupMessages({
  library(rugarch); library(MSGARCH); library(fEGarch)
})
set.seed(CFG$semilla)

inicio_fase1 <- Sys.time()
scripts_fase1 <- list.files(here::here("scripts", "fase1_volatilidad_riesgo"),
                            pattern = "^0[1-9]_.*\\.R$", full.names = TRUE)
for (s in sort(scripts_fase1)) {
  message("Fase 1 | ", basename(s), " | ", format(Sys.time(), "%H:%M"))
  source(s, encoding = "UTF-8")
}

guardar_sesion("fase1")
message(sprintf("Fase 1 terminada en %.1f horas.",
                as.numeric(difftime(Sys.time(), inicio_fase1, units = "hours"))))
