# =============================================================================
# Fase 0: caracterización estadística del mercado cambiario mexicano
#
# Ejecuta en orden los scripts 01 a 12 de esta carpeta en una misma sesión:
# cada uno usa los objetos que crean los anteriores (por ejemplo, los residuos
# del modelo de media alimentan los contrastes ARCH, de quiebres y de memoria).
#
# La semilla se fija una sola vez, al inicio de la fase. Los errores estándar
# bootstrap, la razón de varianzas y los intervalos de dependencia de cola usan
# la misma secuencia aleatoria y en el mismo orden que el documento de la tesis,
# por lo que reproducen sus cifras. No inserte cálculos aleatorios entre ellos.
#
# Resultados: output/fase0/cuadros (CSV) y output/fase0/figuras (PNG).
# Datos que heredan las fases siguientes: data/processed/.
#
# Uso, desde la raíz del proyecto:
#   source("scripts/fase0_caracterizacion/00_ejecutar_fase0.R")
# Lee los datos crudos de data/raw/ (rutas y series en config.yml).
# =============================================================================

source(here::here("R", "utilidades.R"), encoding = "UTF-8")
cargar_proyecto()
CFG <- leer_config()
iniciar_fase("fase0", CFG)
set.seed(CFG$semilla)

inicio_fase0 <- Sys.time()
scripts_fase0 <- list.files(here::here("scripts", "fase0_caracterizacion"),
                            pattern = "^(0[1-9]|1[0-9])_.*\\.R$", full.names = TRUE)
for (s in sort(scripts_fase0)) {
  message("Fase 0 | ", basename(s))
  source(s, encoding = "UTF-8")
}

guardar_sesion()
message(sprintf("Fase 0 terminada en %.1f minutos.",
                as.numeric(difftime(Sys.time(), inicio_fase0, units = "mins"))))
