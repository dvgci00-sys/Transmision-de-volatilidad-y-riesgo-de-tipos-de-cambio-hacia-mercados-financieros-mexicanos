# =============================================================================
# Instala los paquetes de CRAN que faltan para reproducir la investigación.
# Uso, desde la raíz del proyecto:  source("scripts/instalar_paquetes.R")
# =============================================================================

source(file.path("R", "utilidades.R"), encoding = "UTF-8")

faltan <- setdiff(PAQUETES, rownames(utils::installed.packages()))
if (length(faltan) > 0) {
  message("Instalando: ", paste(faltan, collapse = ", "))
  utils::install.packages(faltan)
} else {
  message("Todos los paquetes necesarios ya están instalados.")
}
