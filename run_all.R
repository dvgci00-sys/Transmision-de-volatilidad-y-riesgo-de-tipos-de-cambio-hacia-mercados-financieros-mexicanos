# =============================================================================
# Reproduce la investigación de principio a fin a partir de los datos crudos
# de data/raw/.
#
# Desde la raíz del proyecto, en R:   source("run_all.R")
# o en una terminal:                   Rscript run_all.R
#
# Antes de la primera ejecución instale los paquetes:
#   source("scripts/instalar_paquetes.R")
# =============================================================================

source("scripts/fase0_caracterizacion/00_ejecutar_fase0.R", encoding = "UTF-8")

# La Fase 1 tarda varias horas (ver README) y se reanuda donde quedó si se
# interrumpe. El entorno se vacía entre fases; cada fase fija su propia semilla.
rm(list = ls())
source("scripts/fase1_volatilidad_riesgo/00_ejecutar_fase1.R", encoding = "UTF-8")

# La Fase 2 (conectividad y transmisión del riesgo) tarda varias horas y
# también se reanuda donde quedó.
rm(list = ls())
source("scripts/fase2_conectividad_riesgo/00_ejecutar_fase2.R", encoding = "UTF-8")
