# =============================================================================
# Diagnóstico de la cota de la media en rugarch (docs/fase1.md)
#
# rugarch fija por omisión el intervalo admisible de la media en más o menos
# cien veces el valor absoluto de la media muestral. Sobre una serie centrada
# esa media es del orden de 1e-17 y el intervalo se reduce prácticamente a un
# punto. El script estima el GARCH(1,1) de la primera ventana del MXN/CNY con
# el procedimiento de la tesis (sin cota explícita) y con el corregido (cota de
# más o menos 1 por ciento diario), después de alterar una sola observación en
# cantidades muy por debajo de la precisión de los datos. Con el procedimiento
# de la tesis la verosimilitud alcanzada cambia en decenas de unidades; con el
# corregido no cambia.
#
# Uso, desde la raíz del proyecto, con la Fase 0 ya ejecutada:
#   source("tests/diagnostico_cota_media.R")
# =============================================================================

source(here::here("R", "utilidades.R"), encoding = "UTF-8")
cargar_proyecto()
CFG <- leer_config()
ret <- utils::read.csv(here::here("data", "processed", "tipos_cambio_rendimientos.csv"))
ret$fecha <- as.Date(ret$fecha)
d <- serie_fase1(ret, "MXN_CNY", CFG$fase1$inicio_serie$MXN_CNY)
cal <- calendario_reestimacion(ret$fecha, CFG$fase1$corte_estimacion, CFG$fase1$reestimacion_cada)
r <- d$r[d$Fecha <= cal$Fecha_ajuste[1]]

diagnostico <- do.call(rbind, lapply(c(0, 1e-13, 1e-12, 1e-11), function(eps) {
  x <- r; x[100] <- x[100] + eps
  y <- x - mean(x)
  do.call(rbind, lapply(list(tesis = NULL, corregido = CFG$fase1$cota_media_rugarch), function(cota) {
    set.seed(semilla_clave(list("E01", "MXN_CNY", 1L, "estimacion")))
    a <- ajustar_ventana("E01", y, 0L, NULL, detalles = FALSE, cota_media = cota)
    data.frame(Perturbacion = eps, Procedimiento = if (is.null(cota)) "Tesis" else "Corregido",
               `Media de la serie centrada` = mean(y), `Log-verosimilitud` = a$loglik,
               alpha1 = a$par[["alpha1"]], beta1 = a$par[["beta1"]], check.names = FALSE)
  }))
}))
print(diagnostico, digits = 8, row.names = FALSE)
