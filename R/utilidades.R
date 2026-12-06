# =============================================================================
# Utilidades comunes: paquetes, configuración, guardado de resultados y estilo
# gráfico. Este archivo no depende de ningún paquete al cargarse, por lo que
# también lo usa scripts/instalar_paquetes.R.
# =============================================================================

# Paquetes que usa el proyecto. Todas las funciones se llaman con paquete::
# salvo las de ggplot2, que se adjunta al iniciar cada fase.
PAQUETES <- c(
  "yaml", "here", "readxl",                           # configuración y lectura de datos
  "tidyr", "zoo", "ggplot2", "gridExtra",             # datos y gráficos
  "moments", "nortest", "urca", "tseries", "vars",    # contrastes univariados
  "sandwich", "lmtest", "vrtest", "FinTS", "fracdiff",
  "fGarch", "rugarch", "rmgarch",                     # distribuciones y GARCH (Fase 0)
  "MSGARCH", "fEGarch", "digest", "strucchange",      # cambio de régimen, memoria larga (Fase 1)
  "numDeriv",
  "ConnectednessApproach", "quantreg"                 # conectividad y regresión cuantílica (Fase 2)
)

# Versiones con las que se obtuvieron los resultados de la tesis. Las
# estimaciones GARCH pueden variar en los últimos decimales con otras versiones.
VERSIONES_TESIS <- c(R = "4.5.2", rugarch = "1.5.6", rmgarch = "1.4.2", fEGarch = "1.0.6", MSGARCH = "2.51",
                     ConnectednessApproach = "1.0.4", quantreg = "6.1")

avisar_versiones <- function(referencia = VERSIONES_TESIS) {
  instalada <- vapply(names(referencia), function(p) {
    if (p == "R") return(paste(R.version$major, R.version$minor, sep = "."))
    tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
  }, character(1))
  distinta <- !is.na(instalada) & instalada != referencia
  if (any(distinta))
    message("Versiones distintas de las de la tesis (", paste(names(referencia), referencia, collapse = ", "),
            "): ", paste(names(referencia)[distinta], instalada[distinta], collapse = ", "),
            ". Las cifras que dependen de estimaciones GARCH pueden variar en los últimos decimales.")
  invisible(instalada)
}

# -----------------------------------------------------------------------------
# Inicio de sesión
# -----------------------------------------------------------------------------
cargar_proyecto <- function() {
  faltan <- PAQUETES[!vapply(PAQUETES, requireNamespace, logical(1), quietly = TRUE)]
  if (length(faltan) > 0)
    stop("Faltan paquetes: ", paste(faltan, collapse = ", "),
         ". Ejecute primero scripts/instalar_paquetes.R", call. = FALSE)
  avisar_versiones()

  # Carga todas las funciones del proyecto (R/*.R) en el entorno global
  for (archivo in sort(list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE)))
    source(archivo, encoding = "UTF-8")

  suppressPackageStartupMessages(library(ggplot2))
  options(scipen = 999, digits = 7)
  invisible(TRUE)
}

leer_config <- function(archivo = here::here("config.yml")) {
  yaml::read_yaml(archivo)
}

# Fija la fase activa: define la carpeta de salida y el redondeo de los cuadros
iniciar_fase <- function(fase, config) {
  options(tesis.fase = fase, tesis.decimales = config$decimales)
  ggplot2::theme_set(tema_tesis())
  dir.create(here::here("output", fase, "cuadros"), recursive = TRUE, showWarnings = FALSE)
  dir.create(here::here("output", fase, "figuras"), recursive = TRUE, showWarnings = FALSE)
  invisible(fase)
}

# -----------------------------------------------------------------------------
# Guardado de resultados
# -----------------------------------------------------------------------------

# Redondeo de las columnas numéricas (el mismo que se usó en los cuadros de la tesis)
redondear <- function(x, d = getOption("tesis.decimales", 5)) {
  if (is.data.frame(x)) {
    num <- vapply(x, is.numeric, logical(1))
    x[num] <- lapply(x[num], round, digits = d)
    x
  } else round(x, d)
}

# Guarda un cuadro como CSV en UTF-8 con marca BOM (Excel reconoce así los acentos)
guardar_cuadro <- function(x, nombre, decimales = getOption("tesis.decimales", 5),
                           fase = getOption("tesis.fase", "fase0")) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!is.null(decimales)) x <- redondear(x, decimales)
  archivo <- here::here("output", fase, "cuadros", paste0(nombre, ".csv"))
  con <- file(archivo, open = "w", encoding = "UTF-8")
  on.exit(close(con))
  writeLines("﻿", con, sep = "")
  utils::write.csv(x, con, row.names = FALSE, na = "")
  invisible(archivo)
}

# Guarda un cuadro con el título que tiene en el documento de la etapa. El
# archivo se llama cuadroNN_titulo.csv, donde NN sigue la numeración del
# documento (option tesis.cuadro guarda el último número usado); como en el
# documento, un cuadro sin filas no se guarda ni consume número.
guardar_tabla <- function(x, titulo, ..., decimales = getOption("tesis.decimales", 5)) {
  if (!is.data.frame(x) || !nrow(x)) return(invisible(NULL))
  n <- getOption("tesis.cuadro", 0L) + 1L
  options(tesis.cuadro = n)
  slug <- tolower(chartr("áéíóúüñÁÉÍÓÚÜÑ", "aeiouunAEIOUUN", enc2utf8(titulo)))
  slug <- gsub("[^a-z0-9]+", "_", slug)
  slug <- gsub("^_+|_+$", "", slug)
  if (nchar(slug) > 60) slug <- sub("_[^_]*$", "", substr(slug, 1, 60))
  guardar_cuadro(x, sprintf("cuadro%02d_%s", n, slug), decimales = decimales)
}

# Guarda una figura de ggplot2 (o un arreglo de gridExtra) en PNG a 300 ppp
guardar_figura <- function(grafico, nombre, alto = 5, ancho = 9,
                           fase = getOption("tesis.fase", "fase0")) {
  archivo <- here::here("output", fase, "figuras", paste0(nombre, ".png"))
  ggplot2::ggsave(archivo, plot = grafico, width = ancho, height = alto,
                  units = "in", dpi = 300, bg = "white")
  invisible(archivo)
}

# Guarda los datos intermedios que heredan las fases siguientes (no se versionan)
guardar_procesado <- function(x, nombre) {
  archivo <- here::here("data", "processed", paste0(nombre, ".csv"))
  dir.create(dirname(archivo), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, archivo, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  invisible(archivo)
}

# Aplica 'funcion' a cada elemento de 'tareas' en procesos PSOCK que cargan las
# funciones de R/ (o en la sesión actual si trabajadores = 1). Cada proceso usa
# un solo hilo de álgebra lineal.
aplicar_en_paralelo <- function(tareas, funcion, trabajadores = 1L) {
  if (!length(tareas)) return(list())
  if (trabajadores <= 1L) return(lapply(tareas, funcion))
  cl <- parallel::makePSOCKcluster(min(trabajadores, length(tareas)))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(raiz, libs) {
    .libPaths(libs)
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
    for (f in sort(list.files(file.path(raiz, "R"), pattern = "\\.R$", full.names = TRUE)))
      source(f, encoding = "UTF-8")
    TRUE
  }, here::here(), .libPaths())
  parallel::parLapplyLB(cl, tareas, funcion, chunk.size = 1L)
}

# Registro de la sesión de R con la que se generaron los resultados
guardar_sesion <- function(fase = getOption("tesis.fase", "fase0")) {
  archivo <- here::here("output", fase, "sesion_R.txt")
  writeLines(c(paste("Generado:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")), "",
               utils::capture.output(utils::sessionInfo())), archivo, useBytes = FALSE)
  invisible(archivo)
}

# -----------------------------------------------------------------------------
# Estilo gráfico
# -----------------------------------------------------------------------------
PALETA_SERIES <- c(
  "MXN/USD" = "#005A9C", "MXN/EUR" = "#D55E00", "MXN/GBP" = "#009E73",
  "MXN/JPY" = "#7A5195", "MXN/CNY" = "#E69F00", "USD/EUR" = "#56B4E9",
  "USD/GBP" = "#CC79A7", "JPY/USD" = "#4D6A6D", "CNY/USD" = "#B22222"
)

TIPOS_SERIES <- c(
  "MXN/USD" = "solid", "MXN/EUR" = "dashed", "MXN/GBP" = "dotdash",
  "MXN/JPY" = "longdash", "MXN/CNY" = "twodash", "USD/EUR" = "solid",
  "USD/GBP" = "dashed", "JPY/USD" = "dotdash", "CNY/USD" = "longdash"
)

PALETA_COLAS <- c(
  "derecha" = "#005A9C", "izquierda" = "#D55E00",
  "Superior" = "#005A9C", "Inferior" = "#D55E00"
)

tema_tesis <- function() {
  ggplot2::theme_minimal(base_size = 9, base_family = "serif") +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_line(colour = "#D9E2EC", linewidth = 0.25),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "#A7B6C2", fill = NA, linewidth = 0.35),
      axis.line = ggplot2::element_line(colour = "#526D82", linewidth = 0.25),
      axis.title = ggplot2::element_text(colour = "#17324D"),
      axis.text = ggplot2::element_text(colour = "#334E60"),
      strip.background = ggplot2::element_rect(fill = "#244A64", colour = NA),
      strip.text = ggplot2::element_text(colour = "white", face = "bold", size = 8),
      plot.title = ggplot2::element_text(face = "bold", colour = "#17324D", size = 10),
      plot.subtitle = ggplot2::element_text(colour = "#526D82"),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.background = ggplot2::element_rect(fill = "#F7F9FB", colour = "#D9E2EC"),
      legend.key = ggplot2::element_rect(fill = "#F7F9FB", colour = NA),
      plot.margin = ggplot2::margin(7, 9, 7, 7)
    )
}
