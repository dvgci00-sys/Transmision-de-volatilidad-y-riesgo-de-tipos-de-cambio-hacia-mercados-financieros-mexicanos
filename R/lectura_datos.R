# =============================================================================
# Lectura de los datos crudos (data/raw/)
#
# Los archivos son las exportaciones originales de FRED y del Sistema de
# Información Económica (SIE) del Banco de México con las que se elaboró la
# tesis. Las rutas, las hojas y los identificadores de las series están en
# config.yml (sección datos).
# =============================================================================

VALORES_FALTANTES <- c("", "N/E", "N/D", "ND", ".")

ruta_dato <- function(archivo) {
  ruta <- here::here(archivo)
  if (!file.exists(ruta)) stop("No se encontró el archivo de datos ", archivo, call. = FALSE)
  ruta
}

# Fechas que pueden llegar como fecha, fecha-hora, texto o número de serie de Excel
fecha_segura <- function(x) {
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (inherits(x, "Date"))   return(x)
  sx  <- trimws(as.character(x))
  out <- suppressWarnings(as.Date(
    sx, tryFormats = c("%Y-%m-%d", "%d/%m/%Y", "%Y/%m/%d", "%Y-%m-%d %H:%M:%S")))
  serial <- is.na(out) & grepl("^[0-9]+([.][0-9]+)?$", sx)
  out[serial] <- as.Date(as.numeric(sx[serial]), origin = "1899-12-30")
  out
}

# Números que pueden llegar como texto con separador de miles
numero_sie <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  suppressWarnings(as.numeric(gsub(",", "", trimws(as.character(x)), fixed = TRUE)))
}

# --- Tipos de cambio de la H.10 (una columna de fecha y una por serie) ----------
leer_tipos_cambio <- function(cfg) {
  d <- cfg$datos$tipos_cambio
  crudo <- as.data.frame(readxl::read_excel(ruta_dato(d$archivo), sheet = d$hoja))
  names(crudo)[1] <- "Fecha"
  ausentes <- setdiff(SERIES_FX, names(crudo))
  if (length(ausentes) > 0)
    stop("Series ausentes en ", d$archivo, ": ", paste(ausentes, collapse = ", "), call. = FALSE)
  crudo$Fecha <- fecha_segura(crudo$Fecha)
  crudo[SERIES_FX] <- lapply(crudo[SERIES_FX], numero_sie)
  crudo[, c("Fecha", SERIES_FX)]
}

# --- VIX (exportación de FRED) ---------------------------------------------------
leer_vix <- function(cfg) {
  d <- cfg$datos$vix
  z <- as.data.frame(readxl::read_excel(ruta_dato(d$archivo), sheet = d$hoja,
                                        na = VALORES_FALTANTES))
  out <- data.frame(Fecha = fecha_segura(z[[1]]), VIX = numero_sie(z[[2]]))
  out <- out[!is.na(out$Fecha), ]
  out[order(out$Fecha), ]
}

# --- Exportaciones del SIE ---------------------------------------------------------
# Las primeras filas son metadatos y la fila siguiente lleva los identificadores
# de las series. Algunos archivos del SIE declaran un rango usado de una sola
# celda; si la lectura convencional no encuentra los identificadores, se lee el
# rango explícito de respaldo.
leer_sie <- function(d) {
  ruta <- ruta_dato(d$archivo)
  requeridas <- c("Fecha", unname(unlist(d$series)))
  z <- tryCatch(suppressMessages(readxl::read_excel(
         ruta, sheet = d$hoja, skip = d$filas_encabezado, na = VALORES_FALTANTES)),
       error = function(e) NULL)
  if ((is.null(z) || !all(requeridas %in% names(z))) && !is.null(d$rango_respaldo))
    z <- suppressMessages(readxl::read_excel(ruta, range = d$rango_respaldo,
                                             na = VALORES_FALTANTES))
  ausentes <- setdiff(requeridas, names(z))
  if (length(ausentes) > 0)
    stop("Identificadores ausentes en ", d$archivo, ": ",
         paste(ausentes, collapse = ", "), call. = FALSE)
  out <- data.frame(Fecha = fecha_segura(z[["Fecha"]]))
  for (nm in names(d$series)) out[[nm]] <- numero_sie(z[[d$series[[nm]]]])
  out <- out[!is.na(out$Fecha), , drop = FALSE]
  out[order(out$Fecha), , drop = FALSE]
}

# VIX, IPC, TIIE a 28 días y Bono M (este último sin filtrar, como en el archivo)
leer_entorno <- function(cfg) {
  list(vix  = leer_vix(cfg),
       ipc  = leer_sie(cfg$datos$ipc),
       tiie = leer_sie(cfg$datos$tiie),
       bono = leer_sie(cfg$datos$bono_m))
}
