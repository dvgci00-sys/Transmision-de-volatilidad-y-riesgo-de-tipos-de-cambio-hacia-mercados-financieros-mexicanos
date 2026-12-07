# =============================================================================
# Verificación de la Fase 0 contra las cifras de la tesis
#
# Compara una selección de resultados de output/fase0/cuadros/ con los valores
# publicados en el documento de la Fase 0 (tests/referencia_fase0.csv): conteos
# de la muestra, momentos, contrastes, fechas de quiebre, la decisión sobre el
# panel cambiario y las muestras de estimación. Incluye cifras bootstrap, que
# solo coinciden si la secuencia aleatoria se conserva (ver 00_ejecutar_fase0.R).
#
# Uso, desde la raíz del proyecto, después de ejecutar la Fase 0:
#   source("tests/verificar_fase0.R")
# =============================================================================

ref <- utils::read.csv(here::here("tests", "referencia_fase0.csv"), check.names = FALSE,
                       stringsAsFactors = FALSE, fileEncoding = "UTF-8",
                       colClasses = "character")

leer_cuadro <- function(archivo) {
  utils::read.csv(here::here("output", "fase0", "cuadros", paste0(archivo, ".csv")),
                  check.names = FALSE, stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8-BOM", colClasses = "character")
}

resultado <- do.call(rbind, lapply(seq_len(nrow(ref)), function(i) {
  r <- ref[i, ]
  obtenido <- tryCatch({
    x <- leer_cuadro(r$archivo)
    fila <- if (r$claves == "") as.integer(r$fila) else {
      claves <- strsplit(r$claves, "|", fixed = TRUE)[[1]]
      buscado <- strsplit(r$fila, "|", fixed = TRUE)[[1]]
      which(Reduce(`&`, Map(function(cl, v) trimws(x[[cl]]) == v, claves, buscado)))
    }
    if (length(fila) != 1 || !r$columna %in% names(x)) NA_character_
    else trimws(x[[r$columna]][fila])
  }, error = function(e) NA_character_)

  coincide <- if (is.na(obtenido)) FALSE else if (r$tolerancia == "") {
    obtenido == r$valor
  } else {
    abs(as.numeric(obtenido) - as.numeric(r$valor)) <= as.numeric(r$tolerancia)
  }
  data.frame(cuadro = sub("_.*", "", r$archivo), fila = r$fila, columna = r$columna,
             tesis = r$valor, obtenido = ifelse(is.na(obtenido), "(no encontrado)", obtenido),
             estado = ifelse(isTRUE(coincide), "ok", "DIFERENTE"), check.names = FALSE)
}))

mostrar <- resultado
mostrar$fila <- ifelse(nchar(mostrar$fila) > 40,
                       paste0(substr(mostrar$fila, 1, 37), "..."), mostrar$fila)
ancho_previo <- options(width = 200)
print(mostrar, row.names = FALSE, right = FALSE)
options(ancho_previo)
n_ok <- sum(resultado$estado == "ok")
message(sprintf("\n%d de %d cifras coinciden con la tesis.", n_ok, nrow(resultado)))
if (n_ok < nrow(resultado))
  message("Revise las diferencias: un dato modificado, un cambio en el orden de los ",
          "cálculos aleatorios o una versión distinta de un paquete. Los cuadros 37 a 39, ",
          "46 y 47 dependen de estimaciones GARCH y pueden variar en el cuarto o quinto ",
          "dígito con otras versiones de rugarch y rmgarch (la tesis usó 1.5.6 y 1.4.2).")
