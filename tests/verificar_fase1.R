# =============================================================================
# Verificación de la Fase 1 contra las cifras de la tesis
#
# Compara una selección de resultados de output/fase1/ con los valores de
# tests/referencia_fase1.csv. La columna 'origen' distingue dos casos:
#   tesis      cifra publicada en la tesis o en el artículo, que el código
#              reproduce (Etapas 0 a 4, modelos de fEGarch y MSGARCH fuera de
#              muestra, selección del canónico, BDS y riesgo de cola);
#   corregida  cifra que cambia respecto de la tesis porque este repositorio
#              corrige el motor de pronósticos y lo usa para las cinco series
#              (docs/fase1.md, "Diferencias con la tesis"); el valor de
#              referencia es el de este repositorio.
# Las tolerancias absorben las diferencias de redondeo de los documentos y las
# del optimizador entre sistemas operativos.
#
# Uso, desde la raíz del proyecto, después de ejecutar la Fase 1:
#   source("tests/verificar_fase1.R")
# =============================================================================

ref <- utils::read.csv(here::here("tests", "referencia_fase1.csv"), check.names = FALSE,
                       stringsAsFactors = FALSE, fileEncoding = "UTF-8", colClasses = "character")

leer_cuadro <- function(archivo) {
  utils::read.csv(here::here("output", "fase1", paste0(archivo, ".csv")), check.names = FALSE,
                  stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM", colClasses = "character")
}

resultado <- do.call(rbind, lapply(seq_len(nrow(ref)), function(i) {
  r <- ref[i, ]
  obtenido <- tryCatch({
    x <- leer_cuadro(r$archivo)
    claves <- strsplit(r$claves, "|", fixed = TRUE)[[1]]
    buscado <- strsplit(r$fila, "|", fixed = TRUE)[[1]]
    fila <- which(Reduce(`&`, Map(function(cl, v) trimws(x[[cl]]) == v, claves, buscado)))
    if (length(fila) != 1 || !r$columna %in% names(x)) NA_character_ else trimws(x[[r$columna]][fila])
  }, error = function(e) NA_character_)
  coincide <- if (is.na(obtenido)) FALSE else if (r$tolerancia == "") obtenido == r$valor else
    abs(as.numeric(obtenido) - as.numeric(r$valor)) <= as.numeric(r$tolerancia)
  data.frame(etapa = sub("/.*", "", r$archivo), fila = r$fila, columna = r$columna, origen = r$origen,
             referencia = r$valor, obtenido = ifelse(is.na(obtenido), "(no encontrado)", obtenido),
             estado = ifelse(isTRUE(coincide), "ok", "DIFERENTE"), check.names = FALSE)
}))

# Solo se imprimen las cifras que no coinciden; la tabla completa queda en el
# objeto 'resultado' (por ejemplo, View(resultado)).
for (o in unique(resultado$origen)) {
  g <- resultado[resultado$origen == o, ]
  message(sprintf("%s: %d de %d cifras coinciden.", o, sum(g$estado == "ok"), nrow(g)))
}
if (any(resultado$estado != "ok")) {
  mostrar <- resultado[resultado$estado != "ok", ]
  mostrar$fila <- ifelse(nchar(mostrar$fila) > 32, paste0(substr(mostrar$fila, 1, 29), "..."), mostrar$fila)
  mostrar$columna <- ifelse(nchar(mostrar$columna) > 28, paste0(substr(mostrar$columna, 1, 25), "..."), mostrar$columna)
  ancho_previo <- options(width = 200)
  print(mostrar, row.names = FALSE, right = FALSE)
  options(ancho_previo)
  message("Revise las diferencias: un dato modificado, una versión distinta de rugarch, fEGarch o ",
          "MSGARCH (la tesis usó 1.5.6, 1.0.6 y 2.51) o un cambio en el orden de los cálculos aleatorios.")
}
