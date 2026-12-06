# =============================================================================
# Fase 1. Ejercicio de pronóstico fuera de muestra
#
# Esquema recursivo expansivo: los parámetros se reestiman cada 'cada'
# observaciones con toda la historia previa al bloque y, dentro del bloque,
# quedan fijos mientras la varianza se actualiza día a día con el rendimiento
# observado. El pronóstico del día t usa información hasta t-1 y nada más.
#
# Cada combinación de serie y modelo se procesa en orden de bloques (el ajuste
# de un bloque arranca desde los parámetros del anterior) y se guarda en
# data/processed/fase1/pronosticos/ después de cada bloque, de modo que una
# ejecución interrumpida se reanuda donde quedó.
# =============================================================================

# Datos de trabajo de una serie: fechas y rendimientos desde su inicio declarado
serie_fase1 <- function(ret, serie, inicio = NULL) {
  d <- data.frame(Fecha = as.Date(ret$fecha), r = as.numeric(ret[[serie]]))
  if (!is.null(inicio)) d <- d[d$Fecha >= as.Date(inicio), ]
  d <- d[is.finite(d$r), ]
  rownames(d) <- NULL
  d
}

# Partición entre estimación y evaluación y calendario de reestimación
particion_fase1 <- function(fechas, corte) {
  fechas <- as.Date(fechas)
  list(corte = as.Date(corte),
       fechas_estimacion = fechas[fechas <= as.Date(corte)],
       fechas_evaluacion = fechas[fechas > as.Date(corte)])
}

calendario_reestimacion <- function(fechas, corte, cada) {
  fechas <- sort(as.Date(fechas))
  ev <- fechas[fechas > as.Date(corte)]
  n_bloques <- ceiling(length(ev) / cada)
  do.call(rbind, lapply(seq_len(n_bloques), function(b) {
    i1 <- (b - 1L) * cada + 1L
    i2 <- min(b * cada, length(ev))
    ajuste <- max(fechas[fechas < ev[i1]])
    data.frame(Bloque = b, Fecha_ajuste = ajuste, Primer_pronostico = ev[i1],
               Ultimo_pronostico = ev[i2], N_pronosticos = i2 - i1 + 1L,
               N_entrenamiento = sum(fechas <= ajuste))
  }))
}

# -----------------------------------------------------------------------------
# Una ventana: serie centrada con la media del entrenamiento (y negada en las
# familias asimétricas), ajuste y pronóstico del bloque. La media del pronóstico
# es la del entrenamiento más la que estima el motor, en la orientación original.
# -----------------------------------------------------------------------------
tarea_ventana <- function(id, datos, calendario, b, inicio = NULL, tope = Inf,
                          cota_media = NULL, verificar = FALSE) {
  t0 <- proc.time()[["elapsed"]]
  n <- sum(datos$Fecha <= calendario$Fecha_ajuste[b])
  ix <- which(datos$Fecha >= calendario$Primer_pronostico[b] &
                datos$Fecha <= calendario$Ultimo_pronostico[b])
  if (!(n > 0 && length(ix) == calendario$N_pronosticos[b] && min(ix) == n + 1L))
    stop("Bloque ", b, ": el entrenamiento y el pronóstico no son contiguos.")
  centro <- mean(datos$r[seq_len(n)])
  signo <- signo_de(id)
  y <- signo * (datos$r[seq_len(max(ix))] - centro)
  aj <- ajustar_ventana(id, y, length(ix), inicio, tope = tope, cota_media = cota_media)
  pr <- pronosticar_ventana(aj, id, y, n)
  h <- pr$h
  if (!all(is.finite(h) & h > .Machine$double.eps)) stop("Varianza pronosticada inválida.")
  if (verificar) verificar_causalidad(aj, id, y, n)
  list(ok = TRUE, Fecha = datos$Fecha[ix], r = datos$r[ix], h = h,
       mu = centro + signo * pr$media_motor, par = aj$par, loglik = aj$loglik,
       centro = centro, signo = signo, n_entrenamiento = n,
       optimizador = aj$optimizador, tibio = aj$tibio, intento = aj$intento,
       hessiano = aj$hessiano$estado, avisos = aj$avisos, intentos = aj$intentos,
       estados = if (motor_de(id) == "MSGARCH") estados_msgarch(id, aj$par, y, ix) else NULL,
       segundos = proc.time()[["elapsed"]] - t0)
}

# Alterar r_t y todos los rendimientos posteriores no debe cambiar h_t: verifica
# directamente que el pronóstico solo usa información disponible el día anterior.
verificar_causalidad <- function(ajuste, id, y, n_ent, tol = 1e-6) {
  k <- length(y) - n_ent
  base <- pronosticar_ventana(ajuste, id, y, n_ent)$h
  for (t in unique(c(1L, k))) {
    yp <- y
    futuro <- seq.int(n_ent + t, length(y))
    yp[futuro] <- yp[futuro] + 7 * stats::sd(utils::head(y, n_ent))
    alt <- pronosticar_ventana(ajuste, id, yp, n_ent)$h
    err <- max(abs(base[seq_len(t)] - alt[seq_len(t)]) / pmax(1, abs(base[seq_len(t)])))
    if (!is.finite(err) || err > tol) stop("Falla de causalidad en ", id, ": ", err)
  }
  invisible(TRUE)
}

# Tope de tiempo por intento, calibrado con los ajustes previos de la cadena
tope_ventana <- function(observados, cfg) {
  obs <- observados[is.finite(observados) & observados > 0]
  base <- if (length(obs) >= 3L) max(cfg$piso, cfg$factor * stats::median(obs)) else cfg$inicial
  min(base, cfg$techo)
}

guardar_rds_seguro <- function(x, archivo) {
  tmp <- paste0(archivo, ".tmp")
  saveRDS(x, tmp)
  if (!file.rename(tmp, archivo)) stop("No se pudo guardar ", archivo)
  invisible(archivo)
}

# Cadena completa de bloques de un modelo en una serie, con caché por bloque
ejecutar_cadena <- function(trabajo) {
  archivo <- file.path(trabajo$dir, paste0(trabajo$id, "__", trabajo$serie, ".rds"))
  res <- if (file.exists(archivo)) readRDS(archivo) else list()
  anteriores <- NULL; observados <- numeric()
  for (b in trabajo$bloques) {
    previo <- if (length(res) >= b) res[[b]] else NULL
    if (isTRUE(previo$ok)) {
      anteriores <- previo$par; observados <- c(observados, previo$segundos)
      next
    }
    tope <- tope_ventana(observados, trabajo$tope)
    set.seed(semilla_clave(list(trabajo$id, trabajo$serie, as.integer(b), "estimacion")))
    v <- capturar(tarea_ventana(trabajo$id, trabajo$datos, trabajo$calendario, b,
                                inicio = anteriores, tope = tope,
                                cota_media = trabajo$cota_media,
                                verificar = trabajo$verificar && b == trabajo$bloques[1]))
    if (v$ok) {
      z <- v$valor
      anteriores <- z$par; observados <- c(observados, z$segundos)
    } else {
      z <- list(ok = FALSE, motivo = v$valor$mensaje, tope = tope)
    }
    res[[b]] <- z
    guardar_rds_seguro(res, archivo)
  }
  invisible(archivo)
}

# Ejecuta en paralelo (un proceso por serie y modelo) las cadenas pendientes
ejecutar_pronosticos <- function(ret, cfg, ids, series, dir, trabajadores = 1L,
                                 cota_media = NULL, verificar = TRUE) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f1 <- cfg$fase1
  calendario <- calendario_reestimacion(ret$fecha, f1$corte_estimacion, f1$reestimacion_cada)
  trabajos <- list()
  for (s in series) for (id in ids) {
    inicio <- if (!is.null(f1$inicio_serie[[s]])) f1$inicio_serie[[s]] else NULL
    trabajos[[length(trabajos) + 1L]] <- list(
      id = id, serie = s, datos = serie_fase1(ret, s, inicio), calendario = calendario,
      bloques = calendario$Bloque, dir = dir, tope = f1$tope_segundos,
      cota_media = cota_media, verificar = verificar)
  }
  # Las cadenas más costosas primero y de una en una, para repartir mejor la
  # carga entre procesos (el resultado no depende del orden)
  costo <- c(E08 = 6, E07 = 3, E05 = 2, E06 = 2, E14 = 2, E15 = 2, E02 = 1.5, E03 = 1.5, E04 = 1.5,
             E13 = 1.5, E01 = 1, E09 = 1, E10 = 1)
  peso <- vapply(trabajos, function(t) (if (is.na(costo[t$id])) 1 else costo[[t$id]]) * nrow(t$datos), numeric(1))
  trabajos <- trabajos[order(-peso)]
  if (trabajadores <= 1L) return(invisible(lapply(trabajos, ejecutar_cadena)))
  cl <- parallel::makePSOCKcluster(min(trabajadores, length(trabajos)))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  raiz <- here::here()
  parallel::clusterCall(cl, function(raiz, libs) {
    .libPaths(libs)
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
    for (f in sort(list.files(file.path(raiz, "R"), pattern = "\\.R$", full.names = TRUE)))
      source(f, encoding = "UTF-8")
    TRUE
  }, raiz, .libPaths())
  invisible(parallel::parLapplyLB(cl, trabajos, ejecutar_cadena, chunk.size = 1L))
}

# Reúne los pronósticos guardados en un solo cuadro (una fila por fecha)
leer_pronosticos <- function(dir, ids, series) {
  filas <- list()
  for (s in series) for (id in ids) {
    archivo <- file.path(dir, paste0(id, "__", s, ".rds"))
    if (!file.exists(archivo)) next
    res <- readRDS(archivo)
    for (b in seq_along(res)) {
      z <- res[[b]]
      if (!isTRUE(z$ok)) next
      filas[[length(filas) + 1L]] <- data.frame(
        Serie = s, ID = id, Bloque = b, Fecha = z$Fecha, r = z$r, mu = z$mu, h = z$h)
    }
  }
  if (!length(filas)) return(data.frame())
  out <- do.call(rbind, filas)
  out$m2 <- out$h + out$mu^2
  out$proxy <- out$r^2
  out[order(match(out$Serie, series), out$ID, out$Fecha), ]
}

# Bitácora por ventana: estado, parámetros y metadatos del ajuste
leer_ventanas <- function(dir, ids, series, calendario) {
  filas <- list(); pars <- list()
  for (s in series) for (id in ids) {
    archivo <- file.path(dir, paste0(id, "__", s, ".rds"))
    res <- if (file.exists(archivo)) readRDS(archivo) else list()
    for (b in calendario$Bloque) {
      z <- if (length(res) >= b) res[[b]] else NULL
      ok <- isTRUE(z$ok)
      filas[[length(filas) + 1L]] <- data.frame(
        Serie = s, ID = id, Bloque = b, N_previsto = calendario$N_pronosticos[b],
        N_valido = if (ok) length(z$h) else 0L,
        Estado = if (is.null(z)) "AUSENTE" else if (ok) "OK" else "FALLO",
        Optimizador = if (ok) as.character(z$optimizador) else NA_character_,
        Tibio = if (ok) isTRUE(z$tibio) else NA, Intento = if (ok) as.integer(z$intento) else NA_integer_,
        Hessiano = if (ok) as.character(z$hessiano) else NA_character_,
        Avisos = if (ok) length(z$avisos) else NA_integer_,
        Segundos = if (ok) z$segundos else NA_real_,
        Motivo = if (!ok && !is.null(z)) as.character(z$motivo) else "")
      if (ok) pars[[length(pars) + 1L]] <- data.frame(Serie = s, ID = id, Bloque = b,
                                                      Parametro = names(z$par), Valor = unname(z$par),
                                                      Signo = z$signo, Centro = z$centro)
    }
  }
  list(ventanas = do.call(rbind, filas), parametros = do.call(rbind, pars))
}

# Aplica 'fun' a una lista de tareas en procesos separados (PSOCK, válido en
# Windows, macOS y Linux); cada proceso carga las funciones del proyecto.
en_paralelo <- function(tareas, fun, trabajadores = 1L) {
  if (!length(tareas)) return(list())
  if (trabajadores <= 1L) return(lapply(tareas, fun))
  cl <- parallel::makePSOCKcluster(min(trabajadores, length(tareas)))
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(raiz, libs) {
    .libPaths(libs)
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
    for (f in sort(list.files(file.path(raiz, "R"), pattern = "\\.R$", full.names = TRUE)))
      source(f, encoding = "UTF-8")
    TRUE
  }, here::here(), .libPaths())
  parallel::parLapplyLB(cl, tareas, fun)
}
