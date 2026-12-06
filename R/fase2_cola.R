# =============================================================================
# Fase 2 | Etapa 2.4. Transmisión del riesgo extremo
#
# Funciones de la etapa (con sufijo _e24 para no chocar con las de la Etapa
# 2.3): matrices de pérdidas y variables de estado, Delta CoVaR por regresión
# cuantílica y por excedencia, bootstrap de bloques móviles, inferencia
# analítica con errores HAC, QVAR y conectividad cuantílica, retrocontraste y
# traducción económica. Leen la configuración (CFG24) y los nodos (FX, NODOS)
# que define scripts/fase2_conectividad_riesgo/05_etapa2_4_riesgo_extremo.R.
# =============================================================================

# Panel heredado con las columnas pedidas, ordenado por fecha y, si se pide, sin
# filas incompletas.
preparar_panel_e24 <- function(d, nodos, finitos = TRUE) {
  asegurar(is.data.frame(d), "El panel heredado no es data.frame.")
  asegurar(all(c("Fecha", nodos) %in% names(d)),
           paste0("Faltan columnas del panel: ",
                  paste(setdiff(c("Fecha", nodos), names(d)), collapse = ", ")))
  z <- d[c("Fecha", nodos)]
  z$Fecha <- normalizar_fecha(z$Fecha)
  for (nm in nodos) z[[nm]] <- as.numeric(z[[nm]])
  asegurar(!anyDuplicated(z$Fecha), "El panel contiene fechas duplicadas.")
  if (isTRUE(finitos)) {
    asegurar(all(vapply(z[nodos], function(x) all(is.finite(x)), logical(1))),
             "El panel contiene valores no finitos en los nodos.")
  } else {
    # Paneles con ventana de calentamiento (VaR EVT móvil de la Etapa 2.1): los
    # NA iniciales son parte del diseño y no un defecto de datos. Se exige, en
    # cambio, que quede una cola utilizable y que los no faltantes sean finitos.
    for (nm in nodos) {
      x <- z[[nm]]
      asegurar(sum(is.finite(x)) >= 250L,
               paste0("El panel ", nm, " deja menos de 250 observaciones utilizables."))
      asegurar(!any(is.nan(x)) && !any(is.infinite(x)),
               paste0("El panel ", nm, " contiene NaN o infinitos, no sólo NA."))
    }
  }
  z[order(z$Fecha), , drop = FALSE]
}

a_perdida_e24 <- function(d, nodos) {
  z <- d
  for (nm in nodos) z[[nm]] <- SIGNO_PERDIDA[[nm]] * d[[nm]]
  z
}

# El valor en riesgo de la Fase 1 llega en el calendario de la Fase 1 y con su
# propia fecha; hay que traerlo al calendario del sistema con la misma regla de
# alineación que la Etapa 2.2 aplicó a los paneles cambiarios heredados, no con
# un match directo de fechas. Además arranca tras la ventana de calentamiento de
# la cola móvil, de modo que sus primeras filas son NA por construcción: eso es
# diseño, no defecto, y el recorte se reporta en el control C13.
alinear_fx_f1_e24 <- function(panel, fechas, alineacion = "A") {
  panel <- as.data.frame(panel)
  panel$Fecha <- normalizar_fecha(panel$Fecha)
  adelantar <- function(v) if (identical(alineacion, "B")) c(v[-1L], v[NA_integer_]) else v
  out <- data.frame(Fecha = fechas)
  j <- match(fechas, panel$Fecha)
  for (s in FX) out[[s]] <- adelantar(as.numeric(panel[[s]])[j])
  out
}

# Componentes idiosincráticos: robustez obligatoria heredada del hallazgo 3 de la
# Fase 1, que el acta extiende a las Etapas 2.3 y 2.4.
componentes_idiosincraticos_e24 <- function(d, nodos) {
  z <- d
  r2 <- numeric()
  for (nm in intersect(FX[-1L], nodos)) {
    ajuste <- stats::lm(z[[nm]] ~ z[["MXN_USD"]])
    z[[nm]] <- stats::residuals(ajuste)
    r2[nm] <- summary(ajuste)$r.squared
  }
  attr(z, "R2_factor_USD") <- r2
  z
}

rq_seguro_e24 <- function(d, tau) {
  aj <- tryCatch(quantreg::rq(y ~ ., data = d, tau = tau, method = "fn"),
                 error = function(e) NULL)
  if (is.null(aj))
    aj <- tryCatch(quantreg::rq(y ~ ., data = d, tau = tau, method = "br"),
                   error = function(e) NULL)
  aj
}

# Matriz maestra: una sola alineación (y_t ; x_{t-1} ; Z_{t-1}) compartida por
# los 24 pares ordenados, que es lo que exige E05.1(a). Con contemporaneo = TRUE
# se construye la versión sin rezago, que el acta llama cota superior y que este
# documento reporta como SENSIBILIDAD: sin identificación, nada garantiza que la
# versión contemporánea supere a la rezagada, y puede resultar menor.
#
# Dos detalles de alineación que deciden resultados y no se dejan implícitos:
#
# (1) vix_ya_rezagado. El Log_VIX de la Etapa 2.0 es el último cierre disponible
#     ANTES de la apertura de la sesión t, de modo que la fila t ya contiene
#     información de t-1 o anterior. Tomarlo en el índice de las x lo rezagaría
#     por segunda vez y la variable de estado pasaría a ser de t-2. Se toma por
#     tanto en el índice de las y, y el control C17 comprueba sobre el propio
#     panel que el rezago publicado es de al menos un día. Si algún día la Etapa
#     2.0 cambiara de convención, basta poner el argumento en FALSE.
#
# (2) El valor en riesgo de los cruces entra como columna u_<f> tomada del MISMO
#     índice que x_<f>, no de un segundo emparejamiento por fecha. Así la
#     excedencia de W04 compara la pérdida del día t-1 con el umbral que la Fase
#     1 pronosticó PARA ese mismo día t-1, que es la comparación con contenido:
#     el umbral es ex ante. Se une con all.x para que su ventana de
#     calentamiento no recorte la matriz de las demás variantes, que no lo usan.
construir_maestro_e24 <- function(L, SIG, VIX, contemporaneo = FALSE, VAR = NULL,
                              vix_ya_rezagado = TRUE, ESTADO_BONO = NULL,
                              fechas = NULL) {
  s <- SIG[c("Fecha", NODOS)]
  names(s) <- c("Fecha", paste0("s_", NODOS))
  d <- merge(L[c("Fecha", NODOS)], s, by = "Fecha")
  d <- merge(d, VIX[c("Fecha", "log_VIX")], by = "Fecha")
  # (3) El control doméstico es SIEMPRE el cambio observado del rendimiento del
  #     Bono M, venga la matriz de pérdidas o de residuos estandarizados. Si se
  #     tomara del propio panel, W03 cambiaría a la vez la variable dependiente,
  #     la explicativa y un control, y la diferencia W01 menos W03 dejaría de ser
  #     atribuible al filtrado de volatilidad ni siquiera en sentido descriptivo.
  if (!is.null(ESTADO_BONO))
    d <- merge(d, ESTADO_BONO[c("Fecha", "estado_dy_bono")], by = "Fecha")
  d <- d[order(d$Fecha), , drop = FALSE]
  d <- d[stats::complete.cases(d), , drop = FALSE]
  # (4) Muestra común impuesta ANTES de construir los rezagos. El bootstrap
  #     empareja réplicas por posición, no por fecha: si W01 y W03 tuvieran
  #     longitudes u órdenes distintos, la misma semilla remuestrearía filas
  #     distintas y el par (W01, W03) de cada réplica no sería comparable.
  if (!is.null(fechas)) d <- d[d$Fecha %in% fechas, , drop = FALSE]
  if (!is.null(VAR)) {
    u <- VAR[c("Fecha", FX)]
    names(u) <- c("Fecha", paste0("u_", FX))
    d <- merge(d, u, by = "Fecha", all.x = TRUE)
    d <- d[order(d$Fecha), , drop = FALSE]
  }
  n <- nrow(d)
  asegurar(n > 1000L, "La matriz maestra quedó demasiado corta tras la alineación.")
  iy <- if (contemporaneo) seq_len(n) else 2:n
  ix <- if (contemporaneo) seq_len(n) else 1:(n - 1L)
  out <- data.frame(Fecha = d$Fecha[iy], Fecha_x = d$Fecha[ix])
  for (nm in NODOS) out[[paste0("y_", nm)]] <- d[[nm]][iy]
  for (nm in NODOS) out[[paste0("x_", nm)]] <- d[[nm]][ix]
  for (nm in NODOS) out[[paste0("s_", nm)]] <- d[[paste0("s_", nm)]][ix]
  out$v_VIX <- d$log_VIX[if (isTRUE(vix_ya_rezagado)) iy else ix]
  if (!is.null(ESTADO_BONO)) out$estado_dy_bono <- d$estado_dy_bono[ix]
  if (!is.null(VAR)) for (nm in FX) out[[paste0("u_", nm)]] <- d[[paste0("u_", nm)]][ix]
  out
}

# Trazabilidad temporal de las matrices maestras. Documenta, en vez de prometer,
# que la fecha de la variable emisora precede a la de la receptora y que el
# umbral de excedencia comparte fecha con la pérdida que califica.
#
# Corrección de semántica: "emisora anterior" tiene que significar ANTERIOR. La
# definición previa --all(dif >= 1) || all(dif == 0)-- devolvía TRUE también en
# la capa contemporánea, donde la fecha de la emisora es LA MISMA que la de la
# receptora, y con ello el control C23 acreditaba un orden temporal que esa capa
# no tiene. Se separan las dos afirmaciones: Emisora_anterior es estrictamente
# el rezago positivo, y Orden_temporal_valido dice si cada capa respeta la
# convención que le corresponde (rezago positivo si es rezagada, rezago nulo si
# es contemporánea). La alineación no cambia; cambia lo que la tabla afirma.
trazabilidad_e24 <- function(M, etiqueta) {
  dif <- as.integer(M$Fecha - M$Fecha_x)
  tipo <- if (all(dif == 0L)) "contemporánea" else "rezagada"
  data.frame(Matriz = etiqueta, Filas = nrow(M),
             Desde = min(M$Fecha), Hasta = max(M$Fecha),
             Rezago_minimo_dias = min(dif), Rezago_mediano_dias = stats::median(dif),
             Emisora_anterior = all(dif >= 1L),
             Orden_temporal_valido = if (identical(tipo, "rezagada"))
               all(dif >= 1L) else all(dif == 0L),
             Tipo = tipo,
             Umbral_misma_fecha = if (paste0("u_", FX[1L]) %in% names(M))
               "sí, por construcción de índice" else "no aplica",
             stringsAsFactors = FALSE)
}

# Z_{t-1} del receptor m. Tres controles: el precio global del riesgo (log VIX),
# la escala condicional propia del receptor y el cambio rezagado del rendimiento
# del Bono M. Ese tercero NO es una pendiente de curva --una pendiente exige
# comparar vencimientos y aquí hay un solo tramo de 7 a 10 años--: es el cambio
# diario del rendimiento del tramo largo, que entra como control de condiciones
# financieras domésticas de largo plazo. La columna es la misma en W01 y en W03
# (estado_dy_bono, construida siempre desde las pérdidas observadas), de modo
# que W03 sólo cambia la variable dependiente y la explicativa emisora, no el
# conjunto de controles.
#
# Corrección de identificación: cuando la FUENTE es el Bono M, su cambio
# rezagado ya es el predictor principal. Incluirlo además como estado añade una
# columna algebraicamente idéntica a x, y la matriz de diseño queda singular en
# los cuatro pares Bono M -> cruce. unique() no lo detecta porque los nombres
# difieren. Por eso estados_de_e24() recibe también la fuente y retira ese control
# cuando coincide con ella: el efecto total del emisor se conserva íntegro en x.
estados_de_e24 <- function(f, m, variante) {
  if (variante == "W02") return(character())
  z <- c("v_VIX", paste0("s_", m), "estado_dy_bono")
  if (identical(f, "Bono_M")) z <- setdiff(z, "estado_dy_bono")
  unique(z)
}

# Estado de una celda. Devuelve, además de las métricas, por qué falló cuando
# falla: sin esa información el bootstrap no puede distinguir una réplica que
# convergió en las 24 celdas de otra que convergió en 19. Los estados posibles
# son "ok", "rango_deficiente", "no_convergio", "coef_no_finito" y
# "muestra_corta".
covar_par_e24 <- function(M, f, m, tau, variante) {
  vacio <- function(estado) list(beta = NA_real_, delta = NA_real_,
                                 covar_med = NA_real_, covar_estres = NA_real_,
                                 cobertura = NA_real_, rango = NA_integer_,
                                 columnas = NA_integer_, estado = estado)
  estados <- estados_de_e24(f, m, variante)
  d <- data.frame(y = M[[paste0("y_", m)]], x = M[[paste0("x_", f)]])
  if (length(estados)) d <- cbind(d, M[estados])
  d <- d[stats::complete.cases(d), , drop = FALSE]
  if (nrow(d) < CFG24$minimo_filas_rq) return(vacio("muestra_corta"))
  X <- stats::model.matrix(y ~ ., data = d)
  rango <- tryCatch(qr(X)$rank, error = function(e) NA_integer_)
  if (is.na(rango) || rango < ncol(X)) return(vacio("rango_deficiente"))
  aj <- rq_seguro_e24(d, tau)
  if (is.null(aj)) return(vacio("no_convergio"))
  b <- unname(stats::coef(aj)["x"])
  if (!is.finite(b)) return(vacio("coef_no_finito"))
  q <- stats::quantile(d$x, probs = c(tau, 0.5), type = 6, names = FALSE)
  # Los dos niveles del CoVaR, no sólo su diferencia. El mediano y el de estrés
  # se conservan porque la traducción económica del IPC y del Bono M no es
  # lineal y no puede reconstruirse a partir del incremento solo.
  #
  # W02 no lleva variables de estado, de modo que aquí no hay controles que
  # fijar en su mediana y el marco de predicción es una sola columna. Construirlo
  # con cbind() sobre un data.frame de cero columnas produciría el choque de
  # 1 fila contra 0 filas, así que el marco se arma sólo con lo que existe.
  ctrl <- setdiff(names(d), c("y", "x"))
  medianas <- if (length(ctrl))
    as.data.frame(lapply(d[ctrl], stats::median), check.names = FALSE,
                  stringsAsFactors = FALSE) else NULL
  marco <- function(v) {
    z <- data.frame(x = v)
    if (!is.null(medianas)) z <- cbind(z, medianas)
    z
  }
  covar_med <- tryCatch(as.numeric(stats::predict(aj, newdata = marco(q[2L]))),
                        error = function(e) NA_real_)
  covar_est <- tryCatch(as.numeric(stats::predict(aj, newdata = marco(q[1L]))),
                        error = function(e) NA_real_)
  # Cobertura dentro de muestra con tolerancia para empates y residuos nulos:
  # en regresión cuantílica el ajuste interpola tantas observaciones como
  # parámetros, y la tasa de excedencia estricta no tiene por qué valer tau.
  # Se reportan las tres proporciones y la condición de optimalidad.
  #
  # El umbral de "residuo nulo" tiene que ser RELATIVO A LA ESCALA del receptor,
  # que aquí varía en dos órdenes de magnitud: el IPC está en por ciento diario
  # y la TIIE y el Bono M en puntos base. Un umbral absoluto detectaría los ceros
  # en un nodo y no en otro, y como la condición de cobertura es un control
  # crítico que detiene la corrida, esa asimetría produciría una parada espuria.
  # Se escala por la desviación típica de la variable dependiente y se impone un
  # piso en la precisión de la máquina para el caso degenerado sd = 0.
  r <- d$y - stats::fitted(aj)
  escala_y <- stats::sd(d$y)
  eps <- max(CFG24$tolerancia_residuo * escala_y,
             .Machine$double.eps^0.5 * max(1, mean(abs(d$y))))
  p_pos <- mean(r > eps); p_cero <- mean(abs(r) <= eps); p_neg <- mean(r < -eps)
  list(beta = b, delta = b * (q[1L] - q[2L]),
       covar_med = covar_med, covar_estres = covar_est,
       cobertura = p_pos, cobertura_inclusiva = p_pos + p_cero,
       p_cero = p_cero, p_neg = p_neg, n = nrow(d),
       rango = rango, columnas = ncol(X), estado = "ok")
}

# Vector de métricas de una muestra (o de una réplica). Por par ordenado
# devuelve el delta en unidades del receptor, el normalizado por el rango
# intercuartílico (escala de E05.1), el normalizado por q095 menos mediana
# (escala registrada de H2.5) y los dos niveles del CoVaR; y por combinación de
# variante y cuantil, el estadístico agregado de diagnóstico.
#
# Regla de faltantes, uniforme y explícita (E05.8b). El agregado se calcula
# SOBRE SU UNIVERSO COMPLETO o no se calcula: si alguna de las 24 celdas no es
# finita, o si algún normalizador no es estrictamente positivo, el diagnóstico
# vale NA y la réplica queda marcada como no utilizable. Sustituir esa regla por
# mean(..., na.rm = TRUE) reduciría el denominador en silencio y haría que la
# calibración se midiera sobre un universo distinto en cada réplica.
vector_covar_e24 <- function(M, variantes, taus, pares) {
  out <- numeric(); nombres <- character()
  escala <- function(nm, probs) {
    q <- stats::quantile(M[[paste0("y_", nm)]], probs, type = 6, names = FALSE)
    d <- q[1L] - q[2L]
    if (is.finite(d) && d > 0) d else NA_real_
  }
  iqr <- vapply(NODOS, escala, numeric(1), probs = c(0.75, 0.25))
  rng95 <- vapply(NODOS, escala, numeric(1), probs = c(0.95, 0.50))
  for (v in variantes) for (tau in taus) {
    dn <- rep(NA_real_, nrow(pares))
    for (k in seq_len(nrow(pares))) {
      f <- pares$Fuente[k]; m <- pares$Receptor[k]
      z <- covar_par_e24(M, f, m, tau, v)
      clave <- paste(v, fp(tau, 2), f, m, sep = "__")
      out <- c(out, z$delta, z$delta / iqr[[m]], z$delta / rng95[[m]],
               z$covar_med, z$covar_estres)
      nombres <- c(nombres, paste0(c("D__", "N__", "G__", "CM__", "CE__"), clave))
      dn[k] <- abs(z$delta) / iqr[[m]]
    }
    out <- c(out, if (all(is.finite(dn))) mean(dn) else NA_real_)
    nombres <- c(nombres, paste("DIAG", v, fp(tau, 2), sep = "__"))
  }
  stats::setNames(out, nombres)
}

# Estado por celda de la muestra observada. No entra en el bootstrap: sirve para
# que los controles de cierre sepan qué celdas se estimaron y por qué falló cada
# una de las que no. C06 y C07 se apoyan en esta tabla.
estado_celdas_e24 <- function(M, variantes, taus, pares, etiqueta) {
  do.call(rbind, lapply(variantes, function(v)
    do.call(rbind, lapply(taus, function(tau)
      do.call(rbind, lapply(seq_len(nrow(pares)), function(k) {
        f <- pares$Fuente[k]; m <- pares$Receptor[k]
        z <- covar_par_e24(M, f, m, tau, v)
        data.frame(Panel = etiqueta, Variante = v, Tau = tau, Fuente = f,
                   Receptor = m, Direccion = pares$Direccion[k],
                   Estado = z$estado, Rango = z$rango, Columnas = z$columnas,
                   N = if (is.null(z$n)) NA_integer_ else z$n,
                   Beta = z$beta, Delta = z$delta,
                   CoVaR_mediano = z$covar_med, CoVaR_estres = z$covar_estres,
                   # La cobertura se recoge en ESTE recorrido y no en uno
                   # aparte: son los mismos ajustes, y repetirlos triplicaría el
                   # tiempo de la parte estática además de abrir la posibilidad
                   # de que las dos tablas discrepen por un cambio en una sola.
                   Cobertura_estricta = z$cobertura %||% NA_real_,
                   Cobertura_inclusiva = z$cobertura_inclusiva %||% NA_real_,
                   Residuos_nulos = z$p_cero %||% NA_real_,
                   stringsAsFactors = FALSE)
      }))))))
}

indices_mbb_e24 <- function(n, l) {
  n_bloques <- ceiling(n / l)
  inicios <- sample.int(n - l + 1L, n_bloques, replace = TRUE)
  idx <- unlist(lapply(inicios, function(s) s + 0:(l - 1L)), use.names = FALSE)
  idx[seq_len(n)]
}

replica_covar_e24 <- function(b, M, variantes, taus, pares, l, semilla) {
  set.seed(semilla + b)
  idx <- indices_mbb_e24(nrow(M), l)
  tryCatch(vector_covar_e24(M[idx, , drop = FALSE], variantes, taus, pares),
           error = function(e) NULL)
}

# Una réplica es UTILIZABLE si devolvió un vector y todas las métricas que
# deciden algo son finitas en ella. No basta con que no sea NULL: una réplica en
# la que fallaron cuatro celdas produciría un intervalo construido sobre un
# subconjunto distinto de réplicas en cada celda, y el conteo de C06 diría 500.
# Se conserva además el recuento de fallos por celda, que es lo que permite
# distinguir "convergió siempre" de "convergió casi siempre".
bootstrap_covar_e24 <- function(M, variantes, taus, pares, B, l, semilla, trabajadores = 1L) {
  ids <- seq_len(B)
  if (trabajadores > 1L) {
    cl <- parallel::makePSOCKcluster(min(trabajadores, B))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    # Las funciones y constantes que la réplica necesita viven en el entorno
    # global del documento, no en el marco local de esta función: exportar con
    # envir = environment() fallaría con "objeto no encontrado" en el trabajador.
    parallel::clusterExport(
      cl,
      c("indices_mbb_e24", "vector_covar_e24", "covar_par_e24", "estados_de_e24", "rq_seguro_e24",
        "NODOS", "FX", "CFG24", "fp"),
      envir = globalenv()
    )
    ans <- parallel::parLapplyLB(cl, ids, replica_covar_e24, M = M, variantes = variantes,
                                 taus = taus, pares = pares, l = l, semilla = semilla)
  } else {
    ans <- lapply(ids, replica_covar_e24, M = M, variantes = variantes, taus = taus,
                  pares = pares, l = l, semilla = semilla)
  }
  no_nulas <- !vapply(ans, is.null, logical(1))
  if (!any(no_nulas))
    return(list(muestras = matrix(numeric(), 0, 0), utilizables = 0L, no_nulas = 0L,
                B = B, fallos_por_celda = integer(), completas = 0L))
  M_rep <- do.call(rbind, ans[no_nulas])
  # Sólo las columnas que deciden (D, N, G y el agregado DIAG) exigen finitud;
  # los niveles CM y CE son descriptivos y su ausencia no invalida la réplica.
  decide <- grepl("^(D__|N__|G__|DIAG__)", colnames(M_rep))
  completas <- stats::complete.cases(M_rep[, decide, drop = FALSE]) &
    apply(M_rep[, decide, drop = FALSE], 1L, function(r) all(is.finite(r)))
  fallos <- colSums(!is.finite(M_rep))
  list(muestras = M_rep[completas, , drop = FALSE],
       utilizables = sum(completas), no_nulas = sum(no_nulas), B = B,
       fallos_por_celda = fallos, completas = sum(completas))
}

# Intervalos sobre el conjunto de réplicas utilizables, que es el MISMO para
# todas las celdas por construcción: ya no hay na.rm en los cuantiles ni una
# regla distinta para el valor p. La resolución del p se reporta junto al p.
intervalos_covar_e24 <- function(punto, boot, nivel = CFG24$nivel) {
  alfa <- (1 - nivel) / 2
  cols <- intersect(names(punto), colnames(boot$muestras))
  Bu <- nrow(boot$muestras)
  est <- as.numeric(punto[cols])
  if (Bu < CFG24$minimo_replicas) {
    return(data.frame(
      Metrica = cols, Estimacion = est, LI = NA_real_, LS = NA_real_,
      Mediana_boot = NA_real_, Sesgo_boot = NA_real_, LI_basico = NA_real_,
      LS_basico = NA_real_, p_boot = NA_real_, Resolucion_p = NA_real_,
      B_utilizables = Bu, Excluye_cero_percentil = NA, Excluye_cero_basico = NA,
      Punto_dentro = NA, stringsAsFactors = FALSE))
  }
  q <- function(prob) apply(boot$muestras[, cols, drop = FALSE], 2L, stats::quantile,
                            probs = prob, names = FALSE, type = 6)
  li <- q(alfa); ls <- q(1 - alfa); med <- q(0.5)
  p_dos <- vapply(cols, function(nm) {
    b <- boot$muestras[, nm]
    2 * min((1 + sum(b <= 0)) / (Bu + 1), (1 + sum(b >= 0)) / (Bu + 1), 0.5)
  }, numeric(1))
  data.frame(
    Metrica = cols, Estimacion = est, LI = as.numeric(li), LS = as.numeric(ls),
    Mediana_boot = as.numeric(med), Sesgo_boot = as.numeric(med) - est,
    LI_basico = 2 * est - as.numeric(ls), LS_basico = 2 * est - as.numeric(li),
    p_boot = as.numeric(p_dos), Resolucion_p = 2 / (Bu + 1), B_utilizables = Bu,
    Excluye_cero_percentil = (as.numeric(li) > 0) | (as.numeric(ls) < 0),
    Excluye_cero_basico = (2 * est - as.numeric(ls) > 0) | (2 * est - as.numeric(li) < 0),
    Punto_dentro = est >= as.numeric(li) & est <= as.numeric(ls),
    stringsAsFactors = FALSE)
}

partir_metrica_e24 <- function(x) {
  z <- do.call(rbind, strsplit(x, "__", fixed = TRUE))
  data.frame(Tipo = z[, 1L], Variante = z[, 2L], Tau = as.numeric(z[, 3L]),
             Fuente = z[, 4L], Receptor = z[, 5L], stringsAsFactors = FALSE)
}

# W04. Dos cuantiles empíricos sobre dos submuestras: días en que la pérdida
# rezagada de la fuente supera el valor en riesgo que la Fase 1 pronosticó para
# ese mismo día, y días en que está a menos de una desviación de su mediana.
# El umbral se lee de la columna u_<f> de la matriz maestra, que se construyó
# con el mismo índice que x_<f>: así no hay un segundo emparejamiento por fecha
# que pudiera desfasar el umbral respecto de la pérdida que debe calificar.
excedencia_par_e24 <- function(M, f, m, tau) {
  vacio <- function(ne, nc, estado) list(delta = NA_real_, covar_estres = NA_real_,
                                         covar_calma = NA_real_, n_estres = ne,
                                         n_calma = nc, distintos = NA_integer_,
                                         orden = NA_integer_, en_maximo = NA,
                                         estado = estado)
  # E05.8(a): el universo de W04 es de fuente cambiaria. La dirección inversa no
  # tiene umbral definido --la Fase 1 sólo entregó VaR EVT de los cruces, y la
  # TIIE carece del déficit esperado evaluable que motivó E03--, de modo que
  # inventarle uno excedería el catálogo cerrado. La celda se marca fuera de
  # universo, no como fallo de estimación.
  if (!f %in% FX) return(vacio(NA_integer_, NA_integer_, "fuera_de_universo"))
  cu <- paste0("u_", f)
  if (!cu %in% names(M)) return(vacio(NA_integer_, NA_integer_, "sin_umbral"))
  v <- M[[cu]]
  x <- M[[paste0("x_", f)]]; y <- M[[paste0("y_", m)]]
  ok <- is.finite(v) & is.finite(x) & is.finite(y)
  estres <- ok & (x > v)
  calma <- ok & (abs(x - stats::median(x[ok])) <= stats::sd(x[ok]))
  ne <- sum(estres); nc <- sum(calma)
  if (ne < CFG24$minimo_estres || nc < CFG24$minimo_estres)
    return(vacio(ne, nc, "submuestra_corta"))
  ye <- y[estres]
  q1 <- stats::quantile(ye, tau, type = 6, names = FALSE)
  q0 <- stats::quantile(y[calma], tau, type = 6, names = FALSE)
  # Diagnóstico de información extrema (E05.8a). Con type = 6 el cuantil tau se
  # sitúa en la posición (n+1)*tau del estadístico de orden: si esa posición
  # excede n, el "cuantil" es el máximo de la submuestra y no hay extrapolación
  # alguna. Con 30 observaciones y tau = 0.99 se esperan 0.3 excedencias; una
  # celda puede ser calculable y no sostener inferencia de cola.
  pos <- (ne + 1) * tau
  list(delta = q1 - q0, covar_estres = q1, covar_calma = q0,
       n_estres = ne, n_calma = nc,
       distintos = length(unique(ye)), orden = ceiling(pos),
       en_maximo = pos >= ne,
       estado = if (pos >= ne) "cuantil_en_el_maximo" else "ok")
}

# Ventana móvil. Devuelve dos objetos distintos que antes estaban confundidos:
#
#   (i)  la TRAYECTORIA descriptiva del ΔCoVaR, estimada sobre la ventana que
#        termina en t, y
#   (ii) la PREDICCIÓN un día adelante: con el mismo ajuste de la ventana que
#        termina en t se predice el cuantil condicional de la fila t+1, usando
#        su propia fila de diseño, y se compara con la pérdida observada en t+1.
#
# Lo que había antes no era (ii): evaluaba la observación que cerraba la ventana
# --y que por tanto pertenecía al ajuste-- contra un cuantil incondicional
# calculado sobre TODA la muestra, al que sumaba el ΔCoVaR. Tres defectos a la
# vez: la observación estaba dentro del ajuste, el cuantil base usaba datos
# futuros respecto de casi todas las ventanas, y un cuantil marginal más
# ΔCoVaR no es el cuantil condicional que la regresión predice.
covar_movil_e24 <- function(M, f, m, tau, variante, W) {
  estados <- estados_de_e24(f, m, variante)
  n <- nrow(M)
  if (n < W + 1L) return(NULL)
  fin <- W:n
  d0 <- data.frame(y = M[[paste0("y_", m)]], x = M[[paste0("x_", f)]])
  if (length(estados)) d0 <- cbind(d0, M[estados])
  cols_x <- setdiff(names(d0), "y")
  res <- lapply(fin, function(i) {
    idx <- (i - W + 1L):i
    d <- d0[idx, , drop = FALSE]
    if (anyNA(d)) return(NULL)
    X <- stats::model.matrix(y ~ ., data = d)
    if (qr(X)$rank < ncol(X)) return(NULL)
    aj <- rq_seguro_e24(d, tau)
    if (is.null(aj)) return(NULL)
    b <- unname(stats::coef(aj)["x"])
    q <- stats::quantile(d$x, probs = c(tau, 0.5), type = 6, names = FALSE)
    # Predicción genuina fuera de ventana: la fila i+1 no participó del ajuste.
    pred <- NA_real_; y_obs <- NA_real_; fecha_obj <- as.Date(NA)
    if (i < n) {
      fila <- d0[i + 1L, cols_x, drop = FALSE]
      if (!anyNA(fila)) {
        pred <- as.numeric(stats::predict(aj, newdata = fila))
        y_obs <- d0$y[i + 1L]
        fecha_obj <- M$Fecha[i + 1L]
      }
    }
    data.frame(Fecha_fin_ajuste = M$Fecha[i], Delta = b * (q[1L] - q[2L]),
               Beta = b, Fecha_objetivo = fecha_obj, Cuantil_predicho = pred,
               Perdida_observada = y_obs,
               Excede = if (is.finite(pred) && is.finite(y_obs)) y_obs > pred else NA,
               stringsAsFactors = FALSE)
  })
  ok <- !vapply(res, is.null, logical(1))
  if (!any(ok)) return(NULL)
  z <- do.call(rbind, res[ok])
  attr(z, "ventanas_esperadas") <- length(fin)
  attr(z, "ventanas_perdidas") <- sum(!ok)
  z
}

seleccionar_p_e24 <- function(d, nodos, pmax = CFG24$p_max) {
  x <- as.matrix(d[nodos])
  z <- vars::VARselect(x, lag.max = pmax, type = "const")$selection
  p <- as.integer(z[["SC(n)"]])
  asegurar(is.finite(p) && p >= 1L && p <= pmax, "BIC no seleccionó un rezago admisible.")
  p
}

ajustar_qvar_e24 <- function(x, p, tau) {
  x <- as.matrix(x); n <- nrow(x); k <- ncol(x); nombres <- colnames(x)
  if (n <= p + k * p + 5L) stop("Muestra insuficiente para el VAR cuantílico.", call. = FALSE)
  Y <- x[(p + 1L):n, , drop = FALSE]
  Zl <- do.call(cbind, lapply(seq_len(p), function(l) x[(p + 1L - l):(n - l), , drop = FALSE]))
  Z <- cbind(Constante = 1, Zl)
  B <- matrix(NA_real_, ncol(Z), k)
  for (j in seq_len(k)) {
    aj <- tryCatch(quantreg::rq(Y[, j] ~ Zl, tau = tau, method = "fn"),
                   error = function(e) tryCatch(quantreg::rq(Y[, j] ~ Zl, tau = tau,
                                                             method = "br"),
                                                error = function(e2) NULL))
    if (is.null(aj)) stop("No convergió una ecuación del VAR cuantílico.", call. = FALSE)
    B[, j] <- as.numeric(stats::coef(aj))
  }
  U <- Y - Z %*% B
  A <- lapply(seq_len(p), function(l) {
    filas <- 1L + (l - 1L) * k + seq_len(k)
    a <- t(B[filas, , drop = FALSE]); dimnames(a) <- list(nombres, nombres); a
  })
  # Convención declarada, no implícita: Sigma es la matriz de SEGUNDOS MOMENTOS
  # NO CENTRADOS de los residuos cuantílicos, U'U/n. Los residuos de una
  # regresión cuantílica no tienen media cero salvo en tau = 0.5, de modo que
  # U'U/n no coincide con su covarianza centrada; la identidad exacta es
  #     U'U/n = (U - Ubarra)'(U - Ubarra)/n + Ubarra Ubarra'.
  # Se conserva el producto cruzado no centrado porque es la convención de la
  # implementación de referencia (QVAR de ConnectednessApproach) y cambiarla
  # alteraría la comparabilidad. Pero la diferencia NO es inocua para comparar
  # el TCI entre cuantiles: el segundo término crece con el desplazamiento de
  # la media residual, que es sistemáticamente mayor en las colas que en la
  # mediana, y una parte del TCI de la cola puede venir de ahí. Por eso se
  # devuelven también la media residual y la versión centrada, que el documento
  # reporta como diagnóstico junto al índice.
  Sigma <- crossprod(U) / nrow(U)
  dimnames(Sigma) <- list(nombres, nombres)
  media <- colMeans(U); names(media) <- nombres
  Uc <- sweep(U, 2L, media, "-")
  Sigma_c <- crossprod(Uc) / nrow(Uc)
  dimnames(Sigma_c) <- list(nombres, nombres)
  # Estabilidad: módulo máximo de los valores propios de la matriz compañera.
  # Por encima de uno la representación de medias móviles no converge y el
  # horizonte h deja de tener el sentido que se le atribuye.
  comp <- matrix(0, k * p, k * p)
  comp[seq_len(k), ] <- do.call(cbind, A)
  if (p > 1L) comp[(k + 1L):(k * p), seq_len(k * (p - 1L))] <- diag(k * (p - 1L))
  modulo <- tryCatch(max(Mod(eigen(comp, only.values = TRUE)$values)),
                     error = function(e) NA_real_)
  list(A = A, Sigma = Sigma, Sigma_centrada = Sigma_c, media_residual = media,
       residuos = U, modulo_companera = modulo, p = p, tau = tau, n = nrow(U))
}

ajustar_var_ols_e24 <- function(x, p) {
  x <- as.matrix(x); n <- nrow(x); k <- ncol(x); nombres <- colnames(x)
  Y <- x[(p + 1L):n, , drop = FALSE]
  Zl <- do.call(cbind, lapply(seq_len(p), function(l) x[(p + 1L - l):(n - l), , drop = FALSE]))
  Z <- cbind(Constante = 1, Zl)
  B <- qr.solve(Z, Y)
  U <- Y - Z %*% B
  A <- lapply(seq_len(p), function(l) {
    filas <- 1L + (l - 1L) * k + seq_len(k)
    a <- t(B[filas, , drop = FALSE]); dimnames(a) <- list(nombres, nombres); a
  })
  Sigma <- crossprod(U) / nrow(U); dimnames(Sigma) <- list(nombres, nombres)
  list(A = A, Sigma = Sigma, residuos = U)
}

ma_var_e24 <- function(A, h) {
  p <- length(A); k <- nrow(A[[1L]])
  Psi <- vector("list", h); Psi[[1L]] <- diag(k)
  if (h > 1L) for (s in 1:(h - 1L)) {
    M <- matrix(0, k, k)
    for (l in seq_len(min(p, s))) M <- M + A[[l]] %*% Psi[[s - l + 1L]]
    Psi[[s + 1L]] <- M
  }
  Psi
}

gfevd_manual_e24 <- function(ajuste, h = CFG24$h) {
  A <- ajuste$A; Sigma <- ajuste$Sigma; Psi <- ma_var_e24(A, h)
  k <- nrow(Sigma); nombres <- rownames(Sigma)
  theta <- matrix(0, k, k, dimnames = list(nombres, nombres))
  for (i in seq_len(k)) {
    den <- sum(vapply(Psi, function(P) (P %*% Sigma %*% t(P))[i, i], numeric(1)))
    for (j in seq_len(k)) {
      num <- sum(vapply(Psi, function(P) (P %*% Sigma)[i, j]^2, numeric(1)))
      theta[i, j] <- num / (Sigma[j, j] * den)
    }
  }
  100 * theta / rowSums(theta)
}

metricas_theta_e24 <- function(theta, fx = intersect(FX, colnames(theta))) {
  mx <- setdiff(colnames(theta), fx)
  desde <- rowSums(theta) - diag(theta)
  hacia <- colSums(theta) - diag(theta)
  list(FROM = desde, TO = hacia, NET = hacia - desde,
       TCI = sum(theta[row(theta) != col(theta)]) / nrow(theta),
       NET_FX = sum((hacia - desde)[fx]),
       FROM_FX_MX = if (length(mx)) rowSums(theta[mx, fx, drop = FALSE]) else numeric())
}

tabla_dy_e24 <- function(theta, met, corto = TRUE) {
  et <- if (corto) ETIQUETA_CORTA else ETIQUETA
  z <- data.frame(Receptor = unname(et[rownames(theta)]),
                  matrix(round(theta, 3), nrow = nrow(theta),
                         dimnames = list(NULL, colnames(theta))),
                  FROM = unname(round(met$FROM, 3)), check.names = FALSE)
  rownames(z) <- NULL
  names(z)[seq_len(ncol(theta)) + 1L] <- unname(et[colnames(theta)])
  fila_to <- data.frame(Receptor = "TO", as.list(unname(round(met$TO, 3))),
                        FROM = unname(round(met$TCI, 3)), check.names = FALSE)
  fila_net <- data.frame(Receptor = "NET", as.list(unname(round(met$NET, 3))),
                         FROM = NA_real_, check.names = FALSE)
  names(fila_to) <- names(z); names(fila_net) <- names(z)
  z <- rbind(z, fila_to, fila_net)
  rownames(z) <- NULL
  z
}

qvar_estatico_e24 <- function(d, nodos, p, tau, h = CFG24$h) {
  aj <- ajustar_qvar_e24(as.matrix(d[nodos]), p, tau)
  th <- gfevd_manual_e24(aj, h)
  # Versión centrada del mismo índice, sólo como diagnóstico de cuánto del TCI
  # proviene del desplazamiento de la media residual. No sustituye al principal.
  aj_c <- aj; aj_c$Sigma <- aj$Sigma_centrada
  th_c <- tryCatch(gfevd_manual_e24(aj_c, h), error = function(e) NULL)
  list(theta = th, metricas = metricas_theta_e24(th), tau = tau, p = p,
       theta_centrada = th_c,
       metricas_centradas = if (is.null(th_c)) NULL else metricas_theta_e24(th_c),
       media_residual = aj$media_residual,
       modulo_companera = aj$modulo_companera, n = aj$n, nodos = nodos)
}

qvar_movil_e24 <- function(d, nodos, p, tau, W = CFG24$ventana_qvar, h = CFG24$h,
                       paso = CFG24$paso_qvar) {
  # Rejilla de ventanas con paso. La convención de la Etapa 2.3, N_v = n - W + 1,
  # se conserva como referencia y se reporta como tal; el paso sólo submuestrea
  # esa rejilla para acotar el costo de ajustar un QVAR por ventana. La primera
  # y la última ventana se incluyen siempre, de modo que el tramo cubierto no
  # depende de la aritmética del paso.
  x <- as.matrix(d[nodos]); n <- nrow(x)
  fin_todas <- W:n
  fin <- sort(unique(c(fin_todas[seq(1L, length(fin_todas), by = paso)], n)))
  tci <- rep(NA_real_, length(fin))
  net <- rep(NA_real_, length(fin))
  for (k in seq_along(fin)) {
    idx <- (fin[k] - W + 1L):fin[k]
    z <- tryCatch(gfevd_manual_e24(ajustar_qvar_e24(x[idx, , drop = FALSE], p, tau), h),
                  error = function(e) NULL)
    if (!is.null(z)) {
      mt <- metricas_theta_e24(z)
      tci[k] <- mt$TCI; net[k] <- mt$NET_FX
    }
  }
  data.frame(Fecha = d$Fecha[fin], TCI = tci, NET_FX = net,
             Tau = tau, N_v_convencion = length(fin_todas),
             stringsAsFactors = FALSE)
}

huella_matriz_e24 <- function(M) {
  num <- vapply(M, is.numeric, logical(1))
  list(dim = dim(M), nombres = names(M),
       fechas = range(M$Fecha), fechas_x = range(M$Fecha_x),
       resumen = round(vapply(M[num], function(x)
         c(sum(x, na.rm = TRUE), sum(x^2, na.rm = TRUE), sum(!is.finite(x))),
         numeric(3)), 8))
}

correr_boot_e24 <- function(nm, l) {
  M <- MAESTRAS[[nm]]
  firma <- hash_e22(list(FIRMA_ESTIMACION, "MBB_COVAR", nm, VARIANTES_DE[[nm]], CFG24$taus,
                     CFG24$B, l, CFG24$nivel, CFG24$semilla, huella_matriz_e24(M)))
  cache_obj(file.path(DIR_CACHE24, "bootstrap", paste0(nm, "_l", l, ".rds")), firma,
            function() bootstrap_covar_e24(M, VARIANTES_DE[[nm]], CFG24$taus, PARES_ORD,
                                       CFG24$B, l, CFG24$semilla, TRABAJADORES))
}

# E05.8(e). Exclusión del cero CON DIRECCIÓN. Dos intervalos que excluyen el
# cero en sentidos opuestos no acreditan una dirección robusta: uno diría que la
# transmisión es positiva y el otro que es negativa. Por eso se exige que las
# dos construcciones excluyan el cero Y coincidan en el signo.
signo_excluye_e24 <- function(li, ls) ifelse(is.na(li) | is.na(ls), NA_integer_,
                                         ifelse(li > 0, 1L, ifelse(ls < 0, -1L, 0L)))

# Unidad de la métrica. Las filas normalizadas son ADIMENSIONALES; usar para
# ellas la unidad natural del receptor (por ciento diario, puntos base) sería
# sencillamente falso. W03 está además en desviaciones estándar condicionales.
unidad_metrica_e24 <- function(tipo, variante, receptor) {
  if (tipo == "N") return(rep("adimensional (IQR)", length(receptor)))
  if (tipo == "G") return(rep("adimensional (q095-mediana)", length(receptor)))
  if (variante == "W03") return(rep("desviaciones estándar", length(receptor)))
  unname(UNIDAD[receptor])
}

cuadro_delta_e24 <- function(variante, tau, direccion, tipo = "D") {
  z <- INTERVALOS[INTERVALOS$Tipo == tipo & INTERVALOS$Variante == variante &
                    abs(INTERVALOS$Tau - tau) < 1e-12, ]
  z <- z[if (direccion == "FX->MX") z$Fuente %in% FX else z$Fuente %in% MX3, ]
  # Encabezados cortos: el cuadro tiene 16 columnas y con los nombres largos
  # desbordaba la página incluso en \scriptsize. La clave de abreviaturas se
  # imprime en la nota de cada cuadro (NOTA_INTERVALOS).
  data.frame(
    Fuente = unname(ETIQUETA_CORTA[z$Fuente]), Recep. = unname(ETIQUETA_CORTA[z$Receptor]),
    Unidad = unidad_metrica_e24(tipo, variante, z$Receptor),
    Delta = z$Estimacion, LI = z$LI, LS = z$LS,
    LIb = z$LI_basico, LSb = z$LS_basico,
    Med.b = z$Mediana_boot, Sesgo = z$Sesgo_boot,
    p = z$p_boot, B = z$B_utilizables, l = z$Bloque,
    Cen. = fsi_no(z$Punto_dentro),
    Dist. = fsi_no(z$Distinto_de_cero), Uso = z$Uso,
    check.names = FALSE, stringsAsFactors = FALSE)
}

# --- Estimador de la varianza asintótica --------------------------------------
se_beta_hac_e24 <- function(d, tau, K) {
  vac <- function(e) list(beta = NA_real_, se = NA_real_, n = nrow(d), estado = e,
                          frac_densidad = NA_real_)
  aj <- rq_seguro_e24(d, tau)
  if (is.null(aj)) return(vac("no_convergio"))
  X <- tryCatch(stats::model.matrix(y ~ ., data = d), error = function(e) NULL)
  if (is.null(X)) return(vac("sin_diseno"))
  j <- match("x", colnames(X))
  if (is.na(j)) return(vac("sin_columna_x"))
  b <- unname(stats::coef(aj)[["x"]])
  if (!is.finite(b)) return(vac("coef_no_finito"))
  n <- nrow(X)
  h <- tryCatch(quantreg::bandwidth.rq(tau, n, hs = TRUE), error = function(e) NA_real_)
  if (!is.finite(h) || h <= 0) h <- n^(-1 / 3)
  h <- min(h, (1 - tau) / 2, tau / 2, 0.15)
  aju <- rq_seguro_e24(d, tau + h); ajl <- rq_seguro_e24(d, tau - h)
  if (is.null(aju) || is.null(ajl)) return(vac("sparsity_no_convergio"))
  dif <- as.numeric(X %*% (stats::coef(aju) - stats::coef(ajl)))
  eps <- .Machine$double.eps^0.5
  # Densidad condicional de Hendricks y Koenker, TRUNCADA EN CERO, que es lo que
  # E06.1(c) registró: una diferencia no positiva entre los dos ajustes vecinos
  # señala un cruce local de cuantiles, y esa observación no informa la densidad.
  #
  # Fe de erratas de la versión 1.4. El código escribía pmax(dif, eps) en el
  # DENOMINADOR, que hace lo contrario de truncar: donde la diferencia es nula o
  # negativa --el caso de una serie con empates masivos, como la TIIE-- el
  # cociente estallaba a 2h/1.5e-8, del orden de 3e5; la hessiana se inflaba y
  # la varianza colapsaba a cero. De ahí los errores estándar exactamente nulos
  # y los estadísticos de seis cifras que el placebo detectó. La forma correcta
  # divide por (dif - eps): donde la diferencia no supera la tolerancia el
  # cociente es negativo y pmax(0, .) lo anula, que es la convención de quantreg
  # y la que el acta registró.
  f <- pmax(0, (2 * h) / (dif - eps))
  frac_pos <- mean(f > 0)
  # Si la densidad se anula en casi toda la muestra, la hessiana no es
  # informativa y el sándwich no está definido. Se devuelve el estado en vez de
  # una cifra fabricada: este guardián sólo puede hacer MÁS difícil evaluar la
  # hipótesis, nunca más fácil.
  if (!any(is.finite(f)) || sum(f) <= 0 || frac_pos < 0.5)
    return(c(vac("densidad_insuficiente"), list(frac_densidad = frac_pos)))
  H <- crossprod(X * sqrt(f)) / n
  u <- as.numeric(d$y - stats::fitted(aj))
  psi <- tau - as.numeric(u < 0)
  G <- X * psi
  J <- crossprod(G) / n
  if (K >= 1L) for (k in seq_len(K)) {
    Gk <- crossprod(G[(k + 1L):n, , drop = FALSE], G[1:(n - k), , drop = FALSE]) / n
    J <- J + (1 - k / (K + 1)) * (Gk + t(Gk))
  }
  Hi <- tryCatch(solve(H), error = function(e) NULL)
  if (is.null(Hi)) return(vac("hessiana_singular"))
  V <- Hi %*% J %*% Hi / n
  s <- suppressWarnings(sqrt(V[j, j]))
  if (!is.finite(s) || s <= 0) return(vac("varianza_no_finita"))
  list(beta = b, se = s, n = n, estado = "ok", frac_densidad = frac_pos)
}

# --- Una celda, con el mismo armado de datos que covar_par_e24() ------------------
celda_e06_e24 <- function(M, f, m, tau, variante, K) {
  fila <- function(r, cm) {
    z <- stats::qnorm(1 - (1 - CFG_E06$nivel) / 2)
    est <- r$beta * cm
    data.frame(Fuente = f, Receptor = m, Tau = tau, Variante = variante, K = K,
               beta = r$beta, se = r$se, Multiplicador = cm, Estimacion = est,
               LI = (r$beta - z * r$se) * cm, LS = (r$beta + z * r$se) * cm,
               Estadistico = r$beta / r$se,
               p = 2 * stats::pnorm(abs(r$beta / r$se), lower.tail = FALSE),
               n = r$n, Estado = r$estado,
               Frac_densidad = if (is.null(r$frac_densidad)) NA_real_ else r$frac_densidad,
               stringsAsFactors = FALSE)
  }
  estados <- estados_de_e24(f, m, variante)
  d <- data.frame(y = M[[paste0("y_", m)]], x = M[[paste0("x_", f)]])
  if (length(estados)) d <- cbind(d, M[estados])
  d <- d[stats::complete.cases(d), , drop = FALSE]
  if (nrow(d) < CFG24$minimo_filas_rq)
    return(fila(list(beta = NA_real_, se = NA_real_, n = nrow(d),
                     estado = "muestra_corta"), NA_real_))
  q <- stats::quantile(d$x, probs = c(tau, 0.5), type = 6, names = FALSE)
  r <- tryCatch(se_beta_hac_e24(d, tau, K),
                error = function(e) list(beta = NA_real_, se = NA_real_,
                                         n = nrow(d), estado = "error",
                                         frac_densidad = NA_real_))
  fila(r, q[1L] - q[2L])
}

marca_signo_e24 <- function(z) {
  s <- rep(NA_integer_, nrow(z))
  ok <- is.finite(z$LI) & is.finite(z$LS)
  s[ok] <- ifelse(z$LI[ok] > 0, 1L, ifelse(z$LS[ok] < 0, -1L, 0L))
  s
}

# --- E06.2. Invariancia del veredicto a lo largo de la rejilla de rezagos ------
veredicto_c1_e24 <- function(z) all(vapply(FX, function(f)
  sum(z$Distinto[z$Fuente == f], na.rm = TRUE) >= 2L, logical(1)))

# --- E06.2. Validación por placebo: rotación circular de las emisoras ---------
# La rotación desplaza en bloque TODAS las columnas emisoras respecto de la
# receptora y de las variables de estado. Conserva la dinámica propia de cada
# serie --su agrupamiento de volatilidad, su cola, su persistencia-- y destruye
# sólo la relación cruzada, de modo que bajo la muestra rotada la nula beta = 0
# es cierta por construcción. La cobertura empírica del intervalo nominal mide
# entonces el TAMAÑO del procedimiento, que es la propiedad que una regla de
# exclusión del cero necesita tener controlada.
placebo_e06_e24 <- function(M, tau, variante, K, R, semilla, margen) {
  set.seed(semilla)
  n <- nrow(M)
  lo <- max(1L, as.integer(floor(margen * n))); hi <- as.integer(floor((1 - margen) * n))
  desp <- sample(seq.int(lo, hi), R, replace = TRUE)
  do.call(rbind, lapply(seq_len(R), function(r) {
    s <- desp[r]
    idx <- c((s + 1L):n, seq_len(s))
    Mr <- M
    for (nm in NODOS) Mr[[paste0("x_", nm)]] <- M[[paste0("x_", nm)]][idx]
    z <- do.call(rbind, lapply(seq_len(nrow(PARES_FAM)), function(i)
      celda_e06_e24(Mr, PARES_FAM$Fuente[i], PARES_FAM$Receptor[i], tau, variante, K)))
    z$Replica <- r; z$Desplazamiento <- s
    z
  }))
}

# --- P-R2. El denominador del normalizado, a la vista antes de ningun ranking -
# La metrica normalizada divide entre el RIC del receptor. Cuando los RIC
# difieren en un orden de magnitud, el ordenamiento entre receptores lo fija
# tanto el denominador como el numerador, y un receptor cuyo RIC se reduce a
# unos pocos pasos minimos de su propia serie encabezara la lista por
# construccion. El cuadro hace visible ese denominador antes de que se lea
# ningun ordenamiento, y la comparacion entre receptores que comparten unidad
# muestra si la normalizacion invierte el orden o solo lo reescala.
paso_minimo_e24 <- function(x) {
  u <- sort(unique(round(x[is.finite(x)], 10)))
  d <- diff(u); d <- d[d > 0]
  if (length(d)) min(d) else NA_real_
}

# --- P-R1. Promedios por cruce: magnitud, no cancelacion ----------------------
# Promediar CON SIGNO entre receptores de signo opuesto mide el NETO de dos
# fenomenos distintos, no la intensidad del cruce: una celda negativa cancela
# una positiva y el cruce aparece pequeno por compensacion, no por transmitir
# menos. El ordenamiento y la cifra que se imprime son de MAGNITUD media; la
# media firmada se reporta al lado, que es lo que permite ver cuanta
# cancelacion hay detras de cada cruce.
resumen_por_e24 <- function(columna) {
  g <- split(n99$Estimacion, n99[[columna]])
  z <- data.frame(Clave = names(g),
                  Magnitud = vapply(g, function(x) mean(abs(x), na.rm = TRUE), numeric(1)),
                  Firmado = vapply(g, function(x) mean(x, na.rm = TRUE), numeric(1)),
                  stringsAsFactors = FALSE)
  row.names(z) <- NULL
  z[order(-z$Magnitud), ]
}

orden_por_e24 <- function(receptor, valor) {
  a <- stats::aggregate(list(v = abs(valor)), by = list(Receptor = receptor),
                        FUN = mean, na.rm = TRUE)
  a$Receptor[order(-a$v)]
}

tci_de_e24 <- function(lista, sistema, nodos) data.frame(
  Sistema = sistema, Nodos = length(nodos), Tau = CFG24$taus_qvar,
  TCI = vapply(lista, function(z) z$metricas$TCI, numeric(1)),
  TCI_centrada = vapply(lista, function(z)
    if (is.null(z$metricas_centradas)) NA_real_ else z$metricas_centradas$TCI, numeric(1)),
  NET_FX = vapply(lista, function(z) z$metricas$NET_FX, numeric(1)),
  Media_residual_max = vapply(lista, function(z) max(abs(z$media_residual)), numeric(1)),
  Modulo_companera = vapply(lista, function(z) z$modulo_companera, numeric(1)),
  stringsAsFactors = FALSE)

# Diagnóstico de simetría de colas. Es la prueba decisiva sobre si la brecha
# entre cola y centro mide dependencia o aritmética de la matriz no centrada.
#
# Razonamiento: si el índice de la cola ADVERSA supera al del centro porque el
# sistema se acopla más en el estrés, el índice de la cola FAVORABLE no tiene
# por qué comportarse igual --sería una coincidencia notable--. Si en cambio la
# brecha viene del desplazamiento de la media residual, que es simétrico entre
# las dos colas por construcción (una regresión en 0.95 tiene ~95% de residuos
# negativos y una en 0.05 ~95% positivos, con el mismo |media|), las dos colas
# darán prácticamente el mismo índice. La identidad de U'U/n = S_c + m m' dice
# que la componente añadida es de rango uno y depende de m sólo a través de su
# norma, no de su signo.
brecha_de_e24 <- function(z) {
  g <- function(col, tau) z[[col]][abs(z$Tau - tau) < 1e-12]
  data.frame(Sistema = z$Sistema[1L],
             Brecha_adversa = g("TCI", 0.95) - g("TCI", 0.50),
             Brecha_favorable = g("TCI", 0.05) - g("TCI", 0.50),
             Brecha_adversa_centrada = g("TCI_centrada", 0.95) - g("TCI_centrada", 0.50),
             Brecha_favorable_centrada = g("TCI_centrada", 0.05) - g("TCI_centrada", 0.50),
             Dif_entre_colas = g("TCI", 0.95) - g("TCI", 0.05),
             Cociente_centrada_sin_centrar =
               (g("TCI_centrada", 0.95) - g("TCI_centrada", 0.50)) /
               (g("TCI", 0.95) - g("TCI", 0.50)),
             stringsAsFactors = FALSE)
}

# Diagnóstico POST HOC sobre la MISMA secuencia de excedencias que ya produjo la
# predicción un día adelante: no reestima nada y no toca la familia registrada.
# El cero logarítmico se trata explícitamente --0 log 0 = 0-- porque una
# trayectoria sin excedencias, o sin transiciones de un tipo, haría NaN el
# estadístico y el cuadro mostraría vacíos donde hay información.
xlog_e24 <- function(x, p) if (!is.finite(x) || x == 0) 0 else x * log(p)

lr_kupiec_e24 <- function(x, n, p) {
  if (!is.finite(x) || !is.finite(n) || n <= 0L) return(NA_real_)
  ph <- x / n
  ll0 <- xlog_e24(x, p) + xlog_e24(n - x, 1 - p)
  ll1 <- xlog_e24(x, ph) + xlog_e24(n - x, 1 - ph)
  max(0, -2 * (ll0 - ll1))
}

lr_independencia_e24 <- function(e) {
  e <- as.integer(e); n <- length(e)
  if (n < 3L) return(NA_real_)
  a <- e[-n]; b <- e[-1L]
  n00 <- sum(a == 0L & b == 0L); n01 <- sum(a == 0L & b == 1L)
  n10 <- sum(a == 1L & b == 0L); n11 <- sum(a == 1L & b == 1L)
  if ((n00 + n01) == 0L || (n10 + n11) == 0L) return(NA_real_)
  p01 <- n01 / (n00 + n01); p11 <- n11 / (n10 + n11)
  p2 <- (n01 + n11) / (n00 + n01 + n10 + n11)
  ll0 <- xlog_e24(n00 + n10, 1 - p2) + xlog_e24(n01 + n11, p2)
  ll1 <- xlog_e24(n00, 1 - p01) + xlog_e24(n01, p01) + xlog_e24(n10, 1 - p11) + xlog_e24(n11, p11)
  max(0, -2 * (ll0 - ll1))
}

traducir_e24 <- function(receptor, delta) {
  if (receptor == "IPC") return(1e6 * delta / 100)
  if (receptor == "Bono_M") return(1e6 * (delta / 1e4))
  if (receptor == "TIIE") return(1e6 * (delta / 1e4) * (28 / 360))
  NA_real_
}

traducir_exacta_e24 <- function(receptor, c0, c1) {
  if (receptor == "IPC" && is.finite(c0) && is.finite(c1))
    return(1e6 * (exp(-c0 / 100) - exp(-c1 / 100)))
  NA_real_
}

duracion_convexidad_par_e24 <- function(y, N, m) {
  r <- y / m; n <- N * m; v <- (1 + r)^(-n)
  D_mac <- ((1 + r) / r) * (1 - v) / m
  list(D_mac = D_mac, D_mod = D_mac / (1 + r),
       C = ((2 / r^2) * (1 - v) - (2 * n) / (r * (1 + r)^(n + 1))) / m^2)
}

# Las comparaciones entre capas se hacen sobre el delta NORMALIZADO por el rango
# intercuartílico del receptor, no sobre unidades naturales: la correlación
# entre capas de un vector que mezcla por ciento diario con puntos base cambia
# al reexpresar las tasas, y el orden de los pares con ella.
normalizado_de_e24 <- function(M, pares, tau = 0.99, variante = "W01") {
  iqr <- vapply(NODOS, function(nm) {
    q <- stats::quantile(M[[paste0("y_", nm)]], c(0.75, 0.25), type = 6, names = FALSE)
    q[1L] - q[2L]
  }, numeric(1))
  vapply(seq_len(nrow(pares)), function(k) {
    m <- pares$Receptor[k]
    covar_par_e24(M, pares$Fuente[k], m, tau, variante)$delta / iqr[[m]]
  }, numeric(1))
}

# Sensibilidad de las APRECIACIONES del MXN/USD, con especificación asimétrica.
#
# Por qué NO basta con invertir el signo del cruce. En una regresión cuantílica
# lineal, regresar sobre -x devuelve exactamente -beta: el ajuste es el mismo y
# sólo cambia el rótulo. El "ΔCoVaR de apreciación" que resulta es entonces
#
#   beta * (q_{1-tau}(x) - q_{0.5}(x))
#
# y su cociente contra el de depreciación se reduce a
#
#   (q_{1-tau}(x) - q_{0.5}(x)) / (q_tau(x) - q_{0.5}(x)),
#
# que depende SÓLO de la distribución del cruce emisor y es idéntico en los tres
# receptores. Es decir: mide la asimetría univariada del MXN/USD, no la
# asimetría de la transmisión. Una versión anterior de este documento hacía
# justamente eso y la corrida piloto lo delató, al devolver el mismo cociente a
# quince decimales en los tres receptores.
#
# La especificación que sí puede distinguir las dos colas separa la pendiente:
#
#   Q_tau(L_m,t | .) = alpha + beta^+ x^+_{t-1} + beta^- x^-_{t-1} + delta' Z_{t-1},
#   x^+ = max(x, 0),  x^- = min(x, 0),
#
# de modo que una depreciación extrema mueve el cuantil por beta^+ y una
# apreciación extrema por beta^-. El modelo es continuo en cero y anida el
# lineal (beta^+ = beta^-), que es la hipótesis nula de simetría. Los dos
# incrementos se evalúan desde el MISMO estado mediano:
#
#   Delta_dep = beta^+ (q_0.99^+ - m^+) + beta^- (0      - m^-)
#   Delta_apr = beta^+ (0       - m^+) + beta^- (q_0.01^- - m^-)
#
# con m^+ y m^- las partes positiva y negativa de la mediana de x. Ahora el
# cociente sí varía entre receptores, porque beta^+ y beta^- son distintos en
# cada uno.
#
# Alcance: es una robustez registrada, de modo que E05.1(g) le niega intervalo.
# La diferencia beta^+ - beta^- se reporta como descriptivo, no como contraste.
# Y la cautela heredada de la Fase 1 sigue vigente: en la cola de apreciaciones
# el MXN/USD registró cerca del doble de las excepciones previstas bajo valores
# extremos al uno por ciento, así que el resultado se reporta y no sostiene
# ninguna conclusión de la etapa.
covar_asimetrico_e24 <- function(M, f, m, tau, variante = "W01") {
  vacio <- function(e) list(beta_pos = NA_real_, beta_neg = NA_real_,
                            delta_dep = NA_real_, delta_apr = NA_real_,
                            estado = e)
  estados <- estados_de_e24(f, m, variante)
  x <- M[[paste0("x_", f)]]
  d <- data.frame(y = M[[paste0("y_", m)]],
                  xpos = pmax(x, 0), xneg = pmin(x, 0))
  if (length(estados)) d <- cbind(d, M[estados])
  d <- d[stats::complete.cases(d), , drop = FALSE]
  if (nrow(d) < CFG24$minimo_filas_rq) return(vacio("muestra_corta"))
  X <- stats::model.matrix(y ~ ., data = d)
  rango <- tryCatch(qr(X)$rank, error = function(e) NA_integer_)
  if (is.na(rango) || rango < ncol(X)) return(vacio("rango_deficiente"))
  aj <- rq_seguro_e24(d, tau)
  if (is.null(aj)) return(vacio("no_convergio"))
  cf <- stats::coef(aj)
  bp <- unname(cf["xpos"]); bn <- unname(cf["xneg"])
  if (!is.finite(bp) || !is.finite(bn)) return(vacio("coef_no_finito"))
  q <- stats::quantile(x, probs = c(tau, 1 - tau, 0.5), type = 6, names = FALSE)
  mp <- max(q[3L], 0); mn <- min(q[3L], 0)
  list(beta_pos = bp, beta_neg = bn,
       delta_dep = bp * (max(q[1L], 0) - mp) + bn * (min(q[1L], 0) - mn),
       delta_apr = bp * (max(q[2L], 0) - mp) + bn * (min(q[2L], 0) - mn),
       estado = "ok")
}

# E05.8(e). La invariancia que decide es la del VEREDICTO, no la de cada celda
# tomada por separado. Se calculan dos lecturas del conteo:
#   estricta   una celda discrepante NO cuenta como distinta de cero;
#   permisiva  cuenta si el intervalo de registro excluye el cero.
# Si las dos producen el mismo veredicto de la cláusula 1, la discrepancia no
# llega a cambiar nada y H2.4 es evaluable. Si producen veredictos distintos, el
# veredicto depende de la construcción del intervalo y H2.4 queda no evaluable.
# La lectura estricta es la que se reporta: es la que no rescata la hipótesis.
conteo_cruce_e24 <- function(columna) do.call(rbind, lapply(FX, function(f) {
  z <- d01[d01$Fuente == f, ]
  data.frame(Cruce = ETIQUETA[[f]], Mercados_distintos = sum(z[[columna]]),
             De = nrow(z), Cumple = sum(z[[columna]]) >= 2L, stringsAsFactors = FALSE)
}))

