# =============================================================================
# Fase 2 | Artículo 2: cálculos adicionales de la revisión de diciembre de 2026
#
# Revisión de "Conectividad de volatilidad y riesgo entre tipos de cambio y los
# mercados financieros mexicanos" (Revista Nicolaita de Estudios Económicos).
# No reestima los modelos marginales ni ninguna etapa: parte de los paneles de
# la Etapa 2.2 y de los sistemas estáticos y dinámicos de la 2.3, y comprueba
# que los reproduce antes de usarlos.
#
#   1. Remuestreo de residuos del VAR por bloques móviles (Brüggemann, Jentsch
#      y Trenkler, 2016). Cada réplica genera el panel con los coeficientes
#      estimados, las mismas condiciones iniciales y bloques de los residuos
#      centrados según su posición dentro del bloque, y reestima el VAR con el
#      mismo número de rezagos. No corta la dependencia que reproduce el VAR
#      (a diferencia del remuestreo de bloques de las series de la Etapa 2.3)
#      y deja variar la covarianza contemporánea de los residuos entre réplicas
#      (a diferencia del remuestreo silvestre con signo común por fecha del
#      guion 08). La longitud de bloque es la que el plan fijó para el
#      remuestreo (config.yml, fase2$bootstrap$longitud_bloque: 18
#      observaciones), con 9 y 36 como sensibilidad. Cubre con holgura la
#      dependencia de los cuadrados de los residuos, que es la que los bloques
#      deben conservar (la longitud automática de Politis y White, 2004, con la
#      corrección de Patton et al., 2009, no pasa de 10 observaciones y se
#      reporta), sin reproducir como estructura las correlaciones cruzadas
#      muestrales de los residuos a muchos rezagos, que bajo el nulo son ruido
#      y que bloques mucho más largos convertirían en dinámica cruzada.
#      a) Intervalos percentil y básico de 95% de las métricas de la Tabla 5
#         del artículo, con la salvaguarda de centrado de la Etapa 2.3 (E04.1:
#         desplazamiento de la mediana del TCI no mayor que 1 pp y fracción de
#         réplicas por debajo de la estimación entre 0.25 y 0.75), y los tres
#         contrastes direccionales con el ajuste de Holm. La regla de H1 se
#         aplica igual que en E04.1(e); el veredicto con el remuestreo de la
#         Etapa 2.3 no cambia y este se reporta a su lado.
#      b) Nulo sin dinámica cruzada: VAR diagonal (solo rezagos propios) con
#         los bloques de los residuos del VAR sin restringir, que no contienen
#         dinámica cruzada, frente al remuestreo silvestre del guion 08, que se
#         recalcula aquí con sus mismas semillas (reproduce su cuadro). Para
#         cada esquema se contrastan el NET del bloque y su exceso sobre el
#         nulo analítico calculado con la covarianza de la misma muestra o
#         réplica; el exceso no depende de esa covarianza, que el remuestreo
#         silvestre deja casi fija y el de bloques de residuos deja variar.
#   2. Sistema principal sin la TIIE. La red de volatilidad de seis nodos de la
#      Etapa 2.3 (S1_sigma_comun_A) es el sistema principal sin ese nodo, con la
#      misma muestra y los mismos rezagos; se comprueba reestimándola.
#   3. Episodios con un criterio objetivo. TCI móvil de las ventanas en el
#      decil superior del VIX o de la volatilidad condicional del MXN/USD,
#      medidos en la fecha final de la ventana o como promedio de la ventana,
#      frente al de las demás ventanas y al umbral de H4. Es descriptivo y no
#      modifica el veredicto de H4. El VIX es el cierre del mismo día (o el
#      último anterior), no el predeterminado que se usa como control.
#
# Uso, desde la raíz del proyecto y con la Fase 2 ya ejecutada:
#   source("R/utilidades.R", encoding = "UTF-8"); cargar_proyecto(); CFG <- leer_config()
#   source("scripts/fase2_conectividad_riesgo/10_articulo_2_revision.R", encoding = "UTF-8")
# Con Sys.setenv(ARTICULO2_PRUEBA = "1") antes de correrlo, cada remuestreo usa
# 49 réplicas: sirve para probar el script en un par de minutos y sus cifras no
# son las del artículo. FASE2_TRABAJADORES fija los procesos en paralelo (por
# omisión, núcleos menos uno); las cifras no dependen de ese número porque cada
# réplica fija su propia semilla. Los cuadros se guardan en
# output/fase2/articulo_2/ con el prefijo revision_ y no sustituyen a los que
# arman 06_articulo_2.R y 08_articulo_2_robustez.R.
# =============================================================================

iniciar_fase("fase2/articulo_2", CFG)
inicio_r2 <- Sys.time()
PRUEBA <- identical(Sys.getenv("ARTICULO2_PRUEBA"), "1")
TRABAJADORES <- as.integer(Sys.getenv("FASE2_TRABAJADORES", max(1L, parallel::detectCores() - 1L)))
E20 <- readRDS(here::here("data", "processed", "fase2", "etapa20.rds"))
E22 <- readRDS(here::here("data", "processed", "fase2", "etapa22.rds"))
E23 <- readRDS(here::here("data", "processed", "fase2", "etapa23.rds"))
if (PRUEBA) message("Modo de prueba: 49 réplicas por remuestreo. Las cifras no son las del artículo.")

FX <- unlist(CFG$fase2$nodos_fx)
MX <- c("IPC", "TIIE", "Bono_M")
ETQ <- c(MXN_USD = "MXN/USD", MXN_EUR = "MXN/EUR", MXN_GBP = "MXN/GBP", MXN_JPY = "MXN/JPY",
         IPC = "IPC", TIIE = "TIIE", Bono_M = "Bono M")
H <- E23$estaticos$S1_sigma_A$h
NIVEL <- 0.95
TOLERANCIA_CENTRADO_PP <- 1           # E04.1(b) de la Etapa 2.3
FRANJA_CENTRADO <- c(0.25, 0.75)      # E04.1(b) de la Etapa 2.3
REPLICAS_INTERVALOS <- if (PRUEBA) 49L else 500L   # las de la Etapa 2.3
REPLICAS_NULO <- if (PRUEBA) 49L else 2000L        # las del guion 08
BLOQUE <- as.integer(CFG$fase2$bootstrap$longitud_bloque)
asegurar(identical(BLOQUE, 18L), "La longitud de bloque del plan (PR05) no es la de 18 observaciones.")
BLOQUES_SENSIBILIDAD <- c(BLOQUE %/% 2L, 2L * BLOQUE)
SEMILLA_RESIDUOS <- 20261209L
VENTANA <- 250L                       # ventana móvil principal de la Etapa 2.3
DECIL <- 0.9
cifras <- list()
cifra <- function(prueba, descripcion, valor) cifras[[length(cifras) + 1L]] <<-
  data.frame(Prueba = prueba, Cifra = descripcion, Valor = as.character(valor), check.names = FALSE)
p_uno <- function(x) (1 + sum(x <= 0)) / (length(x) + 1)      # el de la Etapa 2.3
f2 <- function(x) formatC(x, format = "f", digits = 2)

# --- Funciones ------------------------------------------------------------------------------------
nodos_de <- function(nm) colnames(E23$estaticos[[nm]]$theta)

# Longitud de bloque automática (Politis y White, 2004; Patton et al., 2009): la misma del guion 08
longitud_bloque_pw <- function(x) {
  x <- as.numeric(x); n <- length(x); e <- x - mean(x)
  b_max <- ceiling(min(3 * sqrt(n), n / 3))
  kn <- max(5L, as.integer(floor(log10(n))))
  m_max <- as.integer(ceiling(sqrt(n))) + kn
  cv <- 2 * sqrt(log10(n) / n)
  acv <- numeric(m_max + 1L); acorr <- numeric(m_max + 1L); opt_m <- NA_integer_
  for (i in 0:m_max) {
    v1 <- sum(e[(i + 2L):n]^2)
    v2 <- sum(e[seq_len(n - i - 1L)]^2)
    cp <- sum(e[(i + 1L):n] * e[seq_len(n - i)])
    acv[i + 1L] <- cp / n
    acorr[i + 1L] <- abs(cp) / sqrt(v1 * v2)
    if (i >= kn && is.na(opt_m) && all(acorr[(i - kn + 1L):i] < cv)) opt_m <- i - kn
  }
  m <- min(if (is.na(opt_m)) m_max else 2L * max(opt_m, 1L), m_max)
  g <- 0; lr <- acv[1L]
  for (j in seq_len(m)) {
    lam <- if (j / m <= 0.5) 1 else 2 * (1 - j / m)
    g <- g + 2 * lam * j * acv[j + 1L]
    lr <- lr + 2 * lam * acv[j + 1L]
  }
  c(estacionario = min(((2 * g^2) / (2 * lr^2))^(1 / 3) * n^(1 / 3), b_max),
    circular = min(((2 * g^2) / (4 / 3 * lr^2))^(1 / 3) * n^(1 / 3), b_max))
}

# GFEVD de un VAR sin dinámica cruzada (la misma del guion 08)
theta_sin_dinamica_cruzada <- function(Sigma) {
  r2 <- stats::cov2cor(Sigma)^2
  100 * r2 / rowSums(r2)
}

# Coeficientes del VAR diagonal: AR(p) con constante por nodo, en el formato de
# ajustar_var() (filas: constante, rezago 1 de los K nodos, ..., rezago p)
coeficientes_diagonales <- function(x, p) {
  x <- as.matrix(x); n <- nrow(x); k <- ncol(x)
  B <- matrix(0, 1L + k * p, k, dimnames = list(NULL, colnames(x)))
  for (j in seq_len(k)) {
    y <- x[, j]; Y <- y[(p + 1L):n]
    Z <- cbind(1, vapply(seq_len(p), function(l) y[(p + 1L - l):(n - l)], numeric(n - p)))
    b <- qr.solve(Z, Y)
    B[1L, j] <- b[1L]
    for (l in seq_len(p)) B[1L + (l - 1L) * k + j, j] <- b[1L + l]
  }
  B
}

# Panel generado por un VAR(p) con coeficientes B (formato de ajustar_var()),
# condiciones iniciales 'inicio' (p filas) e innovaciones E (una fila por fecha)
generar_var <- function(B, inicio, E) {
  p <- nrow(inicio); k <- ncol(inicio); n <- p + nrow(E)
  nu <- B[1L, ]
  Bl <- lapply(seq_len(p), function(l) B[1L + (l - 1L) * k + seq_len(k), , drop = FALSE])
  x <- matrix(0, n, k, dimnames = list(NULL, colnames(inicio)))
  x[seq_len(p), ] <- inicio
  for (t in (p + 1L):n) {
    v <- nu + E[t - p, ]
    for (l in seq_len(p)) v <- v + x[t - l, ] %*% Bl[[l]]
    x[t, ] <- v
  }
  x
}

# Centrado de Brüggemann et al. (2016): media de los residuos que pueden ocupar
# la posición s de un bloque, para que las innovaciones remuestreadas tengan media cero
centrado_por_posicion <- function(U, l) {
  n <- nrow(U); m <- n - l + 1L
  acum <- rbind(0, apply(U, 2L, cumsum))
  C <- t(vapply(seq_len(l), function(s) (acum[s + m, ] - acum[s, ]) / m, numeric(ncol(U))))
  matrix(C, nrow = l, dimnames = list(NULL, colnames(U)))
}

# Longitud automática para bloques móviles de cada residuo y de su cuadrado. Es
# descriptiva: los cuadrados miden la dependencia de segundo orden que el
# remuestreo debe conservar; en los residuos mismos, una longitud grande indica
# autocorrelación propia que el VAR corto no recoge (la de la TIIE)
longitud_residuos <- function(U) {
  pw <- function(f) vapply(seq_len(ncol(U)), function(j) longitud_bloque_pw(f(U[, j]))[["circular"]], numeric(1))
  data.frame(Nodo = colnames(U), Residuos = pw(identity), Cuadrados = pw(function(u) u^2), check.names = FALSE)
}

# Réplicas del remuestreo de residuos por bloques móviles. B_dgp son los
# coeficientes con que se genera el panel (los del VAR sin restringir, o los del
# VAR diagonal para el nulo); U son los residuos del VAR sin restringir. Cada
# réplica fija la semilla semilla + b, de modo que el resultado no depende del
# número de procesos.
bootstrap_residuos <- function(B_dgp, inicio, U, l, p, h, fx, replicas, semilla, resumen) {
  # Los argumentos se evalúan aquí: una promesa sin evaluar viajaría a los
  # procesos en paralelo con referencias a objetos que allí no existen
  force(B_dgp); force(inicio); force(U); force(l); force(p); force(h); force(fx)
  force(replicas); force(semilla); force(resumen)
  C <- centrado_por_posicion(U, l)
  generar <- generar_var
  nulo_analitico <- theta_sin_dinamica_cruzada
  tarea <- function(ids) lapply(ids, function(b) {
    set.seed(semilla + b)
    n_u <- nrow(U)
    idx <- indices_mbb(n_u, l)
    E <- U[idx, , drop = FALSE] - C[rep_len(seq_len(l), n_u), , drop = FALSE]
    xs <- generar(B_dgp, inicio, E)
    tryCatch({
      aj <- ajustar_var(xs, p)
      th <- gfevd_manual(aj, h)
      m <- metricas_theta(th, fx = fx, mx = setdiff(colnames(th), fx))
      if (resumen) c(TCI = m$TCI, NET_FX = m$NET_FX,
                     NET_FX_nulo = metricas_theta(nulo_analitico(aj$Sigma), fx = fx)$NET_FX) else
        vector_estatico(list(theta = th, metricas = m))
    }, error = function(e) NULL)
  })
  n_grupos <- max(1L, min(TRABAJADORES, replicas))
  grupos <- if (n_grupos == 1L) list(seq_len(replicas)) else
    unname(split(seq_len(replicas), cut(seq_len(replicas), n_grupos, labels = FALSE)))
  ans <- unlist(aplicar_en_paralelo(grupos, tarea, TRABAJADORES), recursive = FALSE)
  validos <- !vapply(ans, is.null, logical(1))
  list(muestras = do.call(rbind, ans[validos]), validos = sum(validos), B = replicas)
}

# Nulo con el remuestreo silvestre del guion 08 (AR propios, signo de Rademacher
# común por fecha, la misma semilla y la misma secuencia aleatoria), que además
# guarda el nulo analítico de cada réplica
nulo_silvestre <- function(x, p, h, fx, B, semilla) {
  x <- as.matrix(x); n <- nrow(x); k <- ncol(x)
  propios <- lapply(seq_len(k), function(j) {
    y <- x[, j]; Y <- y[(p + 1L):n]
    Z <- cbind(1, vapply(seq_len(p), function(l) y[(p + 1L - l):(n - l)], numeric(n - p)))
    b <- qr.solve(Z, Y)
    list(b = as.numeric(b), u = as.numeric(Y - Z %*% b))
  })
  U <- vapply(propios, function(z) z$u, numeric(n - p))
  U <- sweep(U, 2L, colMeans(U))
  inicio <- x[seq_len(p), , drop = FALSE]
  set.seed(semilla)
  res <- matrix(NA_real_, B, 3L, dimnames = list(NULL, c("TCI", "NET_FX", "NET_FX_nulo")))
  for (r in seq_len(B)) {
    eta <- sample(c(-1, 1), n - p, replace = TRUE)
    xs <- vapply(seq_len(k), function(j) {
      b <- propios[[j]]$b
      c(inicio[, j], as.numeric(stats::filter(b[1L] + eta * U[, j], b[-1L], method = "recursive",
                                                init = rev(inicio[, j]))))
    }, numeric(n))
    colnames(xs) <- colnames(x)
    aj <- ajustar_var(xs, p)
    m <- metricas_theta(gfevd_manual(aj, h), fx = fx)
    res[r, ] <- c(m$TCI, m$NET_FX, metricas_theta(theta_sin_dinamica_cruzada(aj$Sigma), fx = fx)$NET_FX)
  }
  res
}

salvaguarda <- function(tci_boot, tci) {
  b <- tci_boot[is.finite(tci_boot)]
  desplazamiento <- stats::median(b) - tci; frac <- mean(b < tci)
  data.frame(TCI = tci, Mediana = stats::median(b), Desplazamiento = desplazamiento, Fraccion_bajo = frac,
             Cumple = abs(desplazamiento) <= TOLERANCIA_CENTRADO_PP &&
               frac >= FRANJA_CENTRADO[1] && frac <= FRANJA_CENTRADO[2])
}

# --- Paneles y comprobación de la GFEVD -------------------------------------------------------------
PANELES <- list(
  S1_sigma_A = preparar_panel(E22$paneles$S1_log_sigma_A, nodos_de("S1_sigma_A")),
  S1_sigma_B = preparar_panel(E22$paneles$S1_log_sigma_B, nodos_de("S1_sigma_B")),
  S1_EVT_A = preparar_panel(E22$paneles$S1_log_ES_A, nodos_de("S1_EVT_A")))
AJUSTES <- lapply(names(PANELES), function(nm) {
  est <- E23$estaticos[[nm]]
  x <- as.matrix(PANELES[[nm]][nodos_de(nm)])
  aj <- ajustar_var(x, est$p)
  th <- gfevd_manual(aj, H)
  asegurar(max(abs(th - est$theta[rownames(th), colnames(th)])) < 1e-6,
           paste("La GFEVD reimplementada no reproduce la estimación de la Etapa 2.3 en", nm))
  aj$x <- x; aj$p <- est$p
  aj$longitudes <- longitud_residuos(aj$residuos)
  aj
})
names(AJUSTES) <- names(PANELES)
LONGITUDES_PW <- do.call(rbind, lapply(names(AJUSTES), function(nm) {
  z <- AJUSTES[[nm]]$longitudes
  data.frame(Sistema = nm, Nodo = unname(ETQ[z$Nodo]), Longitud_PW_residuos = z$Residuos,
             Longitud_PW_cuadrados = z$Cuadrados, check.names = FALSE)
}))
guardar_cuadro(LONGITUDES_PW, "revision_longitud_automatica_de_los_residuos", decimales = 4)
for (nm in names(AJUSTES)) {
  z <- AJUSTES[[nm]]$longitudes
  cifra("Remuestreo de residuos", paste0(nm, ": longitud automática de los cuadrados de los residuos, mínima y máxima"),
        paste(f2(min(z$Cuadrados)), "y", f2(max(z$Cuadrados))))
  cifra("Remuestreo de residuos", paste0(nm, ": longitud automática de los residuos, máxima (nodo)"),
        sprintf("%s (%s)", f2(max(z$Residuos)), ETQ[[z$Nodo[which.max(z$Residuos)]]]))
}

# Corridas del remuestreo de residuos: cada una con su semilla base
CORRIDAS <- data.frame(
  Uso = c(rep("Intervalos", 4L), rep("Nulo", 5L)),
  Sistema = c("S1_sigma_A", "S1_sigma_B", "S1_sigma_A", "S1_sigma_A",
              "S1_sigma_A", "S1_sigma_B", "S1_EVT_A", "S1_sigma_A", "S1_sigma_A"),
  Bloque = c(BLOQUE, BLOQUE, BLOQUES_SENSIBILIDAD, BLOQUE, BLOQUE, BLOQUE, BLOQUES_SENSIBILIDAD),
  stringsAsFactors = FALSE)
CORRIDAS$Principal <- CORRIDAS$Bloque == BLOQUE
CORRIDAS$Corrida <- paste(CORRIDAS$Uso, CORRIDAS$Sistema, CORRIDAS$Bloque, sep = "_")
CORRIDAS$Replicas <- ifelse(CORRIDAS$Uso == "Intervalos", REPLICAS_INTERVALOS, REPLICAS_NULO)
CORRIDAS$Semilla <- SEMILLA_RESIDUOS + 10000L * (seq_len(nrow(CORRIDAS)) - 1L)
guardar_cuadro(CORRIDAS, "revision_corridas_del_remuestreo_de_residuos", decimales = 0)

# --- 1a. Intervalos con remuestreo de residuos -----------------------------------------------------
message("Artículo 2 | remuestreo de residuos: intervalos (", REPLICAS_INTERVALOS, " réplicas)")
correr <- function(z) {
  aj <- AJUSTES[[z$Sistema]]; fx <- intersect(FX, colnames(aj$x))
  B_dgp <- if (z$Uso == "Nulo") coeficientes_diagonales(aj$x, aj$p) else aj$coeficientes
  t0 <- Sys.time()
  out <- bootstrap_residuos(B_dgp, aj$x[seq_len(aj$p), , drop = FALSE], aj$residuos, z$Bloque, aj$p, H, fx,
                            z$Replicas, z$Semilla, resumen = z$Uso == "Nulo")
  message("  ", z$Uso, ", ", z$Sistema, ", bloques de ", z$Bloque, ": ", out$validos, " réplicas válidas en ",
          format(round(difftime(Sys.time(), t0, units = "mins"), 1)))
  out
}
CORRIDAS_INT <- CORRIDAS[CORRIDAS$Uso == "Intervalos", ]
BOOT_RES <- lapply(seq_len(nrow(CORRIDAS_INT)), function(i) correr(CORRIDAS_INT[i, ]))
names(BOOT_RES) <- CORRIDAS_INT$Corrida
corrida_int <- function(nm, l = BLOQUE) paste("Intervalos", nm, l, sep = "_")

SALV <- do.call(rbind, lapply(seq_len(nrow(CORRIDAS_INT)), function(i) {
  z <- CORRIDAS_INT[i, ]; b <- BOOT_RES[[z$Corrida]]
  cbind(data.frame(Sistema = z$Sistema, Remuestreo = "Bloques de residuos del VAR", Bloque = z$Bloque,
                   Replicas = b$B, Validas = b$validos, check.names = FALSE),
        salvaguarda(b$muestras[, "TCI"], E23$estaticos[[z$Sistema]]$metricas$TCI))
}))
CAL23 <- E23$diagnosticos$calibracion
CAL23 <- CAL23[CAL23$Sistema %in% c("S1_sigma_A", "S1_sigma_B"), ]
SALV <- rbind(data.frame(Sistema = CAL23$Sistema, Remuestreo = "Bloques de las series (Etapa 2.3)",
                         Bloque = CAL23$Bloque, Replicas = 500L, Validas = 500L, TCI = CAL23$TCI,
                         Mediana = CAL23$Mediana, Desplazamiento = CAL23$Sesgo,
                         Fraccion_bajo = CAL23$Fraccion_bajo, Cumple = CAL23$Calibrado, check.names = FALSE),
              SALV)
guardar_cuadro(SALV, "revision_salvaguarda_por_remuestreo", decimales = 4)

METRICAS_T5 <- c(TCI = "Índice total", NET_FX = "NET del bloque cambiario", FROM_FX__IPC = "Recibido por el IPC",
                 FROM_FX__Bono_M = "Recibido por el Bono M", FROM_FX__TIIE = "Recibido por la TIIE")
filas_intervalo <- function(sistema, int, remuestreo, bloque, cumple, metricas) {
  z <- int[match(names(metricas), int$Metrica), ]
  data.frame(Sistema = sistema, Remuestreo = remuestreo, Bloque = bloque, Metrica = unname(metricas),
             Estimacion = z$Estimacion, Mediana = z$Mediana_boot,
             IC_percentil_inf = z$LI, IC_percentil_sup = z$LS,
             IC_basico_inf = z$LI_basico, IC_basico_sup = z$LS_basico,
             Salvaguarda = cumple, Uso = if (cumple) "Inferencial" else "Descriptivo", check.names = FALSE)
}
cumple_res <- function(nm, l) SALV$Cumple[SALV$Sistema == nm & SALV$Bloque == l &
                                             SALV$Remuestreo == "Bloques de residuos del VAR"]
INTERVALOS <- do.call(rbind, lapply(c("S1_sigma_A", "S1_sigma_B"), function(nm) {
  met <- if (nm == "S1_sigma_A") METRICAS_T5 else METRICAS_T5[c("TCI", "NET_FX")]
  int_res <- intervalos_boot(E23$estaticos[[nm]], BOOT_RES[[corrida_int(nm)]], nivel = NIVEL)
  rbind(filas_intervalo(nm, E23$intervalos[[nm]], "Bloques de las series (Etapa 2.3)", E23$bloque_usado[[nm]],
                        !is.na(E23$diagnosticos$bloque_registro[[nm]]), met),
        filas_intervalo(nm, int_res, "Bloques de residuos del VAR", BLOQUE, cumple_res(nm, BLOQUE), met))
}))
SENS <- do.call(rbind, lapply(BLOQUES_SENSIBILIDAD, function(l) {
  int <- intervalos_boot(E23$estaticos$S1_sigma_A, BOOT_RES[[corrida_int("S1_sigma_A", l)]], nivel = NIVEL)
  filas_intervalo("S1_sigma_A", int, "Bloques de residuos del VAR (sensibilidad)", l,
                  cumple_res("S1_sigma_A", l), METRICAS_T5)
}))
INTERVALOS <- rbind(INTERVALOS, SENS)
guardar_cuadro(INTERVALOS, "revision_intervalos_por_remuestreo", decimales = 4)

# Regla de H1 de E04.1(e) con cada remuestreo, y contrastes direccionales con Holm
veredicto_h1 <- function(fila) {
  if (!fila$Salvaguarda) return("Sin veredicto inferencial (no supera la salvaguarda)")
  if ((fila$IC_percentil_inf > 0) != (fila$IC_basico_inf > 0))
    return("Sin veredicto inferencial (los intervalos percentil y básico discrepan)")
  if (fila$Estimacion > 0 && fila$IC_percentil_inf > 0) "Se cumple" else "No se cumple"
}
H1 <- INTERVALOS[INTERVALOS$Sistema == "S1_sigma_A" & INTERVALOS$Metrica == METRICAS_T5[["NET_FX"]], ]
H1$Veredicto_H1 <- vapply(seq_len(nrow(H1)), function(i) veredicto_h1(H1[i, ]), character(1))
guardar_cuadro(H1, "revision_veredicto_de_h1_por_remuestreo", decimales = 4)

contrastes <- function(m) c(p_uno(m[, "NET_FX"]), p_uno(m[, "FROM_FX__Bono_M"] - m[, "FROM_FX__IPC"]),
                            p_uno(m[, "FROM_FX__IPC"] - m[, "FROM_FX__TIIE"]))
COMPONENTES <- c("H1: NET del bloque cambiario > 0", "H2: Bono M > IPC", "H2: IPC > TIIE")
HOLM23 <- E23$resultados$holm
CONTRASTES <- rbind(
  data.frame(Componente = COMPONENTES, Remuestreo = "Bloques de las series (Etapa 2.3)", Bloque = E23$bloque_usado[["S1_sigma_A"]],
             p_unilateral = HOLM23$p_boot_unilateral, p_Holm = HOLM23$p_Holm,
             Salvaguarda = HOLM23$Calibrado, check.names = FALSE),
  do.call(rbind, lapply(c(BLOQUE, BLOQUES_SENSIBILIDAD), function(l) {
    pv <- contrastes(BOOT_RES[[corrida_int("S1_sigma_A", l)]]$muestras)
    data.frame(Componente = COMPONENTES,
               Remuestreo = if (l == BLOQUE) "Bloques de residuos del VAR" else "Bloques de residuos del VAR (sensibilidad)",
               Bloque = l, p_unilateral = pv, p_Holm = stats::p.adjust(pv, method = "holm"),
               Salvaguarda = cumple_res("S1_sigma_A", l), check.names = FALSE)
  })))
guardar_cuadro(CONTRASTES, "revision_contrastes_direccionales_por_remuestreo", decimales = 4)

for (i in seq_len(nrow(SALV))) {
  z <- SALV[i, ]
  if (z$Remuestreo == "Bloques de las series (Etapa 2.3)" && z$Bloque != 250L) next
  et <- paste0(z$Sistema, ", ", tolower(z$Remuestreo), ", bloques de ", z$Bloque)
  cifra("Salvaguarda", paste0(et, ": desplazamiento de la mediana del TCI (pp)"), f2(z$Desplazamiento))
  cifra("Salvaguarda", paste0(et, ": fracción de réplicas bajo la estimación"), formatC(z$Fraccion_bajo, format = "f", digits = 3))
  cifra("Salvaguarda", paste0(et, ": supera la salvaguarda"), z$Cumple)
}
for (i in seq_len(nrow(INTERVALOS))) {
  z <- INTERVALOS[i, ]
  cifra("Intervalos", paste0(z$Sistema, ", ", z$Metrica, ", ", tolower(z$Remuestreo), " (bloques de ", z$Bloque, ")"),
        sprintf("%s; percentil [%s, %s]; básico [%s, %s]", f2(z$Estimacion), f2(z$IC_percentil_inf),
                f2(z$IC_percentil_sup), f2(z$IC_basico_inf), f2(z$IC_basico_sup)))
}
for (i in seq_len(nrow(H1))) cifra("H1", paste0("Veredicto con ", tolower(H1$Remuestreo[i]), " (bloques de ", H1$Bloque[i], ")"),
                                   H1$Veredicto_H1[i])
for (i in seq_len(nrow(CONTRASTES)))
  cifra("Contrastes", paste0(CONTRASTES$Componente[i], ", ", tolower(CONTRASTES$Remuestreo[i]), " (bloques de ", CONTRASTES$Bloque[i], ")"),
        sprintf("p = %.4f; Holm = %.4f", CONTRASTES$p_unilateral[i], CONTRASTES$p_Holm[i]))

# --- 1b. Nulo sin dinámica cruzada con dos esquemas de remuestreo -----------------------------------
# Dos estadísticos: el NET del bloque y su exceso sobre el nulo analítico calculado
# con la covarianza de la misma muestra o réplica. Con el esquema silvestre la
# covarianza casi no cambia entre réplicas y ambos contrastes coinciden; con bloques
# de residuos cambia, y el exceso descuenta en cada réplica la parte del NET que
# solo se debe a ella (el NET por sí solo no es pivote respecto de esa covarianza).
message("Artículo 2 | nulo sin dinámica cruzada: silvestre y bloques de residuos (", REPLICAS_NULO, " réplicas)")
SEMILLA_NULO_08 <- 20261207L                     # la del guion 08, una por sistema en este orden
SILVESTRE <- "Silvestre con signo común por fecha"
resumen_nulo <- function(nm, esquema, bloque, mc, semilla) {
  est <- E23$estaticos[[nm]]; aj <- AJUSTES[[nm]]
  net0 <- metricas_theta(theta_sin_dinamica_cruzada(aj$Sigma), fx = intersect(FX, colnames(aj$x)))
  exceso_obs <- est$metricas$NET_FX - net0$NET_FX
  exceso <- mc[, "NET_FX"] - mc[, "NET_FX_nulo"]
  q <- function(v, pr) unname(stats::quantile(v, pr))
  pv <- function(v, obs) (1 + sum(v >= obs)) / (length(v) + 1)
  data.frame(Sistema = nm, Esquema = esquema, Bloque = bloque,
             TCI_observado = est$metricas$TCI, TCI_nulo_analitico = net0$TCI,
             TCI_nulo_mediana = q(mc[, "TCI"], 0.5), TCI_nulo_P025 = q(mc[, "TCI"], 0.025), TCI_nulo_P975 = q(mc[, "TCI"], 0.975),
             NET_observado = est$metricas$NET_FX, NET_nulo_analitico = net0$NET_FX, Exceso_observado = exceso_obs,
             NET_nulo_mediana = q(mc[, "NET_FX"], 0.5), NET_nulo_P025 = q(mc[, "NET_FX"], 0.025),
             NET_nulo_P975 = q(mc[, "NET_FX"], 0.975), NET_nulo_P99 = q(mc[, "NET_FX"], 0.99),
             NET_nulo_maximo = max(mc[, "NET_FX"]), Replicas_NET_mayores_o_iguales = sum(mc[, "NET_FX"] >= est$metricas$NET_FX),
             Valor_p_NET = pv(mc[, "NET_FX"], est$metricas$NET_FX),
             Nulo_analitico_replicas_DE = stats::sd(mc[, "NET_FX_nulo"]),
             Exceso_nulo_mediana = q(exceso, 0.5), Exceso_nulo_P025 = q(exceso, 0.025),
             Exceso_nulo_P975 = q(exceso, 0.975), Exceso_nulo_P99 = q(exceso, 0.99),
             Replicas_exceso_mayores_o_iguales = sum(exceso >= exceso_obs), Valor_p_exceso = pv(exceso, exceso_obs),
             Replicas = nrow(mc), Semilla = semilla, check.names = FALSE)
}
NULO_SIL <- do.call(rbind, lapply(seq_along(AJUSTES), function(i) {
  nm <- names(AJUSTES)[i]; aj <- AJUSTES[[nm]]
  t0 <- Sys.time()
  mc <- nulo_silvestre(aj$x, aj$p, H, intersect(FX, colnames(aj$x)), REPLICAS_NULO, SEMILLA_NULO_08 + i - 1L)
  message("  Nulo, ", nm, ", silvestre: ", nrow(mc), " réplicas en ", format(round(difftime(Sys.time(), t0, units = "mins"), 1)))
  resumen_nulo(nm, SILVESTRE, NA_integer_, mc, SEMILLA_NULO_08 + i - 1L)
}))
CORRIDAS_NULO <- CORRIDAS[CORRIDAS$Uso == "Nulo", ]
NULO_RES <- do.call(rbind, lapply(seq_len(nrow(CORRIDAS_NULO)), function(i) {
  z <- CORRIDAS_NULO[i, ]; b <- correr(z)
  resumen_nulo(z$Sistema, if (z$Principal) "Bloques de residuos del VAR" else "Bloques de residuos del VAR (sensibilidad)",
               z$Bloque, b$muestras, z$Semilla)
}))
NULO <- rbind(NULO_SIL, NULO_RES)
NULO <- NULO[order(match(NULO$Sistema, names(AJUSTES)), NULO$Esquema != SILVESTRE, !is.na(NULO$Bloque) & NULO$Bloque != BLOQUE,
                   NULO$Bloque), ]
# Con 2,000 réplicas, el esquema silvestre reproduce el cuadro del guion 08
ruta_08 <- here::here("output", "fase2", "articulo_2", "cuadros", "robustez_nulo_sin_dinamica_cruzada.csv")
if (!PRUEBA && file.exists(ruta_08)) {
  n08 <- utils::read.csv(ruta_08, fileEncoding = "UTF-8-BOM", check.names = FALSE)
  s <- NULO_SIL[match(n08$Sistema, NULO_SIL$Sistema), ]
  asegurar(max(abs(c(s$NET_nulo_mediana - n08$NET_nulo_mediana, s$NET_nulo_P975 - n08$NET_nulo_P975,
                     s$Valor_p_NET - n08$Valor_p_Monte_Carlo, s$NET_nulo_analitico - n08$NET_nulo_analitico))) < 1e-3,
           "El esquema silvestre no reproduce el cuadro del nulo del guion 08.")
}
guardar_cuadro(NULO, "revision_nulo_por_esquema_de_remuestreo", decimales = 4)
for (i in seq_len(nrow(NULO))) {
  z <- NULO[i, ]
  et <- paste0(z$Sistema, ", ", tolower(z$Esquema), if (!is.na(z$Bloque)) paste0(" (bloques de ", z$Bloque, ")") else "")
  cifra("Nulo", paste0(et, ": NET observado, nulo analítico y exceso (pp)"),
        paste(f2(z$NET_observado), f2(z$NET_nulo_analitico), f2(z$Exceso_observado), sep = "; "))
  cifra("Nulo", paste0(et, ": NET bajo el nulo, mediana [P2.5, P97.5] y P99 (pp)"),
        sprintf("%s [%s, %s]; %s", f2(z$NET_nulo_mediana), f2(z$NET_nulo_P025), f2(z$NET_nulo_P975), f2(z$NET_nulo_P99)))
  cifra("Nulo", paste0(et, ": exceso bajo el nulo, mediana [P2.5, P97.5] y P99 (pp)"),
        sprintf("%s [%s, %s]; %s", f2(z$Exceso_nulo_mediana), f2(z$Exceso_nulo_P025), f2(z$Exceso_nulo_P975), f2(z$Exceso_nulo_P99)))
  cifra("Nulo", paste0(et, ": valor p del NET y del exceso"),
        sprintf("%.4f (%d de %d); %.4f (%d de %d)", z$Valor_p_NET, z$Replicas_NET_mayores_o_iguales, z$Replicas,
                z$Valor_p_exceso, z$Replicas_exceso_mayores_o_iguales, z$Replicas))
  cifra("Nulo", paste0(et, ": desviación estándar del nulo analítico entre réplicas (pp)"), f2(z$Nulo_analitico_replicas_DE))
}

# --- 2. Sistema principal sin la TIIE ----------------------------------------------------------------
EST_C <- E23$estaticos$S1_sigma_comun_A
NOD_C <- nodos_de("S1_sigma_comun_A")
asegurar(setequal(NOD_C, setdiff(nodos_de("S1_sigma_A"), "TIIE")),
         "La red de seis nodos de la Etapa 2.3 no es el sistema principal sin la TIIE.")
aj_c <- ajustar_var(as.matrix(PANELES$S1_sigma_A[NOD_C]), EST_C$p)
th_c <- gfevd_manual(aj_c, H)
asegurar(EST_C$p == E23$estaticos$S1_sigma_A$p &&
           max(abs(th_c - EST_C$theta[rownames(th_c), colnames(th_c)])) < 1e-6,
         "La red de seis nodos no se reproduce con el panel principal sin la TIIE y los mismos rezagos.")
m_c <- metricas_theta(th_c, fx = FX)
radio_c <- local({
  A <- aj_c$A; k <- nrow(A[[1L]]); p <- length(A)
  C <- matrix(0, k * p, k * p); C[seq_len(k), ] <- do.call(cbind, A)
  if (p > 1L) C[(k + 1L):(k * p), seq_len(k * (p - 1L))] <- diag(k * (p - 1L))
  max(Mod(eigen(C, only.values = TRUE)$values))
})
SIN_TIIE <- data.frame(Sistema = "S1_sigma_A", Especificacion = "Sin la TIIE", Nodos = ncol(th_c), Rezagos = EST_C$p,
                       TCI = m_c$TCI, NET_bloque_cambiario = m_c$NET_FX, Recibido_IPC = m_c$FROM_FX_MX[["IPC"]],
                       Recibido_TIIE = NA_real_, Recibido_Bono_M = m_c$FROM_FX_MX[["Bono_M"]],
                       Mayor_receptor = unname(ETQ[names(m_c$FROM_FX_MX)[which.max(m_c$FROM_FX_MX)]]),
                       Radio_espectral = radio_c, check.names = FALSE)
guardar_cuadro(SIN_TIIE, "revision_sistema_sin_tiie", decimales = 4)
cifra("Sin la TIIE", "TCI (%)", f2(SIN_TIIE$TCI))
cifra("Sin la TIIE", "NET del bloque cambiario (pp)", f2(SIN_TIIE$NET_bloque_cambiario))
cifra("Sin la TIIE", "Recibido por el IPC y el Bono M (pp)", paste(f2(SIN_TIIE$Recibido_IPC), "y", f2(SIN_TIIE$Recibido_Bono_M)))
cifra("Sin la TIIE", "Mayor receptor", SIN_TIIE$Mayor_receptor)

# --- 3. Episodios con un criterio objetivo ------------------------------------------------------------
D <- PANELES$S1_sigma_A
TCI_S1 <- E23$dinamicos$S1_sigma_A$tci
UMBRAL_TCI <- E23$diagnosticos$umbral_tci
asegurar(abs(UMBRAL_TCI - (stats::median(TCI_S1$TCI) + stats::sd(TCI_S1$TCI))) < 1e-8,
         "El umbral de H4 no se reproduce con el TCI móvil de la Etapa 2.3.")
FIN <- match(TCI_S1$Fecha, D$Fecha)
asegurar(!anyNA(FIN) && all(diff(FIN) == 1L) && FIN[1L] == VENTANA && utils::tail(FIN, 1L) == nrow(D),
         "Las ventanas móviles no corresponden a ventanas de 250 observaciones del panel principal.")
VIX <- leer_vix(CFG)
VIX <- VIX[is.finite(VIX$VIX) & VIX$VIX > 0, ]
iv <- findInterval(as.numeric(D$Fecha), as.numeric(VIX$Fecha))
asegurar(all(iv >= 1L) && max(as.numeric(D$Fecha - VIX$Fecha[iv])) <= 5,
         "El VIX no cubre las fechas del panel principal.")
VIX_DIA <- VIX$VIX[iv]                            # cierre del mismo día o el último anterior
VOL_USD <- exp(D$MXN_USD)                         # volatilidad condicional del MXN/USD
promedio_ventana <- function(x) { a <- c(0, cumsum(x)); (a[FIN + 1L] - a[FIN - VENTANA + 1L]) / VENTANA }
EPISODIOS <- E20$calendario$episodios
EN_EPISODIO <- Reduce(`|`, lapply(seq_len(nrow(EPISODIOS)), function(i)
  TCI_S1$Fecha >= EPISODIOS$Inicio[i] & TCI_S1$Fecha <= EPISODIOS$Fin[i]))
CRITERIOS <- list(
  list(Indicador = "VIX", Medicion = "Fecha final de la ventana", valor = VIX_DIA[FIN],
       corte = unname(stats::quantile(VIX_DIA, DECIL, type = 7))),
  list(Indicador = "VIX", Medicion = "Promedio de la ventana", valor = promedio_ventana(VIX_DIA),
       corte = unname(stats::quantile(promedio_ventana(VIX_DIA), DECIL, type = 7))),
  list(Indicador = "Volatilidad condicional del MXN/USD", Medicion = "Fecha final de la ventana", valor = VOL_USD[FIN],
       corte = unname(stats::quantile(VOL_USD, DECIL, type = 7))),
  list(Indicador = "Volatilidad condicional del MXN/USD", Medicion = "Promedio de la ventana", valor = promedio_ventana(VOL_USD),
       corte = unname(stats::quantile(promedio_ventana(VOL_USD), DECIL, type = 7))))
OBJETIVO <- do.call(rbind, lapply(CRITERIOS, function(cr) {
  alto <- cr$valor >= cr$corte; tci <- TCI_S1$TCI
  data.frame(Indicador = cr$Indicador, Medicion = cr$Medicion, Corte_decil_superior = cr$corte,
             Ventanas_decil_superior = sum(alto), Ventanas_resto = sum(!alto),
             TCI_promedio_decil_superior = mean(tci[alto]), TCI_promedio_resto = mean(tci[!alto]),
             Diferencia_pp = mean(tci[alto]) - mean(tci[!alto]),
             TCI_mediana_decil_superior = stats::median(tci[alto]), TCI_mediana_resto = stats::median(tci[!alto]),
             Fraccion_sobre_umbral_decil_superior = mean(tci[alto] > UMBRAL_TCI),
             Fraccion_sobre_umbral_resto = mean(tci[!alto] > UMBRAL_TCI),
             Umbral_H4 = UMBRAL_TCI, Supera_umbral = mean(tci[alto]) > UMBRAL_TCI,
             Fraccion_en_episodios_fijados = mean(EN_EPISODIO[alto]),
             Correlacion_Spearman = stats::cor(cr$valor, tci, method = "spearman"), check.names = FALSE)
}))
guardar_cuadro(OBJETIVO, "revision_episodios_con_criterio_objetivo", decimales = 4)
for (i in seq_len(nrow(OBJETIVO))) {
  z <- OBJETIVO[i, ]
  et <- paste0(z$Indicador, ", ", tolower(z$Medicion))
  cifra("Episodios objetivos", paste0(et, ": corte del decil superior"), f2(z$Corte_decil_superior))
  cifra("Episodios objetivos", paste0(et, ": TCI promedio en el decil superior y en las demás ventanas (%)"),
        paste(f2(z$TCI_promedio_decil_superior), "y", f2(z$TCI_promedio_resto)))
  cifra("Episodios objetivos", paste0(et, ": ventanas en el decil superior y fracción sobre el umbral"),
        sprintf("%d; %.3f", z$Ventanas_decil_superior, z$Fraccion_sobre_umbral_decil_superior))
  cifra("Episodios objetivos", paste0(et, ": fracción dentro de los episodios fijados y correlación de Spearman"),
        sprintf("%.3f; %.3f", z$Fraccion_en_episodios_fijados, z$Correlacion_Spearman))
}

guardar_cuadro(do.call(rbind, cifras), "revision_cifras_del_texto", decimales = NULL)
message(sprintf("Artículo 2 | revisión terminada en %.1f minutos",
                as.numeric(difftime(Sys.time(), inicio_r2, units = "mins"))))
