# =============================================================================
# Fase 2 | Artículo 2: robustez adicional pedida en el dictamen de la revista
#
# Pruebas que pidieron los dictaminadores del artículo de conectividad
# (diciembre de 2026). No reestima los modelos marginales ni ninguna etapa:
# parte de los paneles de la Etapa 2.2, de los sistemas estáticos de la 2.3 y
# de las ventanas móviles de 500 observaciones que la 2.3 dejó en caché.
#
#   1. Nulo sin dinámica cruzada. Un VAR con solo rezagos propios y la misma
#      covarianza contemporánea tiene, en todo horizonte, una GFEVD igual a la
#      matriz de correlaciones residuales al cuadrado normalizada por filas
#      (versión analítica). Su distribución muestral se obtiene por Monte
#      Carlo con un bootstrap salvaje de diseño recursivo (Gonçalves y Kilian,
#      2004): un signo común por fecha conserva la covarianza contemporánea y
#      la heterocedasticidad de los residuos y elimina la dinámica cruzada.
#      Cada réplica se estima con el mismo VAR(p) que la especificación
#      principal, de modo que el nulo incluye el sesgo de muestra finita.
#   2. Factor global. Logaritmo del VIX predeterminado (alineación de la
#      Etapa 2.0, la misma del artículo 3) y su rezago como regresores
#      exógenos del VAR.
#   3. Dinámica alternativa. VAR con estructura HAR (rezagos 1, 5 y 22;
#      Corsi, 2009) y VAR en primeras diferencias con orden por BIC.
#   4. Composición del bloque cambiario. Sin cada cruce y solo con el MXN/USD,
#      con el mismo número de rezagos que la especificación principal.
#   5. Ventana móvil de 500 observaciones. NET del bloque en las ventanas que
#      calculó la Etapa 2.3 (el índice total ya está en su Cuadro 34).
#   6. Persistencia de los paneles. ADF y KPSS con constante, radio espectral
#      del VAR y longitud de bloque automática de Politis y White (2004), con
#      la corrección de Patton, Politis y White (2009).
#
# La GFEVD es la reimplementación de R/fase2_conectividad.R; el script
# comprueba antes que reproduce la estimación de la Etapa 2.3. Los cuadros se
# guardan en output/fase2/articulo_2/ con el prefijo robustez_ y no
# sustituyen ninguno de los que arma 06_articulo_2.R. Tarda alrededor de un
# minuto, casi todo en las réplicas del nulo.
# =============================================================================

iniciar_fase("fase2/articulo_2", CFG)
E20 <- readRDS(here::here("data", "processed", "fase2", "etapa20.rds"))
E22 <- readRDS(here::here("data", "processed", "fase2", "etapa22.rds"))
E23 <- readRDS(here::here("data", "processed", "fase2", "etapa23.rds"))
FX <- unlist(CFG$fase2$nodos_fx)
MX <- c("IPC", "TIIE", "Bono_M")
ETQ <- c(MXN_USD = "MXN/USD", MXN_EUR = "MXN/EUR", MXN_GBP = "MXN/GBP", MXN_JPY = "MXN/JPY",
         IPC = "IPC", TIIE = "TIIE", Bono_M = "Bono M")
H <- E23$estaticos$S1_sigma_A$h
P_MAX <- 5L                      # el mismo tope de rezagos que la Etapa 2.3
REPLICAS_NULO <- 2000L
SEMILLA_NULO <- 20261207L
REZAGOS_HAR <- c(1L, 5L, 22L)
DIR_DINAMICA <- here::here("data", "processed", "fase2", "etapa23", "dinamica")
cifras <- list()
cifra <- function(prueba, descripcion, valor) cifras[[length(cifras) + 1L]] <<-
  data.frame(Prueba = prueba, Cifra = descripcion, Valor = valor, check.names = FALSE)

# --- Funciones ------------------------------------------------------------------------------------
nodos_de <- function(nm) colnames(E23$estaticos[[nm]]$theta)

radio_espectral <- function(A) {
  k <- nrow(A[[1L]]); p <- length(A)
  C <- matrix(0, k * p, k * p); C[seq_len(k), ] <- do.call(cbind, A)
  if (p > 1L) C[(k + 1L):(k * p), seq_len(k * (p - 1L))] <- diag(k * (p - 1L))
  max(Mod(eigen(C, only.values = TRUE)$values))
}

resumir <- function(th, fx, sistema, especificacion, p, radio = NA_real_) {
  m <- metricas_theta(th, fx = fx)
  rec <- m$FROM_FX_MX
  valor <- function(s) if (s %in% names(rec)) unname(rec[[s]]) else NA_real_
  data.frame(Sistema = sistema, Especificacion = especificacion, Nodos = ncol(th), Rezagos = p,
             TCI = m$TCI, NET_bloque_cambiario = m$NET_FX, Recibido_IPC = valor("IPC"),
             Recibido_TIIE = valor("TIIE"), Recibido_Bono_M = valor("Bono_M"),
             Mayor_receptor = unname(ETQ[names(rec)[which.max(rec)]]), Radio_espectral = radio,
             check.names = FALSE, stringsAsFactors = FALSE)
}

# GFEVD de un VAR sin dinámica cruzada: no depende del horizonte ni de los rezagos propios
theta_sin_dinamica_cruzada <- function(Sigma) {
  r2 <- stats::cov2cor(Sigma)^2
  100 * r2 / rowSums(r2)
}

# AR(p) con constante por nodo: los rezagos propios del nulo
ajustar_propios <- function(x, p) {
  n <- nrow(x)
  lapply(seq_len(ncol(x)), function(j) {
    y <- x[, j]; Y <- y[(p + 1L):n]
    Z <- cbind(1, vapply(seq_len(p), function(l) y[(p + 1L - l):(n - l)], numeric(n - p)))
    b <- qr.solve(Z, Y)
    list(b = as.numeric(b), u = as.numeric(Y - Z %*% b))
  })
}

# Distribución del TCI y del NET del bloque bajo el nulo, estimados con el VAR(p) principal
nulo_montecarlo <- function(d, nodos, p, h, B, semilla) {
  x <- as.matrix(d[nodos]); n <- nrow(x); k <- ncol(x); fx <- intersect(FX, nodos)
  propios <- ajustar_propios(x, p)
  U <- vapply(propios, function(z) z$u, numeric(n - p))
  U <- sweep(U, 2L, colMeans(U))
  inicio <- x[seq_len(p), , drop = FALSE]
  set.seed(semilla)
  res <- matrix(NA_real_, B, 2L, dimnames = list(NULL, c("TCI", "NET_FX")))
  for (r in seq_len(B)) {
    eta <- sample(c(-1, 1), n - p, replace = TRUE)
    xs <- vapply(seq_len(k), function(j) {
      b <- propios[[j]]$b
      c(inicio[, j], as.numeric(stats::filter(b[1L] + eta * U[, j], b[-1L], method = "recursive",
                                                init = rev(inicio[, j]))))
    }, numeric(n))
    colnames(xs) <- nodos
    m <- metricas_theta(gfevd_manual(ajustar_var(xs, p), h), fx = fx)
    res[r, ] <- c(m$TCI, m$NET_FX)
  }
  res
}

# VAR con regresores exógenos (constante, exógenas y rezagos)
ajustar_varx <- function(x, z, p) {
  x <- as.matrix(x); z <- as.matrix(z); n <- nrow(x); k <- ncol(x); q <- ncol(z)
  Y <- x[(p + 1L):n, , drop = FALSE]
  rezagos <- do.call(cbind, lapply(seq_len(p), function(l) x[(p + 1L - l):(n - l), , drop = FALSE]))
  W <- cbind(1, z[(p + 1L):n, , drop = FALSE], rezagos)
  asegurar(all(is.finite(W)), "El VARX tiene regresores no finitos.")
  B <- qr.solve(W, Y); U <- Y - W %*% B
  A <- lapply(seq_len(p), function(l) {
    a <- t(B[1L + q + (l - 1L) * k + seq_len(k), , drop = FALSE])
    dimnames(a) <- list(colnames(x), colnames(x)); a
  })
  Sigma <- crossprod(U) / nrow(U); dimnames(Sigma) <- list(colnames(x), colnames(x))
  list(A = A, Sigma = Sigma)
}

# VAR con estructura HAR: rezago de un día y promedios de los últimos 5 y 22 días,
# expresado como un VAR(22) restringido para la GFEVD
ajustar_var_har <- function(x, rezagos = REZAGOS_HAR) {
  x <- as.matrix(x); n <- nrow(x); k <- ncol(x); L <- max(rezagos)
  acum <- rbind(0, apply(x, 2L, cumsum))          # acum[t + 1, ] = suma de x[1:t, ]
  filas <- (L + 1L):n
  promedio <- function(m) (acum[filas, , drop = FALSE] - acum[filas - m, , drop = FALSE]) / m
  W <- cbind(1, do.call(cbind, lapply(rezagos, promedio)))
  Y <- x[filas, , drop = FALSE]
  B <- qr.solve(W, Y); U <- Y - W %*% B
  bloque <- function(i) t(B[1L + (i - 1L) * k + seq_len(k), , drop = FALSE])
  A <- lapply(seq_len(L), function(l) {
    a <- matrix(0, k, k)
    for (i in seq_along(rezagos)) if (l <= rezagos[i]) a <- a + bloque(i) / rezagos[i]
    dimnames(a) <- list(colnames(x), colnames(x)); a
  })
  Sigma <- crossprod(U) / nrow(U); dimnames(Sigma) <- list(colnames(x), colnames(x))
  list(A = A, Sigma = Sigma)
}

# Longitud de bloque automática (Politis y White, 2004; Patton et al., 2009)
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

leer_cache_dinamica <- function(nm) {
  ruta <- file.path(DIR_DINAMICA, paste0(nm, ".rds"))
  asegurar(file.exists(ruta), paste0("Falta ", basename(ruta), " en data/processed/fase2/etapa23/dinamica/; ",
                                     "ejecute antes 04_etapa2_3_conectividad.R."))
  readRDS(ruta)$valor
}

resumen_movil <- function(din, sistema, ventana) {
  z <- din$nodos; z <- z[z$Nodo %in% FX, ]
  neto <- tapply(z$NET, as.character(z$Fecha), sum)
  data.frame(Sistema = sistema, Ventana = ventana, Ventanas = nrow(din$tci),
             TCI_mediana = stats::median(din$tci$TCI), TCI_maximo = max(din$tci$TCI),
             NET_positivo_pct = 100 * mean(neto > 0), NET_mediana = stats::median(neto),
             stringsAsFactors = FALSE)
}

# --- Paneles y comprobación de la GFEVD -------------------------------------------------------------
PANELES <- list(
  S1_sigma_A = preparar_panel(E22$paneles$S1_log_sigma_A, nodos_de("S1_sigma_A")),
  S1_sigma_B = preparar_panel(E22$paneles$S1_log_sigma_B, nodos_de("S1_sigma_B")),
  S1_EVT_A = preparar_panel(E22$paneles$S1_log_ES_A, nodos_de("S1_EVT_A")))
for (nm in names(PANELES)) {
  est <- E23$estaticos[[nm]]
  th <- gfevd_manual(ajustar_var(as.matrix(PANELES[[nm]][nodos_de(nm)]), est$p), H)
  asegurar(max(abs(th - est$theta[rownames(th), colnames(th)])) < 1e-6,
           paste("La GFEVD reimplementada no reproduce la estimación de la Etapa 2.3 en", nm))
}
D <- PANELES$S1_sigma_A
NODOS <- nodos_de("S1_sigma_A")
P <- E23$estaticos$S1_sigma_A$p
X <- as.matrix(D[NODOS])

# --- 1. Nulo sin dinámica cruzada -------------------------------------------------------------------
message("Artículo 2 | nulo sin dinámica cruzada (", REPLICAS_NULO, " réplicas por sistema)")
NULO <- do.call(rbind, lapply(seq_along(PANELES), function(i) {
  nm <- names(PANELES)[i]; est <- E23$estaticos[[nm]]; nod <- nodos_de(nm); fx <- intersect(FX, nod)
  aj <- ajustar_var(as.matrix(PANELES[[nm]][nod]), est$p)
  m0 <- metricas_theta(theta_sin_dinamica_cruzada(aj$Sigma), fx = fx)
  mc <- nulo_montecarlo(PANELES[[nm]], nod, est$p, H, REPLICAS_NULO, SEMILLA_NULO + i - 1L)
  q <- function(v, pr) unname(stats::quantile(v, pr))
  mayores <- sum(mc[, "NET_FX"] >= est$metricas$NET_FX)
  data.frame(Sistema = nm, TCI_observado = est$metricas$TCI, NET_observado = est$metricas$NET_FX,
             TCI_nulo_analitico = m0$TCI, NET_nulo_analitico = m0$NET_FX,
             TCI_nulo_mediana = q(mc[, "TCI"], 0.5), TCI_nulo_P025 = q(mc[, "TCI"], 0.025),
             TCI_nulo_P975 = q(mc[, "TCI"], 0.975), NET_nulo_mediana = q(mc[, "NET_FX"], 0.5),
             NET_nulo_P025 = q(mc[, "NET_FX"], 0.025), NET_nulo_P975 = q(mc[, "NET_FX"], 0.975),
             NET_nulo_P99 = q(mc[, "NET_FX"], 0.99), NET_nulo_maximo = max(mc[, "NET_FX"]),
             Replicas_mayores_o_iguales = mayores, Valor_p_Monte_Carlo = (1 + mayores) / (REPLICAS_NULO + 1),
             Replicas = REPLICAS_NULO, Semilla = SEMILLA_NULO + i - 1L, check.names = FALSE)
}))
guardar_cuadro(NULO, "robustez_nulo_sin_dinamica_cruzada", decimales = 4)
for (j in seq_len(nrow(NULO))) {
  z <- NULO[j, ]
  cifra("Nulo", paste0(z$Sistema, ": NET del bloque observado (pp)"), z$NET_observado)
  cifra("Nulo", paste0(z$Sistema, ": NET del bloque sin dinámica cruzada, analítico (pp)"), z$NET_nulo_analitico)
  cifra("Nulo", paste0(z$Sistema, ": parte del NET que reproduce el nulo analítico (%)"),
        100 * z$NET_nulo_analitico / z$NET_observado)
  cifra("Nulo", paste0(z$Sistema, ": mediana del NET bajo el nulo (pp)"), z$NET_nulo_mediana)
  cifra("Nulo", paste0(z$Sistema, ": percentil 2.5 del NET bajo el nulo (pp)"), z$NET_nulo_P025)
  cifra("Nulo", paste0(z$Sistema, ": percentil 97.5 del NET bajo el nulo (pp)"), z$NET_nulo_P975)
  cifra("Nulo", paste0(z$Sistema, ": percentil 99 del NET bajo el nulo (pp)"), z$NET_nulo_P99)
  cifra("Nulo", paste0(z$Sistema, ": valor p de Monte Carlo del NET"), z$Valor_p_Monte_Carlo)
}

# --- 2 a 4. Especificaciones alternativas del sistema de volatilidad -----------------------------------
message("Artículo 2 | especificaciones alternativas")
aj0 <- ajustar_var(X, P)
filas <- list(resumir(gfevd_manual(aj0, H), FX, "S1_sigma_A", "Principal", P, radio_espectral(aj0$A)),
              resumir(theta_sin_dinamica_cruzada(aj0$Sigma), FX, "S1_sigma_A", "Nulo sin dinámica cruzada (analítico)", P))
vix <- E20$datos$base_s1[c("Fecha", "Log_VIX")]
vix$Fecha <- normalizar_fecha(vix$Fecha)
v <- vix$Log_VIX[match(D$Fecha, vix$Fecha)]
asegurar(all(is.finite(v)), "El VIX predeterminado de la Etapa 2.0 no cubre todas las fechas del panel.")
ajx <- ajustar_varx(X, cbind(Log_VIX = v, Log_VIX_rezagado = c(NA_real_, utils::head(v, -1L))), P)
filas[[length(filas) + 1L]] <- resumir(gfevd_manual(ajx, H), FX, "S1_sigma_A",
                                       "Control global: log VIX predeterminado y su rezago (VARX)", P, radio_espectral(ajx$A))
ajh <- ajustar_var_har(X)
filas[[length(filas) + 1L]] <- resumir(gfevd_manual(ajh, H), FX, "S1_sigma_A",
                                       "VAR con estructura HAR (1, 5 y 22)", max(REZAGOS_HAR), radio_espectral(ajh$A))
DIF <- data.frame(Fecha = D$Fecha[-1L], diff(X), check.names = FALSE)
p_dif <- seleccionar_p(DIF, NODOS, pmax = P_MAX)
ajd <- ajustar_var(as.matrix(DIF[NODOS]), p_dif)
filas[[length(filas) + 1L]] <- resumir(gfevd_manual(ajd, H), FX, "S1_sigma_A",
                                       "VAR en primeras diferencias (orden por BIC)", p_dif, radio_espectral(ajd$A))
for (f in FX) {
  nod <- setdiff(NODOS, f); aj <- ajustar_var(X[, nod], P)
  filas[[length(filas) + 1L]] <- resumir(gfevd_manual(aj, H), setdiff(FX, f), "S1_sigma_A",
                                         paste("Sin el", ETQ[[f]]), P, radio_espectral(aj$A))
}
nod <- c("MXN_USD", MX); aj <- ajustar_var(X[, nod], P)
filas[[length(filas) + 1L]] <- resumir(gfevd_manual(aj, H), "MXN_USD", "S1_sigma_A",
                                       "Solo el MXN/USD como bloque cambiario", P, radio_espectral(aj$A))
ESPEC <- do.call(rbind, filas)
guardar_cuadro(ESPEC, "robustez_especificaciones", decimales = 4)
for (j in seq_len(nrow(ESPEC)))
  cifra("Especificaciones", paste0(ESPEC$Especificacion[j], ": NET del bloque (pp)"), ESPEC$NET_bloque_cambiario[j])
sin_cruce <- ESPEC[startsWith(ESPEC$Especificacion, "Sin el"), ]
cifra("Especificaciones", "Sin cada cruce: NET mínimo (pp)", min(sin_cruce$NET_bloque_cambiario))
cifra("Especificaciones", "Sin cada cruce: NET máximo (pp)", max(sin_cruce$NET_bloque_cambiario))
cifra("Persistencia", "Radio espectral del VAR principal", ESPEC$Radio_espectral[1])
cifra("Persistencia", "Vida media implícita del radio espectral (observaciones)", log(0.5) / log(ESPEC$Radio_espectral[1]))

# --- 5. Ventana móvil de 500 observaciones ------------------------------------------------------------
MOVIL <- rbind(resumen_movil(E23$dinamicos$S1_sigma_A, "S1_sigma_A", 250L),
               resumen_movil(leer_cache_dinamica("S1_sigma_A_W500"), "S1_sigma_A", 500L),
               resumen_movil(E23$dinamicos$S1_EVT_A, "S1_EVT_A", 250L),
               resumen_movil(leer_cache_dinamica("S1_EVT_A_W500"), "S1_EVT_A", 500L))
w500 <- E23$robustez$w500
for (nm in c("S1_sigma_A", "S1_EVT_A"))
  asegurar(abs(MOVIL$TCI_mediana[MOVIL$Sistema == nm & MOVIL$Ventana == 500L] -
                 w500$TCI_mediana[w500$Sistema == nm]) < 1e-8,
           paste("La caché de la ventana de 500 no coincide con el Cuadro 34 de la Etapa 2.3 en", nm))
guardar_cuadro(MOVIL, "robustez_ventana_movil", decimales = 4)
for (j in seq_len(nrow(MOVIL))) {
  et <- paste0(MOVIL$Sistema[j], ", ventana de ", MOVIL$Ventana[j])
  cifra("Ventana móvil", paste0(et, ": ventanas con NET del bloque positivo (%)"), MOVIL$NET_positivo_pct[j])
  cifra("Ventana móvil", paste0(et, ": mediana del NET del bloque (pp)"), MOVIL$NET_mediana[j])
  cifra("Ventana móvil", paste0(et, ": mediana del TCI (%)"), MOVIL$TCI_mediana[j])
  cifra("Ventana móvil", paste0(et, ": máximo del TCI (%)"), MOVIL$TCI_maximo[j])
}

# --- 6. Persistencia de los paneles -------------------------------------------------------------------
message("Artículo 2 | persistencia de los paneles")
PERSIST <- do.call(rbind, lapply(c("S1_sigma_A", "S1_EVT_A"), function(nm) {
  d <- PANELES[[nm]]
  do.call(rbind, lapply(nodos_de(nm), function(s) {
    ru <- prueba_ru(d[[s]], "rendimiento")            # con constante y sin tendencia
    pw <- longitud_bloque_pw(d[[s]])
    data.frame(Sistema = nm, Nodo = unname(ETQ[[s]]), ADF = ru$ADF, ADF_5 = ru$ADF_5,
               Rechaza_raiz_unitaria = ru$ADF < ru$ADF_5, KPSS = ru$KPSS, KPSS_5 = ru$KPSS_5,
               Rechaza_estacionariedad = ru$KPSS > ru$KPSS_5,
               Bloque_PW_estacionario = pw[["estacionario"]], Bloque_PW_circular = pw[["circular"]],
               stringsAsFactors = FALSE)
  }))
}))
guardar_cuadro(PERSIST, "robustez_persistencia_de_los_paneles", decimales = 4)
ps <- PERSIST[PERSIST$Sistema == "S1_sigma_A", ]
cifra("Persistencia", "Volatilidad: nodos en que ADF rechaza la raíz unitaria al 5%", sum(ps$Rechaza_raiz_unitaria))
cifra("Persistencia", "Volatilidad: nodos en que KPSS rechaza la estacionariedad al 5%", sum(ps$Rechaza_estacionariedad))
cifra("Persistencia", "Volatilidad: longitud de bloque de Politis y White para bloques móviles, mínima", min(ps$Bloque_PW_circular))
cifra("Persistencia", "Volatilidad: longitud de bloque de Politis y White para bloques móviles, máxima", max(ps$Bloque_PW_circular))

guardar_cuadro(do.call(rbind, cifras), "robustez_cifras_del_texto", decimales = 4)
message("Artículo 2 | robustez adicional terminada")
