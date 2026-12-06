# =============================================================================
# Fase 2 | Conectividad de Diebold y Yilmaz
#
# Descomposición generalizada de la varianza del error de pronóstico (GFEVD,
# Pesaran y Shin, 1998) normalizada por filas, y medidas de conectividad de
# Diebold y Yilmaz (2012): la fila i es el receptor y la columna j el origen
# del choque; TO, FROM y NET son sumas fuera de la diagonal en porcentaje y el
# TCI es el promedio de FROM, sin corrección. La reimplementación manual sirve
# para validar la ruta de ConnectednessApproach que usan las Etapas 2.3 y 2.4.
# =============================================================================

# GFEVD de un VAR(1) con matriz de coeficientes Phi y covarianza Sigma
gfevd_var1 <- function(Phi, Sigma, horizonte = 10L) {
  k <- nrow(Phi)
  respuestas <- vector("list", horizonte)
  respuestas[[1]] <- diag(k)
  if (horizonte > 1L) for (h in 2:horizonte) respuestas[[h]] <- respuestas[[h - 1L]] %*% Phi
  theta <- matrix(0, k, k, dimnames = list(rownames(Phi), colnames(Phi)))
  for (i in seq_len(k)) {
    den <- sum(vapply(respuestas, function(P) (P %*% Sigma %*% t(P))[i, i], numeric(1)))
    for (j in seq_len(k)) {
      num <- sum(vapply(respuestas, function(P) (P %*% Sigma)[i, j]^2, numeric(1)))
      theta[i, j] <- num / (Sigma[j, j] * den)
    }
  }
  100 * theta / rowSums(theta)
}

metricas_gfevd <- function(theta) {
  desde <- rowSums(theta) - diag(theta)
  hacia <- colSums(theta) - diag(theta)
  list(FROM = desde, TO = hacia, NET = hacia - desde, TCI = sum(theta[row(theta) != col(theta)]) / nrow(theta))
}

# VAR(1) simulado con innovaciones normales correlacionadas
simular_var1 <- function(A, Sigma, n, calentamiento, semilla) {
  set.seed(semilla)
  k <- nrow(A)
  e <- matrix(stats::rnorm((n + calentamiento) * k), n + calentamiento, k) %*% chol(Sigma)
  x <- matrix(0, n + calentamiento, k)
  for (t in 2:(n + calentamiento)) x[t, ] <- as.numeric(A %*% x[t - 1L, ]) + e[t, ]
  x <- x[(calentamiento + 1L):(n + calentamiento), , drop = FALSE]
  colnames(x) <- rownames(A)
  x
}

# VAR(1) por mínimos cuadrados con constante
estimar_var1 <- function(x) {
  Y <- x[-1L, , drop = FALSE]
  X <- cbind(1, x[-nrow(x), , drop = FALSE])
  B <- qr.solve(X, Y)
  u <- Y - X %*% B
  list(A = t(B[-1L, , drop = FALSE]), Sigma = crossprod(u) / (nrow(u) - ncol(B)))
}

# Escala de la matriz CT de ConnectednessApproach (fracciones o porcentajes)
escala_ct <- function(ct) {
  if (all(abs(rowSums(ct) - 1) < 1e-8)) 100 else if (all(abs(rowSums(ct) - 100) < 1e-6)) 1 else
    stop("La matriz CT del paquete no está normalizada por filas.", call. = FALSE)
}

# --- Etapa 2.3: conectividad estática, bootstrap y conectividad móvil ----------------------------
# Las funciones leen la configuración de la etapa (CFG23) y los nodos (FX,
# ETIQUETA, ETIQUETA_CORTA) que define scripts/fase2_conectividad_riesgo/04_...

normalizar_fecha <- function(x) if (inherits(x, "Date")) x else as.Date(x)

# Caché con firma: se reutiliza solo si la firma guardada coincide
cache_obj <- function(ruta, firma, calcular) {
  if (file.exists(ruta)) {
    z <- tryCatch(readRDS(ruta), error = function(e) NULL)
    if (is.list(z) && identical(z$firma, firma) && !is.null(z$valor)) return(z$valor)
  }
  valor <- calcular()
  dir.create(dirname(ruta), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(firma = firma, valor = valor), ruta, compress = "xz", version = 3)
  valor
}

preparar_panel <- function(d, nodos) {
  asegurar(is.data.frame(d), "El panel heredado no es data.frame.")
  asegurar(all(c("Fecha", nodos) %in% names(d)),
           paste0("Faltan columnas del panel: ", paste(setdiff(c("Fecha", nodos), names(d)), collapse = ", ")))
  z <- d[c("Fecha", nodos, intersect(c("Horizonte_multiple", "Horizonte_multiple_FX"), names(d)))]
  z$Fecha <- normalizar_fecha(z$Fecha)
  for (nm in nodos) z[[nm]] <- as.numeric(z[[nm]])
  asegurar(!anyDuplicated(z$Fecha), "El panel contiene fechas duplicadas.")
  asegurar(all(vapply(z[nodos], function(x) all(is.finite(x)), logical(1))),
           "El panel contiene valores no finitos en los nodos.")
  z[order(z$Fecha), , drop = FALSE]
}

log_fhs <- function(d, nodos) {
  z <- d
  asegurar(all(vapply(z[nodos], function(x) all(is.finite(x) & x > 0), logical(1))),
           "El panel FHS contiene valores no positivos y no admite logaritmo.")
  z[nodos] <- lapply(z[nodos], log)
  z
}

componentes_idiosincraticos <- function(d, nodos) {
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

seleccionar_p <- function(d, nodos, pmax = CFG23$p_max) {
  x <- as.matrix(d[nodos])
  z <- vars::VARselect(x, lag.max = pmax, type = "const")$selection
  p <- as.integer(z[["SC(n)"]])
  asegurar(is.finite(p) && p >= 1L && p <= pmax, "BIC no seleccionó un rezago admisible.")
  p
}

ajustar_var <- function(x, p) {
  x <- as.matrix(x)
  n <- nrow(x); k <- ncol(x)
  if (n <= p + k * p + 5L) stop("Muestra insuficiente para el VAR.", call. = FALSE)
  Y <- x[(p + 1L):n, , drop = FALSE]
  Zlags <- do.call(cbind, lapply(seq_len(p), function(l) x[(p + 1L - l):(n - l), , drop = FALSE]))
  Z <- cbind(Constante = 1, Zlags)
  B <- qr.solve(Z, Y)
  U <- Y - Z %*% B
  A <- lapply(seq_len(p), function(l) {
    filas <- 2L + (l - 1L) * k + seq_len(k) - 1L
    t(B[filas, , drop = FALSE])
  })
  nombres <- colnames(x)
  A <- lapply(A, function(a) { dimnames(a) <- list(nombres, nombres); a })
  Sigma <- crossprod(U) / nrow(U)
  dimnames(Sigma) <- list(nombres, nombres)
  list(A = A, Sigma = Sigma, residuos = U, coeficientes = B)
}

ma_var <- function(A, h) {
  p <- length(A); k <- nrow(A[[1L]])
  Psi <- vector("list", h)
  Psi[[1L]] <- diag(k)
  if (h > 1L) for (s in 1:(h - 1L)) {
    M <- matrix(0, k, k)
    for (l in seq_len(min(p, s))) M <- M + A[[l]] %*% Psi[[s - l + 1L]]
    Psi[[s + 1L]] <- M
  }
  Psi
}

gfevd_manual <- function(ajuste, h = CFG23$h, generalizada = TRUE) {
  A <- ajuste$A; Sigma <- ajuste$Sigma; Psi <- ma_var(A, h)
  k <- nrow(Sigma); nombres <- rownames(Sigma)
  theta <- matrix(0, k, k, dimnames = list(nombres, nombres))
  if (generalizada) {
    for (i in seq_len(k)) {
      den <- sum(vapply(Psi, function(P) (P %*% Sigma %*% t(P))[i, i], numeric(1)))
      for (j in seq_len(k)) {
        num <- sum(vapply(Psi, function(P) (P %*% Sigma)[i, j]^2, numeric(1)))
        theta[i, j] <- num / (Sigma[j, j] * den)
      }
    }
  } else {
    C <- t(chol(Sigma))
    for (i in seq_len(k)) {
      respuestas <- lapply(Psi, function(P) P %*% C)
      den <- sum(vapply(respuestas, function(R) sum(R[i, ]^2), numeric(1)))
      for (j in seq_len(k)) theta[i, j] <-
        sum(vapply(respuestas, function(R) R[i, j]^2, numeric(1))) / den
    }
  }
  100 * theta / rowSums(theta)
}

metricas_theta <- function(theta, fx = intersect(FX, colnames(theta)),
                           mx = setdiff(colnames(theta), fx)) {
  desde <- rowSums(theta) - diag(theta)
  hacia <- colSums(theta) - diag(theta)
  neto <- hacia - desde
  recibido_fx <- if (length(mx)) rowSums(theta[mx, fx, drop = FALSE]) else numeric()
  neto_fx <- sum(neto[fx])
  lista_pares <- list()
  if (length(mx)) for (f in fx) for (m in mx) {
    lista_pares[[paste(f, m, sep = "__")]] <- theta[m, f] - theta[f, m]
  }
  list(
    FROM = desde, TO = hacia, NET = neto,
    TCI = sum(theta[row(theta) != col(theta)]) / nrow(theta),
    NET_FX = neto_fx, FROM_FX_MX = recibido_fx,
    NET_PARES_FX_MX = unlist(lista_pares)
  )
}

theta_paquete <- function(d, nodos, p, h, window = NULL) {
  x <- zoo::zoo(as.matrix(d[nodos]), order.by = d$Fecha)
  tam <- if (is.null(window)) NULL else as.integer(window + p)
  out <- suppressMessages(ConnectednessApproach::ConnectednessApproach(
    x, nlag = p, nfore = h, window.size = tam,
    model = "VAR", connectedness = "Time"
  ))
  out
}

extraer_theta <- function(ca, nodos) {
  ct <- ca$CT
  if (length(dim(ct)) == 2L) ct <- array(ct, dim = c(nrow(ct), ncol(ct), 1L),
                                         dimnames = c(dimnames(ct), list("estatico")))
  escala <- if (max(abs(apply(ct, 3L, rowSums) - 1), na.rm = TRUE) < 1e-6) 100 else 1
  ct <- escala * ct
  dimnames(ct)[[1L]] <- nodos
  dimnames(ct)[[2L]] <- nodos
  ct
}

estimar_estatico <- function(d, nodos, p = NULL, h = CFG23$h, orden_cholesky = NULL) {
  if (is.null(p)) p <- seleccionar_p(d, nodos)
  if (!is.null(orden_cholesky)) {
    ord <- orden_cholesky
    asegurar(setequal(ord, nodos), "El orden de Cholesky no contiene los mismos nodos.")
    aj <- ajustar_var(as.matrix(d[ord]), p)
    th_ord <- gfevd_manual(aj, h, generalizada = FALSE)
    th <- th_ord[nodos, nodos, drop = FALSE]
    return(list(theta = th, metricas = metricas_theta(th), p = p, h = h,
                metodo = "Cholesky", diferencia_manual_paquete = NA_real_))
  }
  ca <- theta_paquete(d, nodos, p, h, window = NULL)
  th_pkg <- extraer_theta(ca, nodos)[, , 1L]
  aj <- ajustar_var(as.matrix(d[nodos]), p)
  th_man <- gfevd_manual(aj, h, generalizada = TRUE)
  dif <- max(abs(th_pkg - th_man))
  list(theta = th_pkg, metricas = metricas_theta(th_pkg), p = p, h = h,
       metodo = "GFEVD", diferencia_manual_paquete = dif)
}

vector_estatico <- function(est) {
  th <- est$theta; m <- est$metricas
  c(stats::setNames(as.vector(th), paste0("THETA__", rep(rownames(th), times = ncol(th)),
                                          "__", rep(colnames(th), each = nrow(th)))),
    stats::setNames(m$FROM, paste0("FROM__", names(m$FROM))),
    stats::setNames(m$TO, paste0("TO__", names(m$TO))),
    stats::setNames(m$NET, paste0("NET__", names(m$NET))),
    TCI = m$TCI, NET_FX = m$NET_FX,
    stats::setNames(m$FROM_FX_MX, paste0("FROM_FX__", names(m$FROM_FX_MX))),
    stats::setNames(m$NET_PARES_FX_MX, paste0("PAR__", names(m$NET_PARES_FX_MX))))
}

tabla_dy <- function(est, corto = FALSE) {
  et <- if (corto) ETIQUETA_CORTA else ETIQUETA
  th <- est$theta; m <- est$metricas
  z <- data.frame(Receptor = et[rownames(th)], round(th, 4),
                  FROM = round(m$FROM, 4), check.names = FALSE)
  fila_to <- data.frame(Receptor = "TO", as.list(round(m$TO, 4)), FROM = round(m$TCI, 4),
                        check.names = FALSE)
  names(fila_to) <- names(z)
  fila_net <- data.frame(Receptor = "NET", as.list(round(m$NET, 4)), FROM = NA_real_,
                         check.names = FALSE)
  names(fila_net) <- names(z)
  names(z)[seq_along(colnames(th)) + 1L] <- et[colnames(th)]
  names(fila_to) <- names(z); names(fila_net) <- names(z)
  rbind(z, fila_to, fila_net)
}

indices_mbb <- function(n, l) {
  n_bloques <- ceiling(n / l)
  inicios <- sample.int(n - l + 1L, n_bloques, replace = TRUE)
  idx <- unlist(lapply(inicios, function(s) s + 0:(l - 1L)), use.names = FALSE)
  idx[seq_len(n)]
}

replica_mbb <- function(b, datos, p, h, l, semilla) {
  set.seed(semilla + b)
  idx <- indices_mbb(nrow(datos), l)
  xb <- datos[idx, , drop = FALSE]
  z <- tryCatch({
    aj <- ajustar_var(xb, p)
    th <- gfevd_manual(aj, h, generalizada = TRUE)
    vector_estatico(list(theta = th, metricas = metricas_theta(th)))
  }, error = function(e) NULL)
  z
}

bootstrap_mbb <- function(d, nodos, p, h, B, l, semilla, trabajadores = 1L) {
  x <- as.matrix(d[nodos])
  ids <- seq_len(B)
  if (trabajadores > 1L) {
    cl <- parallel::makePSOCKcluster(min(trabajadores, B))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(
      cl,
      c("indices_mbb", "ajustar_var", "ma_var", "gfevd_manual", "metricas_theta",
        "vector_estatico", "FX"),
      envir = environment()
    )
    ans <- parallel::parLapplyLB(
      cl, ids, replica_mbb, datos = x, p = p, h = h, l = l, semilla = semilla
    )
  } else {
    ans <- lapply(ids, replica_mbb, datos = x, p = p, h = h, l = l, semilla = semilla)
  }
  validos <- !vapply(ans, is.null, logical(1))
  if (!any(validos)) return(list(muestras = matrix(numeric(), 0, 0), validos = 0L, B = B))
  mat <- do.call(rbind, ans[validos])
  list(muestras = mat, validos = sum(validos), B = B)
}

# Devuelve el intervalo percentil, que es la construcción de registro de E04.1(d),
# y junto a él el intervalo básico o de percentil invertido y la mediana
# bootstrap. El básico no es solo diagnóstico: E04.1(e) lo usa para decidir la
# evaluabilidad de toda hipótesis que dependa de un intervalo.
intervalos_boot <- function(est, boot, nivel = CFG23$nivel) {
  punto <- vector_estatico(est)
  alfa <- (1 - nivel) / 2
  cols <- intersect(names(punto), colnames(boot$muestras))
  q <- function(prob) apply(boot$muestras[, cols, drop = FALSE], 2L, stats::quantile,
                            probs = prob, na.rm = TRUE, names = FALSE, type = 6)
  li <- q(alfa); ls <- q(1 - alfa); med <- q(0.5)
  p_dos <- vapply(cols, function(nm) {
    b <- boot$muestras[, nm]
    2 * min((1 + sum(b <= 0)) / (length(b) + 1),
            (1 + sum(b >= 0)) / (length(b) + 1), 0.5)
  }, numeric(1))
  est_pt <- as.numeric(punto[cols])
  data.frame(Metrica = cols, Estimacion = est_pt,
             LI = as.numeric(li), LS = as.numeric(ls), p_boot_dos_colas = p_dos,
             Mediana_boot = as.numeric(med),
             Sesgo_boot = as.numeric(med) - est_pt,
             LI_basico = 2 * est_pt - as.numeric(ls),
             LS_basico = 2 * est_pt - as.numeric(li),
             Punto_dentro_percentil = est_pt >= as.numeric(li) & est_pt <= as.numeric(ls),
             stringsAsFactors = FALSE)
}

# Mapa de calor de la matriz de conectividad. La diagonal se deja sin relleno
# porque la participación propia, entre 78 y 96 por ciento, aplastaría la escala
# de color de los términos cruzados, que son los que interesan. Su valor sí se
# imprime, en gris, para que se vea que la fila suma cien.
matriz_larga <- function(est) {
  th <- est$theta
  z <- expand.grid(Receptor = rownames(th), Emisor = colnames(th),
                   KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  z$Valor <- th[cbind(match(z$Receptor, rownames(th)), match(z$Emisor, colnames(th)))]
  z$Propia <- z$Receptor == z$Emisor
  z$Cruzada <- ifelse(z$Propia, NA_real_, z$Valor)
  rango <- range(z$Cruzada, na.rm = TRUE)
  corte <- rango[1] + 0.72 * diff(rango)
  z$Tinta <- ifelse(z$Propia, "propia", ifelse(z$Valor >= corte, "clara", "oscura"))
  z$Receptor <- factor(unname(ETIQUETA_CORTA[z$Receptor]),
                       levels = rev(unname(ETIQUETA_CORTA[rownames(th)])))
  z$Emisor <- factor(unname(ETIQUETA_CORTA[z$Emisor]),
                     levels = unname(ETIQUETA_CORTA[colnames(th)]))
  z
}

calcular_chol <- function(d, nodos, p) {
  orden_fx <- c(intersect(FX, nodos), setdiff(nodos, FX))
  orden_mx <- c(setdiff(nodos, FX), intersect(FX, nodos))
  list(
    FX_primero = estimar_estatico(d, nodos, p = p, h = CFG23$h, orden_cholesky = orden_fx),
    MX_primero = estimar_estatico(d, nodos, p = p, h = CFG23$h, orden_cholesky = orden_mx)
  )
}

dinamica_ca <- function(d, nodos, p, h = CFG23$h, ventana = CFG23$ventana) {
  ca <- theta_paquete(d, nodos, p, h, window = ventana)
  ct <- extraer_theta(ca, nodos)
  nvent <- dim(ct)[3L]
  fechas_txt <- dimnames(ct)[[3L]]
  fechas <- suppressWarnings(as.Date(fechas_txt))
  if (length(fechas) != nvent || anyNA(fechas)) fechas <- tail(d$Fecha, nvent)
  tci <- numeric(nvent)
  nodos_l <- vector("list", nvent)
  pares_l <- vector("list", nvent)
  for (i in seq_len(nvent)) {
    m <- metricas_theta(ct[, , i])
    tci[i] <- m$TCI
    nodos_l[[i]] <- data.frame(
      Fecha = fechas[i], Nodo = names(m$NET),
      FROM = as.numeric(m$FROM), TO = as.numeric(m$TO), NET = as.numeric(m$NET),
      stringsAsFactors = FALSE
    )
    if (length(m$NET_PARES_FX_MX)) {
      claves <- strsplit(names(m$NET_PARES_FX_MX), "__", fixed = TRUE)
      pares_l[[i]] <- data.frame(
        Fecha = fechas[i],
        FX = vapply(claves, `[`, character(1), 1L),
        Mercado = vapply(claves, `[`, character(1), 2L),
        Neto_FX_a_MX = as.numeric(m$NET_PARES_FX_MX), stringsAsFactors = FALSE
      )
    }
  }
  list(
    tci = data.frame(Fecha = fechas, TCI = tci),
    nodos = do.call(rbind, nodos_l),
    pares = do.call(rbind, pares_l),
    p = p, h = h, ventana = ventana, n_filas = nrow(d),
    primera_fecha = min(fechas), ultima_fecha = max(fechas), n_ventanas = nvent
  )
}
