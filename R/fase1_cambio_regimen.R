# =============================================================================
# Fase 1 | Motor de la Etapa 4 (cambio de régimen, MSGARCH 2.51)
#
# MS-GARCH(1,1) de K estados con t sesgada por estado (E09 con dos estados,
# E10 con tres), el control de un estado (K1) y la contingencia C01 (dos
# estados con t simétrica). Se estima sobre el rendimiento centrado con la
# media de la ventana de entrenamiento, en la orientación original.
#
# En la tesis cada arranque corría en un proceso separado con un límite de
# tiempo (1800 segundos por serie para dos estados y 2400 para tres). Ese
# límite nunca se alcanzó (el modelo más lento tardó 140 segundos con sus ocho
# arranques), de modo que aquí los arranques corren en el mismo proceso con las
# mismas semillas, los mismos optimizadores y los mismos controles, y el
# resultado no depende de la velocidad de la máquina.
# =============================================================================

# Identificadores de la etapa y su especificación en especificacion_msgarch()
ESTADOS_MS <- c(E09 = 2L, E10 = 3L, C01 = 2L, K1 = 1L)
# Nombre con que la tesis registró cada identificador; entra en las semillas
ID_SEMILLA_MS <- c(E09 = "E09", E10 = "E10", C01 = "C01", K1 = "CONTROL_K1")

# Distribución invariante de una matriz de transición (filas = origen)
distribucion_invariante <- function(P) {
  K <- nrow(P); a <- rbind(t(P) - diag(K), rep(1, K))
  p <- as.numeric(qr.solve(a, c(rep(0, K), 1), tol = 1e-10))
  if (any(!is.finite(p)) || min(p) < -1e-8) stop("Probabilidades invariantes no identificadas", call. = FALSE)
  p <- pmax(p, 0); p / sum(p)
}

# Condición de segundo momento conjunto. Con a = (alpha_k), B = diag(beta_k) y
# A_i = B + a e_i', la matriz por bloques M_{ji} = P_ij A_i propaga los momentos
# q_i = E[h_t 1{S_t = i}]. Si rho(M) < 1 se resuelve el sistema con término
# constante pi_j omega y la traza de q da E[y_t^2]. Con un estado se reduce a
# omega / (1 - alpha - beta). No garantiza cuarto momento finito.
momentos_ms <- function(par, P) {
  K <- nrow(P)
  w <- par[paste0("alpha0_", 1:K)]; a <- par[paste0("alpha1_", 1:K)]; b <- par[paste0("beta_", 1:K)]
  if (any(!is.finite(c(w, a, b)))) return(list(rho = NA_real_, pi = rep(NA_real_, K), variance = NA_real_))
  pi_inv <- tryCatch(distribucion_invariante(P), error = function(e) rep(NA_real_, K))
  M <- matrix(0, K * K, K * K)
  for (i in 1:K) {
    A <- diag(b, nrow = K); A[, i] <- A[, i] + a
    for (j in 1:K) M[((j - 1) * K + 1):(j * K), ((i - 1) * K + 1):(i * K)] <- P[i, j] * A
  }
  rho <- tryCatch(max(Mod(eigen(M, only.values = TRUE)$values)), error = function(e) NA_real_)
  unc <- NA_real_
  if (is.finite(rho) && rho < 1 - 1e-10 && all(is.finite(pi_inv))) {
    q <- tryCatch(matrix(solve(diag(K * K) - M, as.vector(outer(w, pi_inv))), K, K), error = function(e) NULL)
    if (!is.null(q)) unc <- sum(diag(q))
  }
  list(rho = rho, pi = pi_inv, variance = unc)
}

# Segundo valor propio de la matriz de transición: cero para una mezcla
# independiente, positivo y grande con regímenes persistentes, negativo cuando
# la cadena alterna más que el azar.
lambda2_cadena <- function(P) {
  K <- nrow(P)
  if (is.null(K) || K < 2L) return(NA_real_)
  ev <- tryCatch(eigen(P, only.values = TRUE)$values, error = function(e) NULL)
  if (is.null(ev) || length(ev) < 2L) return(NA_real_)
  z <- ev[order(Mod(ev), decreasing = TRUE)][2]
  if (abs(Im(z)) < 1e-8) Re(z) else Mod(z)
}

permutar_estados <- function(par, P, ord, K) {
  out <- par
  familias <- unique(sub("_[0-9]+$", "", names(par)[!grepl("^P_", names(par))]))
  for (f in familias) out[paste0(f, "_", 1:K)] <- par[paste0(f, "_", ord)]
  if (K > 1) for (i in 1:K) for (j in 1:(K - 1)) out[paste0("P_", i, "_", j)] <- P[ord[i], ord[j]]
  out
}

series_motor <- function(x, K, n) {
  d <- dim(x)
  if (is.null(d)) stop("El motor cambió la dimensión de su salida", call. = FALSE)
  m <- matrix(as.numeric(x), nrow = d[1], ncol = K)
  if (nrow(m) < n) stop("Salida del motor más corta que la muestra", call. = FALSE)
  m[seq_len(n), , drop = FALSE]
}

# Extracción de varianzas por estado, probabilidades predictivas, filtradas y
# suavizadas, PIT y pronóstico de un paso. Los estados se etiquetan por su
# varianza media ponderada por la probabilidad suavizada, de menor a mayor;
# dentro de grupos con diferencias de hasta 5 por ciento se desempata por omega
# y por índice nativo. La misma permutación se aplica a todo lo exportado.
extraer_ms <- function(par, y, K, dist) {
  sp <- especificacion_ms(K, dist); n <- length(y)
  par <- stats::setNames(as.numeric(par), sp$label)
  P <- if (K == 1L) matrix(1, 1, 1) else matrix(MSGARCH::TransMat(sp, par = par), K, K)
  st <- MSGARCH::State(sp, par = par, data = y)
  # calc_ht devuelve (T+1) x 1 x K; PredProb y SmoothProb tienen T+1 filas cuya
  # última corresponde a T+1, y FiltProb tiene T (MSGARCH 2.51).
  hp <- series_motor(sp$rcpp.func$calc_ht(matrix(par, nrow = 1), y), K, n + 1)
  pred <- series_motor(st$PredProb, K, n + 1)
  filt <- series_motor(st$FiltProb, K, n)
  smooth <- series_motor(st$SmoothProb, K, n)
  h <- hp[1:n, , drop = FALSE]
  duro <- all(is.finite(h)) && all(h > 0) && all(is.finite(P)) && all(P >= 0) &&
    max(abs(rowSums(P) - 1)) < 1e-7 && all(is.finite(pred)) && all(pred >= -1e-8) &&
    max(abs(rowSums(pred) - 1)) < 1e-6 && max(abs(rowSums(smooth) - 1)) < 1e-6 &&
    max(abs(rowSums(filt) - 1)) < 1e-6
  if (!duro) stop("Salida del filtro no admisible (varianzas o probabilidades)", call. = FALSE)
  sig <- as.numeric(MSGARCH::Volatility(sp, par = par, data = y))
  if (length(sig) != n || !all(is.finite(sig)) || !any(sig > 0))
    stop("Volatilidad filtrada no utilizable", call. = FALSE)
  propia <- sqrt(rowSums(pred[1:n, , drop = FALSE] * h))
  brecha_vol <- max(abs(sig - propia)) / max(1, max(sig))
  avisos <- character(0)
  if (!is.finite(brecha_vol) || brecha_vol > 1e-6)
    avisos <- c(avisos, sprintf("Volatility no coincide con la mezcla predictiva (brecha relativa %.2e)", brecha_vol))
  pit <- tryCatch(as.numeric(MSGARCH::PIT(sp, par = par, data = y, do.its = TRUE, do.norm = FALSE)),
                  error = function(e) rep(NA_real_, n))
  if (length(pit) != n || !all(is.finite(pit)) || min(pit) < 0 || max(pit) > 1) {
    avisos <- c(avisos, "PIT no utilizable"); pit <- rep(NA_real_, n)
  }
  hnext <- sum(pred[n + 1, ] * hp[n + 1, ])
  if (!is.finite(hnext) || hnext <= 0) { avisos <- c(avisos, "Pronóstico de un paso no finito"); hnext <- NA_real_ }
  occ <- colMeans(smooth)
  v <- colSums(smooth * h) / colSums(smooth)
  ord <- order(v, na.last = TRUE); empate <- FALSE
  if (K > 1) {
    i <- 1L
    while (i <= K) {
      j <- i
      while (j < K && is.finite(v[ord[i]]) && is.finite(v[ord[j + 1]]) && v[ord[j + 1]] <= 1.05 * v[ord[i]]) j <- j + 1L
      if (j > i) { empate <- TRUE; g <- ord[i:j]; ord[i:j] <- g[order(par[paste0("alpha0_", g)], g)] }
      i <- j + 1L
    }
  }
  po <- permutar_estados(par, P, ord, K)
  Pord <- P[ord, ord, drop = FALSE]
  vit <- tryCatch(match(as.integer(st$Viterbi[, 1]), ord), error = function(e) rep(NA_integer_, n))
  list(par = po, par_native = par, order = ord, transition = Pord,
       sigma = sig, variance = sig^2, pit = pit, z = y / sig,
       h_state = h[, ord, drop = FALSE], pred = pred[1:n, ord, drop = FALSE],
       filtered = filt[, ord, drop = FALSE], smoothed = smooth[, ord, drop = FALSE],
       viterbi = vit, h_next = hnext, h_next_state = hp[n + 1, ord], prob_next = pred[n + 1, ord],
       occupancy = occ[ord], state_variance = v[ord], tie = empate,
       lambda2 = lambda2_cadena(Pord),
       duracion = { d <- diag(Pord); ifelse(d < 1, 1 / (1 - d), Inf) },
       brecha_volatilidad = brecha_vol, avisos = avisos, moments = momentos_ms(po, Pord))
}

especificacion_ms <- function(K, dist) MSGARCH::CreateSpec(
  variance.spec = list(model = rep("sGARCH", K)),
  distribution.spec = list(distribution = rep(dist, K)),
  switch.spec = list(do.mix = FALSE))

# Arranque informado por los segmentos de varianza (o perturbado si jitter)
arranque_ms <- function(sp, y, seg, semilla, jitter = FALSE) {
  set.seed(semilla); K <- sp$K; p <- sp$par0
  vv <- sort(seg$variances); if (!length(vv) || any(!is.finite(vv))) vv <- stats::var(y)
  v <- as.numeric(stats::quantile(vv, probs = seq(.1, .9, length.out = K), names = FALSE))
  if (length(vv) == 1 && K > 1) v <- vv * seq(.5, 1.5, length.out = K)
  for (k in 1:K) {
    a <- .07; b <- .88
    if (jitter) { a <- stats::runif(1, .035, .12); b <- stats::runif(1, .73, .93 - a) }
    p[paste0("alpha0_", k)] <- max(v[k] * (1 - a - b), 1e-6)
    p[paste0("alpha1_", k)] <- a; p[paste0("beta_", k)] <- b
    p[paste0("nu_", k)] <- if (jitter) stats::runif(1, 5, 15) else 8
    if (paste0("xi_", k) %in% names(p)) p[paste0("xi_", k)] <- if (jitter) stats::runif(1, .8, 1.25) else 1
  }
  if (K > 1) {
    stay <- if (jitter) stats::runif(1, .85, .98) else .95
    for (i in 1:K) for (j in 1:(K - 1)) p[paste0("P_", i, "_", j)] <- if (i == j) stay else (1 - stay) / (K - 1)
  }
  stats::setNames(pmin(pmax(p, sp$lower + 1e-7), sp$upper - 1e-7), sp$label)
}

# GPH sobre |y - media|, con m = floor(T^a)
gph_absolutos <- function(y, potencias = c(.5, .6, .7)) {
  x <- abs(y - mean(y)); x <- x - mean(x); n <- length(x)
  per <- Mod(stats::fft(x))^2 / (2 * pi * n)
  sapply(potencias, function(a) {
    m <- min(floor(n^a), floor((n - 1) / 2)); j <- 1:m
    fit <- stats::lm(log(pmax(per[j + 1], .Machine$double.xmin)) ~ log(4 * sin(pi * j / n)^2))
    unname(-stats::coef(fit)[2])
  })
}

# Segmentación de Bai y Perron sobre |y| (h = 0.15, BIC, máximo cinco cortes),
# solo para informar los arranques
segmentos_varianza <- function(y) {
  x <- abs(y)
  fit <- strucchange::breakpoints(x ~ 1, h = .15, breaks = 5)
  nb <- which.min(stats::BIC(fit)) - 1L
  cortes <- if (nb > 0) strucchange::breakpoints(fit, breaks = nb)$breakpoints else integer()
  grupo <- findInterval(seq_along(x) - 1, c(0, cortes))
  list(breaks = cortes, variances = as.numeric(tapply(y, grupo, stats::var)),
       means = as.numeric(tapply(y, grupo, mean)))
}

# Un arranque: FitML con BFGS (o Nelder-Mead seguido de BFGS) y el código de
# convergencia real del optimizador, que FitML no expone en su salida
ajustar_arranque_ms <- function(y, K, dist, inicio, metodo, seg, semilla, ctl) {
  set.seed(semilla)
  sp <- especificacion_ms(K, dist)
  p0 <- if (identical(inicio, "automatico")) NULL else arranque_ms(sp, y, seg, semilla, identical(inicio, "perturbado"))
  registro <- NULL
  optfun <- function(vPw, f_nll, spec, data, do.plm) {
    k <- 0L
    objetivo <- function(v, spec, data, do.plm) {
      val <- tryCatch({
        z <- f_nll(v, spec = spec, data = data, do.plm = do.plm)
        if (length(z) == 1L && is.finite(z)) z else 1e10
      }, error = function(e) 1e10)
      k <<- k + 1L
      val
    }
    ctrl_bfgs <- list(maxit = ctl$maxit_bfgs, reltol = ctl$reltol, ndeps = rep(ctl$ndeps, length(vPw)))
    if (identical(metodo, "NM-BFGS")) {
      op0 <- stats::optim(vPw, objetivo, spec = spec, data = data, do.plm = do.plm, method = "Nelder-Mead",
                          control = list(maxit = ctl$maxit_nm, reltol = ctl$reltol))
      op <- stats::optim(op0$par, objetivo, spec = spec, data = data, do.plm = do.plm,
                         method = "BFGS", control = ctrl_bfgs)
      op$counts <- op$counts + op0$counts
    } else {
      op <- stats::optim(vPw, objetivo, spec = spec, data = data, do.plm = do.plm,
                         method = "BFGS", control = ctrl_bfgs)
    }
    registro <<- list(convergence = op$convergence, message = if (is.null(op$message)) "" else op$message,
                      evaluaciones = k)
    op
  }
  fit <- MSGARCH::FitML(sp, y, ctr = list(par0 = p0, do.plm = TRUE, do.se = FALSE, OptimFUN = optfun))
  if (!is.finite(fit$loglik) || fit$loglik <= -1e9)
    stop("La optimización no encontró un valor finito de la verosimilitud", call. = FALSE)
  list(loglik = as.numeric(fit$loglik), convergence = registro$convergence, message = registro$message,
       evaluaciones = registro$evaluaciones, extract = extraer_ms(fit$par, y, K, dist))
}

# Errores estándar condicionales a la media preestimada: hessiano numérico en
# la escala de trabajo de MSGARCH y método delta hacia la escala natural
inferencia_ms <- function(par, y, K, dist) {
  sp <- especificacion_ms(K, dist)
  unmap <- utils::getFromNamespace("f_unmapPar", "MSGARCH")
  map <- utils::getFromNamespace("f_mapPar", "MSGARCH")
  nll <- utils::getFromNamespace("f_nll", "MSGARCH")
  u <- unmap(par, sp, TRUE)
  f <- function(x) nll(stats::setNames(x, names(u)), spec = sp, data = y, do.plm = TRUE)
  H <- stats::optimHess(u, f)
  ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  bueno <- all(is.finite(ev)) && min(ev) > 1e-7 && max(ev) / min(ev) < 1e10
  J <- numDeriv::jacobian(function(x) as.numeric(map(stats::setNames(x, names(u)), sp, TRUE)), u)
  V <- if (bueno) J %*% solve(H, t(J)) else matrix(NA_real_, length(par), length(par))
  se <- sqrt(pmax(diag(V), 0)); names(se) <- names(par)
  list(se = se, covariance = V, hessian_eigen = ev, hessian_ok = bueno)
}

# Estimación completa de una especificación: arranques fijados de antemano
# (informado, automático y perturbados; una cuarta parte con Nelder-Mead como
# preacondicionador), clasificación A, B o F y errores estándar del ganador.
ajustar_ms <- function(y, fechas, serie, id, seg, ctl, series) {
  K <- ESTADOS_MS[[id]]; dist <- if (id == "C01") "std" else "sstd"
  ns <- as.integer(ctl$arranques[[paste0("k", K)]])
  n_nm <- if (ns >= 2L) max(1L, ns %/% 4L) else 0L
  metodos <- c(rep("BFGS", max(1L, ns - n_nm)), rep("NM-BFGS", n_nm))[seq_len(ns)]
  arranques <- c("informado", "automatico", rep("perturbado", max(0L, ns - 2L)))[seq_len(ns)]
  intentos <- list(); candidatos <- list(); t0 <- proc.time()[["elapsed"]]
  for (j in seq_len(ns)) {
    semilla <- ctl$semilla + match(serie, series) * 10000L +
      sum(utils::head(utf8ToInt(ID_SEMILLA_MS[[id]]), 6)) * 100L + j
    t1 <- proc.time()[["elapsed"]]
    z <- tryCatch(list(ok = TRUE, value = ajustar_arranque_ms(y, K, dist, arranques[j], metodos[j], seg, semilla, ctl)),
                  error = function(e) list(ok = FALSE, error = conditionMessage(e)))
    bueno <- isTRUE(z$ok) && isTRUE(z$value$convergence == 0) && is.finite(z$value$loglik)
    intentos[[j]] <- data.frame(
      Serie = serie, ID = id, Inicio = j, Metodo = metodos[j], Arranque = arranques[j], Semilla = semilla,
      Segundos = round(proc.time()[["elapsed"]] - t1, 1),
      Convergencia = if (isTRUE(z$ok)) z$value$convergence else NA_integer_,
      Util = bueno, LogLik = if (isTRUE(z$ok)) z$value$loglik else NA_real_,
      Mensaje = if (isTRUE(z$ok)) z$value$message else z$error)
    if (bueno) candidatos[[as.character(j)]] <- z$value
  }
  base <- list(serie = serie, id = id, K = K, dist = dist, dates = fechas, y = y,
               attempts = do.call(rbind, intentos), usable = FALSE, class = "F")
  if (!length(candidatos)) {
    base$reason <- "Ningún arranque admisible con código de convergencia cero"
    base$seconds <- proc.time()[["elapsed"]] - t0
    return(base)
  }
  ll <- vapply(candidatos, function(x) x$loglik, numeric(1))
  gana <- which.max(ll); mejor <- candidatos[[gana]]
  estable <- sum(abs(ll - max(ll)) < ctl$tolerancia_loglik) >= 2
  if (estable) {
    cerca <- candidatos[abs(ll - max(ll)) < ctl$tolerancia_loglik]
    estable <- sum(vapply(cerca, function(x)
      sqrt(mean(((x$extract$sigma - mejor$extract$sigma) / mejor$extract$sigma)^2)) < ctl$tolerancia_sigma,
      logical(1))) >= 2
  }
  inf <- tryCatch(inferencia_ms(mejor$extract$par, y, K, dist), error = function(e) NULL)
  x <- mejor$extract
  frontera <- any(x$par[grepl("^alpha1_", names(x$par))] + x$par[grepl("^beta_", names(x$par))] > .995) ||
    any(x$transition < 1e-5) || any(x$par[grepl("^nu_", names(x$par))] < 2.1)
  banderas <- c(
    if (!estable) "Óptimo no replicado",
    if (isTRUE(x$tie)) "Estados próximos (menos de 5 por ciento)",
    if (any(x$occupancy < .01)) "Ocupación suavizada menor de 1 por ciento",
    if (frontera) "Parámetro cercano a frontera",
    if (is.null(inf) || !isTRUE(inf$hessian_ok)) "Hessiano o errores estándar no regulares",
    if (!is.finite(x$moments$rho) || x$moments$rho >= 1 - 1e-8) "Segundo momento conjunto no certificado",
    if (K > 1L && is.finite(x$lambda2) && x$lambda2 < ctl$lambda_minima)
      sprintf("Cadena poco persistente o alternante (lambda2 = %.3f)", x$lambda2),
    if (K > 1L && any(is.finite(x$duracion)) && min(x$duracion) < ctl$duracion_minima)
      sprintf("Duración esperada mínima de %.1f observaciones", min(x$duracion)),
    x$avisos)
  base$usable <- TRUE
  base$class <- if (length(banderas)) "B" else "A"
  base$reason <- paste(banderas, collapse = "; ")
  base$best_start <- as.integer(names(candidatos)[gana])
  base$loglik <- max(ll); base$stable <- estable; base$ll_range <- diff(range(ll))
  base$extract <- x; base$inference <- inf
  base$seconds <- proc.time()[["elapsed"]] - t0
  base
}

# Diagnósticos de residuos de la etapa. El término de tamaño de Engle y Ng usa
# el residuo crudo rezagado, no el estandarizado.
diagnosticos_ms <- function(z, eps, rezagos = c(5L, 10L, 20L)) {
  ok <- is.finite(z) & is.finite(eps); z <- z[ok]; eps <- eps[ok]; n <- length(z)
  if (n < 60L) return(NULL)
  filas <- lapply(rezagos, function(L) {
    m <- stats::embed(z^2, L + 1); f <- stats::lm(m[, 1] ~ m[, -1]); lmv <- nrow(m) * summary(f)$r.squared
    ln <- sum(vapply(1:L, function(j) {
      a <- z[(j + 1):n] * z[1:(n - j)]; length(a) * mean(a)^2 / mean(a^2) }, numeric(1)))
    lb <- stats::Box.test(z^2, lag = L, type = "Ljung-Box")
    data.frame(Rezago = L, ARCH_LM = lmv, p_ARCH = stats::pchisq(lmv, L, lower.tail = FALSE),
               Q2 = unname(lb$statistic), p_Q2 = lb$p.value,
               LNS = ln, p_LNS = stats::pchisq(ln, L, lower.tail = FALSE))
  })
  rez <- eps[-n]; neg <- as.numeric(rez < 0); Y <- z[-1]^2
  f <- stats::lm(Y ~ neg + I(neg * rez) + I((1 - neg) * rez))
  b <- stats::coef(f)[-1]; V <- stats::vcov(f)[-1, -1, drop = FALSE]
  w <- tryCatch(as.numeric(crossprod(b, solve(V, b))), error = function(e) NA_real_)
  list(portmanteau = do.call(rbind, filas),
       engle = data.frame(Signo = b[1], Negativo = b[2], Positivo = b[3], Conjunto = w,
                          p_conjunto = stats::pchisq(w, 3, lower.tail = FALSE), row.names = NULL))
}

# Réplicas del estimador GPH bajo el modelo ajustado, sin reestimar MSGARCH.
# La matriz draw de MSGARCH 2.51 tiene dimensión nahead x nsim.
simular_gph_ms <- function(par, K, dist, n, B, semilla) {
  sim <- stats::simulate(especificacion_ms(K, dist), par = par, nahead = n, nsim = B, nburn = 1000, seed = semilla)
  draw <- matrix(as.numeric(sim$draw), nrow = n, ncol = B)
  t(vapply(seq_len(B), function(i) gph_absolutos(draw[, i]), numeric(3)))
}
