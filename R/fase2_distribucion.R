# =============================================================================
# Fase 2 | Etapa 2.1. Falsificación distribucional acotada (H2.8)
#
# Conserva las dinámicas canónicas de la Fase 1 (FIAPARCH para MXN/USD y
# MXN/JPY, FIEGARCH para MXN/EUR y MXN/GBP) y solo sustituye la distribución
# estandarizada de las innovaciones: REF es la t sesgada (sstd) reestimada con
# el mismo motor, P01 la Laplace promedio sesgada (sald) y P02 el error
# generalizado sesgado (sged). Densidad, distribución, cuantil y déficit
# esperado siguen la parametrización de Fernández y Steel de fEGarch,
# estandarizada a media cero y varianza uno.
# =============================================================================

acotar_unidad <- function(x, eps = 1e-10) pmin(pmax(x, eps), 1 - eps)

coef_ald <- function(P) {
  P <- as.integer(round(P))
  cc <- rep(1, P + 1L)
  if (P >= 2L) for (j in seq_len(P - 1L)) cc[j + 2L] <- 2 * (P - j) / ((j + 1) * (2 * P - j)) * cc[j + 1L]
  cc
}

# Primer momento absoluto de la distribución simétrica estandarizada
m1_base <- function(dist, shape) {
  if (dist == "sstd") {
    nu <- shape
    return(2 * sqrt(nu - 2) * gamma((nu + 1) / 2) / ((nu - 1) * sqrt(pi) * gamma(nu / 2)))
  }
  if (dist == "sged") return(gamma(2 / shape) / sqrt(gamma(1 / shape) * gamma(3 / shape)))
  if (dist == "sald") {
    P <- as.integer(round(shape)); a <- sqrt(2 * (P + 1)); K <- 2^(-2 * P) * choose(2 * P, P)
    return(K / a * sum(coef_ald(P) * gamma(0:P + 2)))
  }
  stop("Distribución no reconocida.", call. = FALSE)
}

pdf_base <- function(x, dist, shape) {
  if (dist == "sstd") {
    s <- sqrt(shape / (shape - 2))
    return(stats::dt(x * s, df = shape) * s)
  }
  if (dist == "sged") {
    a <- sqrt(gamma(1 / shape) / gamma(3 / shape))
    return(shape / (2 * a * gamma(1 / shape)) * exp(-(abs(x) / a)^shape))
  }
  if (dist == "sald") {
    P <- as.integer(round(shape)); a <- sqrt(2 * (P + 1)); K <- 2^(-2 * P) * choose(2 * P, P)
    cc <- coef_ald(P); ax <- a * abs(x)
    pol <- vapply(ax, function(v) sum(cc * v^(0:P)), numeric(1))
    return(a * K / 2 * exp(-ax) * pol)
  }
  stop("Distribución no reconocida.", call. = FALSE)
}

cdf_base <- function(x, dist, shape) {
  if (dist == "sstd") return(stats::pt(x * sqrt(shape / (shape - 2)), df = shape))
  if (dist == "sged") {
    a <- sqrt(gamma(1 / shape) / gamma(3 / shape)); v <- (abs(x) / a)^shape
    return(0.5 + sign(x) * 0.5 * stats::pgamma(v, shape = 1 / shape))
  }
  if (dist == "sald") {
    P <- as.integer(round(shape)); a <- sqrt(2 * (P + 1)); K <- 2^(-2 * P) * choose(2 * P, P)
    cc <- coef_ald(P); j <- 0:P; ax <- a * abs(x)
    area <- vapply(ax, function(v) K / 2 * sum(cc * gamma(j + 1) * stats::pgamma(v, shape = j + 1)), numeric(1))
    return(0.5 + sign(x) * area)
  }
  stop("Distribución no reconocida.", call. = FALSE)
}

momentos_fs <- function(dist, shape, skew) {
  M1 <- m1_base(dist, shape)
  c(media = M1 * (skew - 1 / skew), sd = sqrt((1 - M1^2) * (skew^2 + skew^(-2)) + 2 * M1^2 - 1))
}

pdf_std <- function(x, dist, shape, skew) {
  mo <- momentos_fs(dist, shape, skew)
  raw <- x * mo[["sd"]] + mo[["media"]]
  cte <- 2 / (skew + 1 / skew)
  dens <- ifelse(raw <= 0, cte * pdf_base(skew * raw, dist, shape), cte * pdf_base(raw / skew, dist, shape))
  as.numeric(mo[["sd"]] * dens)
}

cdf_std <- function(x, dist, shape, skew) {
  mo <- momentos_fs(dist, shape, skew)
  raw <- x * mo[["sd"]] + mo[["media"]]
  den <- skew + 1 / skew
  out <- ifelse(raw <= 0, 2 / den / skew * cdf_base(skew * raw, dist, shape),
                (1 / skew) / den + 2 * skew / den * (cdf_base(raw / skew, dist, shape) - 0.5))
  acotar_unidad(as.numeric(out))
}

q_std <- function(p, dist, shape, skew) {
  vapply(p, function(pp) stats::uniroot(function(x) cdf_std(x, dist, shape, skew) - pp, interval = c(-12, 12),
                                        extendInt = "yes", tol = 1e-10)$root, numeric(1))
}

es_inferior_std <- function(alpha, dist, shape, skew) {
  q <- q_std(alpha, dist, shape, skew)
  stats::integrate(function(x) x * pdf_std(x, dist, shape, skew), lower = -Inf, upper = q,
                   subdivisions = 500L, rel.tol = 1e-8, stop.on.error = TRUE)$value / alpha
}

forma_nombre <- function(dist) switch(dist, sstd = "df", sged = "shape", sald = "P",
                                      stop("Distribución no reconocida.", call. = FALSE))

# Medidas predictivas en la orientación de pérdida (rendimiento positivo =
# depreciación del peso; el motor recibe la serie negada)
medidas_predictivas <- function(r, mu, sigma, dist, shape, skew) {
  eta <- -(r - mu) / sigma
  salida <- data.frame(r = r, mu = mu, sigma = sigma, eta = eta,
                       PIT = acotar_unidad(1 - cdf_std(eta, dist, shape, skew)),
                       log_dens = log(pmax(pdf_std(eta, dist, shape, skew), .Machine$double.xmin)) - log(sigma))
  for (a in c(0.005, 0.01)) {
    et <- if (a == 0.005) "005" else "01"
    salida[[paste0("VaR_sup_", et)]] <- mu - sigma * q_std(a, dist, shape, skew)
    salida[[paste0("VaR_inf_", et)]] <- mu - sigma * q_std(1 - a, dist, shape, skew)
  }
  salida$ES_sup_01 <- mu - sigma * es_inferior_std(0.01, dist, shape, skew)
  salida
}

# Masa, momentos, error del cuantil y coherencia del ES de la densidad ajustada
verificar_distribucion <- function(dist, shape, skew) {
  f <- function(x) pdf_std(x, dist, shape, skew)
  integra <- function(g) tryCatch(stats::integrate(g, -Inf, Inf, subdivisions = 2000L, rel.tol = 1e-10)$value,
                                  error = function(e) NA_real_)
  p <- c(0.005, 0.01, 0.99, 0.995)
  es_densidad <- es_inferior_std(0.01, dist, shape, skew)
  es_cuantil <- tryCatch(stats::integrate(function(u) q_std(u, dist, shape, skew), 1e-9, 0.01,
                                          subdivisions = 200L, rel.tol = 1e-7)$value / 0.01,
                         error = function(e) NA_real_)
  c(Masa = integra(f), Media = integra(function(x) x * f(x)), Varianza = integra(function(x) x^2 * f(x)),
    Error_cuantil = max(abs(cdf_std(q_std(p, dist, shape, skew), dist, shape, skew) - p)),
    ES_densidad = es_densidad, ES_cuantil = es_cuantil)
}

# --- Estimación ------------------------------------------------------------------------

# Arranque cálido: los parámetros del bloque previo, llevados a la escala con
# que fEGarch estandariza internamente la muestra de entrenamiento
convertir_inicio_e21 <- function(inicio, y_ent, especificacion, dist) {
  req <- c("mu", if (especificacion == "E14") c("omega", "delta") else "omega_sig")
  if (is.null(inicio) || !is.numeric(inicio) || !all(req %in% names(inicio)) || any(!is.finite(inicio))) return(NULL)
  if (dist == "sald") inicio <- inicio[names(inicio) != "P"]
  escala <- stats::sd(y_ent)
  if (!is.finite(escala) || escala <= 0) return(NULL)
  inicio["mu"] <- inicio["mu"] / escala
  if (especificacion == "E14") inicio["omega"] <- inicio["omega"] / escala^inicio["delta"]
  if (especificacion == "E15") inicio["omega_sig"] <- inicio["omega_sig"] - 2 * log(escala)
  inicio
}

aviso_convergencia <- function(avisos)
  any(grepl("convergence failed|failed to converge|non[.-]convergence", avisos, ignore.case = TRUE))

# Ajuste con la cadena de intentos de la tesis: arranque cálido (si existe),
# frío y frío con control ampliado; se conserva el primero que converge o, si
# ninguno, el de mayor verosimilitud.
ajustar_fegarch_e21 <- function(r, especificacion, dist, ajuste, n_test = 0L, inicio = NULL) {
  n_test <- as.integer(n_test)
  centro <- mean(utils::head(r, length(r) - n_test))
  y <- -(r - centro)
  llamar <- function(start, control) {
    if (especificacion == "E14") {
      fEGarch::fiaparch(rt = y, cond_dist = dist, orders = c(1, 1), drange = ajuste$drange_E14, n_test = n_test,
                        start_pars = start, parallel = FALSE, Prange = ajuste$Prange, skip_vcov = TRUE,
                        control = control)
    } else {
      esp <- fEGarch::fiegarch_spec(orders = c(1, 1), cond_dist = dist)
      fEGarch::fEGarch(spec = esp, rt = y, drange = ajuste$drange_E15, n_test = n_test, start_pars = start,
                       parallel = FALSE, Prange = ajuste$Prange, skip_vcov = TRUE, control = control)
    }
  }
  inicio_conv <- convertir_inicio_e21(inicio, utils::head(y, length(y) - n_test), especificacion, dist)
  plan <- list()
  if (!is.null(inicio_conv)) plan[[length(plan) + 1L]] <- list(etiqueta = "calido", start = inicio_conv, control = list())
  plan[[length(plan) + 1L]] <- list(etiqueta = "frio", start = NULL, control = list())
  plan[[length(plan) + 1L]] <- list(etiqueta = "frio_control_ampliado", start = NULL, control = ajuste$control_ampliado)
  registro <- list(); candidatos <- list()
  for (i in seq_along(plan)) {
    t0 <- proc.time()[["elapsed"]]
    z <- capturar(llamar(plan[[i]]$start, plan[[i]]$control))
    mala <- z$ok && aviso_convergencia(z$avisos)
    registro[[i]] <- data.frame(Intento = plan[[i]]$etiqueta, Error = !z$ok, No_convergencia = mala,
                                Segundos = round(proc.time()[["elapsed"]] - t0, 2))
    if (z$ok) {
      candidatos[[length(candidatos) + 1L]] <- list(fit = z$valor, etiqueta = plan[[i]]$etiqueta, convergencia = !mala)
      if (!mala) break
    }
  }
  registro <- do.call(rbind, registro)
  if (!length(candidatos)) return(list(fit = NULL, centro = centro, convergencia = FALSE, intento = NA_character_,
                                       registro = registro))
  conv <- vapply(candidatos, function(cc) isTRUE(cc$convergencia), logical(1))
  elegido <- if (any(conv)) candidatos[[which(conv)[1L]]] else
    candidatos[[which.max(vapply(candidatos, function(cc) as.numeric(cc$fit@llhood), numeric(1)))]]
  if (n_test > 0L) elegido$fit@test_obs <- as.numeric(utils::tail(y, n_test))
  list(fit = elegido$fit, centro = centro, convergencia = elegido$convergencia, intento = elegido$etiqueta,
       registro = registro)
}

# Ajuste de muestra completa de una serie y distribución, con caché
tarea_e21_completa <- function(tarea) {
  archivo <- file.path(tarea$dir, "completo.rds")
  previo <- if (file.exists(archivo)) readRDS(archivo) else NULL
  if (is.list(previo) && identical(as.numeric(previo$Fecha), as.numeric(tarea$Fecha)) &&
      identical(previo$r, tarea$r)) return(invisible(archivo))
  aj <- ajustar_fegarch_e21(tarea$r, tarea$especificacion, tarea$dist, tarea$ajuste)
  n <- length(tarea$r)
  item <- list(Fecha = tarea$Fecha, r = tarea$r, convergencia = aj$convergencia, intento = aj$intento,
               registro = aj$registro, mu = rep(NA_real_, n), sigma = rep(NA_real_, n), parametros = NULL,
               llhood = NA_real_, bic = NA_real_, error = TRUE)
  if (!is.null(aj$fit)) {
    sigma <- as.numeric(aj$fit@sigt); cmean <- as.numeric(aj$fit@cmeans)
    ok <- length(sigma) == n && length(cmean) == n && all(is.finite(sigma)) && all(sigma > 0)
    if (ok) { item$mu <- aj$centro - cmean; item$sigma <- sigma }
    item$parametros <- aj$fit@pars; item$llhood <- as.numeric(aj$fit@llhood)
    item$bic <- as.numeric(aj$fit@inf_criteria[["bic"]]); item$error <- !ok
  }
  guardar_rds_seguro(item, archivo)
}

# Bloques fuera de muestra en orden, con arranque cálido desde el bloque previo
# convergido; cada bloque se guarda al terminar
tarea_e21_oos <- function(tarea) {
  anterior <- NULL
  for (b in seq_len(max(tarea$cal$Bloque))) {
    archivo <- file.path(tarea$dir, sprintf("bloque_%03d.rds", b))
    fechas_b <- tarea$cal$Fecha[tarea$cal$Bloque == b]
    k <- length(fechas_b)
    r_hasta <- tarea$r[tarea$Fecha <= max(fechas_b)]
    r_b <- utils::tail(r_hasta, k)
    previo <- if (file.exists(archivo)) readRDS(archivo) else NULL
    if (is.list(previo) && identical(as.numeric(previo$Fecha), as.numeric(fechas_b)) && identical(previo$r, r_b)) {
      if (isTRUE(previo$convergencia) && !isTRUE(previo$error)) anterior <- previo$parametros
      next
    }
    aj <- ajustar_fegarch_e21(r_hasta, tarea$especificacion, tarea$dist, tarea$ajuste, n_test = k, inicio = anterior)
    item <- list(bloque = b, Fecha = fechas_b, r = r_b, convergencia = aj$convergencia, intento = aj$intento,
                 registro = aj$registro, mu = rep(NA_real_, k), sigma = rep(NA_real_, k), parametros = NULL, error = TRUE)
    if (!is.null(aj$fit)) {
      item$parametros <- aj$fit@pars
      pr <- tryCatch(fEGarch::predict_roll(aj$fit, step_size = 1, refit_after = NULL, parallel = FALSE),
                     error = function(e) NULL)
      if (!is.null(pr)) {
        sg <- utils::tail(as.numeric(pr@sigt), k); cm <- utils::tail(as.numeric(pr@cmeans), k)
        if (length(sg) == k && length(cm) == k && all(is.finite(sg)) && all(sg > 0) && all(is.finite(cm))) {
          item$mu <- aj$centro - cm; item$sigma <- sg; item$error <- FALSE
        }
      }
    }
    guardar_rds_seguro(item, archivo)
    if (isTRUE(item$convergencia) && !item$error) anterior <- item$parametros
  }
  invisible(tarea$dir)
}

ejecutar_tarea_e21 <- function(tarea) {
  dir.create(tarea$dir, recursive = TRUE, showWarnings = FALSE)
  tryCatch({
    if (identical(tarea$tipo, "completo")) tarea_e21_completa(tarea) else tarea_e21_oos(tarea)
    NA_character_
  }, error = function(e) conditionMessage(e))
}

# --- Contrastes ------------------------------------------------------------------------

lr_binomial <- function(x, alpha) {
  x <- as.integer(x); n <- length(x); k <- sum(x); phat <- k / n
  LR <- max(0, -2 * (stats::dbinom(k, n, alpha, log = TRUE) - stats::dbinom(k, n, phat, log = TRUE)))
  list(Tasa = phat, LR = LR, p = stats::pchisq(LR, 1, lower.tail = FALSE))
}

# Independencia de Christoffersen con la verosimilitud de Bernoulli de la cadena de Markov
lr_independencia <- function(x) {
  x <- as.integer(x)
  if (length(x) < 2L) return(list(LR = NA_real_, p = NA_real_, n11 = NA_integer_))
  a <- utils::head(x, -1L); b <- utils::tail(x, -1L)
  n00 <- sum(a == 0 & b == 0); n01 <- sum(a == 0 & b == 1); n10 <- sum(a == 1 & b == 0); n11 <- sum(a == 1 & b == 1)
  logbern <- function(k, n, p) {
    if (n == 0) return(0)
    (if (k > 0) k * log(p) else 0) + (if (n - k > 0) (n - k) * log(1 - p) else 0)
  }
  p0 <- if (n00 + n01) n01 / (n00 + n01) else 0
  p1 <- if (n10 + n11) n11 / (n10 + n11) else 0
  p <- (n01 + n11) / (n00 + n01 + n10 + n11)
  LR <- max(0, -2 * (logbern(n01 + n11, n00 + n01 + n10 + n11, p) - logbern(n01, n00 + n01, p0) - logbern(n11, n10 + n11, p1)))
  list(LR = LR, p = stats::pchisq(LR, 1, lower.tail = FALSE), n11 = n11)
}

cc_test <- function(x, alpha) {
  uc <- lr_binomial(x, alpha); ind <- lr_independencia(x); LR <- uc$LR + ind$LR
  list(Tasa = uc$Tasa, LRuc = uc$LR, LRind = ind$LR, LRcc = LR, p = stats::pchisq(LR, 2, lower.tail = FALSE))
}

berkowitz_lr3 <- function(u) {
  z <- stats::qnorm(acotar_unidad(u)); y <- utils::tail(z, -1L); x <- utils::head(z, -1L)
  ajuste <- stats::lm(y ~ x)
  e <- stats::residuals(ajuste); s2 <- mean(e^2)
  LR <- max(0, -2 * (sum(stats::dnorm(y, log = TRUE)) - sum(stats::dnorm(e, sd = sqrt(s2), log = TRUE))))
  list(LR = LR, p = stats::pchisq(LR, 3, lower.tail = FALSE), Media = unname(stats::coef(ajuste)[1]),
       Rho = unname(stats::coef(ajuste)[2]), Varianza = s2)
}

# Varianza de largo plazo de la media (Newey y West con núcleo de Bartlett)
nw_var_media <- function(x, L) {
  x <- x[is.finite(x)]; n <- length(x); xc <- x - mean(x)
  v <- sum(xc * xc) / n
  for (l in seq_len(min(L, n - 1L))) v <- v + 2 * (1 - l / (L + 1)) * sum(xc[(l + 1L):n] * xc[1L:(n - l)]) / n
  max(v / n, .Machine$double.eps)
}
