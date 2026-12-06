# =============================================================================
# Fase 1. Diagnósticos de residuos y medidas derivadas de los modelos
# =============================================================================

# ARCH-LM sobre los residuos estandarizados (n R2 de la regresión auxiliar).
# 'gl_ajustado' descuenta los parámetros estimados de la dinámica de varianza.
arch_lm <- function(z, rezago, fitdf = 0L) {
  z <- as.numeric(z[is.finite(z)]); rezago <- as.integer(rezago)
  gl_aj <- max(1L, rezago - as.integer(fitdf))
  e <- stats::embed(z^2, rezago + 1L)
  y <- e[, 1]; X <- cbind(1, e[, -1, drop = FALSE])
  reg <- stats::lm.fit(X, y)
  r2 <- min(1, max(0, 1 - sum(reg$residuals^2) / sum((y - mean(y))^2)))
  est <- nrow(e) * r2
  data.frame(Prueba = "ARCH-LM", Rezago = rezago, Estadistico = est,
             p_valor = stats::pchisq(est, df = rezago, lower.tail = FALSE),
             p_ajustado = stats::pchisq(est, df = gl_aj, lower.tail = FALSE))
}

# Portmanteau robusto de Lobato, Nankervis y Savin (2001) sobre los residuos
portmanteau_lns <- function(z, rezago) {
  x <- as.numeric(z[is.finite(z)]); x <- x - mean(x); n <- length(x)
  comp <- vapply(seq_len(rezago), function(j) {
    pr <- x[(j + 1L):n] * x[1L:(n - j)]
    mean(pr)^2 / mean(pr^2)
  }, numeric(1))
  est <- n * sum(comp)
  data.frame(Prueba = "LNS Q*", Rezago = as.integer(rezago), Estadistico = est,
             p_valor = stats::pchisq(est, df = rezago, lower.tail = FALSE), p_ajustado = NA_real_)
}

# Portmanteau ponderado de Fisher y Gallagher (2012) sobre los residuos al
# cuadrado, con nula gamma que descuenta los parámetros de la varianza. La
# aproximación gamma solo existe si D > 0, es decir, si el rezago supera unas
# tres veces el número de parámetros de la varianza; si no, el contraste queda
# vacío (NA), como en la tesis.
box_ponderado_fg <- function(z, rezago, fitdf) {
  x <- as.numeric(z[is.finite(z)])^2; n <- length(x)
  m <- as.integer(rezago); k <- as.integer(fitdf)
  fila <- data.frame(Prueba = "Box ponderado FG", Rezago = m, Estadistico = NA_real_,
                     p_valor = NA_real_, p_ajustado = NA_real_)
  D <- 2 * m^2 + 3 * m + 1 - 6 * m * k
  if (n <= m + 10L || m <= k || D <= 0) return(fila)
  rho <- as.numeric(stats::acf(x, lag.max = m, plot = FALSE, demean = TRUE)$acf)[-1]
  if (any(!is.finite(rho))) return(fila)
  j <- seq_len(m)
  fila$Estadistico <- n * (n + 2) * sum((m - j + 1) / m * rho^2 / (n - j))
  fila$p_valor <- stats::pgamma(fila$Estadistico, shape = (3 / 4) * (m + 1)^2 * m / D,
                                scale = (2 / 3) * D / (m * (m + 1)), lower.tail = FALSE)
  fila
}

# Los tres contrastes en los rezagos 5, 10 y 20
diagnosticar_residuos <- function(z, fitdf, rezagos = c(5L, 10L, 20L)) {
  do.call(rbind, lapply(rezagos, function(k)
    rbind(arch_lm(z, k, fitdf), portmanteau_lns(z, k), box_ponderado_fg(z, k, fitdf))))
}

# Pearson ajustado de la bondad de ajuste de la distribución (rugarch::gof)
bondad_ajuste <- function(fit, grupos = c(20L, 30L, 40L, 50L)) {
  g <- as.matrix(rugarch::gof(fit, groups = grupos))
  data.frame(Grupos = as.integer(g[, 1]), Estadistico = as.numeric(g[, 2]), p_valor = as.numeric(g[, 3]))
}

# Contraste de sesgo de signo y de tamaño de Engle y Ng (1993). Las columnas se
# rotulan en la convención original del proyecto (tamaño positivo = depreciación):
# si el modelo se estimó sobre la serie negada se intercambian las de tamaño.
engle_ng <- function(z, eps, negada = FALSE) {
  z <- as.numeric(z); eps <- as.numeric(eps); n <- min(length(z), length(eps))
  z <- utils::tail(z, n); eps <- utils::tail(eps, n)
  menos <- as.numeric(eps < 0); mas <- 1 - menos
  d <- data.frame(y = z[2:n]^2, const = 1, zminus = menos[1:(n - 1L)],
                  czminus = menos[1:(n - 1L)] * eps[1:(n - 1L)],
                  czplus = mas[1:(n - 1L)] * eps[1:(n - 1L)])
  d <- d[stats::complete.cases(d), ]
  aux <- stats::lm(y ~ const + zminus + czminus + czplus - 1, data = d)
  sm <- summary(aux)$coefficients
  b <- stats::coef(aux)[c("zminus", "czminus", "czplus")]
  V <- stats::vcov(aux)[names(b), names(b)]
  wald <- as.numeric(crossprod(b, solve(V, b)))
  p_neg <- sm["czminus", "Pr(>|t|)"]; p_pos <- sm["czplus", "Pr(>|t|)"]
  data.frame(`p signo` = sm["zminus", "Pr(>|t|)"],
             `p tamaño positivo` = if (negada) p_neg else p_pos,
             `p tamaño negativo` = if (negada) p_pos else p_neg,
             Conjunto = wald, `p conjunto` = stats::pchisq(wald, 3L, lower.tail = FALSE),
             check.names = FALSE)
}

# Misma prueba con la implementación de rugarch (Etapas 1 y 2)
engle_ng_rugarch <- function(fit, negada = FALSE) {
  b <- rugarch::signbias(fit)
  pos <- if (negada) "Negative Sign Bias" else "Positive Sign Bias"
  neg <- if (negada) "Positive Sign Bias" else "Negative Sign Bias"
  data.frame(`p signo` = b["Sign Bias", "prob"], `p tamaño positivo` = b[pos, "prob"],
             `p tamaño negativo` = b[neg, "prob"], Conjunto = b["Joint Effect", "t-value"],
             `p conjunto` = b["Joint Effect", "prob"], check.names = FALSE)
}

# --- Curvas de impacto de noticias y asimetría en la varianza -------------------
esperado_abs_z <- function(skew, shape) {
  f <- function(u) abs(u) * rugarch::ddist("sstd", u, skew = skew, shape = shape)
  v <- try(stats::integrate(f, -Inf, Inf, rel.tol = 1e-6)$value, silent = TRUE)
  if (inherits(v, "try-error")) sqrt(2 / pi) else v
}

# Varianza del día siguiente como función del choque de hoy (convención del motor)
impacto_noticias <- function(cf, id, eps, s2) {
  cf <- as.list(cf)
  switch(id,
    E01 = cf$omega + cf$alpha1 * eps^2 + cf$beta1 * s2,
    E05 = cf$omega + (cf$alpha1 + cf$gamma1 * (eps < 0)) * eps^2 + cf$beta1 * s2,
    E06 = { zz <- eps / sqrt(s2); ez <- esperado_abs_z(cf$skew, cf$shape)
            exp(cf$omega + cf$alpha1 * zz + cf$gamma1 * (abs(zz) - ez) + cf$beta1 * log(s2)) },
    E07 = { d <- cf$delta
            (cf$omega + cf$alpha1 * (abs(eps) - cf$gamma1 * eps)^d + cf$beta1 * s2^(d / 2))^(2 / d) },
    stop("Curva de impacto no definida para ", id))
}

# Razón entre la varianza del día siguiente a una depreciación y a una
# apreciación de dos desviaciones (modelos estimados sobre la serie negada)
razon_varianza <- function(id, cf, s2) {
  sg <- sqrt(s2)
  as.numeric(impacto_noticias(cf, id, -2 * sg, s2) / impacto_noticias(cf, id, 2 * sg, s2))
}

# Razón entre los términos de impacto (no comparable entre familias)
razon_reaccion <- function(id, cf) {
  cf <- as.list(cf)
  switch(id, E05 = (cf$alpha1 + cf$gamma1) / cf$alpha1, E06 = exp(-4 * cf$alpha1),
         E07 = ((1 + cf$gamma1) / (1 - cf$gamma1))^cf$delta)
}

# --- Memoria larga: ponderadores del desarrollo ARCH(infinito) --------------------
ponderadores_fi <- function(d, phi, beta, M = 500L) {
  pi_j <- numeric(M + 1L); pi_j[1] <- 1
  for (j in seq_len(M)) pi_j[j + 1L] <- pi_j[j] * (j - 1 - d) / j
  c_j <- numeric(M + 1L); c_j[1] <- 1
  for (j in seq_len(M)) c_j[j + 1L] <- pi_j[j + 1L] - phi * pi_j[j]
  a_j <- numeric(M + 1L); a_j[1] <- 1
  for (j in seq_len(M)) a_j[j + 1L] <- c_j[j + 1L] + beta * a_j[j]
  -a_j[-1]
}

ponderadores_modelo <- function(cf, id, M = 500L) {
  v <- function(nm) unname(cf[nm])[1]
  switch(id,
    E01 = v("alpha1") * v("beta1")^(seq_len(M) - 1L),
    E08 = ponderadores_fi(v("delta"), v("alpha1"), v("beta1"), M),
    E14 = ponderadores_fi(v("d"), v("phi1"), v("beta1"), M),
    rep(NA_real_, M))
}

resumen_decaimiento <- function(lam) {
  acum <- cumsum(lam) / sum(lam)
  c(`Rezagos para la mitad del peso` = which(acum >= 0.5)[1],
    `Peso 100 sobre peso 1` = lam[100] / lam[1],
    `Fracción del peso más allá de 100` = 1 - acum[100])
}
