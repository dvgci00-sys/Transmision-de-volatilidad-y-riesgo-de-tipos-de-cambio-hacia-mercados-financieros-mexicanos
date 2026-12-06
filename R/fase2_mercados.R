# =============================================================================
# Fase 2 | Etapa 2.2. Volatilidad y riesgo de los mercados mexicanos
#
# Funciones de la etapa: contrastes (cobertura, Diebold y Mariano, ARCH-LM,
# Engle y Ng, memoria larga, Hill, ICSS y Bai y Perron, transformada integral,
# BDS), motor de estimación de los candidatos V01 a V05 (rugarch y fEGarch),
# pronósticos por bloques con caché, riesgo de cola histórico y fuera de
# muestra (GARCH-EVT con las funciones de la Etapa 7 de la Fase 1, t sesgada y
# simulación histórica filtrada) y contraste de Acerbi y Székely.
#
# Las funciones leen las constantes de la etapa (CFG_EST, CFG_COLA, CFG_INF,
# CFG_MEM, CFG_BDS, CFG_QUI, MODELOS22, COTA_MEDIA_E22, FIRMA_EST, DIR_CACHE22)
# y los objetos que construye scripts/fase2_conectividad_riesgo/03_... en el
# entorno global; en los procesos en paralelo se exportan con la tarea.
# =============================================================================

unir <- function(l) {
  l <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, l)
  if (!length(l)) return(data.frame())
  nms <- unique(unlist(lapply(l, names)))
  l <- lapply(l, function(x) { for (n in setdiff(nms, names(x))) x[[n]] <- NA; x[nms] })
  out <- do.call(rbind, l); rownames(out) <- NULL; out
}
asegurar <- function(x, msg) if (!isTRUE(x)) stop(msg, call. = FALSE)
`%||%` <- function(a, b) if (is.null(a) || !length(a)) b else a
hash_e22 <- function(x) digest::digest(x, algo = "sha256")
# Caché validada por contenido: la clave y la huella del valor deben coincidir;
# un archivo con otra clave o dañado se recalcula.
cache_e22 <- function(f, clave, calcular) {
  o <- if (file.exists(f)) tryCatch(readRDS(f), error = function(e) NULL) else NULL
  if (!is.null(o) && identical(o$clave, clave) && identical(o$huella, hash_e22(o$valor))) return(o$valor)
  v <- calcular()
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  guardar_rds_seguro(list(clave = clave, huella = hash_e22(v), valor = v), f)
  v
}

# Cola en ventana móvil sobre los residuos en orientación de pérdida: ventana
# fija y fronteras cada 'paso'; la observación i usa el ajuste de la última
# frontera estrictamente anterior y las primeras 'ventana' el primer ajuste.
cola_movil_e22 <- function(z, ventana = CFG_COLA$ventana, paso = CFG_COLA$paso) {
  n <- length(z); asegurar(n > ventana, paste0("La historia tiene ", n, " residuos y la ventana es de ", ventana, "."))
  fr <- seq.int(ventana, n, by = paso); if (fr[length(fr)] < n) fr <- c(fr, n)
  fits <- lapply(fr, function(f) ajustar_colas(z[seq.int(f - ventana + 1L, f)]))
  list(fits = fits, fronteras = fr, idx = pmax(findInterval(seq_len(n) - 1L, fr), 1L), inicial = seq_len(n) <= fr[1])
}

## ---- Cobertura: Kupiec y Christoffersen con verosimilitudes de Bernoulli ----------
xlog <- function(n, p) if (n == 0) 0 else n * log(p)
cc22 <- function(I, a) {
  I <- as.integer(I); n <- length(I)
  if (n < 3L || anyNA(I)) return(c(n = n, Excepciones = NA, Esperadas = n * a, LRuc = NA, LRind = NA, LRcc = NA, p_uc = NA, p_ind = NA, p_cc = NA))
  k <- sum(I); uc <- max(0, 2 * (xlog(k, k / n) + xlog(n - k, 1 - k / n) - xlog(k, a) - xlog(n - k, 1 - a)))
  aa <- I[-n]; bb <- I[-1]
  n00 <- sum(aa == 0 & bb == 0); n01 <- sum(aa == 0 & bb == 1); n10 <- sum(aa == 1 & bb == 0); n11 <- sum(aa == 1 & bb == 1)
  p0 <- if (n00 + n01 > 0) n01 / (n00 + n01) else 0; p1 <- if (n10 + n11 > 0) n11 / (n10 + n11) else 0; p <- (n01 + n11) / (n - 1)
  l0 <- xlog(n00 + n10, 1 - p) + xlog(n01 + n11, p); l1 <- xlog(n00, 1 - p0) + xlog(n01, p0) + xlog(n10, 1 - p1) + xlog(n11, p1)
  li <- max(0, 2 * (l1 - l0)); lc <- uc + li
  c(n = n, Excepciones = k, Esperadas = n * a, LRuc = uc, LRind = li, LRcc = lc, p_uc = stats::pchisq(uc, 1, lower.tail = FALSE),
    p_ind = stats::pchisq(li, 1, lower.tail = FALSE), p_cc = stats::pchisq(lc, 2, lower.tail = FALSE))
}
## ---- Diebold y Mariano con varianza de largo plazo de Bartlett --------------------
var_media_hac <- function(x, L) { n <- length(x); z <- x - mean(x); v <- mean(z^2)
  for (l in seq_len(min(L, n - 1L))) v <- v + 2 * (1 - l / (L + 1)) * sum(z[-seq_len(l)] * z[seq_len(n - l)]) / n
  max(v, 0) / n }
dm22 <- function(a, b, L = CFG_INF$hac) {
  asegurar(length(a) == length(b) && all(is.finite(c(a, b))), "Diebold y Mariano recibió pérdidas incompletas.")
  d <- a - b; se <- sqrt(var_media_hac(d, L))
  est <- if (se > 0) mean(d) / se else if (abs(mean(d)) < 1e-12) 0 else sign(mean(d)) * Inf
  c(N = length(d), QLIKE_A = mean(a), QLIKE_B = mean(b), Delta = mean(d), DM = est, p = 2 * stats::pnorm(-abs(est)))
}
## ---- ARCH-LM, Ljung y Box y Engle y Ng --------------------------------------------
arch_lm_e22 <- function(e, lags = CFG_INF$arch) { e <- e[is.finite(e)]; e <- e - mean(e); m <- stats::embed(e^2, lags + 1L)
  f <- stats::lm(m[, 1] ~ m[, -1]); st <- nrow(m) * summary(f)$r.squared
  c(LM = st, gl = lags, p = stats::pchisq(st, lags, lower.tail = FALSE)) }
ljung_box_e22 <- function(x, lags = CFG_INF$lb) { b <- stats::Box.test(x - mean(x), lag = lags, type = "Ljung-Box"); c(Q = unname(b$statistic), p = b$p.value) }
engle_ng_e22 <- function(z, eps) {
  neg <- as.numeric(eps < 0); n <- length(z)
  d <- data.frame(y = z[-1]^2, const = 1, sg = neg[-n], neg = (neg * eps)[-n], pos = ((1 - neg) * eps)[-n])
  f <- stats::lm(y ~ const + sg + neg + pos - 1, data = d); cf <- summary(f)$coefficients; ii <- c("sg", "neg", "pos")
  b <- stats::coef(f)[ii]; V <- stats::vcov(f)[ii, ii, drop = FALSE]; W <- as.numeric(crossprod(b, solve(V, b)))
  c(b_signo = unname(b[1]), b_neg = unname(b[2]), b_pos = unname(b[3]), t_signo = cf["sg", "t value"], t_neg = cf["neg", "t value"],
    t_pos = cf["pos", "t value"], p_signo = cf["sg", "Pr(>|t|)"], p_neg = cf["neg", "Pr(>|t|)"], p_pos = cf["pos", "Pr(>|t|)"],
    Wald = W, p_conjunto = stats::pchisq(W, 3, lower.tail = FALSE))
}
## ---- Memoria larga: GPH y Whittle local con la regla de d de la Etapa 3 ----------
gph_lw <- function(v, b) {
  n <- length(v); m <- floor(n^b); lam <- 2 * pi * seq_len(m) / n
  I <- Mod(stats::fft(v - mean(v)))[2:(m + 1L)]^2 / (2 * pi * n)
  asegurar(all(is.finite(I)) && sum(I) > 0, "Periodograma inválido.")
  g <- fracdiff::fdGPH(v, bandw.exp = b)
  obj <- function(d) log(mean(lam^(2 * d) * I)) - 2 * d * mean(log(lam))
  lw <- stats::optimize(obj, c(-0.49, 0.99), tol = 1e-8)$minimum
  d <- c(g$d, lw); ee <- c(g$sd.as, 1 / (2 * sqrt(m)))
  data.frame(Exponente = b, m = m, Estimador = c("GPH", "Whittle local"), d = d, EE = ee, t = d / ee)
}
memoria <- function(e, bandw = CFG_MEM$bandw) {
  e <- e - mean(e)
  out <- unir(lapply(c("Absoluto", "Cuadrado"), function(tipo) {
    v <- if (tipo == "Absoluto") abs(e) else e^2
    unir(lapply(bandw, function(b) transform(gph_lw(v, b), Transformacion = tipo)))
  }))
  # Regla de la Etapa 3: d = 0 está en la frontera del espacio paramétrico y la
  # prueba de frontera 50:50 equivale a la unilateral 1 - Phi(t); d >= 0.498 es borde.
  out$p_unilateral <- stats::pnorm(out$t, lower.tail = FALSE)
  out$Significativo <- out$d > 0 & out$p_unilateral < CFG_MEM$alpha
  out$Borde <- out$d >= CFG_MEM$frontera
  out[c("Transformacion", "Exponente", "m", "Estimador", "d", "EE", "t", "p_unilateral", "Significativo", "Borde")]
}
## ---- Índice de cola de Hill (regla del Cuadro 18 de la Fase 0) --------------------
hill <- function(L) {
  n <- length(L)
  unir(lapply(c("Adversa", "Favorable"), function(cola) {
    z <- sort((if (cola == "Adversa") L else -L)[if (cola == "Adversa") L > 0 else L < 0], decreasing = TRUE)
    unir(lapply(c(0.05, 0.10), function(fr) { k <- floor(fr * n)
      a <- if (length(z) > k && k > 0L && z[k + 1L] > 0) 1 / mean(log(z[seq_len(k)] / z[k + 1L])) else NA_real_
      data.frame(Cola = cola, Fraccion = fr, k = k, Indice = a, EE = a / sqrt(k),
        Momentos = ifelse(is.na(a), "NE", ifelse(a > 4, "Existe el cuarto momento", ifelse(a > 2, "Existe la varianza, no el cuarto momento", "No existe la varianza")))) }))
  }))
}
## ---- Cambios en la varianza: ICSS con kappa2 y Bai y Perron -----------------------
k2_estadistico <- function(a) {
  n <- length(a); if (n < 30L) return(list(est = 0, k = NA_integer_))
  q <- a^2; z <- q - mean(q); L <- floor(4 * (n / 100)^(2 / 9)); v <- mean(z^2)
  for (l in seq_len(min(L, n - 1L))) v <- v + 2 * (1 - l / (L + 1)) * sum(z[-seq_len(l)] * z[seq_len(n - l)]) / n
  if (!is.finite(v) || v <= 0) return(list(est = 0, k = NA_integer_))
  g <- cumsum(z) / sqrt(n * v); k <- which.max(abs(g)); list(est = abs(g[k]), k = k)
}
icss_k2 <- function(a, critico = CFG_QUI$critico_k2) {
  n <- length(a)
  prueba <- function(lo, hi) { if (hi - lo + 1L < 30L) return(NULL); r <- k2_estadistico(a[lo:hi])
    if (is.finite(r$est) && r$est > critico && !is.na(r$k) && r$k < hi - lo + 1L) lo + r$k - 1L else NULL }
  puntos <- integer(); t1 <- 1L; t2 <- n
  repeat {
    k <- prueba(t1, t2); if (is.null(k)) break
    kf <- k; repeat { k2 <- prueba(t1, kf); if (is.null(k2)) break; kf <- k2 }
    kl <- k; repeat { k2 <- prueba(kl + 1L, t2); if (is.null(k2)) break; kl <- k2 }
    if (kf >= kl) { puntos <- c(puntos, kf); break }
    puntos <- c(puntos, kf, kl); t1 <- kf + 1L; t2 <- kl
  }
  puntos <- sort(unique(puntos))
  for (iter in seq_len(50)) {
    if (!length(puntos)) break
    cp <- c(0L, puntos, n); nuevos <- integer()
    for (j in seq_along(puntos)) { k <- prueba(cp[j] + 1L, cp[j + 2L]); if (!is.null(k)) nuevos <- c(nuevos, k) }
    nuevos <- sort(unique(nuevos))
    estable <- length(nuevos) == length(puntos) && all(abs(nuevos - puntos) <= 2L)
    puntos <- nuevos; if (estable) break
  }
  puntos
}
bai_perron <- function(x) {
  e <- abs(x - mean(x)); n <- length(e); dd <- data.frame(e = e)
  bp <- strucchange::breakpoints(e ~ 1, data = dd, h = CFG_QUI$h, breaks = CFG_QUI$max_quiebres)
  rs <- summary(bp)$RSS; m <- as.integer(colnames(rs)); rss <- rs["RSS", ]; bic <- rs["BIC", ]
  lwz <- log(rss / n) + ((m + 1) + m) * 0.299 * log(n)^2.1 / n
  sel <- data.frame(m = m, RSS = rss, BIC = bic, LWZ = lwz, Elige_BIC = m == m[which.min(bic)], Elige_LWZ = m == m[which.min(lwz)])
  m_bic <- m[which.min(bic)]; m_lwz <- m[which.min(lwz)]
  puntos <- if (m_bic > 0) strucchange::breakpoints(bp, breaks = m_bic)$breakpoints else integer()
  ci <- if (m_bic > 0) capturar(stats::confint(bp, breaks = m_bic, level = 0.95, het.err = TRUE,
    vcov. = function(x, ...) sandwich::NeweyWest(x, prewhite = FALSE, adjust = TRUE))) else list(ok = TRUE, valor = NULL)
  lim <- if (m_bic > 0 && ci$ok) as.matrix(ci$valor$confint) else matrix(NA_real_, length(puntos), 3)
  list(puntos = puntos, m_bic = m_bic, m_lwz = m_lwz, seleccion = sel, ic = lim, ic_ok = ci$ok,
    ic_error = if (ci$ok) "" else ci$valor$mensaje, h = floor(CFG_QUI$h * n))
}
sortear_quiebres <- function(n, m, hn) {
  L <- n - (m + 1L) * hn; if (m < 1L || L < 0L) return(integer())
  u <- sort(sample.int(L + 1L, m, replace = TRUE) - 1L); hn + u + (seq_len(m) - 1L) * hn
}
## ---- Transformada integral de probabilidad ----------------------------------------
berkowitz <- function(u) {
  z <- stats::qnorm(pmin(pmax(u, 1e-10), 1 - 1e-10)); f <- stats::lm(z[-1] ~ z[-length(z)]); e <- stats::residuals(f); v <- mean(e^2)
  LR <- max(0, 2 * (sum(stats::dnorm(e, sd = sqrt(v), log = TRUE)) - sum(stats::dnorm(z[-1], log = TRUE))))
  c(LR3 = LR, p = stats::pchisq(LR, 3, lower.tail = FALSE))
}
diagnostico_pit <- function(u) {
  if (length(u) < 50L || any(!is.finite(u)) || any(u <= 0 | u >= 1)) return(c(N = length(u), Media = NA, KS = NA, p_KS = NA, p_LB_u = NA, p_LB_u2 = NA, LR3 = NA, p_Berkowitz = NA))
  ks <- suppressWarnings(stats::ks.test(u, "punif", exact = FALSE)); bk <- berkowitz(u)
  c(N = length(u), Media = mean(u), KS = unname(ks$statistic), p_KS = ks$p.value, p_LB_u = unname(ljung_box_e22(u)["p"]),
    p_LB_u2 = unname(ljung_box_e22((u - mean(u))^2)["p"]), LR3 = unname(bk["LR3"]), p_Berkowitz = unname(bk["p"]))
}
## ---- BDS con el esquema de la Etapa 6 de la Fase 1 --------------------------------
bds_estadisticos_e22 <- function(z, radios = CFG_BDS$radios, recorte = CFG_BDS$recorte) {
  asegurar(length(z) > recorte + 30L && all(is.finite(z)), "Residuos BDS insuficientes o no finitos.")
  z <- z[seq.int(recorte + 1L, length(z))]; sdz <- stats::sd(z); asegurar(is.finite(sdz) && sdz > 0, "BDS sin dispersión.")
  b <- tseries::bds.test(z, m = CFG_BDS$m, eps = radios * sdz); st <- as.matrix(b$statistic); pv <- as.matrix(b$p.value)
  asegurar(identical(dim(st), c(2L, length(radios))) && all(is.finite(st)), "Dimensiones o resultados BDS inesperados.")
  data.frame(Dimension = rep(2:3, times = length(radios)), Radio = rep(radios, each = 2L), Estadistico = as.numeric(st),
    p_asintotico = as.numeric(pv), N = length(z))
}
mc_intervalo <- function(k, fallos, B, delta) c(inferior = if (k == 0) 0 else stats::qbeta(delta / 2, k, B - k + 1),
  superior = if (k + fallos >= B) 1 else stats::qbeta(1 - delta / 2, k + fallos + 1, B - k - fallos))
bds_resumen_e22 <- function(obs, replicas, B) {
  buenos <- vapply(replicas, function(r) isTRUE(r$ok), logical(1)); nb <- sum(buenos)
  t_obs <- obs$Estadistico[obs$Radio == 1]; k <- integer(2)
  for (r in replicas[buenos]) k <- k + as.integer(abs(r$estadisticos) >= abs(t_obs))
  delta <- CFG_BDS$error_MC / 4
  ci <- t(vapply(k, mc_intervalo, numeric(2), fallos = length(replicas) - nb, B = max(1L, length(replicas)), delta = delta))
  lo <- stats::p.adjust(ci[, 1], "holm"); hi <- stats::p.adjust(ci[, 2], "holm")
  punto <- if (nb) (1 + k) / (1 + nb) else rep(NA_real_, 2)
  estado <- if (length(replicas) < B) rep("PENDIENTE", 2) else if (nb / B < CFG_BDS$validos_min) rep("NO_EVALUABLE", 2) else
    ifelse(hi < CFG_BDS$alpha, "RECHAZA", ifelse(lo > CFG_BDS$alpha, "NO_RECHAZA", "INCONCLUSO_MC"))
  data.frame(Dimension = 2:3, Radio = 1, B = B, Validas = nb, Fallidas = length(replicas) - nb, Superaciones = k,
    p_MC = punto, p_Holm = stats::p.adjust(punto, "holm"), Limite_inferior_Holm = lo, Limite_superior_Holm = hi, Estado = estado)
}
## ---- Riesgo paramétrico de la t sesgada en orientación de pérdida ------------------
qloss <- function(p, forma, sesgo) -q_sstd(1 - p, forma, sesgo)
es_t <- function(alpha, forma, sesgo) {
  f <- function(u) qloss(u, forma, sesgo)
  r <- tryCatch(stats::integrate(f, 1 - alpha, 1, rel.tol = 1e-8, subdivisions = 500L, stop.on.error = TRUE)$value,
    error = function(e) tryCatch(stats::integrate(f, 1 - alpha, 1 - 1e-10, rel.tol = 1e-8, subdivisions = 500L)$value, error = function(e) NA_real_))
  r / alpha
}
F_loss_t <- function(zl, forma, sesgo) 1 - rugarch::pdist("sstd", q = -zl, mu = 0, sigma = 1, skew = sesgo, shape = forma)


# Con 'cota' se fija el intervalo admisible de la media (más o menos 'cota' en las
# unidades de la serie). Sin ella rugarch lo fija en cien veces el valor absoluto
# de la media muestral, que sobre la serie centrada es del orden de 1e-15: la
# media queda fija en cero y el optimizador se vuelve sensible al ruido de punto
# flotante (procedimiento de la tesis; ver docs/fase2.md).
spec_rugarch_e22 <- function(id, cota = COTA_MEDIA_E22) {
  sp <- rugarch::ugarchspec(
    variance.model = list(model = switch(id, V01 = "sGARCH", V02 = "gjrGARCH", V03 = "eGARCH"), garchOrder = c(1, 1)),
    mean.model = list(armaOrder = c(0, 0), include.mean = TRUE), distribution.model = "sstd")
  if (!is.null(cota)) rugarch::setbounds(sp) <- list(mu = c(-cota, cota))
  sp
}
# fEGarch estima sobre la muestra de entrenamiento dividida entre su desviación
# estándar y reescala al final; el arranque cálido se lleva a esa escala interna.
convertir_inicio_e22 <- function(st, ent, id) {
  req <- c("mu", if (id == "V04") c("omega", "delta") else "omega_sig")
  if (is.null(st) || !all(req %in% names(st)) || any(!is.finite(st))) return(NULL)
  sc <- stats::sd(ent); if (!is.finite(sc) || sc <= 0) return(NULL)
  st["mu"] <- st["mu"] / sc
  if (id == "V04") st["omega"] <- st["omega"] / sc^st["delta"] else st["omega_sig"] <- st["omega_sig"] - 2 * log(sc)
  st
}
validar_e22 <- function(id, p, sg, mu, se, codigo, avisos, detalles, persistencia = NA_real_) {
  g <- function(nm) if (nm %in% names(p)) unname(p[[nm]]) else NA_real_
  fegarch <- id %in% c("V04", "V05")
  forma <- g(if (fegarch) "df" else "shape"); sesgo <- g("skew"); d <- if (fegarch) g("d") else NA_real_
  adm <- switch(id,
    V01 = isTRUE(g("omega") > 0 && g("alpha1") >= 0 && g("beta1") >= 0 && g("alpha1") + g("beta1") < 1),
    V02 = isTRUE(g("omega") > 0 && g("alpha1") >= 0 && g("beta1") >= 0 && g("alpha1") + g("gamma1") >= 0 && persistencia < 1),
    V03 = isTRUE(abs(g("beta1")) < 1),
    V04 = isTRUE(g("omega") > 0 && abs(g("gamma")) < 1 && g("delta") > 0 && all(is.finite(p))),
    V05 = isTRUE(all(is.finite(p)) && (is.na(g("phi1")) || abs(g("phi1")) < 1)), FALSE)
  memoria_ok <- !fegarch || isTRUE(d > 0 && d <= CFG_EST$d_lim[2] + 1e-8)
  varianza_ok <- length(sg) > 0L && all(is.finite(sg)) && all(sg > 0) && all(is.finite(mu))
  aviso_conv <- any(grepl("convergence failed|failed to converge|non-convergence|did not converge", avisos, ignore.case = TRUE))
  util <- isTRUE(adm && memoria_ok && varianza_ok && is.finite(forma) && forma > 2 && is.finite(sesgo) && sesgo > 0 &&
    identical(as.integer(codigo), 0L) && !aviso_conv && all(is.finite(p)))
  fr_d <- fegarch && isTRUE(d >= CFG_EST$d_frontera)
  fr_forma <- isTRUE(forma < CFG_EST$forma_frontera_inf || forma > CFG_EST$forma_frontera_sup)
  fr_sesgo <- isTRUE(sesgo < CFG_EST$sesgo_frontera[1] || sesgo > CFG_EST$sesgo_frontera[2])
  ee_ok <- if (detalles) length(se) == length(p) && all(is.finite(se) & se > 0) else NA
  clase <- if (!util) "F" else if (isFALSE(ee_ok) || fr_d || fr_forma || fr_sesgo) "B" else "A"
  motivo <- c(if (!adm) "parámetros no admisibles", if (!memoria_ok) "d fuera de (0, 0.499]", if (!varianza_ok) "varianza no finita",
    if (!(is.finite(forma) && forma > 2)) "forma no admisible", if (!(is.finite(sesgo) && sesgo > 0)) "sesgo no admisible",
    if (!identical(as.integer(codigo), 0L)) paste("código", codigo), if (aviso_conv) "aviso de no convergencia")
  list(util = util, clase = clase, forma = forma, sesgo = sesgo, d = d, frontera_d = fr_d, frontera_forma = fr_forma,
    frontera_sesgo = fr_sesgo, ee_validos = ee_ok, motivo = paste(motivo, collapse = "; "))
}
ajustar_e22 <- function(y, id, k = 0L, inicio = NULL, detalles = FALSE, guardar_objeto = TRUE) {
  k <- as.integer(k); nt <- length(y) - k; centro <- mean(y[seq_len(nt)]); yy <- y - centro
  motor <- MODELOS22$Motor[match(id, MODELOS22$ID)]
  plan <- if (motor == "rugarch") c(if (!is.null(inicio)) list(list(etiqueta = "cálido", solver = "hybrid", inicio = inicio)),
      lapply(CFG_EST$solvers_rugarch, function(sv) list(etiqueta = paste("frío", sv), solver = sv, inicio = NULL))) else
    c(if (!is.null(inicio)) list(list(etiqueta = "cálido", inicio = inicio, control = list())),
      list(list(etiqueta = "frío", inicio = NULL, control = list())),
      list(list(etiqueta = "frío con control ampliado", inicio = NULL, control = CFG_EST$control_ampliado)))
  intentos <- list(); mejor <- NULL
  for (j in seq_along(plan)) {
    pl <- plan[[j]]; t0 <- proc.time()[["elapsed"]]
    z <- capturar({
      if (motor == "rugarch") {
        sp <- spec_rugarch_e22(id)
        if (!is.null(pl$inicio)) rugarch::setstart(sp) <- as.list(pl$inicio)
        f <- rugarch::ugarchfit(sp, data = yy, out.sample = k, solver = pl$solver, solver.control = list(trace = 0),
          fit.control = list(scale = 0, stationarity = 1))
        codigo <- as.integer(f@fit$convergence)
        asegurar(identical(codigo, 0L), paste("rugarch devolvió código de convergencia", codigo))
        p <- rugarch::coef(f); sg <- as.numeric(rugarch::sigma(f)); mu <- as.numeric(rugarch::fitted(f))
        ll <- as.numeric(rugarch::likelihood(f)); se <- as.numeric(f@fit$se.coef)
        pers <- as.numeric(rugarch::persistence(f))
      } else {
        st <- convertir_inicio_e22(pl$inicio, yy[seq_len(nt)], id)
        args <- list(rt = yy, n_test = k, start_pars = st, drange = CFG_EST$d_lim, parallel = FALSE,
          skip_vcov = !detalles, control = pl$control)
        f <- if (id == "V04") do.call(fEGarch::fiaparch, c(args, list(orders = c(1, 1), cond_dist = "sstd"))) else
          do.call(fEGarch::fEGarch, c(args, list(spec = fEGarch::fiegarch_spec(orders = c(1, 1), cond_dist = "sstd"))))
        codigo <- 0L; p <- f@pars; sg <- as.numeric(f@sigt); mu <- as.numeric(f@cmeans); ll <- as.numeric(f@llhood)
        se <- if (detalles) as.numeric(f@se) else NA_real_; pers <- NA_real_
      }
      asegurar(length(sg) == nt && length(mu) == nt, "Longitud de la varianza filtrada inesperada.")
      list(f = f, p = p, sg = sg, mu = mu, ll = ll, se = se, codigo = codigo, pers = pers)
    })
    v <- if (z$ok) validar_e22(id, z$valor$p, z$valor$sg, z$valor$mu, z$valor$se, z$valor$codigo, z$avisos, detalles, z$valor$pers) else NULL
    intentos[[j]] <- data.frame(Intento = j, Arranque = pl$etiqueta, Utilizable = !is.null(v) && v$util,
      Clase = if (is.null(v)) "F" else v$clase, Segundos = proc.time()[["elapsed"]] - t0,
      Motivo = substr(if (!z$ok) z$valor$mensaje else if (!v$util) v$motivo else paste(z$avisos, collapse = " | "), 1, 200))
    if (!is.null(v) && v$util) { mejor <- list(z = z$valor, v = v); break }
  }
  intentos <- unir(intentos)
  if (is.null(mejor)) return(list(ok = FALSE, id = id, clase = "F", intentos = intentos, par = NULL))
  zv <- mejor$z; v <- mejor$v
  list(ok = TRUE, id = id, par = zv$p, se = zv$se, sigma = zv$sg, mu = centro + zv$mu, z = (yy[seq_len(nt)] - zv$mu) / zv$sg,
    centro = centro, ll = zv$ll, forma = v$forma, sesgo = v$sesgo, d = v$d, clase = v$clase, frontera_d = v$frontera_d,
    frontera_forma = v$frontera_forma, frontera_sesgo = v$frontera_sesgo, ee_validos = v$ee_validos,
    persistencia = zv$pers, intentos = intentos, n = nt,
    fit = if (guardar_objeto) zv$f else NULL, yy = if (guardar_objeto) yy[seq_len(nt)] else NULL)
}
pronosticar_e22 <- function(a, k) {
  if (a$id %in% c("V01", "V02", "V03")) {
    fc <- rugarch::ugarchforecast(a$fit, n.ahead = 1, n.roll = k - 1L)
    sg <- as.numeric(rugarch::sigma(fc)); mu <- as.numeric(rugarch::fitted(fc)) + a$centro
  } else {
    fc <- fEGarch::predict_roll(a$fit, step_size = 1, refit_after = NULL, parallel = FALSE)
    sg <- utils::tail(as.numeric(fc@sigt), k); mu <- utils::tail(as.numeric(fc@cmeans), k) + a$centro
  }
  asegurar(length(sg) == k && length(mu) == k && all(is.finite(c(sg, mu))) && all(sg > 0), "Pronóstico del bloque inválido.")
  list(sigma = sg, mu = mu)
}
# Respuesta de la varianza a un choque. Se filtra, con los parámetros fijos, una
# trayectoria que termina en un choque de tamaño s y h días sin noticias; devuelve
# la suma de sigma^2 de los h días siguientes. Dos choques de igual tamaño y signo
# contrario solo difieren si el término asimétrico actúa.
respuesta_choque_e22 <- function(a, choques, pasos = 5L, pars = NULL) {
  p <- if (is.null(pars)) a$par else { q <- a$par; q[names(pars)] <- pars; q }
  mu <- unname(p[["mu"]])
  if (a$id %in% c("V01", "V02", "V03")) {
    sp <- spec_rugarch_e22(a$id); rugarch::setfixed(sp) <- as.list(p)
    base <- utils::tail(a$yy, 500L)
    vapply(choques, function(s) { dd <- c(base, mu + s, rep(mu, pasos))
      sg <- as.numeric(rugarch::sigma(rugarch::ugarchfilter(sp, data = dd)))
      sum(sg[length(base) + 1L + seq_len(pasos)]^2) }, numeric(1))
  } else {
    o <- a$fit; o@pars[names(p)] <- p
    vapply(choques, function(s) { o@test_obs <- c(mu + s, rep(mu, pasos))
      sg <- utils::tail(as.numeric(fEGarch::predict_roll(o, step_size = 1, refit_after = NULL, parallel = FALSE)@sigt), pasos + 1L)
      sum(sg[-1]^2) }, numeric(1))
  }
}
tarea_oos_e22 <- function(job) {
  d <- job$d; id <- job$id; s <- job$s; anterior <- NULL; res <- list()
  bloques <- sort(unique(d$Bloque[d$Tramo == "Evaluación"]))
  for (b in bloques) {
    ii <- which(d$Bloque == b & d$Tramo == "Evaluación"); h <- seq_len(max(ii)); k <- length(ii)
    asegurar(identical(utils::tail(h, k), ii), "Bloque no contiguo.")
    # Los ajustes de fEGarch no dependen de la cota de la media de rugarch: su
    # caché lleva una firma propia y se comparte entre ambos procedimientos
    fe <- id %in% c("V04", "V05")
    clave <- hash_e22(list(if (fe) FIRMA_EST_FE else FIRMA_EST, s, id, b, as.numeric(d$Fecha[h]), d$y[h]))
    zz <- cache_e22(file.path(if (fe) DIR_CACHE22_FE else DIR_CACHE22, "oos", s, id, sprintf("b%03d.rds", b)), clave, function() {
      a <- ajustar_e22(d$y[h], id, k, anterior)
      if (!a$ok) return(list(ok = FALSE, par = NULL, intentos = a$intentos, datos = NULL))
      q <- capturar(pronosticar_e22(a, k))
      if (!q$ok) return(list(ok = FALSE, par = a$par, intentos = unir(list(a$intentos, data.frame(Intento = NA, Arranque = "pronóstico",
        Utilizable = FALSE, Clase = "F", Segundos = NA, Motivo = q$valor$mensaje))), datos = NULL))
      fc <- q$valor
      out <- data.frame(Mercado = s, ID = id, Fecha = d$Fecha[ii], Bloque = b, x = d$x[ii], L = d$L[ii], y = d$y[ii],
        mu_y = fc$mu, sigma = fc$sigma, forma = a$forma, sesgo = a$sesgo, d_frac = a$d, Clase = a$clase,
        Frontera = a$frontera_d || a$frontera_forma || a$frontera_sesgo, Multiple = d$Multiple[ii])
      out$m2 <- out$sigma^2 + out$mu_y^2; out$muL <- -out$mu_y; out$zL <- (out$L - out$muL) / out$sigma
      out$QLIKE <- log(out$m2) + out$x^2 / out$m2
      list(ok = TRUE, par = a$par, intentos = a$intentos, datos = out)
    })
    if (isTRUE(zz$ok)) anterior <- zz$par
    res[[as.character(b)]] <- zz
  }
  list(Mercado = s, ID = id, bloques = res, datos = unir(lapply(res, `[[`, "datos")),
    completo = length(res) == length(bloques) && all(vapply(res, function(z) isTRUE(z$ok), logical(1))))
}

# Enmienda E03. El cuantil de la Pareto generalizada existe para cualquier xi; la
# media de los excesos, y con ella el déficit esperado, solo si xi < 1. Se separan
# las dos condiciones: un ajuste convergente habilita el VaR y solo xi < 1 habilita
# el ES. Así un nodo sin ES puede seguir reportando su cuantil como descriptivo.
cola_ajustada <- function(f) isTRUE(f$sup$ok) && is.finite(f$sup$xi)
cola_valida <- function(f) cola_ajustada(f) && f$sup$xi < 1
riesgo_historico <- function(s) {
  a <- COMPLETOS[[s]]; d <- DATOS[[s]]; zL <- -a$z; muL <- -a$mu; sg <- a$sigma
  mv <- cola_movil_e22(zL); n <- length(zL)
  out <- data.frame(Fecha = d$Fecha, L = d$L, muL = muL, sigma = sg, log_sigma = log(sg), zL = zL,
    Ventana_cola = ifelse(mv$inicial, "inicial", "movil"), Frontera_cola = mv$fronteras[mv$idx])
  for (nm in c("VaR_EVT_1", "ES_EVT_1", "VaR_EVT_5", "ES_EVT_5", "VaR_FHS_1", "ES_FHS_1", "k_EVT_1")) out[[nm]] <- NA_real_
  reg <- list()
  for (k in seq_along(mv$fits)) { f <- mv$fits[[k]]; ii <- which(mv$idx == k)
    q_ok <- cola_ajustada(f); es_ok <- cola_valida(f)
    reg[[k]] <- data.frame(Frontera = mv$fronteras[k], Hasta = d$Fecha[mv$fronteras[k]], Valida_cuantil = q_ok, Valida_ES = es_ok,
      xi = f$sup$xi %||% NA_real_, EE_xi = f$sup$se_xi %||% NA_real_, Excesos = f$sup$n_exc %||% NA_integer_,
      Motivo = if (es_ok) "" else if (q_ok) "xi mayor o igual a 1: el déficit esperado no existe" else (f$sup$motivo %||% "ajuste de cola no utilizable"))
    if (!length(ii)) next
    # La simulación histórica filtrada no usa la Pareto: se calcula siempre.
    qf <- stats::quantile(f$z, 0.99, type = 8, names = FALSE)
    out$VaR_FHS_1[ii] <- muL[ii] + sg[ii] * qf; out$ES_FHS_1[ii] <- muL[ii] + sg[ii] * mean(f$z[f$z > qf])
    if (!q_ok) next
    q1 <- cuantil_semiparametrico(0.99, f); q5 <- cuantil_semiparametrico(0.95, f)
    out$VaR_EVT_1[ii] <- muL[ii] + sg[ii] * q1; out$VaR_EVT_5[ii] <- muL[ii] + sg[ii] * q5
    if (!es_ok) next
    k1 <- deficit_semiparametrico(0.99, f, "Superior"); k5 <- deficit_semiparametrico(0.95, f, "Superior")
    out$ES_EVT_1[ii] <- muL[ii] + sg[ii] * k1; out$ES_EVT_5[ii] <- muL[ii] + sg[ii] * k5; out$k_EVT_1[ii] <- k1 }
  kt1 <- es_t(0.01, a$forma, a$sesgo); kt5 <- es_t(0.05, a$forma, a$sesgo)
  out$ES_t_1 <- muL + sg * kt1; out$ES_t_5 <- muL + sg * kt5
  list(datos = out, registro = unir(reg))
}
riesgo_oos <- function(s) {
  id <- CANON$ID[CANON$Nodo == s]; o <- OOS_LISTA[[paste(s, id, sep = "_")]]$datos; o <- o[order(o$Fecha), ]
  bloques <- sort(unique(o$Bloque[o$Fecha >= CFG_COLA$inicio_retro]))
  filas <- list(); pits <- list(); reg <- list(); ajustes <- list()
  for (b in bloques) {
    ii <- which(o$Bloque == b & o$Fecha >= CFG_COLA$inicio_retro); previos <- which(o$Fecha < min(o$Fecha[ii]))
    asegurar(max(o$Fecha[previos]) < min(o$Fecha[ii]), "La cola fuera de muestra usa información futura.")
    hz <- o$zL[previos]; f <- ajustar_colas(hz); q_ok <- cola_ajustada(f); es_ok <- cola_valida(f); ajustes[[as.character(b)]] <- f
    reg[[as.character(b)]] <- data.frame(Bloque = b, Desde = min(o$Fecha[ii]), Hasta = max(o$Fecha[ii]), Historia = length(hz),
      Valida_cuantil = q_ok, Valida_ES = es_ok, xi = f$sup$xi %||% NA_real_, EE_xi = f$sup$se_xi %||% NA_real_,
      Excesos = f$sup$n_exc %||% NA_integer_,
      Motivo = if (es_ok) "" else if (q_ok) "xi mayor o igual a 1: el déficit esperado no existe" else (f$sup$motivo %||% "ajuste de cola no utilizable"))
    forma <- o$forma[ii[1]]; sesgo <- o$sesgo[ii[1]]
    for (al in CFG_COLA$niveles) {
      qf <- stats::quantile(hz, 1 - al, type = 8, names = FALSE)
      mult <- list(EVT = c(if (q_ok) cuantil_semiparametrico(1 - al, f) else NA_real_, if (es_ok) deficit_semiparametrico(1 - al, f, "Superior") else NA_real_),
        t_sesgada = c(qloss(1 - al, forma, sesgo), es_t(al, forma, sesgo)), FHS = c(qf, mean(hz[hz > qf])))
      for (met in names(mult)) filas[[paste(b, al, met)]] <- data.frame(Fecha = o$Fecha[ii], Bloque = b, Metodo = met, Nivel = al,
        L = o$L[ii], muL = o$muL[ii], sigma = o$sigma[ii], VaR = o$muL[ii] + o$sigma[ii] * mult[[met]][1],
        ES = o$muL[ii] + o$sigma[ii] * mult[[met]][2], forma = forma, sesgo = sesgo)
    }
    pits[[as.character(b)]] <- data.frame(Fecha = o$Fecha[ii], Bloque = b,
      u_EVT = if (q_ok) as.numeric(acumulada_semiparametrica(o$zL[ii], f)) else NA_real_, u_t = F_loss_t(o$zL[ii], forma, sesgo),
      u_FHS = (vapply(o$zL[ii], function(v) sum(hz <= v), numeric(1)) + 0.5) / (length(hz) + 1))
  }
  list(datos = unir(filas), pit = unir(pits), registro = unir(reg), ajustes = ajustes, historia_oos = o)
}
acerbi_szekely <- function(g, met, alpha, rr, semilla, B = CFG_INF$B_es) {
  n <- nrow(g); exc <- sum(g$L > g$VaR)
  base <- c(N = n, Excepciones = exc, Z2 = NA_real_, p = NA_real_, EE_MC = NA_real_, B = 0)
  if (n < 50L || any(!is.finite(c(g$VaR, g$ES))) || any(g$ES <= 0) || exc < CFG_INF$min_exc_es) return(base)
  set.seed(semilla); tot <- numeric(B); o <- rr$historia_oos
  for (b in unique(g$Bloque)) {
    h <- g[g$Bloque == b, ]; k <- nrow(h); u <- matrix(stats::runif(B * k, 1e-12, 1 - 1e-12), B, k)
    zs <- switch(met, EVT = matrix(cuantil_semiparametrico(as.numeric(u), rr$ajustes[[as.character(b)]]), B, k),
      t_sesgada = matrix(qloss(as.numeric(u), h$forma[1], h$sesgo[1]), B, k),
      FHS = { hz <- o$zL[o$Fecha < min(h$Fecha)]; matrix(stats::quantile(hz, as.numeric(u), type = 1, names = FALSE), B, k) })
    Ls <- sweep(sweep(zs, 2, h$sigma, `*`), 2, h$muL, `+`)
    contrib <- sweep(Ls * sweep(Ls, 2, h$VaR, `>`), 2, h$ES, `/`)
    if (any(!is.finite(contrib))) return(base)
    tot <- tot + rowSums(contrib)
  }
  zobs <- 1 - sum(g$L * (g$L > g$VaR) / g$ES) / (n * alpha); zs <- 1 - tot / (n * alpha)
  pp <- (1 + sum(zs <= zobs)) / (1 + B)
  c(N = n, Excepciones = exc, Z2 = zobs, p = pp, EE_MC = sqrt(pp * (1 - pp) / (B + 1)), B = B)
}

bds_lote_e22 <- function(job) {
  cache_e22(job$archivo, job$clave, function() lapply(job$indices, function(b) {
    r <- capturar({
      # Incidencia de rugarch 1.5-6: en .sgarchsim la rama que se activa cuando el
      # calentamiento supera el tamaño de la muestra ajustada escribe el nombre de
      # una variable en minúsculas y aborta. Con 5 000 días de calentamiento y unas
      # 4 000 observaciones de estimación, esa rama se activa siempre. Se simula con
      # ugarchpath desde los parámetros estimados, que es el mismo bootstrap
      # paramétrico con arranque incondicional y el mismo calentamiento.
      sp <- spec_rugarch_e22("V01"); rugarch::setfixed(sp) <- as.list(job$ref$par)
      sim <- rugarch::ugarchpath(sp, n.sim = job$n, n.start = job$quemado, m.sim = 1L, rseed = job$semilla + b)
      a <- ajustar_e22(as.numeric(rugarch::fitted(sim)), "V01", 0L, inicio = job$ref$par, detalles = FALSE, guardar_objeto = FALSE)
      asegurar(isTRUE(a$ok), "Reestimación no utilizable.")
      bds_estadisticos_e22(a$z, radios = 1)$Estadistico
    })
    list(ok = r$ok && length(r$valor) == 2L, estadisticos = if (r$ok) r$valor else NULL, motivo = if (r$ok) "" else r$valor$mensaje)
  }))
}

# En los procesos en paralelo, las constantes de la etapa viajan con la tarea
# (job$contexto) y se instalan en el entorno global del proceso antes de llamar
# a la función indicada en job$funcion.
ejecutar_con_contexto_e22 <- function(job) {
  list2env(job$contexto, envir = globalenv())
  tryCatch(get(job$funcion)(job), error = function(e) structure(list(mensaje = conditionMessage(e)), class = "fallo_tarea"))
}
