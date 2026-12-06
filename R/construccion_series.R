# =============================================================================
# Construcción de las series de trabajo a partir de los datos crudos
# =============================================================================

# Series primarias de la H.10 y su dirección de cotización:
#   DEXMXUS, DEXJPUS, DEXCHUS: divisa extranjera por USD
#   DEXUSEU, DEXUSUK:          USD por divisa extranjera
SERIES_FX <- c("DEXMXUS", "DEXUSEU", "DEXUSUK", "DEXJPUS", "DEXCHUS")

# Bloque A: cruces contra el peso. Bloque B: componentes externos contra el dólar
SER_A <- c("MXN_USD", "MXN_EUR", "MXN_GBP", "MXN_JPY", "MXN_CNY")
SER_B <- c("USD_EUR", "USD_GBP", "JPY_USD", "CNY_USD")
SER   <- c(SER_A, SER_B)

ETIQ <- c(MXN_USD = "MXN/USD", MXN_EUR = "MXN/EUR", MXN_GBP = "MXN/GBP",
          MXN_JPY = "MXN/JPY", MXN_CNY = "MXN/CNY", USD_EUR = "USD/EUR",
          USD_GBP = "USD/GBP", JPY_USD = "JPY/USD", CNY_USD = "CNY/USD")

# Identidades de arbitraje triangular: r(cruce) = r(MXN/USD) + s * r(componente externo)
MAPA <- list(
  MXN_EUR = list(ext = "USD_EUR", s = +1),
  MXN_GBP = list(ext = "USD_GBP", s = +1),
  MXN_JPY = list(ext = "JPY_USD", s = -1),
  MXN_CNY = list(ext = "CNY_USD", s = -1)
)

# -----------------------------------------------------------------------------
# Tipos de cambio: niveles y rendimientos logarítmicos en puntos porcentuales
# -----------------------------------------------------------------------------
# crudo: data.frame con Fecha y las cinco series de la H.10 (leer_tipos_cambio)
construir_tipos_cambio <- function(crudo, inicio, fin) {
  crudo <- crudo[!is.na(crudo$Fecha) &
                   crudo$Fecha >= as.Date(inicio) & crudo$Fecha <= as.Date(fin), ]
  crudo <- crudo[order(crudo$Fecha), ]

  # Los feriados de EE. UU. no tienen cotización: se eliminan, no se arrastran
  faltantes <- is.na(crudo[SERIES_FX])
  conteo <- list(
    n_bruto   = nrow(crudo),
    n_feriado = sum(apply(faltantes, 1, all)),
    n_parcial = sum(apply(faltantes, 1, any) & !apply(faltantes, 1, all)))

  dat <- crudo[stats::complete.cases(crudo[SERIES_FX]), ]
  dat <- dat[order(dat$Fecha), ]

  niv <- data.frame(
    fecha   = dat$Fecha,
    MXN_USD = dat$DEXMXUS,
    MXN_EUR = dat$DEXMXUS * dat$DEXUSEU,
    MXN_GBP = dat$DEXMXUS * dat$DEXUSUK,
    MXN_JPY = dat$DEXMXUS / dat$DEXJPUS,
    MXN_CNY = dat$DEXMXUS / dat$DEXCHUS,
    USD_EUR = dat$DEXUSEU,
    USD_GBP = dat$DEXUSUK,
    JPY_USD = dat$DEXJPUS,
    CNY_USD = dat$DEXCHUS,
    stringsAsFactors = FALSE
  )

  ret <- data.frame(fecha = niv$fecha[-1])
  for (s in SER) ret[[s]] <- 100 * diff(log(niv[[s]]))

  list(niv = niv, ret = ret, conteo = conteo)
}

# -----------------------------------------------------------------------------
# Entorno de modelación: VIX, IPC, TIIE a 28 días y Bono M de 7 a 10 años
# -----------------------------------------------------------------------------

# Rendimiento al vencimiento del Bono M a partir del precio sucio.
# Convención del Banco de México: cupones cada 182 días sobre un valor nominal
# de 100 y tasa anualizada en base 360.
ytm_bono <- function(P, plazo, cupon) {
  if (!is.finite(P) || !is.finite(plazo) || !is.finite(cupon) ||
      plazo <= 0 || P <= 0) return(NA_real_)
  N <- max(1L, as.integer(ceiling(plazo / 182)))
  d <- plazo - (N - seq_len(N)) * 182
  C <- cupon * 182 / 360
  f <- function(y) {
    z <- 1 + y * 182 / 360
    sum(C * z^(-d / 182)) + 100 * z^(-plazo / 182) - P
  }
  r <- try(stats::uniroot(f, interval = c(1e-8, 1.5), tol = 1e-12)$root,
           silent = TRUE)
  if (inherits(r, "try-error")) NA_real_ else 100 * r
}

# Filtra el vector de precios, calcula el rendimiento al vencimiento e
# identifica los reemplazos del título de referencia. En un día sin reemplazo el
# plazo residual disminuye exactamente los días naturales transcurridos;
# cualquier desviación, o un cambio de cupón, señala un título distinto.
preparar_bono <- function(bono) {
  bono <- bono[is.finite(bono$Plazo) & is.finite(bono$Precio_Limpio) &
                 is.finite(bono$Precio_Sucio) & is.finite(bono$Cupon) &
                 bono$Precio_Limpio > 0 & bono$Plazo > 0, ]
  bono <- bono[order(bono$Fecha), ]
  bono$YTM <- vapply(seq_len(nrow(bono)), function(i)
    ytm_bono(bono$Precio_Sucio[i], bono$Plazo[i], bono$Cupon[i]), numeric(1))

  dias_cal <- c(NA_integer_, as.integer(diff(bono$Fecha)))
  d_plazo  <- c(NA_real_,    diff(bono$Plazo))
  d_cupon  <- c(NA_real_,    diff(bono$Cupon))
  bono$Cambio_referencia <-
    (!is.na(dias_cal) & !is.na(d_plazo) & abs(d_plazo + dias_cal) > 0.5) |
    (!is.na(d_cupon)  & abs(d_cupon) > 1e-10)
  bono$Cambio_referencia[1] <- FALSE
  bono$ID_referencia <- cumsum(bono$Cambio_referencia)
  bono
}

# Último cierre del VIX estrictamente anterior a cada fecha de corte
vix_antes_de <- function(corte, vix_ok) {
  x   <- as.numeric(corte)
  ind <- findInterval(x - 1e-6, as.numeric(vix_ok$Fecha))
  ind[is.na(x) | ind < 1L] <- NA_integer_
  data.frame(VIX_pred = vix_ok$VIX[ind], Fecha_VIX = vix_ok$Fecha[ind])
}

# Constructor común de las muestras núcleo y ampliada
construir_muestra <- function(fechas, niv, panel, ipc, tiie, vix_ok, maestro,
                              bono = NULL, fecha_cambio_tiie = "2025-01-01") {
  fechas <- sort(fechas)
  d <- data.frame(Fecha = fechas)

  j <- match(fechas, niv$fecha)
  for (s in panel) {
    d[[s]] <- niv[[s]][j]
    d[[paste0("R_", s)]] <- c(NA_real_, 100 * diff(log(d[[s]])))
  }

  d$IPC       <- ipc$IPC[match(fechas, ipc$Fecha)]
  d$TIIE28    <- tiie$TIIE28[match(fechas, tiie$Fecha)]
  d$R_IPC     <- c(NA_real_, 100 * diff(log(d$IPC)))
  d$D_TIIE_pb <- c(NA_real_, 100 * diff(d$TIIE28))

  if (!is.null(bono)) {
    k          <- match(fechas, bono$Fecha)
    d$YTM      <- bono$YTM[k]
    d$Plazo    <- bono$Plazo[k]
    id_ref     <- bono$ID_referencia[k]
    d$D_YTM_pb <- c(NA_real_, 100 * diff(d$YTM))
    # Un cambio que conecta dos referencias distintas no es un cambio de mercado
    d$D_YTM_pb[c(FALSE, diff(id_ref) != 0L)] <- NA_real_
  }

  paso <- match(fechas, maestro)
  d$Salto_maestro <- c(NA_integer_, diff(paso))
  d$Multidia <- as.integer(!is.na(d$Salto_maestro) & d$Salto_maestro > 1L)

  # El VIX entra con el último cierre anterior a la apertura de la ventana
  apertura  <- c(as.Date(NA_character_), utils::head(fechas, -1))
  vx        <- vix_antes_de(apertura, vix_ok)
  d$VIX_pred        <- vx$VIX_pred
  d$Fecha_VIX       <- vx$Fecha_VIX
  d$Rezago_VIX_dias <- as.integer(d$Fecha - d$Fecha_VIX)
  d$Log_VIX         <- log(d$VIX_pred)
  d$D_TIIE_2025     <- as.integer(d$Fecha >= as.Date(fecha_cambio_tiie))
  d
}
