# =============================================================================
# Fase 0 | 11. Composición del panel cambiario
#
# El dólar es el ancla del sistema y no es candidato a exclusión. Las cuatro
# divisas restantes reciben el mismo tratamiento con reglas de registro previo
# (config.yml, fase0$reglas_panel):
#   1. aporte del componente externo de al menos 20% de la varianza del cruce;
#   2. R2 del cruce contra MXN/USD de a lo sumo 0.80;
#   3. a lo sumo 5% de rendimientos nulos en el componente externo;
#   4. número de condición del panel resultante de a lo sumo 30. Si se excede,
#      se retira de forma iterativa la divisa cuya exclusión más lo reduce.
# El resultado (PANEL_FX) gobierna la dimensión del sistema en las fases
# siguientes. Cuadros 48 y 49.
# =============================================================================

reglas     <- CFG$fase0$reglas_panel
ANCLA      <- "MXN_USD"
CANDIDATAS <- names(MAPA)                # MXN/EUR, MXN/GBP, MXN/JPY, MXN/CNY
PANEL_MAX  <- c(ANCLA, CANDIDATAS)       # panel completo sometido a evaluación

kappa_cor <- function(cols) numero_condicion(ret[, cols])
kappa_max <- kappa_cor(PANEL_MAX)

# --- Cuadro 48. Matriz de decisión ----------------------------------------------
# El deterioro atribuido es el cociente entre el número de condición del panel
# completo y el del mismo panel sin la divisa evaluada.
si_no <- function(x) ifelse(x, "Sí", "No")
crit <- do.call(rbind, lapply(CANDIDATAS, function(cr) {
  ex <- MAPA[[cr]]$ext
  ap <- 100 * var(ret[[ex]]) / var(ret[[cr]])
  r2 <- cor(ret[[cr]], ret[[ANCLA]])^2
  pz <- 100 * mean(ret[[ex]] == 0)
  k_sin <- kappa_cor(setdiff(PANEL_MAX, cr))
  data.frame(Divisa = unname(ETIQ[cr]), ap = ap,
             pasa_ap = si_no(ap >= reglas$aporte_externo_min), r2 = r2,
             pasa_r2 = si_no(r2 <= reglas$r2_max), pz = pz,
             pasa_pz = si_no(pz <= reglas$nulos_max), k_sin = k_sin,
             deterioro = kappa_max / k_sin, row.names = NULL)
}))
pasa_individual <- crit$pasa_ap == "Sí" & crit$pasa_r2 == "Sí" & crit$pasa_pz == "Sí"

names(crit) <- c("Divisa", "Aporte externo (%)",
                 paste0(">= ", reglas$aporte_externo_min, "%"), "R2 vs MXN/USD",
                 sprintf("<= %.2f", reglas$r2_max), "Nulos comp. ext. (%)",
                 paste0("<= ", reglas$nulos_max, "%"), "Condición sin la divisa",
                 "Deterioro atribuido")
guardar_cuadro(crit, "cuadro48_matriz_de_decision_panel")

# --- Cuadro 49. Umbral de condicionamiento aplicado al panel --------------------

PANEL_FX <- c(ANCLA, CANDIDATAS[pasa_individual])
while (length(PANEL_FX) > 2L && kappa_cor(PANEL_FX) > reglas$condicion_max) {
  cand <- setdiff(PANEL_FX, ANCLA)
  k    <- vapply(cand, function(z) kappa_cor(setdiff(PANEL_FX, z)), numeric(1))
  PANEL_FX <- setdiff(PANEL_FX, cand[which.min(k)])
}

paneles <- list(
  `Panel completo (todas las candidatas)` = PANEL_MAX,
  `Panel retenido tras los criterios individuales` = c(ANCLA, CANDIDATAS[pasa_individual]),
  `Panel final` = PANEL_FX)
paneles <- paneles[!duplicated(vapply(paneles, paste, character(1), collapse = "+"))]

cond_tab <- do.call(rbind, lapply(names(paneles), function(nm) {
  p <- paneles[[nm]]
  data.frame(Panel = nm, `Composición` = paste(unname(ETIQ[p]), collapse = ", "),
             `Series` = length(p), `Número de condición` = kappa_cor(p),
             umbral = si_no(kappa_cor(p) <= reglas$condicion_max),
             check.names = FALSE, row.names = NULL)
}))
names(cond_tab)[5] <- paste0("<= ", reglas$condicion_max)
guardar_cuadro(cond_tab, "cuadro49_condicionamiento_panel")

message("  Panel cambiario: ", paste(unname(ETIQ[PANEL_FX]), collapse = ", "))
guardar_procesado(data.frame(serie = PANEL_FX, etiqueta = unname(ETIQ[PANEL_FX])),
                  "panel_fx")
