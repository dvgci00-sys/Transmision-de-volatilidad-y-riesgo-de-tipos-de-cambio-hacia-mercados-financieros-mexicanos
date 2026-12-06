# =============================================================================
# Fase 0 | 08. Memoria larga condicionada a cambios estructurales
#
# Geweke y Porter-Hudak con tres anchos de banda y R/S modificado de Lo sobre
# |e_t|, antes y después de sustraer la media de cada régimen de Bai y Perron.
# La regla de decisión sobre FIGARCH está en docs/fase0.md. Cuadros 33 a 35.
# =============================================================================

# --- Cuadro 33. GPH sobre |e_t| sin ajustar por régimen -------------------------
gph_tab <- do.call(rbind, lapply(SER_A, function(s)
  cbind(Serie = unname(ETIQ[s]), gph_multi(abs(resid_media[[s]])))))
guardar_cuadro(gph_tab, "cuadro33_memoria_gph")

# --- Cuadro 34. R/S modificado de Lo sobre |e_t| --------------------------------
# Región de no rechazo al 5%: [0.809, 1.862]; ancho q de Andrews (1991)
lo_tab <- do.call(rbind, lapply(SER_A, function(s)
  cbind(Serie = unname(ETIQ[s]), lo_rs(abs(resid_media[[s]])))))
names(lo_tab) <- c("Serie", "Estadístico V", "Ancho q", "Decisión al 5%")
guardar_cuadro(lo_tab, "cuadro34_memoria_lo")

# --- Cuadro 35. Memoria larga antes y después del ajuste por régimen ------------
comp_mem <- do.call(rbind, lapply(SER_A, function(s) {
  y  <- abs(resid_media[[s]])
  ya <- ajusta_regimen(y, bp_res[[s]]$breakpoints)
  g0 <- fracdiff::fdGPH(y,  bandw.exp = 0.6)
  g1 <- fracdiff::fdGPH(ya, bandw.exp = 0.6)
  l0 <- lo_rs(y); l1 <- lo_rs(ya)
  data.frame(Serie = unname(ETIQ[s]),
             `d sin ajustar` = g0$d, `t sin ajustar` = g0$d / g0$sd.as,
             `d ajustado` = g1$d, `t ajustado` = g1$d / g1$sd.as,
             `Reducción (%)` = 100 * (1 - g1$d / g0$d),
             `V de Lo sin ajustar` = l0$V, `V de Lo ajustado` = l1$V,
             check.names = FALSE, row.names = NULL)
}))
guardar_cuadro(comp_mem, "cuadro35_memoria_ajustada_por_regimen")
