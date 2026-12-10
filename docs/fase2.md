# Fase 2: conectividad y transmisión del riesgo hacia los mercados mexicanos

La Fase 2 mide cuánto del riesgo de los mercados financieros mexicanos se asocia con el riesgo cambiario del peso. Toma de la Fase 1 la volatilidad condicional, los residuos estandarizados y el déficit esperado (ES) de los cuatro cruces del panel principal (MXN/USD, MXN/EUR, MXN/GBP y MXN/JPY), construye los mismos objetos para tres mercados mexicanos de referencia (el S&P/BMV IPC, la TIIE a 28 días y el Bono M de 7 a 10 años) y estima, sobre un calendario común, la conectividad de Diebold y Yilmaz entre ambos bloques y la dependencia de cola por Delta CoVaR y conectividad cuantílica. Los resultados se leen como transmisión predictiva, no como contagio ni como causalidad.

De esta fase salieron dos artículos: "Conectividad de volatilidad y riesgo entre tipos de cambio y los mercados financieros mexicanos" (Capítulo 4 de la tesis) y "Riesgo de cola condicional entre tipos de cambio y los mercados financieros mexicanos" (Capítulo 5).

## Diseño

| Elemento | Decisión |
|---|---|
| Nodos | Cuatro cruces del peso y tres mercados mexicanos: IPC (rendimiento logarítmico, %), TIIE a 28 días y Bono M (cambios en puntos base) |
| Calendario | Fechas de la H.10 con cierre mexicano válido; los niveles se alinean antes de diferenciar, de modo que un feriado mexicano produce un rendimiento cambiario de varios días (fechas de horizonte múltiple, marcadas) |
| Muestras | S1, del 19 de mayo de 2003 al 31 de diciembre de 2024 (5 232 cambios), con siete nodos; S3, extendida al 14 de agosto de 2026; S3T, la extendida sin la TIIE (seis nodos) |
| Alineaciones | A: el movimiento cambiario del día t con el cierre mexicano de t (principal); B: el del día t + 1 (robustez obligatoria, porque la H.10 se fija al mediodía de Nueva York) |
| Orientación | La pérdida es el movimiento adverso con signo positivo: depreciación del peso, caída del IPC, alza de la TIIE y alza del rendimiento del Bono M |
| Modelos de los receptores | Tabla de decisión D2.7, fijada antes de estimar: los diagnósticos de asimetría (Engle y Ng) y memoria larga (GPH y Whittle local) eligen dos candidatos, que se comparan fuera de muestra con QLIKE y Diebold y Mariano sobre la partición de la Fase 1 |
| Riesgo de cola | GARCH-EVT con la Pareto generalizada de la Fase 1 (ventana de 1 000 residuos, actualizada cada 20); t sesgada y simulación histórica filtrada como comparación; regla de evaluabilidad de la cola (Enmienda E03) |
| Conectividad | GFEVD de un VAR (orden por BIC, horizonte de 10 días) con ConnectednessApproach 1.0.4, validada contra una reimplementación; ventana móvil de 250 observaciones |
| Inferencia | Bootstrap de bloques móviles de 500 réplicas; la longitud del bloque se elige en la rejilla 18, 60, 120 y 250 con una salvaguarda de centrado (E04.1 y E05.1); Holm dentro de cada familia de hipótesis |
| Dependencia de cola | Delta CoVaR por regresión cuantílica con variables de estado (W01), sin ellas (W02), sobre residuos estandarizados (W03) y por excedencia (W04); conectividad cuantílica (QVAR) en 0.05, 0.50 y 0.95 |

Los parámetros, semillas y reglas están en el bloque `fase2` de `config.yml`. Los episodios de estrés que gobiernan H2.3 se fijaron antes de estimar: los cuatro primeros son la partición ex ante de la Fase 0 y los tres últimos los del plan de análisis.

## Hipótesis y puntos de decisión

| Hipótesis | Regla | Etapa |
|---|---|---|
| H2.1 | NET del bloque cambiario positivo, con intervalo bootstrap que excluye el cero, en S1 sigma A | 2.3 |
| H2.2 | El Bono M es el mayor receptor desde el bloque cambiario y la TIIE el menor | 2.3 |
| H2.3 | TCI móvil promedio por episodio mayor que la mediana más una desviación en al menos 4 de 7 episodios | 2.3 |
| H2.4 | Delta CoVaR al 0.99 distinto de cero en 2 de 3 receptores por cruce y QCI en 0.95 mayor que en 0.50 | 2.4 |
| H2.5 | Delta CoVaR normalizado menor sobre residuos estandarizados (W03) que en W01 en la mayoría de los pares | 2.4 |
| H2.7 | Diferencia máxima entre las matrices de riesgo y de volatilidad menor que 5 pp y correlación de los TCI móviles mayor que 0.95 | 2.3 |
| H2.8 | Ninguna distribución alternativa supera a la t sesgada | 2.1 |
| H2.10 | El signo de H2.1 y el orden de H2.2 sobreviven en la alineación B y el rango de dos órdenes extremos de Cholesky no pasa de 10 pp | 2.3 |

En los artículos las hipótesis se renumeraron: H1 = H2.1, H2 = H2.2, H3 = H2.10, H4 = H2.3, H5 = H2.7 (artículo 2), H6 = H2.4 y H7 = H2.5 (artículo 3). H2.6 y H2.9 dependían de etapas que no se ejecutaron (2.5 y 2.6).

## Scripts y resultados

Los scripts de `scripts/fase2_conectividad_riesgo/` se ejecutan en orden con `00_ejecutar_fase2.R`. Cada uno lee de `data/processed/fase2/` lo que necesita de los anteriores (`etapa20.rds` a `etapa24.rds`), de modo que puede volver a ejecutarse solo. Los cuadros se guardan en `output/fase2/<etapa>/cuadros/` con el número que tienen en el documento de cada etapa; los cuadros de procedencia, firmas y controles de cierre de esos documentos no se reproducen, porque documentaban la cadena de archivos de la corrida original, y tampoco los que solo citaban cifras de la Fase 0 (están en `output/fase0/`).

| Script | Etapa | Contenido | Carpeta |
|---|---|---|---|
| `01_etapa2_0_infraestructura.R` | 2.0 | Lectura de las fuentes, Bono M con la corrección del cupón, TIIE en fecha de determinación, cambios de la tasa objetivo, calendario común, sistemas S1, S3 y S3T con las alineaciones A y B, paneles cambiarios de la Fase 1, orientación de pérdidas, episodios y validación de la GFEVD con procesos simulados | `etapa2_0_infraestructura` |
| `02_etapa2_1_falsificacion_distribucional.R` | 2.1 | REF, P01 y P02 sobre las dinámicas canónicas de los cruces, en muestra completa y en los 83 bloques; criterio bayesiano, Kupiec, Berkowitz, Amisano y Giacomini ponderado en colas, cobertura condicional y decisión sobre H2.8 | `etapa2_1_distribucion` |
| `03_etapa2_2_mercados_mexicanos.R` | 2.2 | Descriptivos, diagnósticos de D2.7, Hill, BDS, selección fuera de muestra, canónico de muestra completa, riesgo de cola histórico y retrocontrastado, evaluabilidad de la cola, cronología de quiebres y paneles para 2.3 y 2.4 | `etapa2_2_mercados_mexicanos` |
| `04_etapa2_3_conectividad.R` | 2.3 | Conectividad estática y bootstrap, órdenes de Cholesky, conectividad móvil, episodios, semejanza entre los sistemas de riesgo y de volatilidad, extensión a 2025 y 2026, robusteces y veredictos | `etapa2_3_conectividad` |
| `05_etapa2_4_riesgo_extremo.R` | 2.4 | Delta CoVaR W01 a W04 con bootstrap e inferencia analítica, conectividad cuantílica estática y móvil, dinámica, retrocontraste, traducción económica, robusteces y veredictos de H2.4 y H2.5 | `etapa2_4_riesgo_extremo` |
| `06_articulo_2.R` | Artículo 2 | Tablas, figura y cifras del texto del artículo de conectividad, con el diagnóstico de estabilidad de los VAR móviles | `articulo_2` |
| `07_articulo_3.R` | Artículo 3 | Tablas, figuras y cifras del texto del artículo de riesgo de cola | `articulo_3` |
| `08_articulo_2_robustez.R` | Artículo 2 | Robustez adicional pedida en el dictamen de la revista: nulo sin dinámica cruzada, control por el VIX, VAR con estructura HAR y en primeras diferencias, composición del bloque cambiario, ventana de 500 y persistencia de los paneles | `articulo_2` |
| `09_articulo_3_revision.R` | Artículo 3 | Cálculos adicionales pedidos en el dictamen de la revista: Delta CoVaR con el escenario del emisor fijo, filtrado separado del emisor y del receptor con remuestreo pareado, conectividad cuantílica con las matrices centrada y no centrada (estática y móvil, total y de los cruces hacia cada mercado) y figuras del artículo revisado | `articulo_3` |
| `10_articulo_2_revision.R` | Artículo 2 | Cálculos adicionales de la revisión del dictamen: remuestreo de residuos del VAR por bloques móviles (intervalos de las métricas direccionales y nulo sin dinámica cruzada, junto al silvestre del guion 08), sistema principal sin la TIIE y episodios con un criterio objetivo (VIX y volatilidad del MXN/USD) | `articulo_2` |
| `11_articulo_2_tvp_var.R` | Artículo 2 | Conectividad dinámica con un VAR de parámetros variables (TVP-VAR), sin ventana móvil: regla de H4, criterio objetivo y NET del bloque cambiario, con los factores de Antonakakis et al. (2020) y con los valores por omisión de ConnectednessApproach | `articulo_2` |

Las Etapas 2.1 a 2.4 guardan lo costoso en `data/processed/fase2/` (ajustes por bloque, réplicas, ventanas móviles) y se reanudan donde quedaron. La caché lleva la huella del código de estimación y de los insumos, de modo que un cambio en cualquiera obliga a reestimar. `FASE2_TRABAJADORES` fija el número de procesos en paralelo y `FASE2_MODO=piloto` ejecuta las Etapas 2.3 y 2.4 con menos réplicas, solo para probar el código (no reproduce la tesis).

## Correspondencia con los artículos

Los scripts `06_articulo_2.R` y `07_articulo_3.R` arman las tablas y figuras de los artículos con los objetos de las etapas, sin reestimar nada, y guardan en `cifras_del_texto.csv` las cifras que cita cada texto (con la sección del artículo en que aparecen). La numeración es la de las versiones enviadas a las revistas; la Tabla 2 del artículo 2 (reglas de decisión) es texto y está arriba, en "Hipótesis y puntos de decisión".

| Artículo 2 (Capítulo 4) | Archivo en `output/fase2/articulo_2/` | Origen |
|---|---|---|
| Tabla 1. Sistemas estimados | `cuadros/tabla1_sistemas.csv` | Etapa 2.3, Cuadro 2 |
| Tabla 3. Matriz de conectividad de la volatilidad | `cuadros/tabla3_matriz_de_volatilidad.csv` | Etapa 2.3, Cuadro 9 |
| Tabla 4. Métricas direccionales con intervalos bootstrap | `cuadros/tabla4_inferencia_de_las_metricas_direccionales.csv` | Etapa 2.3, Cuadro 11 |
| Tabla 5. Horizonte, robustez y órdenes de Cholesky | `cuadros/tabla5_horizonte_robustez_y_cholesky.csv` | Etapa 2.3, Cuadros 19, 33 y 37 |
| Tabla 6. Episodios de estrés | `cuadros/tabla6_episodios.csv` | Etapa 2.3, Cuadros 22 y 23 |
| Tabla 7. Componente común del MXN/USD | `cuadros/tabla7_componente_comun_del_dolar.csv` | Etapa 2.3, Cuadro 36 |
| Figura 1. Conectividad móvil | `figuras/figura1_conectividad_movil.png` | Etapa 2.3, conectividad móvil |
| Estabilidad de los VAR móviles (sección 4.4) | `cuadros/cuadro_estabilidad_de_los_var_moviles.csv` y `cuadro_ventanas_fuera_del_eje.csv` | Calculado en el script del artículo |
| Robustez adicional del dictamen | `cuadros/robustez_nulo_sin_dinamica_cruzada.csv`, `robustez_especificaciones.csv`, `robustez_ventana_movil.csv`, `robustez_persistencia_de_los_paneles.csv` y `robustez_cifras_del_texto.csv` | Calculado en `08_articulo_2_robustez.R` |
| Revisión del dictamen: remuestreo de residuos | `cuadros/revision_intervalos_por_remuestreo.csv`, `revision_salvaguarda_por_remuestreo.csv`, `revision_veredicto_de_h1_por_remuestreo.csv`, `revision_contrastes_direccionales_por_remuestreo.csv`, `revision_longitud_automatica_de_los_residuos.csv` y `revision_corridas_del_remuestreo_de_residuos.csv` | Calculado en `10_articulo_2_revision.R` |
| Revisión del dictamen: nulo sin dinámica cruzada por esquema de remuestreo | `cuadros/revision_nulo_por_esquema_de_remuestreo.csv` | Calculado en `10_articulo_2_revision.R` |
| Revisión del dictamen: sistema principal sin la TIIE | `cuadros/revision_sistema_sin_tiie.csv` | Etapa 2.3 (red de seis nodos), comprobada en `10_articulo_2_revision.R` |
| Revisión del dictamen: episodios con un criterio objetivo | `cuadros/revision_episodios_con_criterio_objetivo.csv` | Calculado en `10_articulo_2_revision.R` |
| Revisión del dictamen: cifras del texto | `cuadros/revision_cifras_del_texto.csv` | Calculado en `10_articulo_2_revision.R` |
| Revisión del dictamen: conectividad con un TVP-VAR | `cuadros/revision_tvp_var_resumen.csv`, `revision_tvp_var_episodios.csv`, `revision_tvp_var_criterio_objetivo.csv`, `revision_tvp_var_serie_diaria.csv`, `revision_tvp_var_promedios_anuales.csv` y `revision_tvp_var_cifras_del_texto.csv`, y `figuras/figura_revision_tvp_var_tci.png` | Calculado en `11_articulo_2_tvp_var.R` |

El script `08_articulo_2_robustez.R` agrega las pruebas que pidieron los dictaminadores del artículo 2, sin reestimar ninguna etapa. El nulo sin dinámica cruzada es un VAR con solo rezagos propios y la covarianza contemporánea estimada: su GFEVD no depende del horizonte (es la matriz de correlaciones residuales al cuadrado, normalizada por filas), y su distribución muestral se obtiene con 2,000 réplicas de un bootstrap salvaje de diseño recursivo con un signo común por fecha (Gonçalves y Kilian, 2004), que conserva la covarianza contemporánea y la heterocedasticidad de los residuos; en cada réplica se estima el mismo VAR que en la especificación principal. El control global agrega como regresores exógenos el logaritmo del VIX predeterminado de la Etapa 2.0 (el mismo del artículo 3) y su rezago. Las especificaciones dinámicas alternativas son un VAR con estructura HAR (rezagos de 1, 5 y 22 días) y un VAR en primeras diferencias con orden por BIC; la composición del bloque se prueba sin cada cruce y solo con el MXN/USD. El NET de la ventana de 500 sale de las ventanas que la Etapa 2.3 dejó en caché, y la persistencia se describe con ADF y KPSS con constante (como en la Fase 0), el radio espectral del VAR y la longitud de bloque de Politis y White (2004) con la corrección de Patton et al. (2009). Antes de usarla, el script comprueba que la GFEVD reimplementada reproduce la de la Etapa 2.3 y que la caché de la ventana de 500 coincide con su Cuadro 34. Estas cifras no forman parte de `tests/verificar_fase2.R`.

El script `10_articulo_2_revision.R` agrega los cálculos de la revisión de diciembre de 2026 del artículo 2, sin reestimar ninguna etapa. El remuestreo de residuos por bloques móviles (Brüggemann, Jentsch y Trenkler, 2016) genera cada réplica con los coeficientes del VAR estimado, las mismas condiciones iniciales y bloques de sus residuos, centrados según su posición dentro del bloque, y reestima el VAR con el mismo número de rezagos; a diferencia del remuestreo de bloques de las series, no corta la dependencia que reproduce el VAR. La longitud de bloque es la de 18 observaciones que fijó el plan (`fase2$bootstrap$longitud_bloque`), con 9 y 36 como sensibilidad; la longitud automática de Politis y White aplicada a los cuadrados de los residuos, que se reporta, no pasa de 10. Con ese remuestreo se recalculan los intervalos de las métricas direccionales con la salvaguarda de centrado de E04.1, la regla de H1 de E04.1(e) y los contrastes direccionales con el ajuste de Holm; el veredicto con el remuestreo de la Etapa 2.3 no cambia y el nuevo se reporta a su lado. El nulo sin dinámica cruzada se calcula con dos esquemas: el silvestre del guion 08, con sus mismas semillas (reproduce su cuadro), y bloques de residuos del VAR sin restringir con los coeficientes del VAR diagonal. Para cada esquema se contrastan el NET del bloque y su exceso sobre el nulo analítico calculado con la covarianza de la misma muestra o réplica: el esquema silvestre deja esa covarianza casi fija y el de bloques la deja variar, de modo que solo el exceso es comparable entre ambos. El sistema principal sin la TIIE es la red de volatilidad de seis nodos de la Etapa 2.3, que el script reestima para comprobarla. Los episodios con un criterio objetivo comparan el TCI móvil de las ventanas del decil superior del VIX (cierre del mismo día) o de la volatilidad condicional del MXN/USD, en la fecha final o en promedio de la ventana, con el de las demás ventanas y con el umbral de H4; es descriptivo. Cada réplica fija su semilla, así que las cifras no dependen de `FASE2_TRABAJADORES`; con `ARTICULO2_PRUEBA=1` se usan 49 réplicas, solo para probar el script. Estas cifras no forman parte de `tests/verificar_fase2.R`.

El script `11_articulo_2_tvp_var.R` estima la conectividad dinámica del sistema principal de volatilidad (siete nodos, alineación simultánea) con el TVP-VAR de Antonakakis, Chatziantoniou y Gabauer (2020), sin reestimar ninguna etapa y como alternativa a la ventana móvil. Usa las funciones `BayesPrior`, `TVPVAR` y `TimeConnectedness` de ConnectednessApproach (las mismas que llama `ConnectednessApproach(model = "TVP-VAR")`) y, antes de estimar, comprueba que el panel de la Etapa 2.2 reproduce el VAR estático de la Etapa 2.3. Los coeficientes y la covarianza se actualizan en cada fecha con un filtro de Kalman, con un factor de olvido de 0.99 para los coeficientes y uno de decaimiento de 0.96 para la covarianza (los del artículo, que los toma de Koop y Korobilis, 2014), dos rezagos, horizonte de 10, descomposición generalizada y una distribución previa de MCO estimada con las primeras 250 observaciones. La sensibilidad usa los valores por omisión del paquete (0.99 en ambos factores y la previa con toda la muestra). La regla de H4, el criterio objetivo del guion 10 (con el cierre del VIX del mismo día) y el NET del bloque se evalúan en las fechas de las ventanas móviles (desde la observación 250), de modo que el umbral es comparable con el del TCI móvil y la distribución previa no pesa en la regla. Es descriptivo, no usa números aleatorios y no cambia el veredicto de H4. Estas cifras no forman parte de `tests/verificar_fase2.R`.

| Artículo 3 (Capítulo 5) | Archivo en `output/fase2/articulo_3/` | Origen |
|---|---|---|
| Tabla 1. Delta CoVaR principal | `cuadros/tabla1_covar_principal.csv` | Etapa 2.4, Cuadros 8 y 9 |
| Tabla 2. Sensibilidades | `cuadros/tabla2_sensibilidades.csv` | Etapa 2.4, Cuadro 39 |
| Tabla 3. Delta CoVaR sobre residuos estandarizados | `cuadros/tabla3_covar_sobre_residuos.csv` | Etapa 2.4, Cuadro 14 |
| Tabla 4. Normalizado sobre pérdidas y residuos (H2) | `cuadros/tabla4_normalizado_perdidas_y_residuos.csv` | Etapa 2.4, Cuadros 15 y 16 |
| Tabla 5. Conectividad cuantílica estática | `cuadros/tabla5_conectividad_cuantilica.csv` | Etapa 2.4, Cuadros 27 y 29 |
| Tabla 6. Cobertura de la predicción móvil | `cuadros/tabla6_cobertura_de_la_prediccion_movil.csv` | Etapa 2.4, Cuadros 34 y 35 |
| Tabla 7. Magnitudes económicas | `cuadros/tabla7_magnitudes_economicas.csv` | Etapa 2.4, Cuadros 36, 37 y 50 |
| Figuras 1 y 2. Delta CoVaR móvil y conectividad cuantílica móvil | `figuras/figura1_covar_movil.png`, `figuras/figura2_conectividad_cuantilica_movil.png` | Etapa 2.4 |
| Revisión del dictamen: escenario fijo del emisor | `cuadros/revision_escenario_fijo.csv` | Calculado en `09_articulo_3_revision.R` |
| Revisión del dictamen: filtrado separado del emisor y del receptor | `cuadros/revision_filtrado_separado.csv` y `revision_salvaguarda_filtrado_separado.csv` | Calculado en `09_articulo_3_revision.R` |
| Revisión del dictamen: conectividad cuantílica con las matrices M y S | `cuadros/revision_conectividad_estatica.csv`, `revision_conectividad_movil.csv` y `revision_conectividad_movil_brechas.csv` | Calculado en `09_articulo_3_revision.R` |
| Revisión del dictamen: figuras del artículo revisado | `figuras/figura1_covar_movil_revision.png` y `figuras/figura2_conectividad_cuantilica_M_y_S.png` (series en `cuadros/revision_covar_movil_series.csv` y `revision_conectividad_movil.csv`) | Calculado en `09_articulo_3_revision.R` |

El script `09_articulo_3_revision.R` agrega los cálculos que pidieron los dictaminadores del artículo 3, sin reestimar ningún filtro ni ninguna etapa. Reconstruye las matrices de pérdidas y de residuos de la Etapa 2.4 y, antes de usarlas, comprueba que reproducen sus Delta CoVaR, su normalizado de H2 y sus índices de conectividad estáticos y móviles. El escenario fijo evalúa los cuantiles 0.95 y 0.99 del receptor con el mismo estado del emisor (su percentil 99 frente a su mediana): como el Delta CoVaR es la pendiente cuantílica por la distancia entre los dos estados del emisor, basta cambiar esa distancia. El filtrado separado estima en 0.99 dos variantes con los controles de la principal (solo el emisor estandarizado y solo el receptor estandarizado) y acompaña los cambios del Delta CoVaR normalizado respecto de las pérdidas con un remuestreo de bloques móviles pareado: las cuatro matrices comparten filas, cada réplica usa los mismos índices en las cuatro y las semillas son las de la Etapa 2.4. La longitud de bloque sale de la rejilla (18, 60, 120 y 250) y de la salvaguarda de centrado registradas en esa etapa, aplicadas a cada variante; si ninguna longitud la cumple en las cuatro, los intervalos se calculan con bloques de 250 y se rotulan como descriptivos. La conectividad cuantílica se recalcula con la matriz de segundos momentos no centrada de los residuos (la convención de ConnectednessApproach) y con la centrada, con los mismos coeficientes en cada ventana, y se reporta por separado lo que los cuatro cruces aportan al IPC, al Bono M y a la TIIE; la sensibilidad con la configuración de Chatziantoniou, Gabauer y Stenfors (2021) usa ventanas de 200 observaciones y horizonte de 20. Con `ARTICULO3_PRUEBA=1` el remuestreo usa 49 réplicas, solo para probar el script. Estas cifras no forman parte de `tests/verificar_fase2.R`.

## Verificación

`tests/verificar_fase2.R` compara 252 cifras con `tests/referencia_fase2.csv`, después de ejecutar la fase en modo completo. Las de origen `tesis` (207) son cifras de los documentos de las etapas o de los artículos que no dependen de las correcciones del apartado siguiente: las Etapas 2.0 y 2.1 completas, los diagnósticos y el modelo canónico de cada mercado en la 2.2, los modelos de fEGarch, la cronología de quiebres, la conectividad de los cambios diarios, la conectividad cuantílica, el Delta CoVaR hacia la TIIE y los veredictos de todas las hipótesis. Las de origen `corregida` (45) son las que esas correcciones modifican (puntos 1 y 2), con el valor de este repositorio.

Coinciden todas en la computadora del autor (Windows 11, R 4.5.2), que generó los resultados de `output/fase2/`, y en el entorno de prueba (Linux, R 4.5.2). El bootstrap del sistema de cambios diarios, que no depende de la corrección, reproduce exactamente los intervalos del artículo 2 (índice total de 44.55 con intervalo percentil [41.59, 47.07] y NET del bloque cambiario de 21.26 con [17.18, 26.30]), y lo mismo ocurre con los intervalos del Delta CoVaR hacia la TIIE en el artículo 3, lo que confirma que los remuestreos consumen la secuencia aleatoria como en la tesis. Las Etapas 2.0 y 2.1 reproducen los documentos de la tesis cuadro por cuadro, salvo el contraste de Amisano y Giacomini de la 2.1 (punto 3 del apartado siguiente). Con `cota_media_rugarch: null`, que ejecuta el procedimiento de la tesis, la Etapa 2.3 reproduce la matriz de conectividad del artículo 2 con diferencias de 0.03 pp como máximo (índice total de 38.78 frente a 38.77) y la 2.4 reproduce la conectividad cuantílica exactamente y el Delta CoVaR con diferencias de hasta 0.006 pp en el IPC y 0.01 pb en el Bono M; esas diferencias provienen de los ajustes de rugarch descritos en el punto 1.

## Diferencias con la tesis

### 1. Cota de la media en rugarch

Es el mismo problema que se corrigió en la Fase 1 (`docs/fase1.md`, "Cota de la media en rugarch"). La Etapa 2.2 estima el GARCH(1,1), el GJR-GARCH y el EGARCH de los tres mercados con rugarch sobre series centradas y media constante; sin una cota explícita, rugarch limita la media a más o menos cien veces el valor absoluto de la media muestral, que en una serie centrada es del orden de 1e-16, y el óptimo alcanzado pasa a depender del ruido de punto flotante. Con el procedimiento de la tesis, la media del canónico del IPC queda en 4.6e-16 y su log-verosimilitud en -8,014.62 en la computadora del autor y en -8,014.64 en el entorno de prueba, y la prueba BDS sobre los residuos del GARCH(1,1) de la TIIE vale 1.82 en el documento de la etapa y 0.51 en el entorno de prueba con el mismo código. Esas cifras no pueden reproducirse en otra computadora.

El repositorio fija la cota en `fase2$mercados$cota_media_rugarch: 1` (en las unidades de cada serie: por ciento en el IPC, puntos base en la TIIE y el Bono M); con `null` se ejecuta el procedimiento de la tesis, solo con fines ilustrativos. FIEGARCH (fEGarch), la simulación histórica filtrada y todo lo que no usa los ajustes de rugarch de los mercados no cambian. Lo que cambia y en cuánto (la columna del repositorio es la de `output/fase2/`):

| Cifra | Tesis | Repositorio |
|---|---|---|
| Tabla D2.7 y modelo canónico de cada mercado | GARCH(1,1) en IPC y Bono M; FIEGARCH en TIIE | Igual |
| Diebold y Mariano, valor p (IPC; TIIE; Bono M) | 0.739; 4.5e-05; 0.440 | 0.737; 1.5e-04; 0.526 |
| Log-verosimilitud del canónico (IPC; Bono M) | -8,014.62; -18,402.47 | -8,014.58; -18,401.79 |
| Persistencia del canónico (IPC; Bono M) | 0.9823; 0.9803 | 0.9832; 0.9804 |
| BDS con bootstrap, TIIE, dimensión 3 | No rechaza (p = 0.143) | Inconcluso por error de Monte Carlo (p de Holm = 0.052) |
| Índice total de volatilidad, S1, alineación A | 38.77 | 38.82 |
| NET del bloque cambiario (A; B) | 18.71; 32.59 | 18.75; 32.97 |
| Recibido desde el bloque cambiario (IPC; Bono M; TIIE) | 15.89; 14.54; 1.44 | 15.94; 14.74; 1.44 |
| Índice total y NET del sistema de déficit esperado | 44.50; 17.94 | 44.56; 18.01 |
| Rango de Cholesky del NET (volatilidad; déficit esperado) | 39.70; 35.88 | 40.32; 36.55 |
| H5: diferencia máxima; correlación de los índices móviles | 2.50; 0.9971 | 2.49; 0.9971 |
| Umbral de H4; episodios que lo superan | 51.66; 2 de 7 | 51.68; 2 de 7 |
| Delta CoVaR principal en 0.99 hacia el IPC (recorrido) | 0.313 a 0.428 | 0.311 a 0.430 |
| Delta CoVaR principal en 0.99 hacia el Bono M (recorrido) | 3.17 a 4.47 | 3.07 a 4.46 |
| H2 del artículo 3: pares con menor normalizado (con signo; en magnitud) | 8 y 6 de 12 | 8 y 6 de 12 |
| Pares hacia el Bono M cuyo intervalo básico excluye el cero (bloques de 250) | 3 | 2 |
| Ruta analítica: menor valor p sin ajustar | 0.096 (MXN/EUR hacia Bono M) | 0.073 (MXN/JPY hacia Bono M) |
| Sensibilidad del Bono M por año de duración (pesos por millón) | 424.1 | 411.1 |

Ningún veredicto cambia: H2.1 queda sin veredicto inferencial, H2.2, H2.3 y H2.10 no se cumplen, H2.7 se cumple, H2.4 queda no evaluable y H2.5 cumple su regla formal sin atenuación de magnitud. Las cifras de los artículos que más se mueven son las del Delta CoVaR hacia el Bono M (por ejemplo, de 4.19 a 3.98 pb desde el MXN/EUR), porque la volatilidad del receptor entra como variable de estado y el ajuste en el percentil 99 descansa en unas cincuenta observaciones.

### 2. Controles de la capa contemporánea del Delta CoVaR

La especificación del Delta CoVaR declara rezagadas una observación las variables de estado que no son el VIX (la volatilidad condicional del receptor y el cambio del rendimiento del Bono M), y la capa contemporánea de las robusteces (Etapa 2.4, Cuadro 39; artículo 3, Tabla 2) debía cambiar solo la datación del evento del emisor. En el código de la tesis, la matriz contemporánea fechaba también esos controles en el mismo día que la pérdida del receptor. Con el Bono M como receptor, el control del cambio del rendimiento del Bono M era entonces idéntico a la variable dependiente: la regresión cuantílica ajusta sin error, la pendiente del cruce vale cero salvo ruido de máquina y su signo depende de la plataforma (con el mismo código, 8 signos iguales a los de la base en la computadora del autor y 10 en el entorno de prueba; 9 en la tesis). Los cuatro pares hacia el Bono M de esa capa no medían nada, y el resto de la capa mezclaba el evento contemporáneo con controles contemporáneos.

El repositorio toma los controles de la matriz rezagada, fecha por fecha, y del armado contemporáneo solo la pérdida y el valor en riesgo del emisor (`fase2$riesgo_extremo$controles_rezagados_en_capa_contemporanea: true`; con `false` se ejecuta la capa de la tesis). Ninguna otra cifra cambia, porque la capa contemporánea solo se reporta como sensibilidad:

| Capa contemporánea | Tesis | Repositorio |
|---|---|---|
| Observaciones | 5,232 | 5,231 |
| Magnitud media normalizada (la base: 1.183) | 1.755 | 1.129 |
| Correlación con la base | 0.917 | 0.978 |
| Signos iguales a los de la base | 9 de 12 | 11 de 12 |

La lectura cambia: con los controles bien datados, el evento contemporáneo no eleva la magnitud media del Delta CoVaR (1.129 frente a 1.183 de la base) y conserva 11 de 12 signos; el único que cambia es el del MXN/USD hacia la TIIE. El aumento a 1.755 y los tres signos distintos que reportó la tesis provenían de la datación de los controles, no del comovimiento del mismo día.

### 3. Ajustes heredados en la Etapa 2.1

El documento de la Etapa 2.1 importó los ajustes de fEGarch de una compilación anterior del mismo cuaderno (versión 1.0), cuyo procedimiento de arranque no se conservó, y solo reestimó 45 bloques de MXN/EUR con P02. El repositorio reestima los 1,008 ajustes con el procedimiento final. El criterio bayesiano, la cobertura y la decisión sobre H2.8 coinciden exactamente; el parámetro de forma de REF difiere en la quinta cifra decimal y el estadístico de Amisano y Giacomini en la segunda o la tercera según el cruce (por ejemplo, -1.858 frente a -1.851 en MXN/JPY con P01). En MXN/USD con P01, el único con un valor p de Holm cercano a 0.05, la computadora del autor reproduce el documento (2.495 y 0.0504); en el entorno de prueba son 2.497 y 0.0501, también sobre 0.05.

### 4. Diferencias de plataforma

Con el mismo código y los mismos datos, la mayoría de los cuadros de la computadora del autor (Windows) y del entorno de prueba (Linux) coinciden en todas sus cifras o difieren en la tercera cifra significativa o más allá. Las excepciones provienen de óptimos que están en una frontera o que no son únicos, y ninguna cambia un veredicto:

- La cadena fuera de muestra de FIEGARCH en la TIIE (fEGarch), cuyo parámetro de grados de libertad está en la frontera de 2.02, termina con una pérdida QLIKE de 4.8690 en Windows, igual que en el documento de la etapa, y de 4.8731 en Linux, aunque el canónico de muestra completa coincide en todos sus parámetros. Por ello la TIIE tiene déficit esperado de Pareto en 5 de 50 bloques del retrocontraste en Windows y en 6 en Linux, y en la comparación del déficit esperado por valores extremos con el de la t sesgada (Etapa 2.2, Cuadro 51) la fila de la TIIE se calcula sobre 98 días en Windows y 118 en Linux. La regla de evaluabilidad excluye a la TIIE en ambos casos.
- La ruta analítica del Delta CoVaR (E06.1) estima la densidad de Hendricks y Koenker con ajustes en los cuantiles 0.985 y 0.995, que descansan en unas pocas decenas de observaciones y cuya solución es sensible a la aritmética de punto flotante. Algunos errores estándar difieren hasta en una tercera parte entre plataformas; el menor valor p sin ajustar es 0.073 en Windows y 0.078 en Linux (MXN/JPY hacia el Bono M en ambos) y ninguno sobrevive a Holm.
- Los contrastes de Monte Carlo heredan las pequeñas diferencias de los parámetros que simulan: en el BDS con bootstrap de la TIIE (dimensión 3) el valor p de Holm es 0.052 en Windows y 0.054 en Linux.
- En la cobertura dentro de muestra del canónico del Bono M al 5% hay 281 excepciones en Windows y 282 en Linux; la cobertura condicional se rechaza en ambos casos.

Las tolerancias de `tests/referencia_fase2.csv` dejan fuera estas cifras.

### 5. Lo que no se reproduce

Los cuadros de procedencia, firmas y controles de cierre de los documentos de las etapas, y los que solo citaban cifras de la Fase 0 (el apéndice del yuan de la Etapa 2.4), no se regeneran. El diagnóstico de estabilidad de los VAR móviles del artículo 2 se calculó después del protocolo con un script auxiliar; el repositorio lo calcula en `06_articulo_2.R`.

## Tiempo de cómputo

En la computadora del autor (Windows 11, con el número de procesos por omisión), la fase completa tardó cinco horas y media: menos de un minuto la Etapa 2.0, 45 minutos la 2.1, tres horas y 23 minutos la 2.2, 46 minutos la 2.3 y 35 minutos la 2.4; los scripts de los artículos, menos de un minuto, y el de robustez adicional del artículo 2, alrededor de un minuto. En la 2.2, la cronología de quiebres de Bai y Perron tomó por sí sola unas dos horas, porque strucchange calcula el triángulo de sumas de cuadrados (de orden T al cuadrado) de los tres mercados y del MXN/USD, uno tras otro, en un solo proceso.

En el entorno de prueba (Linux, dos núcleos y dos procesos), la Etapa 2.0 tardó unos minutos; la 2.1, 80 minutos (1,008 ajustes de fEGarch); la 2.2, alrededor de hora y media (los pronósticos de FIEGARCH fuera de muestra y la cronología de quiebres de Bai y Perron, de diez a veinte minutos por mercado, concentran el tiempo); la 2.3, 37 minutos (la conectividad móvil de 18 sistemas y el bootstrap de 500 réplicas en cuatro longitudes de bloque), y la 2.4, 47 minutos (el bootstrap del Delta CoVaR, las 150 rotaciones del placebo y las 227,136 regresiones cuantílicas móviles, 48 trayectorias de 4,732 ventanas). En total, unas cuatro horas; con más núcleos baja casi en proporción, salvo la conectividad móvil y el Delta CoVaR móvil, que corren en un solo proceso. Todo queda en `data/processed/fase2/`, y una ejecución interrumpida continúa donde quedó.
