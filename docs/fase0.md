# Fase 0: caracterización estadística del mercado cambiario mexicano

La Fase 0 es el diagnóstico empírico del que se derivan las decisiones de especificación de las fases siguientes: la ecuación de la media, la distribución de las innovaciones, el número de regímenes de volatilidad, la pertinencia de los modelos asimétricos y de memoria larga, la composición del panel cambiario y las muestras con las que se estima la transmisión hacia los mercados mexicanos. Cada contraste se incluye porque determina una de esas decisiones.

El universo inicial son las cinco divisas de la canasta de Derechos Especiales de Giro del FMI (USD, EUR, JPY, CNY y GBP), un criterio externo y anterior a los resultados. Los cruces del peso frente al euro, la libra, el yen y el yuan se construyen por arbitraje triangular con el dólar, de modo que se analizan dos bloques: el Bloque A (los cinco cruces contra el peso) y el Bloque B (los cuatro componentes externos contra el dólar), que permite separar la dependencia mecánica de la económica.

## Resultados y scripts

Los cuadros se guardan en `output/fase0/cuadros/` y las figuras en `output/fase0/figuras/`. La numeración sigue la del documento de la Fase 0 de la tesis.

| Script | Tema | Cuadros | Figuras |
|---|---|---|---|
| `01_construccion_y_auditoria.R` | Construcción de los cruces, identidades triangulares, cobertura, rendimientos nulos y régimen del yuan | 2 a 7 | 1 |
| `02_niveles.R` | ADF, PP, KPSS, Zivot y Andrews, ADF con quiebre y cointegración de Johansen | 9 a 12 | 2 |
| `03_descriptiva.R` | Momentos con errores estándar bootstrap, percentiles, volatilidad por episodio y movimientos extremos | 13 a 16 | 3 y 4 |
| `04_colas.R` | Normalidad, índice de Hill y distribuciones candidatas | 17 a 19 | 5 y 6 |
| `05_media.R` | Portmanteau robusto, razón de varianzas y orden ARMA | 20 a 25 | |
| `06_arch.R` | Efectos ARCH sobre los residuos del modelo de media | 26 | |
| `07_quiebres.R` | ICSS, Bai y Perron con intervalos de Bai (1997) y segmentación del yuan | 27 a 32 | 7 |
| `08_memoria_larga.R` | GPH y R/S de Lo antes y después del ajuste por régimen | 33 a 35 | |
| `09_asimetria.R` | Filtro GARCH(1,1)-t, sesgo de signo y BDS | 37 a 39 | |
| `10_multivariado.R` | Descomposición de varianza, correlaciones, condicionamiento, dependencia de cola y correlación condicional constante | 40 a 47 | 8 a 10 |
| `11_composicion_panel.R` | Reglas de registro previo y panel cambiario final | 48 y 49 | |
| `12_entorno_modelacion.R` | VIX, IPC, TIIE y Bono M; calendario maestro y muestras núcleo y ampliada | 51 a 63 | 11 |

Los cuadros del documento que no se calculan están en otros lugares: el 1 (series primarias) y el 50 (selección del entorno) en el README, el 8 (relevancia estructural de las divisas) en `data/referencia/relevancia_divisas.csv`, el 36 y el 64 (reglas de decisión y síntesis) en este documento, y el 65 (entorno de ejecución) en `output/fase0/sesion_R.txt`.

## Reglas de decisión de registro previo

Los umbrales se fijaron antes de observar los resultados y están en `config.yml`.

Composición del panel cambiario. El dólar es el ancla y no es candidato a exclusión. Una divisa se retiene si su componente externo aporta al menos 20% de la varianza del cruce, si el R2 del cruce contra el MXN/USD no supera 0.80 y si su componente externo tiene a lo sumo 5% de rendimientos nulos. Al panel resultante se le exige un número de condición de la matriz de correlaciones no mayor que 30 (si se excede, se retira la divisa cuya exclusión más lo reduce). Con estos criterios el panel queda en MXN/USD, MXN/EUR, MXN/GBP y MXN/JPY, y el MXN/CNY se excluye del sistema multivariado por redundancia informativa y por su efecto sobre el condicionamiento (no por falta de estimabilidad).

Memoria larga (cuadro 36 del documento). Tras sustraer la media de cada régimen de Bai y Perron:

| Resultado | Interpretación | Consecuencia sobre el catálogo |
|---|---|---|
| d desciende por debajo de 0.10 o pierde significancia | La persistencia corresponde a cambios estructurales no modelados | Se excluye FIGARCH y se adopta la especificación con cambio de régimen o con variables indicadoras |
| d permanece por encima de 0.15 y es significativo en los tres anchos de banda | Ambos fenómenos coexisten | Se incorporan FIGARCH e HYGARCH |
| Resultado intermedio o inestable entre anchos de banda | Evidencia no concluyente | La especificación fraccional se incorpora solo como verificación de robustez |

## Del diagnóstico a la especificación (cuadro 64 del documento)

| Hallazgo | Implicación |
|---|---|
| Niveles integrados de orden uno y rendimientos estacionarios | Modelación en rendimientos sin diferenciación adicional |
| Dependencia lineal en la media débil o ausente | Ecuación de la media parsimoniosa |
| Efectos ARCH robustos sobre residuos filtrados | Familia GARCH |
| Colas pesadas | Conjunto acotado de distribuciones condicionales y enfoque para medidas de riesgo de cola |
| Sesgo de signo significativo | Especificaciones asimétricas, con el signo interpretado según la convención MXN/USD (un rendimiento positivo es una depreciación del peso) |
| Cambios estructurales múltiples en la varianza | Número de regímenes de la especificación con cambio de estado |
| Memoria larga tras el ajuste por régimen | Especificaciones fraccionales según la regla anterior |
| Rechazo del BDS sobre residuos estandarizados | Familias de aprendizaje automático |
| Rechazo de la correlación condicional constante | Correlación condicional dinámica |
| Dependencia de cola asimétrica | Variante asimétrica de la correlación dinámica |
| Condicionamiento aceptable del panel | Viabilidad numérica de la estimación multivariada |

## Entorno de modelación

| Componente | Serie | Uso |
|---|---|---|
| Riesgo global | VIX, VIXCLS (FRED) | Regresor predeterminado de las ecuaciones de varianza, con el último cierre anterior a la apertura de la ventana de rendimiento |
| Accionario | S&P/BMV IPC de cierre, SF43716 (SIE, CF103) | Serie endógena, muestra núcleo |
| Dinero interbancario | TIIE a 28 días, SF43783 (SIE, CF101) | Serie endógena, muestra núcleo |
| Deuda soberana | Bono M de referencia de 7 a 10 años, SF45430, SF45454, SF45455 y SF45478 (SIE, CF300) | Serie endógena, muestra ampliada (cambio del rendimiento al vencimiento, sin los días de reemplazo del título) |
| Riesgo país | EMBI México | Excluido por falta de datos de libre acceso |

## Verificación

El código parte de los mismos archivos de Excel con los que se elaboró el documento de la Fase 0 (`data/raw/`). Los 59 cuadros que calcula coinciden con los que produce el código original con esos datos, incluidas las cifras bootstrap, porque la semilla y el orden de los cálculos aleatorios se conservan. `tests/verificar_fase0.R` compara 74 cifras con las del documento. Las que dependen de estimaciones GARCH (cuadros 37 a 39, 46 y 47) pueden variar en el cuarto o quinto dígito con versiones de rugarch y rmgarch distintas de las usadas en la tesis (1.5.6 y 1.4.2).
