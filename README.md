# Volatilidad y transmisión del riesgo cambiario hacia los mercados financieros mexicanos

Código de la tesis de maestría *Volatilidad y transmisión del riesgo en el mercado de divisas hacia indicadores financieros mexicanos* (Maestría en Ciencias en Economía Agrícola y de los Recursos Naturales, Universidad Autónoma Chapingo, 2026).

La investigación caracteriza la volatilidad y el riesgo de cola de cinco tipos de cambio del peso mexicano (frente al dólar, el euro, la libra esterlina, el yen y el yuan) y mide cómo se transmite ese riesgo hacia los mercados accionario, de dinero y de deuda soberana en México. Emplea modelos de la familia GARCH (simétricos, asimétricos, de memoria larga y con cambio de régimen), selección fuera de muestra con el conjunto de confianza de modelos, valor en riesgo y déficit esperado con sus retrocontrastes, conectividad de Diebold y Yilmaz y medidas de dependencia de cola condicional, con datos diarios de 1999 a 2026.

English summary. R code and data for a master's thesis in economics on Mexican peso exchange-rate volatility, tail risk and risk spillovers to Mexican equity, money and sovereign bond markets (daily data, 1999 to 2026). It includes the raw data files (FRED and Banco de México exports), statistical characterization, GARCH-family volatility models (asymmetric, long-memory and regime-switching) with out-of-sample model selection, VaR and Expected Shortfall with backtesting, and connectedness and tail-dependence measures. Every table and figure is reproducible from the raw data with one command.

![Volatilidad móvil anualizada de los cruces del peso, ventanas de 250 días](output/fase0/figuras/figura04_volatilidad_movil.png)

## Estado

| Fase | Contenido | Código |
|---|---|---|
| 0 | Caracterización estadística de los tipos de cambio, composición del panel cambiario y construcción de las muestras con los mercados mexicanos | Depurado |
| 1 | Modelos de volatilidad y riesgo de cola de los cruces del peso: asimetría, memoria larga, cambio de régimen, selección fuera de muestra y VaR y déficit esperado | Depurado |
| 2 | Conectividad de volatilidad y de riesgo, y dependencia de cola condicional con los mercados mexicanos | Depurado |

## Estructura

```
├── config.yml            muestra, series, semilla y reglas de decisión
├── run_all.R             reproduce todo de principio a fin
├── R/                    funciones (lectura de datos, construcción de series, modelos, contrastes)
├── scripts/
│   ├── instalar_paquetes.R
│   ├── fase0_caracterizacion/
│   ├── fase1_volatilidad_riesgo/
│   └── fase2_conectividad_riesgo/
├── data/
│   ├── raw/              exportaciones originales de FRED y del SIE (Excel)
│   ├── processed/        series y pronósticos que heredan las fases (no se versionan)
│   └── referencia/       cronologías de eventos y cuadro de relevancia de divisas
├── output/
│   ├── fase0/            cuadros (CSV) y figuras (PNG)
│   ├── fase1/            una carpeta por etapa y los cuadros del artículo de la Fase 1
│   └── fase2/            una carpeta por etapa y las tablas de los artículos 2 y 3
├── docs/
│   ├── fase0.md          guía de la Fase 0: resultados, reglas de decisión y supuestos
│   ├── fase1.md          guía de la Fase 1: diseño, catálogo, scripts y diferencias con la tesis
│   ├── fase2.md          guía de la Fase 2: diseño, hipótesis, scripts, artículos y diferencias con la tesis
│   └── tesis/            enlace al documento de la tesis en el repositorio institucional
└── tests/                verificación contra las cifras de la tesis
```

## Cómo reproducir los resultados

Requisitos: R 4.3 o posterior (los resultados de la tesis se obtuvieron con R 4.5.2). Los datos vienen incluidos, así que no hace falta descargarlos.

1. Clone el repositorio y abra la carpeta como proyecto (VS Code o RStudio). Todo se ejecuta desde la raíz.
2. Instale los paquetes:
   ```r
   source("scripts/instalar_paquetes.R")
   ```
3. Ejecute el proyecto completo:
   ```r
   source("run_all.R")
   ```
4. Compare los resultados con las cifras de la tesis:
   ```r
   source("tests/verificar_fase0.R")
   source("tests/verificar_fase1.R")
   source("tests/verificar_fase2.R")
   ```

La Fase 0 tarda alrededor de media hora en una computadora personal; la prueba de Zivot y Andrews y el bootstrap de la razón de varianzas concentran la mayor parte del tiempo. La Fase 1 es mucho más costosa: tardó unas tres horas en la computadora del autor y tres y media en una de dos núcleos. La mayor parte se va en los pronósticos fuera de muestra y en el bootstrap de la prueba BDS, que se reparten entre procesos, de modo que con más núcleos bajan casi en proporción (`docs/fase1.md`, "Tiempo de cómputo"). Ambos pasos guardan su avance en `data/processed/fase1/` (cada bloque de pronóstico y cada réplica del BDS), de modo que si la ejecución se interrumpe basta con volver a lanzarla para que continúe donde quedó. El número de procesos en paralelo se fija con la variable de entorno `FASE1_TRABAJADORES` (por omisión, el número de núcleos menos uno).

La Fase 2 tardó cinco horas y media en la computadora del autor y unas cuatro en el entorno de prueba de dos núcleos; lo que más pesa son los ajustes fuera de muestra de los mercados mexicanos, la cronología de quiebres (unas dos horas en la computadora del autor) y el bootstrap de bloques móviles de las Etapas 2.3 y 2.4 (`docs/fase2.md`, "Tiempo de cómputo"). Guarda su avance en `data/processed/fase2/` y usa `FASE2_TRABAJADORES` para el paralelo. Con `FASE2_MODO=piloto` las Etapas 2.3 y 2.4 corren con pocas réplicas, solo para probar el código.

## Datos

La carpeta `data/raw/` contiene las exportaciones originales con las que se elaboró la tesis, consultadas en agosto de 2026. Las rutas, las hojas y los identificadores de las series están en `config.yml`.

| Archivo | Fuente | Series usadas | Uso |
|---|---|---|---|
| `fred_h10_tipos_de_cambio.xlsx` | FRED, reporte H.10 de la Reserva Federal | DEXMXUS (pesos por dólar), DEXUSEU (dólares por euro), DEXUSUK (dólares por libra), DEXJPUS (yenes por dólar), DEXCHUS (yuanes por dólar) | Factor peso-dólar, cruces del peso y componentes externos |
| `fred_vixcls.xlsx` | FRED (índice de Cboe) | VIXCLS (VIX, cierre) | Variable global predeterminada |
| `banxico_cf103_bolsa_mexicana.xlsx` | SIE del Banco de México, cuadro CF103 | SF43716 (S&P/BMV IPC, cierre) | Mercado accionario |
| `banxico_cf101_mercado_de_dinero.xlsx` | SIE del Banco de México, cuadro CF101 | SF43783 (TIIE a 28 días) y SF61745 (tasa objetivo) | Mercado de dinero y fechas de cambio de la política monetaria |
| `banxico_cf300_vector_precios_gubernamentales.xlsx` | SIE del Banco de México, cuadro CF300 | SF45430, SF45454, SF45455 y SF45478 (Bono M de referencia de 7 a 10 años: plazo, precio limpio, precio sucio y cupón) | Mercado de deuda soberana (rendimiento al vencimiento) |

Las exportaciones del SIE traen más series que las usadas; el código lee solo las listadas. Los tipos de cambio provienen del reporte H.10 (tipos de mediodía en Nueva York), que da sincronía horaria a todas las paridades, y los cruces del peso se construyen por arbitraje triangular con el dólar.

Los datos se incluyen con fines académicos y sin fines de lucro, para facilitar la replicación. Pertenecen a sus fuentes (Reserva Federal y Banco de la Reserva Federal de San Luis, Cboe Global Markets, Banco de México, S&P Dow Jones Indices y Grupo BMV); quien los reutilice debe citarlas y atender sus términos de uso, por ejemplo los de FRED en <https://fred.stlouisfed.org/legal>.

## Convenciones

- MXN/USD denota pesos por dólar (en la notación ISO de mercado, USD/MXN). Un rendimiento positivo es una depreciación del peso, de modo que el signo esperado de la asimetría es contrario al habitual en renta variable.
- Los rendimientos son diferencias logarítmicas en puntos porcentuales; los cambios de tasas, en puntos base.
- Los feriados de Estados Unidos se eliminan en lugar de arrastrar el último valor, para no introducir rendimientos nulos artificiales.
- La semilla aleatoria se fija una vez por fase y los cálculos bootstrap conservan el orden del documento de la tesis, por lo que sus cifras se reproducen exactamente. En la Fase 1, cada ajuste, réplica o contraste aleatorio deriva su propia semilla de una clave fija (modelo, serie, bloque y uso), de modo que el resultado no depende del orden de ejecución ni del número de procesos en paralelo.
- En la Fase 1, las familias asimétricas se estiman sobre el rendimiento negado para que la innovación negativa del motor sea una depreciación del peso; los pronósticos y los residuos se devuelven a la orientación original.

## Tesis y artículos

El documento de la tesis está en el repositorio institucional de la Universidad Autónoma Chapingo: <https://repositorio.chapingo.edu.mx/items/380b0708-86bf-4329-a8f6-768740a86490>.

De la Fase 0 y la Fase 1 se derivó el artículo "Asimetría, memoria larga y riesgo de cola del peso mexicano", que forma el Capítulo 3 de la tesis. Sus cuadros y su figura se regeneran en `output/fase1/articulo_1/`; la correspondencia está en `docs/fase1.md`, que también documenta en qué cifras el código de este repositorio difiere de la tesis y por qué.

De la Fase 2 se derivaron "Conectividad de volatilidad y riesgo entre tipos de cambio y los mercados financieros mexicanos" (Capítulo 4) y "Riesgo de cola condicional entre tipos de cambio y los mercados financieros mexicanos" (Capítulo 5). Sus tablas, figuras y las cifras que citan sus textos se regeneran en `output/fase2/articulo_2/` y `output/fase2/articulo_3/`; `docs/fase2.md` documenta la correspondencia y las diferencias con la tesis. Las pruebas de robustez que se agregaron al artículo de conectividad durante su dictamen (nulo sin dinámica cruzada, control por el VIX, especificaciones dinámicas alternativas, composición del bloque cambiario, ventana de 500 observaciones y persistencia de los paneles) se calculan en `scripts/fase2_conectividad_riesgo/08_articulo_2_robustez.R`. Los cálculos que se agregaron al artículo de riesgo de cola durante su dictamen (escenario fijo del emisor, filtrado separado del emisor y del receptor y conectividad cuantílica con las matrices centrada y no centrada) se calculan en `scripts/fase2_conectividad_riesgo/09_articulo_3_revision.R`. Los de la revisión de diciembre de 2026 del artículo de conectividad (remuestreo de residuos del VAR por bloques móviles para los intervalos y para el nulo sin dinámica cruzada, sistema sin la TIIE y episodios con un criterio objetivo) se calculan en `scripts/fase2_conectividad_riesgo/10_articulo_2_revision.R`. La conectividad dinámica con un VAR de parámetros variables (TVP-VAR), que se agregó en esa revisión como alternativa a la ventana móvil, se calcula en `scripts/fase2_conectividad_riesgo/11_articulo_2_tvp_var.R`.

## Cómo citar

Dario Vasquez Gonzalez (2026). *Volatilidad y transmisión del riesgo en el mercado de divisas hacia indicadores financieros mexicanos* [Tesis de maestría, Universidad Autónoma Chapingo]. <https://repositorio.chapingo.edu.mx/items/380b0708-86bf-4329-a8f6-768740a86490>

## Licencia

El código se distribuye bajo la licencia MIT (ver `LICENSE`). Los datos pertenecen a sus fuentes y se rigen por sus términos de uso.
