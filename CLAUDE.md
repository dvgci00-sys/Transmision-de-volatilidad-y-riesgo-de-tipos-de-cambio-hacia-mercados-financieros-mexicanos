# Guía para Claude Code

## Proyecto

Código público de la tesis de maestría "Volatilidad y transmisión del riesgo en el mercado de divisas hacia indicadores financieros mexicanos" (Universidad Autónoma Chapingo, 2026). El repositorio forma parte del portafolio profesional del autor, así que el código debe ser legible, reproducible y sin referencias a su computadora. El lenguaje es R; la documentación y los nombres van en español.

Fases: la Fase 0 (caracterización), la Fase 1 (modelos de volatilidad y riesgo de cola) y la Fase 2 (conectividad y dependencia de cola, de donde salen los artículos 2 y 3) están depuradas.

## Cómo se ejecuta

Todo se ejecuta desde la raíz del proyecto.

- Datos: los Excel originales de FRED y del SIE están en `data/raw/` y se leen con las funciones de `R/lectura_datos.R`; rutas, hojas e identificadores en `config.yml`. No se modifican a mano.
- Fase 0 completa: `source("scripts/fase0_caracterizacion/00_ejecutar_fase0.R")`. Tarda alrededor de media hora; casi todo el tiempo se va en la razón de varianzas con bootstrap (`05_media.R`) y en la prueba de Zivot y Andrews (`02_niveles.R`).
- Fase 1 completa: `source("scripts/fase1_volatilidad_riesgo/00_ejecutar_fase1.R")`. Requiere la Fase 0 y tarda varias horas: los pronósticos fuera de muestra (`06_...`) y el bootstrap de la prueba BDS (`07_...`) se guardan bloque por bloque y réplica por réplica en `data/processed/fase1/`, así que una ejecución interrumpida se reanuda. `FASE1_TRABAJADORES` fija el número de procesos en paralelo.
- Fase 2 completa: `source("scripts/fase2_conectividad_riesgo/00_ejecutar_fase2.R")`. Requiere las Fases 0 y 1 y tarda varias horas. A diferencia de las fases anteriores, cada script lee de `data/processed/fase2/etapa2N.rds` lo que necesita de los anteriores, de modo que puede ejecutarse solo; el ejecutor limpia el entorno entre scripts. `FASE2_TRABAJADORES` fija los procesos en paralelo y `FASE2_MODO=piloto` reduce las réplicas de las Etapas 2.3 y 2.4 para probar el código.
- Todo el proyecto: `source("run_all.R")`.
- Verificación contra la tesis: `source("tests/verificar_fase0.R")`, `source("tests/verificar_fase1.R")` y `source("tests/verificar_fase2.R")`.

## Estructura y convenciones

- `config.yml` contiene la muestra, las series, la semilla y los umbrales de decisión. No escribir fechas, series ni umbrales dentro de los scripts.
- `R/` contiene solo funciones (sin efectos al cargarse). `cargar_proyecto()` las carga todas y verifica los paquetes.
- `scripts/<fase>/` contiene scripts numerados que se ejecutan en orden en una sola sesión mediante `00_ejecutar_<fase>.R`; cada uno usa objetos creados por los anteriores.
- Sin `setwd()` ni rutas absolutas: usar `here::here()`.
- Funciones de paquetes con `paquete::funcion()`, salvo las de ggplot2 (que se adjunta).
- Cuadros con `guardar_cuadro()` (CSV UTF-8 en `output/<fase>/cuadros/`) y figuras con `guardar_figura()` (PNG a 300 ppp en `output/<fase>/figuras/`). Los nombres siguen la numeración del documento de la fase: `cuadroNN_tema.csv`, `figuraNN_tema.png`.
- Los datos que hereda otra fase se guardan con `guardar_procesado()` en `data/processed/`.
- Los paquetes nuevos se agregan al vector `PAQUETES` de `R/utilidades.R`.

## Reproducibilidad (no romper)

- `set.seed()` se llama una sola vez, en `00_ejecutar_<fase>.R`. Los cálculos bootstrap (errores estándar de asimetría y curtosis, razón de varianzas, dependencia de cola) consumen la secuencia aleatoria en el orden del documento de la tesis. No insertar cálculos aleatorios antes de ellos ni reordenar los scripts.
- En la Fase 1 cada paso aleatorio fija su semilla a partir de una clave (`semilla_clave()` o las semillas de `config.yml`); las etiquetas de `fase1$etiquetas_semilla` reproducen los arranques múltiples de la tesis y no deben cambiarse.
- Los pronósticos guardados en `data/processed/fase1/pronosticos/` se reutilizan: si se cambia el motor de estimación (`R/fase1_modelos.R` o `R/fase1_pronosticos.R`), hay que borrar esa carpeta para que se reestimen. Lo mismo vale para las réplicas del BDS (`data/processed/fase1/bds/`), que dependen del ajuste de muestra completa del modelo canónico.
- El bootstrap del contraste del ES (Etapa 7) consume la secuencia aleatoria en el orden de la tesis a partir de `semilla_cola`: si cambia un solo conteo de excepciones, cambian los valores p de los contrastes posteriores dentro del error de Monte Carlo.
- En la Fase 2 la caché de cada etapa (`data/processed/fase2/`) lleva la huella de los insumos y del código de estimación: en la Etapa 2.4, del archivo `R/fase2_cola.R` completo, de modo que cualquier cambio en él, incluso en un comentario, obliga a recalcular el bootstrap y las ventanas móviles. La cota de la media de rugarch de los mercados mexicanos (`fase2$mercados$cota_media_rugarch`) forma parte de la huella de la Etapa 2.2; con `null` se ejecuta el procedimiento de la tesis, en una caché aparte. La datación de los controles de la capa contemporánea del Delta CoVaR (`fase2$riesgo_extremo$controles_rezagados_en_capa_contemporanea`) se aplica en el script de la Etapa 2.4 y no entra en la huella: cambiarla solo exige volver a ejecutar `05_...` y `07_...`, que reutilizan la caché.
- Después de cualquier cambio en una fase, ejecutar su `tests/verificar_<fase>.R`.
- Los cuadros de `output/` son los de la computadora del autor (Windows 11, R 4.5.2). Entre sistemas operativos los resultados difieren en los últimos decimales (sobre todo los del MS-GARCH); las tolerancias de `tests/referencia_fase1.csv` están calibradas con una ejecución en Windows y otra en Linux, de modo que una diferencia mayor indica un cambio real (`docs/fase1.md`, "Verificación"). En la Fase 2, `tests/referencia_fase2.csv` deja fuera las pocas cifras que dependen de la plataforma (`docs/fase2.md`, "Diferencias de plataforma").
- `data/raw/` y `output/` se versionan; `data/processed/` no (se reconstruye en cada ejecución).


## Estilo de la documentación

Español, voz impersonal, oraciones directas. Los comentarios y aclaraciones van entre paréntesis y no entre guiones. Sin negritas.
