# Fase 1: modelos de volatilidad y riesgo de cola de los cruces del peso

La Fase 1 compara especificaciones de varianza condicional para los cinco cruces del peso frente a las divisas de la canasta de derechos especiales de giro (MXN/USD, MXN/EUR, MXN/GBP, MXN/JPY y MXN/CNY), selecciona fuera de muestra la que mejor pronostica a un día el segundo momento de cada cruce y, sobre ella, estima y retrocontrasta el valor en riesgo (VaR) y el déficit esperado (ES) en las dos direcciones del riesgo. Las familias candidatas se eligieron a partir de las propiedades que el diagnóstico de la Fase 0 encontró en las series (asimetría de signo, persistencia cercana a uno, memoria larga aparente y cambios de varianza), no por imitar una especificación de la literatura.

De esta fase salió el artículo "Asimetría, memoria larga y riesgo de cola del peso mexicano", que forma el Capítulo 3 de la tesis. Sus cuadros y su figura se regeneran en `output/fase1/articulo\_1/` (ver la correspondencia más abajo).

## Diseño

|Elemento|Decisión|
|-|-|
|Series|Cinco cruces; MXN/CNY desde el 22 de julio de 2005 (antes, su componente externo tiene varianza degenerada)|
|Muestra de estimación inicial|Hasta el 31 de diciembre de 2019: 5,270 rendimientos por serie larga y 3,622 para MXN/CNY|
|Evaluación|Del 2 de enero de 2020 al 14 de agosto de 2026: 1,655 pronósticos a un paso por serie|
|Esquema|Ventana expansiva, reestimación cada 20 observaciones (83 bloques, el último de 15); dentro de cada bloque los parámetros quedan fijos y la varianza se actualiza día a día; cada bloque arranca desde los parámetros del anterior|
|Media|Constante, ARMA(0,0); la serie se centra con la media de la ventana de entrenamiento|
|Innovaciones|t de Student sesgada de Fernández y Steel estandarizada (GED sesgada solo en E13)|
|Orientación|Las familias asimétricas (E05, E06, E07, E14, E15) se estiman sobre la serie negada, de modo que una innovación negativa del motor es una depreciación del peso; pronósticos y residuos se restituyen a la orientación original|
|Objetivo de pronóstico|Segundo momento q = h + mu^2 frente al proxy r^2|
|Pérdidas|QLIKE, log(q) + r^2/q (primaria), y error cuadrático (secundaria)|
|Selección|MCS de Hansen, Lunde y Nason con estadístico de rango, 5,000 réplicas de bootstrap por bloques de 20; el MCS al 90% con QLIKE gobierna y el canónico es el de menor QLIKE dentro de él|
|Contrastes auxiliares|Diebold y Mariano frente a E01 (HAC de Bartlett con 0 y 20 rezagos, corrección de Harvey, Leybourne y Newbold, Holm por serie, pérdida, rezago y papel), Mincer y Zarnowitz con HAC(20), BDS con bootstrap paramétrico|
|Cola|t sesgada del modelo, simulación histórica filtrada (FHS) y valores extremos (Pareto generalizada sobre el percentil 90), reestimada cada bloque con 250 observaciones de calentamiento; Kupiec, Christoffersen y McNeil y Frey con Holm|

Todos los parámetros (fechas, semillas, réplicas, umbrales, número de arranques) están en el bloque `fase1` de `config.yml`.

## Catálogo de especificaciones

|ID|Especificación|Motor|Papel|
|-|-|-|-|
|E01|GARCH(1,1)|rugarch|Línea base|
|E02|GARCH(1,2)|rugarch|Verificación de orden|
|E03|GARCH(2,1)|rugarch|Verificación de orden|
|E04|IGARCH(1,1)|rugarch|Referencia de persistencia|
|E05|GJR-GARCH(1,1)|rugarch|Asimetría|
|E06|EGARCH(1,1)|rugarch|Asimetría|
|E07|APARCH(1,1)|rugarch|Asimetría|
|E08|FIGARCH(1,d,1)|rugarch|Memoria larga|
|E09|MS-GARCH de dos estados|MSGARCH|Cambio de régimen|
|E10|MS-GARCH de tres estados|MSGARCH|Cambio de régimen|
|E13|GARCH(1,1) con GED sesgada|rugarch|Falsación de la distribución|
|E14|FIAPARCH(1,d,1)|fEGarch|Memoria larga y asimetría|
|E15|FIEGARCH(1,d,1), d en (0, 0.499)|fEGarch|Memoria larga y asimetría|

El conjunto principal del MCS son E01, E05 a E10, E14 y E15; E02, E03, E04 y E13 son auxiliares. La Fase 1 comprende las Etapas 0 a 4, 6, 7 y 10. La Etapa 5 (E11 y E12, GARCH con el VIX como regresor) y la Etapa 9 (estimación multivariada) no se ejecutaron por decisión de alcance. La Etapa 8 (aprendizaje automático) no se ejecutó por una regla fijada de antemano: abrirla exigía que la prueba BDS rechazara en al menos dos de los cuatro cruces de historia larga, y no hubo ningún rechazo confirmado (cuatro cruces sin rechazo y MXN/JPY inconcluso tras 999 réplicas; `etapa10\_consolidacion/cuadros/cuadro\_compuerta\_bds\_del\_acta\_01.csv`). En lugar de la estimación multivariada, la Fase 2 recibe paneles univariados de volatilidad y riesgo de cola.

En la notación de Bollerslev, GARCH(p, q) tiene p rezagos de la varianza y q del choque, de modo que E02 añade alpha2 y E03 añade beta2 (`garchOrder = c(2, 1)` y `c(1, 2)` en rugarch).

## Scripts y resultados

Los cuadros se guardan en `output/fase1/<etapa>/cuadros/` y las figuras en `output/fase1/<etapa>/figuras/`. La numeración sigue la de los documentos de cada etapa de la tesis; cuando un archivo reúne varios cuadros del documento, su nombre lleva el primero y el último.

|Script|Etapa|Contenido|Carpeta|
|-|-|-|-|
|`01\_etapa0\_protocolo\_evaluacion.R`|0|Partición, calendario de 83 bloques y validación por simulación del protocolo (recuperación del modelo verdadero, MCS, tamaño de Diebold y Mariano, retrocontrastes, Acerbi y Székely)|`etapa0\_protocolo`|
|`02\_etapa1\_linea\_base\_simetrica.R`|1|E01 a E04: estimación con arranques múltiples, criterios, persistencia, diagnósticos, bondad de ajuste de la distribución|`etapa1\_linea\_base`|
|`03\_etapa2\_asimetria.R`|2|E05 a E07 sobre la serie negada: coeficiente asimétrico, criterios frente a E01, identificación del APARCH, Engle y Ng, razones de varianza|`etapa2\_asimetria`|
|`04\_etapa3\_memoria\_larga.R`|3|E08, E14 y E15: parámetro fraccional, diagnóstico de frontera, ponderadores ARCH(infinito), contraste con el padre de memoria corta y puente entre motores|`etapa3\_memoria\_larga`|
|`05\_etapa4\_cambio\_de\_regimen.R`|4|E09, E10 y el control de un estado: lectura de la cadena, criterios, cronología, diagnósticos y simulación de la memoria aparente|`etapa4\_cambio\_regimen`|
|`06\_etapa6\_pronosticos\_fuera\_de\_muestra.R`|6|Pronósticos de los 13 modelos en las cinco series y cobertura|`etapa6\_pronosticos`|
|`07\_etapa6\_seleccion\_de\_modelos.R`|6|MCS, canónico, Diebold y Mariano, calibración, sensibilidades, descomposiciones, parámetro fraccional por ventana, anexo de cola, ajuste de muestra completa y BDS|`etapa6\_seleccion`|
|`08\_etapa7\_riesgo\_de\_cola.R`|7|VaR y ES con tres tratamientos de la cola, retrocontrastes, transformada integral y reconstrucción histórica de 1999 a 2026|`etapa7\_riesgo\_de\_cola`|
|`09\_etapa10\_consolidacion.R`|10|Magnitudes económicas, entrega a la Fase 2 y cuadros del artículo|`etapa10\_consolidacion`, `articulo\_1`|

Las funciones están en `R/`: `fase1\_modelos.R` (catálogo y ajuste por ventana), `fase1\_pronosticos.R` (ejercicio fuera de muestra), `fase1\_evaluacion.R` (pérdidas, MCS, Diebold y Mariano, calibración y retrocontrastes del protocolo), `fase1\_dentro\_muestra.R` y `fase1\_diagnosticos.R` (Etapas 1 a 3), `fase1\_cambio\_regimen.R` (Etapa 4), `fase1\_seleccion.R` (Etapa 6) y `fase1\_colas.R` (Etapa 7).

La Fase 1 deja en `data/processed/fase1/` lo que hereda la Fase 2: los pronósticos de los trece modelos (`pronosticos\_fuera\_de\_muestra.csv`), el paquete de la selección (`paquete\_fase2.rds`), el de la cola (`paquete\_cola.rds`), el objeto de entrega (`entrega\_fase1\_a\_fase2.rds`) y los paneles diarios de las cuatro series del sistema (log sigma, varianza, residuos y ES al 1% con EVT y FHS). Las cadenas de pronóstico (`pronosticos/`) y las réplicas del BDS (`bds/`) se guardan por bloque y por réplica, de modo que una ejecución interrumpida se reanuda donde quedó.

## Correspondencia con el artículo

En el Capítulo 3 de la tesis, la Tabla N del artículo es el Cuadro 3.N y la sección X.Y es la 3.(X+2).Y (la sección 4.3 del artículo es la 3.6.3 de la tesis).

|Artículo|Tesis|Archivo|
|-|-|-|
|Tabla 1. Series primarias de FRED|Cuadro 3.1|README, sección de datos|
|Tabla 2. Persistencia de la línea base y ajuste de las especificaciones asimétricas|Cuadro 3.2|`articulo\_1/cuadros/tabla2\_base\_y\_asimetria.csv`|
|Tabla 3. Parámetro fraccional por cruce y familia|Cuadro 3.3|`articulo\_1/cuadros/tabla3\_memoria\_larga.csv`|
|Tabla 4. Características de los estados del MS-GARCH de dos estados|Cuadro 3.4|`articulo\_1/cuadros/tabla4\_cambio\_de\_regimen.csv`|
|Tabla 5. Selección por QLIKE y comparación con GARCH(1,1)|Cuadro 3.5|`articulo\_1/cuadros/tabla5\_seleccion.csv`|
|Tabla 6. Excepciones del VaR y ES medio al 1% de las depreciaciones|Cuadro 3.6|`articulo\_1/cuadros/tabla6\_colas.csv`|
|Tabla 7. Volatilidad condicional y ES al 1% en la reconstrucción histórica|Cuadro 3.7|`articulo\_1/cuadros/tabla7\_economia.csv`|
|Figura 1. Diferencia acumulada de QLIKE por magnitud del rendimiento al cuadrado|Figura del Capítulo 3|`articulo\_1/figuras/figura1\_qlike\_por\_magnitud.png`|

Las cifras del texto que no están en las tablas provienen de los cuadros de cada etapa (por ejemplo, las vidas medias de `etapa1\_linea\_base/cuadros/cuadro17\_persistencia.csv`, el segundo valor propio del MXN/JPY de `etapa4\_cambio\_regimen/cuadros/cuadro14\_lectura\_de\_la\_cadena.csv`, la simulación de la memoria aparente de `cuadro28\_29\_memoria\_aparente\_simulada.csv`, los rangos de d por ventana de `etapa6\_seleccion/cuadros/cuadro37\_38\_parametro\_fraccional\_por\_ventana.csv` y el BDS de `cuadro28\_29\_bds\_bootstrap\_parametrico.csv`).

## Verificación

`tests/verificar\_fase1.R` compara 239 cifras de `output/fase1/` con `tests/referencia\_fase1.csv` e imprime solo las que no coinciden (la tabla completa queda en el objeto `resultado`). De ellas, 195 provienen de la tesis o del artículo y el código las reproduce: todas las de las Etapas 0 a 4 que se registraron; en la Etapa 6, los canónicos, las pérdidas de FIAPARCH, FIEGARCH y MS-GARCH, los rangos del parámetro fraccional y la prueba BDS; en la Etapa 7, las excepciones, los retrocontrastes, la sensibilidad a la ventana de la cola y la reconstrucción histórica de las Tablas 6 y 7. Las 44 restantes cambian por las correcciones descritas en el apartado siguiente; su referencia es la de este repositorio, obtenida en la computadora del autor, que generó los cuadros de `output/fase1/`.

La fase se ejecutó desde cero en dos sistemas con las mismas versiones de R (4.5.2), rugarch, fEGarch y MSGARCH: la computadora del autor (Windows 11) y un entorno de prueba (Linux). En ambos coinciden las 239 cifras. Como los optimizadores se detienen por tolerancia y la aritmética de punto flotante no es idéntica entre sistemas, las tolerancias de la referencia reflejan la precisión numérica de cada cálculo:

* Los canónicos, los conjuntos de confianza, los conteos de excepciones del VaR y los veredictos de las pruebas son iguales en los dos sistemas. Las únicas excepciones son los diagnósticos de residuos del MS-GARCH de tres estados dentro de muestra, que dependen del óptimo local al que llega (apartado "Diferencias numéricas menores"), y un valor p sin ajustar de ese modelo en MXN/EUR que cruza el 10%.
* La QLIKE media de los modelos estimados con rugarch y fEGarch difiere a lo más en 0.00001; la de los MS-GARCH, a lo más en 0.0006 (el de tres estados en MXN/EUR).
* Lo que se calcula con esas pérdidas hereda la diferencia. Los valores p que comparan al canónico con la línea base o con su rival cambian en la cuarta cifra decimal, y las sumas de la descomposición por magnitud, en la segunda. Los de pares de modelos casi idénticos (GARCH(1,2) frente a GARCH(1,1), por ejemplo, con una diferencia media de pérdidas cercana a cero) o de los MS-GARCH pueden cambiar más, sin cruzar el 5%.
* Dentro de muestra, las duraciones del MS-GARCH de dos estados varían en la primera o la segunda cifra decimal (154.83 y 154.91 días en el estado tranquilo de MXN/EUR), porque la verosimilitud es casi plana en las probabilidades de permanencia.

Dentro de un mismo sistema, el resultado no depende del orden de ejecución ni de la sesión. Dos ejecuciones completas sobre los mismos pronósticos guardados producen los mismos 126 cuadros y 17 figuras (solo difieren las columnas que registran segundos de cómputo), y reestimar desde cero los primeros bloques de cadenas de los tres motores reproduce los parámetros y las varianzas pronosticadas sin ninguna diferencia. Ninguna ventana alcanzó el tope de tiempo por intento (`tope\_segundos` en `config.yml`), de modo que la velocidad de la computadora tampoco altera qué ajuste se conserva. Con versiones de rugarch, fEGarch o MSGARCH distintas de las de la tesis (1.5.6, 1.0.6 y 2.51; `cargar\_proyecto()` avisa si son otras) las diferencias pueden ser mayores.

## Diferencias con la tesis

El código reproduce las cifras de la tesis dentro de muestra (Etapas 0 a 4) y las de los modelos estimados con fEGarch y MSGARCH fuera de muestra; `tests/verificar\_fase1.R` las compara con los documentos de la tesis. Al depurar el motor de pronósticos de la Etapa 6 se encontraron tres problemas que este repositorio corrige. Las cifras que dependen de ellos difieren de las de la tesis; el último apartado resume cuáles y en cuánto.

### Cota de la media en rugarch

El motor de la Etapa 6 centra cada ventana con la media de entrenamiento y la estima con media constante. Cuando no recibe una cota explícita, rugarch limita la media a más o menos cien veces el valor absoluto de la media muestral; sobre una serie centrada esa media es del orden de 1e-17, el intervalo admisible se reduce prácticamente a un punto y el optimizador pierde la escala del problema. El óptimo alcanzado pasa a depender del ruido de punto flotante: en la primera ventana del MXN/CNY, alterar una sola observación en 1e-13 cambia la log-verosimilitud alcanzada por el GARCH(1,1) de -3,333.22 a -3,441.51, mientras que con una cota de más o menos 1 por ciento diario se mantiene en -3,276.98 en todos los casos (`tests/diagnostico\_cota\_media.R` repite el ejercicio). Con ese procedimiento, la primera ventana del MXN/USD terminó en esta computadora 130 unidades de log-verosimilitud por debajo del máximo; en otra terminaría en otro punto.

En consecuencia, los pronósticos fuera de muestra de las especificaciones estimadas con rugarch (E01 a E08 y E13) no provenían del máximo de la verosimilitud y no pueden reproducirse en otra computadora, ni siquiera con el mismo código. El repositorio fija la cota en `cota\_media\_rugarch: 1` (`config.yml`). Con ella, la primera ventana de E01, E05, E06 y E07 alcanza exactamente el óptimo estimado dentro de muestra en las Etapas 1 y 2, que se estimaron sobre la serie sin centrar y no estaban afectadas. Tampoco lo están FIAPARCH, FIEGARCH y los MS-GARCH (otros motores), ni, en consecuencia, los modelos canónicos, la prueba BDS y el riesgo de cola de la Etapa 7. Con `cota\_media\_rugarch: null` se ejecuta el procedimiento de la tesis, solo con fines ilustrativos.

### Arranque de FIGARCH fuera de muestra

Con la cota corregida, el arranque automático de rugarch para FIGARCH termina en la frontera d = 1 con una verosimilitud menor que la del GARCH(1,1) que FIGARCH anida (en la primera ventana del MXN/USD, -4,363.09 frente a -4,361.86 de E01 y -4,344.95 del óptimo de la Etapa 3). La Etapa 3 había resuelto lo mismo con un arranque construido desde E01. El motor fuera de muestra añade ahora ese arranque como tercer intento en cada ventana de E08 y conserva el de mayor verosimilitud.

### Errores del filtro de MSGARCH

Algunos pasos de BFGS llevan los parámetros a regiones donde el filtro de MSGARCH lanza un error (una matriz de transición que no puede invertirse) y el ajuste completo de la ventana fracasaba. El motor trata esos puntos como inadmisibles (valor infinito), de modo que BFGS acorta el paso. Donde no hay error la trayectoria del optimizador es idéntica a la de la tesis; en esta ejecución el cambio solo afectó la primera ventana del MS-GARCH de tres estados en MXN/EUR.

### Un solo motor para las cinco series

En la tesis, los pronósticos de MXN/USD, MXN/EUR y MXN/GBP (y una parte de los de MXN/JPY) se heredaron de una versión anterior del motor de la Etapa 6 cuyo código no se conservó con los Rmd; solo MXN/CNY y el resto de MXN/JPY se estimaron con la versión final. El repositorio estima todas las series con un solo motor, el final con las correcciones anteriores. Por la misma razón, las etiquetas de los auxiliares E02 y E03 se usan aquí como en el catálogo (E02 añade alpha2 y E03 añade beta2); en el motor de la Etapa 6 de la tesis estaban intercambiadas.

### Diferencias numéricas menores

En la computadora del autor, las pérdidas fuera de muestra de FIAPARCH, FIEGARCH y los MS-GARCH difieren de las de la tesis en menos de 0.0001, salvo el MS-GARCH de dos estados en MXN/EUR (0.1203 frente a 0.1206), cuyos pronósticos la tesis heredó de la versión anterior del motor. La selección no cambia por ello, pero sí un conteo de excepciones de la Etapa 7 (punto 6 del apartado siguiente).

El MS-GARCH de tres estados dentro de muestra (E10 en la Etapa 4) es multimodal, y el óptimo al que llega el mejor de sus ocho arranques depende del sistema. En la computadora del autor coincide con el de la tesis en MXN/EUR, MXN/GBP, MXN/JPY y MXN/CNY, y en MXN/USD queda 0.4 unidades de log-verosimilitud por debajo; en el entorno de prueba (Linux) termina en otros óptimos en MXN/USD, MXN/EUR y MXN/GBP (en MXN/EUR, 4.8 unidades por encima del de la tesis), con diagnósticos de residuos distintos. La tesis ya lo clasificaba como un óptimo no replicado. Ninguna cifra del artículo depende de E10 dentro de muestra, y en ambos sistemas el MS-GARCH de dos estados conserva el menor BIC en las cinco series.

### Efecto sobre el artículo (Capítulo 3 de la tesis)

Los modelos canónicos no cambian (FIAPARCH en MXN/USD, MXN/JPY y MXN/CNY; FIEGARCH en MXN/EUR y MXN/GBP). Por ello se reproducen las Tablas 2, 3, 4, 6 y 7 del artículo (Cuadros 3.2 a 3.4, 3.6 y 3.7 de la tesis), la prueba BDS, la calibración de Mincer y Zarnowitz, los rangos del parámetro fraccional por ventana, las sensibilidades del MCS (sin 2020 y con el proxy acotado) y la reconstrucción histórica. Cambia lo que compara al canónico con los modelos estimados con rugarch, sobre todo con la línea base, cuya pérdida baja en los cinco cruces cuando la estimación alcanza el máximo de la verosimilitud.

Tabla 5 del artículo, Cuadro 3.5 de la tesis (tesis / este repositorio):

|Cruce|Modelo|QLIKE base|QLIKE elegida|MCS 90%|Valor p|
|-|-|-|-|-|-|
|MXN/USD|FIAPARCH|0.278 / 0.265|0.210 / 0.210|1 / 1|<0.001 / <0.001|
|MXN/EUR|FIEGARCH|0.143 / 0.126|0.100 / 0.100|6 / 8|0.024 / 0.210|
|MXN/GBP|FIEGARCH|0.182 / 0.179|0.158 / 0.158|9 / 9|0.279 / 0.520|
|MXN/JPY|FIAPARCH|0.675 / 0.667|0.631 / 0.631|4 / 4|0.007 / 0.007|
|MXN/CNY|FIAPARCH|0.243 / 0.235|0.192 / 0.192|3 / 3|0.003 / 0.009|

QLIKE media fuera de muestra de los nueve modelos del conjunto principal (tesis / repositorio):

|Cruce|E01|E05|E06|E07|E08|E09|E10|E14|E15|
|-|-|-|-|-|-|-|-|-|-|
|MXN/USD|0.2778 / 0.2651|0.2566 / 0.2499|0.2550 / 0.2553|0.2541 / 0.2540|0.2476 / 0.2413|0.2563 / 0.2563|0.2517 / 0.2517|0.2104 / 0.2104|0.2261 / 0.2261|
|MXN/EUR|0.1434 / 0.1259|0.1299 / 0.1176|0.1093 / 0.1158|0.1323 / 0.1146|0.1410 / 0.1225|0.1206 / 0.1203|0.1412 / 0.1412|0.1104 / 0.1104|0.1004 / 0.1004|
|MXN/GBP|0.1817 / 0.1789|0.1724 / 0.1734|0.1660 / 0.1695|0.1762 / 0.1718|0.1621 / 0.1694|0.1626 / 0.1627|0.1636 / 0.1636|0.1644 / 0.1644|0.1581 / 0.1581|
|MXN/JPY|0.6754 / 0.6667|0.6523 / 0.6461|0.6455 / 0.6455|0.6487 / 0.6421|0.6651 / 0.6568|0.6604 / 0.6604|0.6637 / 0.6637|0.6314 / 0.6314|0.6388 / 0.6388|
|MXN/CNY|0.2430 / 0.2348|0.2234 / 0.2220|0.2183 / 0.2212|0.2289 / 0.2234|0.2192 / 0.2172|0.2240 / 0.2240|0.2168 / 0.2168|0.1923 / 0.1923|0.1998 / 0.1997|

Afirmaciones del texto que cambian:

1. Sección 4.3 (3.6.3 en la tesis). "La prueba directa la rechazó en cuatro cruces" y "la línea base fue superada en cuatro de los cinco cruces": la prueba de Diebold y Mariano con Holm rechaza en tres (MXN/USD, MXN/JPY y MXN/CNY). En MXN/EUR la ventaja de FIEGARCH sobre GARCH(1,1) deja de ser significativa (valor p de Holm de 0.114 con HAC de 0 rezagos y de 0.210 con 20), y el MCS al 90% de ese cruce retiene ocho modelos, entre ellos la línea base y FIGARCH (en el artículo, seis sin ninguno de los dos). El contraste con Hansen y Lunde (2005) se debilita: la línea base queda superada con significancia en tres de los cinco cruces.
2. Sección 4.3 (3.6.3). "En MXN/GBP ... FIEGARCH obtuvo la menor QLIKE anual solo en 2024": la obtiene en 2021, 2024 y 2026.
3. Sección 4.3 (3.6.3). "La prueba directa entre el elegido y el segundo del conjunto no rechazó (p entre 0.277 y 0.585), y ningún día aislado invirtió el ordenamiento al omitirse": el intervalo pasa a 0.296 a 0.655. En MXN/GBP el segundo deja de ser FIGARCH y pasa a ser el MS-GARCH de dos estados, y omitir un solo día invierte el ordenamiento entre ambos, lo que refuerza que la elección en ese cruce no la respalda la muestra.
4. Figura 1 y sección 4.3 (3.6.3). La descomposición por magnitud se mide frente a la línea base, que cambia. MXN/USD conserva el patrón descrito (pierde en los días ordinarios, 15.6, y gana en los altos y extremos, -52.4 y -53.6), lo mismo que MXN/EUR (la mayor parte de su ventaja en los ordinarios, -38.5 de -42.2). En MXN/CNY desaparece la pérdida en los días ordinarios (-2.6, antes 11.9), de modo que FIAPARCH ya no pierde frente a la línea base en ese grupo, aunque 96% de su ventaja sigue en los días altos y extremos. En MXN/GBP el grupo alto pasa de una ventaja pequeña a una desventaja pequeña (1.1, antes -6.8).
5. Secciones 4.5 y 5 (3.6.5 y 3.7). Por el punto anterior, MXN/CNY deja de ser "el único cruce con la misma distribución de la ventaja por grupos de magnitud" que MXN/USD; se mantiene que su mejora se concentra en los días de mayor magnitud.
6. Sección 4.4 (3.6.4). Este cambio no viene de la cota de la media sino de usar un solo motor: los pronósticos canónicos de MXN/USD, MXN/EUR y MXN/GBP, que en la tesis provenían de la versión anterior del motor, difieren de los de la tesis en el quinto decimal. Eso basta para que el VaR al 2.5% de las depreciaciones de MXN/USD con EVT registre 29 excepciones en lugar de 30 (el 12 de mayo de 2021 el rendimiento quedó a 0.0009 puntos porcentuales del VaR). Los rechazos nominales de cobertura condicional con EVT pasan de tres a cuatro y, como el bootstrap del ES consume números aleatorios en un orden fijo, los valores p de los contrastes posteriores cambian dentro del error de Monte Carlo: los rechazos nominales del ES con FHS pasan de tres a cuatro y, en la familia de sensibilidad, el valor p ajustado del ES al 5% de las apreciaciones de MXN/USD es 0.056 con EVT (antes 0.028, de modo que esa señal queda justo por encima de 5%) y 0.028 con FHS (antes 0.026). Ningún rechazo sobrevive a la corrección principal, como en el artículo. La traducción a pesos de la diferencia del ES en MXN/EUR es de 2,221 pesos por millón (antes 2,222).

El resumen, el abstract y las conclusiones no dependen de estas cifras, salvo la frase de la sección 5 (3.7 en la tesis) sobre la distribución de la ventaja del cruce con el yuan.

### Lo que no se regenera

Los documentos de cada etapa contenían texto interpretativo, auditorías internas (migración de cachés entre revisiones del motor, reejecución instrumentada de ventanas, costo de cómputo observado) y el Acta 02 de ajuste de alcance. El repositorio conserva los cálculos que producen resultados y deja la interpretación en la tesis y el artículo; las decisiones de alcance se resumen en la sección de catálogo.

## Tiempo de cómputo

En la computadora del autor (Windows 11, con el número de procesos por omisión), la fase completa tardó unas tres horas: 1.1 horas las Etapas 0 a 4, 1.4 los pronósticos fuera de muestra, media hora la selección con el BDS y unos minutos el resto. En la computadora de prueba (Linux, dos núcleos, R 4.5.2) tardó alrededor de tres horas y media con `FASE1\_TRABAJADORES = 2`:

|Paso|Cómputo|Duración con dos procesos|
|-|-|-|
|Pronósticos fuera de muestra (65 cadenas de 83 ventanas)|unas 5 horas|cerca de 3 horas|
|BDS con reestimación (299 réplicas por cruce y 999 en MXN/JPY, unos 2 segundos cada una)|poco más de 1 hora|unos 35 minutos|
|Etapas 0 a 4, selección, riesgo de cola y consolidación|20 a 30 minutos|20 a 30 minutos|

FIGARCH concentra más de la cuarta parte del tiempo de los pronósticos, porque cada ventana se estima con tres arranques; los MS-GARCH, al partir de los parámetros del bloque anterior, son de los más rápidos. Los dos pasos costosos se reparten entre procesos, de modo que con más núcleos su duración baja casi en proporción. Como ambos guardan cada ventana y cada réplica en `data/processed/fase1/`, una segunda ejecución con esas carpetas tarda solo lo del último renglón.

