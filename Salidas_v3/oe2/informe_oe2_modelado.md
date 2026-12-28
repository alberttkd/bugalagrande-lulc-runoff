# OE2: modelado espacio-temporal con MOLUSCE

Fecha: 2026-12-06.
Scripts:
- `Scripts/31_oe2_molusce_modelado.py`, que llama a `Scripts/31b_molusce_modelado.py` con el Python de QGIS;
- `Scripts/32_figuras_molusce.py`, para las figuras y la línea base aleatoria.

Salidas: `Salidas_v3/oe2/modelado/`. Complementa `informe_oe2.md`, que contiene las matrices de cambio.

**Advertencia.** Los mapas de entrada no tienen evaluación de exactitud. La "validación" de este informe compara una simulación con otro mapa clasificado (2025), no con el terreno.

## 1. Respuesta corta
- **Se ejecutó el modelado completo de MOLUSCE 5.3.0 con su propio código:** potencial de transición con red neuronal (ANN) y con regresión logística (LR), simulación por autómata celular y estadísticos de validación (kappa). Se calibró con 1986→2001 y se validó contra el mapa 2025.
- **La regresión logística ubica el cambio mejor que el azar; la red neuronal, no.**

  | Modelo | Figura de mérito | Azar con la misma cantidad de cambio |
  |---|---|---|
  | LR | 15–20 % | 10–12 % |
  | ANN | 5–7 % | 9–12 % |

  La red neuronal queda por debajo del azar.
- **Ninguna simulación supera a la persistencia en acierto total.** Suponer que nada cambia entre 2001 y 2025 acierta el 78,8 % de los píxeles. La mejor simulación acierta el 76,8 %.
  - Es lo habitual en modelos de cambio cuando el cambio es pequeño frente a la persistencia y los mapas tienen error.
  - Significa que el modelo **no sirve como predicción**, solo para construir escenarios.
- **El modelo no anticipa la "recuperación de bosque" de la zona baja** (por debajo de 1 200 m). Esa recuperación es la mayor parte del cambio 2001–2025 y probablemente es un artefacto de clasificación (ver `informe_oe2.md`, sección 6).
- **Escenario 2040** (LR calibrada con 2001→2025, 15 años más de la misma tendencia):
  - Bosque 74,4 %, Pastos 18,5 %, Cultivo 1,6 %, Urbano 0,2 % de la cuenca analizada.
  - Coincide en cantidades con el escenario A del CA-Markov hecho en Python (script 19): Bosque 74,4 %, Pastos 17,8 %.
  - Es un escenario exploratorio, no una predicción.

## 2. Método
### Insumos
- **Mapas:** los de la base común del OE2 (`entradas_molusce/lulc_<año>.tif`, 66 825 ha).
- **Variables explicativas estáticas**, en la misma grilla de 30 m:
  - altitud (DEM Copernicus GLO-30);
  - pendiente en grados, derivada del mismo DEM;
  - distancia a la red de drenaje (`hidrologia/red_drenaje.tif`, script 21).
- **Vías y centros poblados no se incluyeron** porque el proyecto no tiene esas capas. Son variables habituales en estos modelos y su ausencia limita el poder explicativo. Se podrían añadir desde OpenStreetMap, lo que requiere una descarga.

### Flujo de MOLUSCE (mismas clases que la interfaz)
1. **Mapa de transiciones.** `AreaAnalyst(inicial, final).getChangeMap()` codifica cada píxel con su transición i→j.
2. **Potencial de transición** con vecindad 1 (ventana de 3 × 3) y muestreo estratificado por transición (6 000 muestras, semilla 2026):
   - **ANN** (`MlpManager`): una capa oculta de 10 neuronas, 300 épocas, tasa de aprendizaje 0,1, momento 0,05 y 20 % de las muestras para validación. Los valores de la interfaz por defecto son 1 000 épocas y 1 000 muestras aleatorias; se usaron más muestras y menos épocas por tiempo de cálculo.
   - **LR** (`LR`): hasta 100 iteraciones.
3. **Simulación.** El `Simulator` de MOLUSCE hace una iteración. Mueve, para cada transición i→j, el número de píxeles que indica la tabla que recibe. Los coloca en los píxeles donde el modelo predice esa transición, empezando por los de mayor confianza.
   - Si el modelo predice menos sitios que los pedidos, la transición se recorta. Por eso el cambio realizado puede ser menor que el pedido (`cuotas_pedidas_vs_realizadas.csv`).
4. **Validación.**
   - Con MOLUSCE: `DependenceCoef(referencia, simulado)`, que da kappa, kappa de histograma, kappa de ubicación y porcentaje correcto.
   - Además, sobre el cambio:
     - la figura de mérito (aciertos / (aciertos + omisiones + falsas alarmas + errores de clase));
     - dos líneas base: la persistencia y la misma cantidad de cambio repartida al azar (30 repeticiones).

### Cuotas de cambio (cuántos píxeles mueve el simulador)
| Variante | Origen de las cuotas | Cambio pedido |
|---|---|---|
| Estándar | Tabla 1986→2001 de MOLUSCE, tal como la usa la interfaz con 1 iteración. Equivale a 15 años de cambio aplicados a un intervalo de 24 | 18,3 % de la cuenca |
| Ajustada | Matriz de Markov 1986→2001 elevada a 24/15, aplicada al mapa 2001 | 26,0 % |
| Oráculo | Cantidades observadas 2001→2025. Prueba solo la capacidad de ubicar el cambio | 21,2 % |
| Proyección 2040 | Matriz 2001→2025 elevada a 15/24, aplicada al mapa 2025 | 12,1 % |

Las variantes 2 a 4 entregan al simulador de MOLUSCE una tabla de cuotas en lugar de su tabla cruzada. El código de asignación es el del complemento sin cambios. La interfaz de MOLUSCE no permite ajustar la cantidad al largo del intervalo; por eso se agregaron estas variantes.

## 3. Calibración (`modelado_diag.json`)
| Modelo | Calibración | Ajuste |
|---|---|---|
| ANN | 1986→2001 | Kappa de validación interna 0,35, error cuadrático mínimo 0,10 |
| LR | 1986→2001 | Kappa de entrenamiento 0,71, pseudo-R² de conteo 0,72 |
| ANN | 2001→2025 | Kappa de validación interna 0,38 |

Son métricas sobre las muestras de entrenamiento, que sobrerrepresentan las transiciones raras. No miden la capacidad predictiva en el mapa.

## 4. Validación retrospectiva: simular 2025 desde 2001 (`validacion_molusce.csv`, `validacion_vs_azar.csv`)
| Simulación | Kappa | Kappa ubicación | Correcto | Cambio simulado | Figura de mérito | Azar con el mismo cambio |
|---|---|---|---|---|---|---|
| **Persistencia (2001 = 2025)** | **0,59** | 0,77 | **78,8 %** | 0 % | 0 % | — |
| ANN estándar | 0,38 | 0,49 | 68,2 % | 14,4 % | 4,8 % | 9,2 % |
| ANN ajustada | 0,35 | 0,44 | 66,9 % | 17,1 % | 6,2 % | 10,7 % |
| ANN oráculo | 0,40 | 0,46 | 70,4 % | 12,9 % | 6,6 % | 11,8 % |
| LR estándar | 0,46 | 0,63 | 72,0 % | 18,0 % | 15,3 % | 9,6 % |
| LR ajustada | 0,41 | 0,59 | 68,7 % | 23,4 % | 16,0 % | 10,2 % |
| **LR oráculo** | **0,53** | 0,60 | **76,8 %** | 15,0 % | **20,3 %** | 12,0 % |

El cambio observado entre 2001 y 2025 es el 21,2 % de la cuenca. La línea base aleatoria varía menos de ±0,2 puntos entre las 30 repeticiones.

**Lectura.**
1. **LR es mejor que ANN.**
   - Con la LR, la ubicación del cambio supera al azar por 6–8 puntos de figura de mérito.
   - La ANN queda por debajo del azar: con estas variables y muestras, su potencial es peor que no tener modelo.
   - No hace falta afinar la topología de la red: el resultado de la LR muestra que el límite está en la información disponible (tres variables de relieve e hidrografía y mapas con error), no en el algoritmo.
2. **Ninguna simulación supera a la persistencia en acierto total.** Cada píxel que se mueve en un sitio equivocado produce dos errores (la omisión donde sí cambió y la falsa alarma donde no). Ese patrón es frecuente en la literatura de validación de modelos de cambio de uso. Aquí se agrava porque buena parte del "cambio" de referencia es ruido de clasificación (ver `informe_oe2.md`).
3. **Dónde falla** (`fig_oe2_molusce_validacion.png`):
   - **Omisiones**, concentradas en la zona baja del noroeste. Ahí el mapa 2025 muestra una gran "recuperación de bosque", pero el potencial Pastos→Bosque calibrado con 1986→2001 es casi nulo. En 1986–2001 esa transición ocurrió sobre todo en laderas medias.
   - **Falsas alarmas**, en un bloque del centro-sur, donde el modelo esperaba la misma transición y el mapa 2025 no la muestra.
   - Si la recuperación de la zona baja es un artefacto, el modelo "falla" en esos píxeles por la razón correcta.
4. **Cantidades.** Incluso con las cantidades observadas (oráculo), MOLUSCE solo logra colocar el 60 % de la transición Pastos→Bosque pedida y el 32 % de Cultivo→Bosque. El modelo no predice esa transición en suficientes píxeles.

## 5b. Sensibilidad a las vías de OpenStreetMap (scripts 33 y 31 `--vias`; salidas en `modelado_vias/`)
**Datos.** Vías `highway` de OpenStreetMap descargadas con Overpass API el 2026-12-06 (base OSM 2026-12-06T00:03Z,
licencia ODbL; `Datos_Referencia/OSM/vias_osm_bugalagrande.json`, 4,3 MB). Se usaron 1 969 tramos, 1 546 km: 384 km de
vías principales (trunk, primary, secondary, tertiary y enlaces) y el resto locales (track 643 km, unclassified 344 km,
residential 129 km, service 46 km). Se excluyeron senderos y vías peatonales. Se rasterizaron en la grilla de 30 m y se
añadieron dos factores: distancia a vías principales (media en la cuenca 3,1 km; percentil 90: 7,5 km) y distancia a
cualquier vía (media 1,1 km; percentil 90: 2,6 km). Todo lo demás es idéntico a la corrida sin vías.

| Simulación (2001→2025) | FoM sin vías | FoM con vías | Azar (con vías) | Correcto con vías |
|---|---|---|---|---|
| LR estándar | 15,3 % | 16,1 % | 9,1 % | 72,8 % |
| LR ajustada | 16,0 % | 16,1 % | 9,0 % | 69,8 % |
| LR oráculo | 20,3 % | 20,0 % | 10,4 % | 77,7 % |
| ANN estándar / ajustada / oráculo | 4,8 / 6,2 / 6,6 % | 1,1 / 1,3 / 1,9 % | 1,0 / 1,1 / 1,5 % | 78,2 / 78,1 / 78,7 % |
| Persistencia | 0 % | 0 % | — | 78,8 % |

- **LR:** el ajuste de calibración sube un poco (kappa de entrenamiento 0,71 → 0,74; pseudo-R² de conteo 0,72 → 0,75),
  pero la figura de mérito en la validación cambia menos de 1 punto. Las vías no mejoran la ubicación del cambio.
- **ANN:** con cinco factores la red apenas aprende (kappa de validación interna 0,07, frente a 0,35 sin vías) y predice
  muy pocas ubicaciones de transición: el simulador solo coloca alrededor del 5 % de la cuota pedida (cambio simulado ≈ 1 %), por
  eso su porcentaje correcto se acerca al de la persistencia. No es una mejora; es un modelo que casi no cambia nada.
- **2040 (LR con vías):** Bosque 74,5 %, Pastos 18,4 %, Cultivo 1,5 %, Urbano 0,21 % (sin vías: 74,4 / 18,5 / 1,6 / 0,21 %).
- **Interpretación.** El cambio dominante en la cuenca (Pastos↔Bosque, en buena parte cambio de etiqueta en mosaicos
  arbolados) no se organiza alrededor de las vías a esta escala. Las vías serían más útiles para la expansión urbana,
  que aquí ocupa solo 89 ha.
- **Límite.** La red vial es la de 2026: usarla para calibrar 1986→2001 es anacrónico (las vías construidas después de
  1986 se "ven" desde el pasado). La completitud de OSM en zonas rurales es desigual y no se evaluó.

## 5. Escenario 2040 (`sim_proy_LR_2040.tif`, `areas_2040_comparacion.csv`, `fig_oe2_molusce_2040.png`)
Se usó la LR, por su mejor validación, calibrada con 2001→2025. Simula desde 2025 con las cuotas de 15 años. Cambia el 10,8 % de la cuenca y se realiza el 90 % del cambio pedido.

| Clase (% de la cuenca analizada) | 2025 | 2040 MOLUSCE (LR) | 2040 CA-Markov A (script 19) |
|---|---|---|---|
| Bosque | 70,1 | 74,4 | 74,4 |
| Agua | 0,5 | 0,4 | 0,4 |
| Páramo | 5,3 | 5,0 | 5,0 |
| Pastos | 21,5 | 18,5 | 17,8 |
| Urbano | 0,16 | 0,21 | 0,14 |
| Cultivo | 2,4 | 1,6 | 2,3 |

**Cómo interpretarlo:**
- Las cantidades coinciden con el CA-Markov porque ambos parten de la misma tendencia 2001–2025. Difieren en la ubicación (otro modelo de potencial) y en Cultivo: MOLUSCE solo realiza el 17 % de la transición Pastos→Cultivo pedida.
- El escenario extrapola una tendencia (Pastos→Bosque) que, según el OE1 y el OE2, es en buena parte un cambio de etiqueta en mosaicos arbolados. **No debe presentarse como predicción de reforestación.**
- Con la ANN (`sim_proy_ANN_2040.tif`) el resultado es parecido: Bosque 72,1 % y Pastos 19,2 %.

## 6. Qué cumple y qué no, frente a la propuesta
- **Cumple** el "modelado espacio-temporal utilizando el complemento MOLUSCE":
  - se usaron los módulos de MOLUSCE para el potencial de transición, la simulación por autómata celular y la validación kappa;
  - todo queda reproducible por script;
  - los insumos están listos para repetirlo en la interfaz.
- **Repetirlo en la interfaz de QGIS:**
  1. En *Inputs*, cargar como estado inicial y final `lulc_1986.tif` y `lulc_2001.tif`, y como factores los tres `factor_*.tif`.
  2. En *Area Changes*, calcular la tabla cruzada.
  3. En *Transition Potential Modeling*, elegir *Logistic Regression*, vecindad 1, muestreo *Stratified*, 6 000 muestras y 100 iteraciones.
  4. En *Cellular Automata Simulation*, 1 iteración.
  5. En *Validation*, usar `lulc_2025.tif` como referencia.

  Debe dar valores del orden de la fila "LR estándar". No idénticos, porque el muestreo es aleatorio.
- **Lo que no cumple:** no da una proyección confiable.
  - La validación retrospectiva no supera a la persistencia.
  - Los mapas de entrada tienen un error comparable al cambio que se modela.
  - Faltan variables de acceso (vías, centros poblados).
- **Recomendación para la tesis:** presentar el modelado como ejercicio metodológico, con su validación. Usar el escenario 2040 solo como "qué pasaría si la tendencia de los mapas continúa".

## 7. Límites
- La validación es contra un mapa clasificado, no contra el terreno.
- Hay una sola corrida por modelo. Con otra semilla de muestreo los resultados de la ANN y de la LR pueden variar algunos puntos.
- Las variables son estáticas y pocas. No hay vías, centros poblados, suelos, tenencia ni áreas protegidas.
- Las cuotas "ajustada" y de 2040 vienen de potencias fraccionarias de matrices de Markov; la corrección por entradas negativas está en `modelado_diag.json`.
- El 0,35 % de exceso en algunas transiciones realizadas frente a las pedidas (por ejemplo, Pastos→Bosque en 2040) viene del relleno de los píxeles sin predicción en el borde de la base común. Es despreciable.

## 8. Reproducibilidad
```
.venv/Scripts/python.exe Scripts/31_oe2_molusce_modelado.py      # ≈ 8 min
.venv/Scripts/python.exe Scripts/32_figuras_molusce.py
```
- Requisitos: QGIS 4.2.2 y MOLUSCE 5.3.0 en el perfil por defecto de QGIS.
- Con `--prueba`, el script 31 hace una corrida corta de depuración.

## Referencias de método (verificar antes de citar)
- NextGIS / Asia Air Survey. MOLUSCE, complemento de QGIS, versión 5.3.0.
- La figura de mérito y la lectura de aciertos, omisiones y falsas alarmas siguen el uso habitual de R. G. Pontius en la validación de modelos de cambio de uso. No se verificó aquí una referencia concreta; buscarla y verificarla antes de citarla.
