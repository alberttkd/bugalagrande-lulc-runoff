# OE2: transformaciones de la cobertura 1986–2001–2025

Fecha: 2026-12-06.
Scripts: `Scripts/30_oe2_cambios.py`, que llama a `Scripts/30b_molusce_tabulacion.py` con el Python de QGIS.
Salidas: esta carpeta (`Salidas_v3/oe2/`).

**Objetivo de la propuesta:** "cuantificar las transformaciones espaciales en el uso y cobertura del suelo entre 1990 y 2025, mediante matrices de cambio y modelado espacio-temporal utilizando el complemento MOLUSCE en QGIS". Según la sección 2.2, MOLUSCE debe dar las matrices de cambio y su visualización en mapas temáticos.

**Advertencia general.** Los mapas no tienen evaluación de exactitud (OE1). Todo lo que sigue describe lo que dicen los mapas, no necesariamente lo que ocurrió en el terreno. La sección 6 muestra que el error de los mapas es del mismo orden que el cambio medido.

## 1. Respuesta corta
- Entre 1986 y 2025 cambia de clase el **23,6 %** de la cuenca: 15 766 de las 66 825 ha analizadas.
- **Cambio dominante: Pastos → Bosque**, con 8 830 ha. Le sigue Bosque → Pastos, con 3 352 ha.
- **Balance neto de los mapas:**

  | Clase | 1986 | 2025 | Cambio |
  |---|---|---|---|
  | Bosque | 60,2 % | 70,1 % | +9,9 pp |
  | Pastos | 31,4 % | 21,5 % | −9,9 pp |
  | Cultivo | 1,9 % | 2,4 % | +0,5 pp |
  | Urbano | 0,08 % | 0,16 % | +0,08 pp |
- **No aparecen las dinámicas que planteaba la propuesta** (expansión urbana, intensificación agrícola, reducción de la vegetación natural):
  - la expansión urbana es de 89 ha;
  - la intensificación agrícola (Pastos → Cultivo) es de 1 121 ha y se concentra por debajo de 1 200 m;
  - en balance neto, la vegetación natural aumenta.
- **Los dos intervalos son distintos:**
  - **1986–2001:** casi todo es intercambio. Se pierde bosque en unos sitios y se gana en otros (16,1 % de la cuenca), con un cambio neto pequeño (1,7 %).
  - **2001–2025:** casi todo es cambio neto de cantidad (12,2 %), en una sola dirección: Pastos → Bosque.
- **Parte del cambio es error de los mapas:**
  - dos mapas del mismo año 2025 hechos con distinto procesamiento difieren en el 14,0 % de la cuenca;
  - el 7,3 % de la cuenca "cambia y vuelve" a su clase de 1986;
  - por debajo de 1 200 m, el 49 % del área aparece como bosque recuperado entre 2001 y 2025.

## 2. Datos y método
**Mapas.**
- Clasificación v3 (SVM) de 1986, 2001 y 2025: `clasificacion/clas_<P>_svm_filtrado.tif`.
- Como sensibilidad, los mapas con radiometría armonizada de 2001 y 2025 (script 18): `calidad/armonizado_rf_<P>.tif`.
- **1986 en lugar de 1990.** La propuesta dice 1990, pero se usa 1986 porque fue la fecha clasificada. Los intervalos son 1986–2001 (15 años), 2001–2025 (24 años) y 1986–2025 (39 años).

**Base común.**
- Píxeles de la cuenca (`hidrologia/subcuencas.tif`) válidos en los cinco mapas: 742 502 píxeles de 30 m, es decir, 66 825 ha.
- Queda fuera el 6,6 % de la cuenca, por nubes en alguna fecha. Por eso todas las matrices suman la misma área.
- El agua fuera del corredor fluvial se reasignó igual que en los scripts 22 y 27 (OE3/OE4), para que el OE2 describa los mismos mapas que alimentan la hidrología.
- Los mapas preparados están en `entradas_molusce/lulc_<año>.tif`: una banda, nodata 0, códigos 1 Bosque, 2 Agua, 3 Páramo, 4 Pastos, 5 Urbano y 6 Cultivo.

**MOLUSCE.**
- Las matrices se calcularon con el propio código del complemento: NextGIS MOLUSCE 5.3.0, instalado en el perfil de QGIS del autor.
- Se ejecutaron sin interfaz con el Python de QGIS 4.2.2, usando las clases `Raster` y `CrossTableManager`. Son las mismas que usa la pestaña *Area Changes* del complemento.
- Se obtuvieron:
  - la tabla cruzada en píxeles;
  - la *Transition Matrix* (cada fila suma 1);
  - la tabla de cambios de área.
- MOLUSCE entrega las áreas en m²; aquí se pasan a hectáreas.
- Las tablas de MOLUSCE coinciden píxel a píxel con un cálculo independiente en numpy (diferencia máxima 0; `oe2_diag.json`).

**Además de lo que da MOLUSCE** (todo calculado desde las mismas tablas cruzadas):
- Componentes del cambio por clase: ganancia, pérdida, persistencia, cambio neto e intercambio (Pontius et al., 2004).
- Componentes del paisaje: cantidad, intercambio y desplazamiento (Pontius y Santacruz, 2014).
- Análisis de intensidad en tres niveles: intervalo, categoría y transición (Aldwaik y Pontius, 2012).
- Mapas temáticos de categorías de cambio y de trayectorias 1986 → 2001 → 2025.

## 3. Áreas por fecha (`areas_clase.csv`, `cambios_area_*.csv`)
| Clase | 1986 (ha) | 2001 (ha) | 2025 (ha) | 1986 % | 2001 % | 2025 % | 2025 armonizado % |
|---|---|---|---|---|---|---|---|
| Bosque | 40 220 | 39 187 | 46 863 | 60,2 | 58,6 | 70,1 | 62,4 |
| Agua | 491 | 533 | 316 | 0,7 | 0,8 | 0,5 | 0,5 |
| Páramo | 3 815 | 3 961 | 3 555 | 5,7 | 5,9 | 5,3 | 5,4 |
| Pastos | 20 981 | 21 914 | 14 380 | 31,4 | 32,8 | 21,5 | 29,3 |
| Urbano | 52 | 66 | 105 | 0,08 | 0,10 | 0,16 | 0,09 |
| Cultivo | 1 266 | 1 164 | 1 606 | 1,9 | 1,7 | 2,4 | 2,3 |

## 4. Matrices de cambio
### 1986 → 2025 (ha; filas = 1986, columnas = 2025; `matriz_1986_2025_ha.csv`)
| 1986 \ 2025 | Bosque | Agua | Páramo | Pastos | Urbano | Cultivo | Total 1986 |
|---|---|---|---|---|---|---|---|
| Bosque | **36 486** | 41 | 254 | 3 352 | 27 | 60 | 40 220 |
| Agua | 151 | **255** | 0 | 1 | 6 | 77 | 491 |
| Páramo | 535 | 0 | **3 137** | 143 | 0 | 0 | 3 815 |
| Pastos | 8 830 | 0 | 164 | **10 834** | 32 | 1 121 | 20 981 |
| Urbano | 15 | 1 | 0 | 1 | **16** | 19 | 52 |
| Cultivo | 846 | 19 | 0 | 48 | 23 | **329** | 1 266 |
| Total 2025 | 46 863 | 316 | 3 555 | 14 380 | 105 | 1 606 | 66 825 |

Matriz de transición de MOLUSCE, 1986 → 2025: proporción de cada clase de 1986 que termina en cada clase de 2025 (`matriz_1986_2025_transicion.csv`).
- **Clases estables:** el bosque persiste en un 0,91 y el páramo en un 0,82.
- **Pastos:** solo persisten en un 0,52; el 0,42 pasa a Bosque.
- **Cultivo:** persiste en un 0,26 y el 0,67 pasa a Bosque.
- **Urbano:** persiste en un 0,31.

Que una clase agrícola o urbana pierda dos tercios de su área en una sola dirección no es plausible. Lo más probable es que indique error de mapa: Cultivo y Urbano tienen un solo sitio de entrenamiento cada una (sección 6).

Las matrices 1986 → 2001 y 2001 → 2025 están en `matriz_1986_2001_*.csv` y `matriz_2001_2025_*.csv`. Las transiciones principales son:

| Transición | 1986 → 2001 | 2001 → 2025 |
|---|---|---|
| Bosque → Pastos | 5 082 ha | 2 248 ha |
| Pastos → Bosque | 4 479 ha | 8 494 ha |
| Pastos → Cultivo | 254 ha | 1 217 ha |
| Cultivo → Bosque | 127 ha | 781 ha |
| Páramo → Bosque | 329 ha | 630 ha |
| Bosque → Páramo | 576 ha | 143 ha |

## 5. Componentes e intensidad del cambio
### Componentes del paisaje (`componentes_paisaje.csv`, en % de la cuenca)
| Par | Cambio total | Cantidad (neto) | Intercambio | Desplazamiento | Persistencia |
|---|---|---|---|---|---|
| 1986 → 2001 | 18,3 | 1,7 | 16,1 | 0,5 | 81,7 |
| 2001 → 2025 | 21,2 | 12,2 | 7,7 | 1,3 | 78,8 |
| 1986 → 2025 | 23,6 | 10,5 | 11,8 | 1,2 | 76,4 |
| 2001 armonizado → 2025 armonizado | 18,9 | 7,0 | 11,4 | 0,5 | 81,1 |
| *Mismo año: 2001 → 2001 armonizado* | *6,8* | *3,2* | *2,8* | *0,8* | *93,2* |
| *Mismo año: 2025 → 2025 armonizado* | *14,0* | *8,0* | *4,1* | *1,9* | *86,0* |

**Cómo leer la tabla:**
- El **intercambio** es área que una clase gana en un sitio y pierde en otro, sin cambiar su total.
- La **cantidad** es el cambio neto de las proporciones.
- Entre 1986 y 2001 el bosque pierde 6 009 ha y gana 4 976 ha: un neto de solo −1 033 ha, pero un recambio de casi 10 000 ha.
- Ese intercambio puede ser real (rotación entre potrero y rastrojo) o puede ser desacuerdo de posición entre dos clasificaciones. Sin validación no se pueden separar.

### Intensidad (`intensidad_*.csv`, `fig_oe2_componentes_intensidad.png`)
**Intervalo.** Ritmo de cambio anual, en % de la cuenca, frente a un ritmo uniforme de 1,01 %/año:

| Intervalo | Ritmo anual | Lectura |
|---|---|---|
| 1986–2001 | 1,22 %/año | rápido |
| 2001–2025 | 0,88 %/año | lento |

El cambio no se acelera; en el periodo reciente es más lento.

**Categoría** (activa = la clase cambia más rápido que el paisaje en ese intervalo):
- **Bosque:** latente en ganancia y en pérdida en 1986–2001. En 2001–2025 su ganancia es apenas activa (0,90 frente a 0,88 %/año) y su pérdida es muy latente (0,26 %/año). En otras palabras, el bosque reciente pierde poco.
- **Pastos:** activos en ambos sentidos en 1986–2001. En 2001–2025 solo su pérdida es activa (1,88 %/año).
- **Cultivo, Urbano y Agua:** activos en casi todo. Son clases pequeñas, con mucho recambio relativo a su tamaño, lo que es típico de clases pequeñas mal clasificadas.

**Transición:**
- La ganancia de Bosque "busca" (es decir, ocurre más de lo esperado al azar) en Pastos en ambos intervalos, y también en Cultivo en 2001–2025.
- La pérdida de Bosque busca Pastos en ambos intervalos.
- Los dos movimientos de fondo son, por tanto, un vaivén Bosque ↔ Pastos.

## 6. Mapas temáticos y fiabilidad del cambio
### Categorías de cambio (`categorias_cambio_<par>.tif`, `categorias_cambio.csv`, `fig_oe2_mapas_cambio.png`)
| Categoría | 1986 → 2001 | 2001 → 2025 | 1986 → 2025 |
|---|---|---|---|
| Pérdida de bosque (a pastos, cultivo o urbano) | 7,9 % | 3,4 % | 5,1 % |
| Recuperación de bosque (desde pastos o cultivo) | 6,9 % | 13,9 % | 14,5 % |
| Pastos → cultivo | 0,4 % | 1,8 % | 1,7 % |
| Expansión urbana | 0,07 % | 0,12 % | 0,13 % |
| Cambios en el límite bosque–páramo | 1,8 % | 1,4 % | 1,6 % |
| Otros | 1,2 % | 0,6 % | 0,6 % |
| Sin cambio | 81,7 % | 78,8 % | 76,4 % |

Además, `transicion_<par>.tif` guarda cada transición con el código origen × 10 + destino; por ejemplo, 41 = Pastos → Bosque.

### Trayectorias 1986 → 2001 → 2025 (`trayectorias_1986_2001_2025.tif`, `trayectorias.csv`)
| Trayectoria | % de la cuenca |
|---|---|
| Estable | 69,1 |
| Cambio solo en 1986–2001 | 9,7 |
| Cambio solo en 2001–2025 | 12,6 |
| Cambia y vuelve a la clase de 1986 | 7,3 |
| Dos cambios distintos | 1,3 |

La reversión más frecuente es Bosque → Pastos → Bosque, con 3 176 ha (4,8 % de la cuenca; `reversiones_principales.csv`).

### Cambio por altitud (`cambio_por_altitud.csv`; DEM Copernicus GLO-30)
| Franja | % de la cuenca | Cambia 2001→2025 | Recuperación de bosque 2001→2025 | Pastos → cultivo 2001→2025 |
|---|---|---|---|---|
| < 1 200 m | 8,7 | **73,7 %** | **49,3 %** | 20,2 % |
| 1 200–1 800 m | 16,3 | 24,9 % | 16,3 % | 0,4 % |
| 1 800–2 400 m | 25,8 | 17,4 % | 11,5 % | 0 % |
| > 2 400 m | 49,3 | 12,7 % | 8,1 % | 0 % |

### ¿Cuánto del cambio es real? (interpretación)
1. **Ruido de clasificación del mismo orden que el cambio.**
   - Dos mapas del mismo año hechos con distinto procesamiento (v3 y armonizado) difieren en el 6,8 % (2001) y el 14,0 % (2025) de la cuenca.
   - El cambio medido entre fechas es del 18–24 %. Una parte comparable al cambio puede ser solo método.
2. **Señales de error en los mapas:**
   - el 7,3 % de la cuenca cambia y vuelve a su clase;
   - Cultivo y Urbano persisten muy poco (26 % y 31 %);
   - el 67 % del Cultivo de 1986 aparece como Bosque en 2025.
3. **La recuperación de bosque 2001→2025 es sospechosa sobre todo en la parte baja.**
   - Por debajo de 1 200 m, la mitad del área pasaría de pastos o cultivo a bosque, y otra quinta parte de pastos a cultivo. Un cambio así en 24 años en la zona más agrícola de la cuenca es poco verosímil.
   - Coincide con lo que mostró el OE1: los píxeles "ganados" por el bosque ya tenían cobertura arbórea en 2000 según Hansen, pero casi ninguno es bosque según MapBiomas. Son mosaicos con árboles (café con sombrío, agroforestería) que el mapa de 2001 llamó Pastos y el de 2025 Bosque.
   - También concuerda con el sesgo conocido de la v3 (el DEM como predictor y ROIs de bosque sesgados en altura).
   - Con los mapas armonizados, la ganancia neta de bosque baja de +7 676 ha a +4 261 ha.
4. **Lo que sí parece robusto:**
   - la mayor parte de la cuenca (≈ 69–76 %) mantiene su cobertura;
   - el cambio se concentra en el par Bosque ↔ Pastos;
   - no hay expansión urbana relevante (≈ 0,1 % de la cuenca);
   - ninguna versión de los mapas muestra una pérdida neta fuerte de bosque.
   - MapBiomas, independiente, muestra una recuperación moderada de bosque, sobre todo antes de 2001 (OE1).

## 7. Relación con la propuesta y con el resto de objetivos
- **Matrices de cambio con MOLUSCE: cumplido.** Se usó el código del complemento, se verificó contra un cálculo independiente y se agregaron componentes, intensidad, trayectorias y mapas temáticos.
  - Para reproducirlo en la interfaz: en QGIS cargar `entradas_molusce/lulc_1986.tif` y `lulc_2025.tif`, abrir MOLUSCE → *Inputs* (estado inicial y final) → *Area Changes* y *Transition Matrix*. Debe dar las mismas cifras que `cambios_area_1986_2025.csv` y `matriz_1986_2025_transicion.csv`.
- **"Modelado espacio-temporal" con MOLUSCE: hecho.** Está en `informe_oe2_modelado.md` (scripts 31, 31b y 32).
  - Potencial de transición con red neuronal y con regresión logística, simulación por autómata celular de MOLUSCE, calibración 1986→2001 y validación contra 2025.
  - La regresión logística ubica el cambio mejor que el azar (figura de mérito 15–20 % frente a 10–12 %). Ninguna simulación supera a la persistencia en acierto total.
  - Escenario 2040: Bosque 74,4 % y Pastos 18,5 %, igual en cantidades al CA-Markov A del script 19. Es exploratorio.
- **El "cambio principal" para la tabla de la sección 2.4 (OE4)** es Pastos → Bosque (8 830 ha entre 1986 y 2025), no Bosque → Urbano como en el ejemplo de la propuesta.
  - Es coherente con el OE4: la atribución del ΔCN coincide con la matriz de este informe.
  - El OE4 rellenó las nubes y aquí se excluyen, por eso su 24 % y el 23,6 % de aquí difieren ligeramente.

## 8. Límites
- Mapas sin evaluación de exactitud. Las áreas de cambio no están ajustadas por error de clasificación (Olofsson et al. 2014 requiere la muestra de validación etiquetada).
- Se excluye el 6,6 % de la cuenca por nubes. Las proporciones se refieren a las 66 825 ha analizadas.
- El intercambio, la reversión y el cambio de clases pequeñas son especialmente sensibles al error de posición de las clasificaciones.
- Las fechas son compuestos por periodo (P1986, P2001, P2025). Las duraciones de 15 y 24 años son aproximadas.

## 9. Reproducibilidad
```
.venv/Scripts/python.exe Scripts/30_oe2_cambios.py
```
- Requisitos: QGIS 4.2.2 en `C:\Program Files\QGIS 4.2.2` y el complemento MOLUSCE en el perfil por defecto. El script llama a `python-qgis.bat`.
- Insumos: mapas v3 y armonizados, `hidrologia/subcuencas.tif`, `markov/agua_plausible.tif` y el DEM.

## Referencias de método
Las tres fueron verificadas en Crossref el 2026-12-06 (título, autores y año); conviene revisar el texto completo antes de citarlas.
- Aldwaik, S. Z., y Pontius, R. G. (2012). Intensity analysis to unify measurements of size and stationarity of land changes by interval, category, and transition. *Landscape and Urban Planning*. https://doi.org/10.1016/j.landurbplan.2012.02.010
- Pontius, R. G., Shusas, E., y McEachern, M. (2004). Detecting important categorical land changes while accounting for persistence. *Agriculture, Ecosystems & Environment*. https://doi.org/10.1016/j.agee.2003.09.008
- Pontius, R. G., y Santacruz, A. (2014). Quantity, exchange, and shift components of difference in a square contingency table. https://doi.org/10.1080/2150704X.2014.969814. Crossref registra la revista como *International Journal of Remote Sensing*, aunque el prefijo de la DOI corresponde a *Remote Sensing Letters*; hay que confirmar la revista, el volumen y las páginas.
- NextGIS / Asia Air Survey. MOLUSCE (Modules for Land Use Change Simulations), complemento de QGIS, versión 5.3.0.
