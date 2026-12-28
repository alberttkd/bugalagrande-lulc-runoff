# Simulación Markov a 2040 — subcuenca del río Bugalagrande (2026-12-05, revisión con restricción del Agua)

Scripts:
- `Scripts/19d_mascara_agua.py`: corredor fluvial a partir del DEM.
- `Scripts/19_markov_2040.py`: cálculo.
- `Scripts/19b_figuras_markov.py`: figuras.
- `Scripts/19c_texturas_2040.py`: texturas para Blender.
- `Scripts/20_sensibilidad_cn.py`: sensibilidad SCS-CN.

Entradas: mapas v3 (`clas_<P>_svm_filtrado.tif`) y mapas armonizados del script 18 (`calidad/armonizado_rf_<P>.tif`).
**Todo es preliminar**: los mapas no tienen validación independiente (`clase_ref` sin etiquetar).
La versión anterior, sin la restricción del Agua, está en `_previo_sin_restriccion_agua/`.

## Cambio respecto a la primera versión: restricción física del Agua
**Problema.** Los escenarios B y D mostraban "Agua" en laderas y en granos dispersos del abanico aluvial: 1,8 % y
2,7 % del área, frente a 0,4–0,5 % en A y C. Ese Agua venía de los mapas de entrada:
- Mapa v3 de 2001: vetas en cañones de tributarios, probablemente sombras.
- Mapas armonizados: parches en laderas a más de 2000 m, con pendiente mediana de 25°.

Markov aprendía esas transiciones y las proyectaba.

**Criterio** (script 19d, solo DEM Copernicus GLO-30 más una regla de persistencia):
1. Se rellenan las depresiones del DEM (priority-flood) y se calcula la red de drenaje D8. Son cauces los píxeles con
   área drenada ≥ 5 km².
2. El corredor fluvial está formado por los píxeles que cumplen las tres condiciones: a ≤ 90 m de un cauce,
   pendiente ≤ 15° y altura sobre el cauce más cercano ≤ 15 m. Para el río principal (≥ 100 km²) los límites son
   240 m y ≤ 20 m, por la llanura aluvial.
3. Se añade el agua persistente, es decir, Agua en las tres fechas v3.

**Comprobación.** El 85 % del agua persistente cae dentro del corredor sin haberse usado para construirlo.

**Aplicación** (script 19):
- En los cinco mapas de entrada, el Agua fuera del corredor se reasigna a la clase no-Agua dominante en una
  ventana de 7×7 píxeles, que se amplía si hace falta. Se reasignó el 42 % del Agua de 1986, el 60 % de 2001, el
  25 % de 2025 y el 78–82 % de los armonizados. La mayor parte pasó a Bosque y el resto sobre todo a Pastos; el
  detalle está en `resumen.json`.
- En la asignación espacial, el Agua solo puede aparecer dentro del corredor.
- Resultado: 0 píxeles de Agua fuera del corredor en los cuatro escenarios.
- A y C también cambian (4,4 % de píxeles reubicados) porque cambian los mapas de entrada y el modelo de potencial.
  Sus cantidades casi no varían.

## Método
- **Cadena de Markov de primer orden, homogénea en el tiempo.** La matriz de transición de cada escenario se
  calcula sobre los píxeles válidos en ambas fechas y se escala al horizonte de 15 años con P^(15/T). Las entradas
  negativas o imaginarias que genera la raíz se anulan y la fila se renormaliza.
- **Escenarios.** Los cuatro proyectan desde 2025:

  | | Transiciones | T (años) | Estado inicial |
  |---|---|---|---|
  | A | 2001→2025, v3 | 24 | v3 2025 |
  | B | 1986→2001, v3 | 15 | v3 2025 |
  | C | 1986→2025, v3 | 39 | v3 2025 |
  | D | 2001→2025, armonizado | 24 | armonizado 2025 |

- **Asignación espacial (tipo CA-Markov / LCM).** Para cada clase de origen, un Random Forest estima P(clase final
  | variables). Variables: cota, pendiente, orientación, fracción de cada clase en una ventana de 7×7 píxeles y
  distancia a cada clase. Las cuotas de Markov se asignan de forma voraz a los píxeles con mayor potencial.

## Resultados (% del área válida, mapas 2040)
| Clase | 1986 | 2001 | 2025 | 2040 A | 2040 B | 2040 C | 2040 D* |
|---|---|---|---|---|---|---|---|
| Bosque | 60,4 | 58,6 | 69,9 | **74,3** | **64,8** | **72,1** | **64,7** |
| Pastos | 30,7 | 32,0 | 21,0 | 17,2 | 26,1 | 19,0 | 26,2 |
| Páramo | 5,6 | 6,1 | 5,4 | 5,1 | 5,8 | 5,3 | 5,6 |
| Cultivo | 2,4 | 2,4 | 3,0 | 2,9 | 2,7 | 3,0 | 2,8 |
| Agua | 0,7 | 0,8 | 0,5 | 0,4 | 0,6 | 0,4 | 0,4 |
| Urbano | 0,2 | 0,1 | 0,2 | 0,3 | 0,1 | 0,3 | 0,2 |

Los valores observados de 1986, 2001 y 2025 ya incluyen la restricción del Agua.
\*D parte del 2025 armonizado (Bosque 62,0 %, Pastos 28,8 %), no del v3.

Rango para el Bosque en 2040: **65–74 %**. La dirección depende del periodo que se toma como tendencia:
- con la dinámica 1986–2001, el bosque baja unos 5 puntos;
- con 2001–2025, sube unos 4;
- con radiometría armonizada, sube unos 3 puntos, pero sobre una base más baja.

## Validación
**Cantidades (retrospectiva).** El desacuerdo de cantidad se expresa en % del área.

| Prueba | Markov | Persistencia |
|---|---|---|
| 2001 + B^(24/15) → 2025 | 13,7 % | **12,1 %** |
| 1986 + A^(15/24) → 2001 | 9,8 % | **1,9 %** |

**Ubicación** (calibrado con 1986→2001, simula 2025):
- Con las cuotas observadas: figura de mérito 21,7 %, frente a 17,6 % de una asignación aleatoria.
- Con las cuotas de Markov: 15,4 % frente a 11,9 %.
- El acuerdo global (73,9 % y 66,6 %) queda por debajo del de la persistencia (79,0 %).

La restricción del Agua no cambia la conclusión: Markov no supera a la persistencia, y las variables espaciales
aportan algo de información sobre dónde ocurre el cambio, pero poca.

## Señales de error de mapa que persisten
Todas son probabilidades a 15 años:
- **Cultivo→Bosque:** 35 % en A. Apunta a confusión Cultivo/Bosque y a un único sitio de entrenamiento de Cultivo.
- **Persistencia de Urbano:** 59 % en A y 23 % en B.
- **Agua→Bosque:** bajó de 55 % a 27 % en A con la restricción. El resto son píxeles de borde del cauce, mezcla de
  agua y vegetación a 30 m.
- El 22 % de la cuenca cambia de clase entre 2001 y 2025, una tasa muy alta para 24 años.

## Sensibilidad hidrológica ilustrativa (script 20, `sensibilidad_cn.csv`)
Se usaron los CN del TR-55 (USDA-NRCS 1986, tablas 2-2a a 2-2c, págs. 2-5 a 2-7) con suelo uniforme del grupo
hidrológico B o C, sin ajuste por pendiente y con una lluvia ilustrativa de 100 mm.

| Mapa | CN (B) | CN (C) | ΔQ vs 2025 (B) | ΔQ vs 2025 (C) |
|---|---|---|---|---|
| 1986 v3 | 59,8 | 73,1 | +9,9 % | +4,1 % |
| 2001 v3 | 60,0 | 73,2 | +11,0 % | +4,5 % |
| 2025 v3 | 58,5 | 72,2 | — | — |
| 2025 armonizado | 59,6 | 72,9 | +7,7 % | +3,2 % |
| 2040 A | 57,9 | 71,9 | −4,3 % | −1,8 % |
| 2040 B | 59,2 | 72,7 | +5,0 % | +2,0 % |
| 2040 C | 58,2 | 72,1 | −2,2 % | −0,9 % |
| 2040 D | 59,2 | 72,7 | +4,7 % | +2,0 % |

**Lectura:**
- Todos los mapas, observados o simulados, caen en una banda de unas 2 unidades de CN.
- La diferencia entre el 2025 v3 y el 2025 armonizado (mismo año, otra radiometría) es de +7,7 % en Q. Es del mismo
  orden que todo el cambio 1986→2025 (+9,9 %). Con los mapas actuales, la señal de uso del suelo sobre la escorrentía
  no se distingue del error de clasificación.
- El grupo hidrológico del suelo (B frente a C) duplica Q. El dato edafológico pesa más que el cambio de cobertura.

## Cómo usar estos resultados
- Preséntalos como **escenarios exploratorios**, no como predicción.
- Antes de usarlos en la tesis:
  1. Etiquetar la muestra de validación y ajustar las áreas por error de clasificación (Olofsson et al. 2014).
  2. Añadir sitios de entrenamiento de Cultivo y Urbano.
  3. Repetir con mapas armonizados de las tres fechas.
  4. Considerar fusionar Pastos y Cultivo.
- La restricción del Agua solo se aplicó dentro del modelo de cambio. Los mapas v3 de 1986, 2001 y 2025 y sus
  láminas conservan el Agua espuria original.

## Archivos
- `agua_plausible.tif`, `agua_plausible_diag.json`, `area_drenada_km2.npy`
- `matriz_<E>_{observada_intervalo,anual,2025_2040}.csv`
- `proyeccion_markov_2025_2040.csv`
- `estados_observados.csv`
- `validacion_cantidades.csv`, `validacion_espacial.csv`
- `sim_2040_<E>.tif`
- `areas_mapas_2040.csv`
- `resumen.json`
- `sensibilidad_cn.csv`
- `fig_trayectorias_2040.png`, `fig_mapas_2040.png`
