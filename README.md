# Cobertura del suelo y escorrentía en la cuenca del río Bugalagrande, 1986–2025

Proyecto de grado en Ingeniería Topográfica y Geomática (Universidad del Quindío), desarrollado en el marco del proyecto
GEOIDE 2025.197. Pregunta: ¿cuánto cambia la escorrentía de diseño al sustituir la cobertura de 1986 por la de 2025?

> **English summary.** Landsat composites for 1986, 2001 and 2025 were classified into six land-cover classes, compared with
> transition matrices and MOLUSCE, and fed into an SCS-CN / HEC-HMS model of a 715 km² Andean basin in Valle del Cauca,
> Colombia. Replacing the 1986 map with the 2025 map changes the simulated 100-year peak by −2.3 %; method choices (soil
> groups, slope-adjusted CN, lag formula) move it by 14–21 %. The maps have no independent accuracy assessment and the
> hydrological model is not calibrated, so only relative comparisons are meaningful.

![La cuenca del río Bugalagrande sobre el relieve de la cordillera Central](Manuscritos/figuras/render_contexto_hero.jpg)

## Resultados principales

| Resultado | Valor |
|---|---|
| Área comparable en todas las fechas | 66 825 ha |
| Área que cambia de clase entre 1986 y 2025, según los mapas | 23,6 % |
| Desacuerdo entre dos clasificaciones del mismo año 2025 | 14,0 % |
| Cambio del caudal pico Tr 100 al pasar de la cobertura de 1986 a la de 2025 | −2,3 % (−0,6 % con el mapa 2025 armonizado) |
| Cambio del pico por decisiones de método (suelo, pendiente, retardo) | de −20 % a +21 % |

![Mapas de cobertura de 1986, 2001 y 2025](Manuscritos/figuras/F02_mapas_lulc.png)

![Cambio del número de curva y sensibilidad del caudal pico](Manuscritos/figuras/F11_oe4_sensibilidad.png)

## Limitaciones

- **Los mapas no tienen evaluación de exactitud independiente.** Los puntos de `Salidas_v3/validacion/` están sin etiquetar.
  Solo se midió la concordancia con otros productos: 72–84 % para bosque/no bosque (Hansen, WorldCover y MapBiomas).
- **Cultivo y Urbano** se entrenaron con un solo sitio por periodo; sus áreas no son fiables.
- **Buena parte del bosque «ganado» entre 2001 y 2025** es probablemente un cambio de etiqueta en mosaicos arbolados: el 63 %
  ya tenía cobertura arbórea ≥ 30 % en 2000 según Hansen.
- **El modelo hidrológico no está calibrado ni validado con caudales observados.** Los caudales absolutos (≈ 3 800 m³/s para
  Tr 100) parecen altos y no deben usarse para diseño. Lo que se reporta es la comparación relativa.
- **Los mapas de 2040 son escenarios exploratorios.** En la prueba retrospectiva ninguna simulación supera a la persistencia.

## Contenido

| Carpeta | Contenido |
|---|---|
| `GEE/` | Google Earth Engine: inventario de escenas, composites medoid, referencia MapBiomas |
| `Scripts/` | Cadena en Python, numerada por orden de ejecución |
| `Salidas_v3/clasificacion/` | Mapas de cobertura (SVM con variables espectrales y topográficas) |
| `Salidas_v3/entrenamiento/`, `metricas/`, `calidad/` | Muestras, validación cruzada por sitios y diagnósticos |
| `Salidas_v3/validacion/` | Muestra estratificada sin etiquetar y [concordancia con productos independientes](Salidas_v3/validacion/independientes/informe_oe1_concordancia.md) |
| `Salidas_v3/oe2/` | [Matrices de cambio](Salidas_v3/oe2/informe_oe2.md) y [modelado con MOLUSCE](Salidas_v3/oe2/informe_oe2_modelado.md) |
| `Salidas_v3/markov/` | [Escenarios CA-Markov a 2040](Salidas_v3/markov/informe_markov_2040.md) |
| `Salidas_v3/hidrologia/` | [Escorrentía de diseño](Salidas_v3/hidrologia/informe_oe3.md), [efecto del cambio de cobertura](Salidas_v3/hidrologia/oe4/informe_oe4.md) y proyecto HEC-HMS |
| `Manuscritos/figuras/` | Figuras finales y [su trazabilidad](Manuscritos/figuras/LEEME_figuras.md) |
| `Reportes/` | Control de calidad de los stacks y [diagnóstico del procesamiento inicial](Reportes/correccion_stacks_landsat.md) |

**Clases:** 1 Bosque, 2 Agua, 3 Páramo, 4 Pastos, 5 Urbano, 6 Cultivo; 0 sin dato.
**Referencia espacial:** WGS 84 / UTM 18N (EPSG:32618), píxel de 30 m; alturas sobre el geoide EGM2008.

### Scripts por etapa

| Scripts | Etapa |
|---|---|
| 01–06 | Reparación de stacks y pruebas iniciales de clasificación |
| 07–11 | Entrenamiento, clasificación, diagnóstico y muestra de validación (la versión vigente es la `b`, v3) |
| 12–17 | Visualización 3D en Blender |
| 18–20 | Diagnóstico del bosque, escenarios a 2040 y sensibilidad del número de curva |
| 21–27 | Subcuencas, CN, lluvia de diseño, HEC-HMS e impacto de la cobertura |
| 28–29 | Comparación con Hansen, WorldCover y MapBiomas |
| 30–33 | Matrices de cambio y modelado con MOLUSCE |
| 34 | Figuras finales |

## Reproducir

Python 3.12 y `pip install -r requirements.txt`. Además, QGIS 4.2.2 con MOLUSCE 5.3.0 (scripts 30b y 31b), HEC-HMS 4.14
(script 25) y Blender 5.1 (scripts 13 y 16). Las rutas de estos programas están al inicio de cada script.

El repositorio permite revisar los resultados, pero **no basta por sí solo para repetir toda la cadena**. No incluye los
insumos de terceros ni los rásteres pesados, que los scripts buscan aquí:

| Insumo | Ruta esperada (relativa a la raíz del repositorio) |
|---|---|
| Composites exportados con `GEE/03_composite_medoid_antihaze.js` | `Descargas/` |
| Copernicus DEM GLO-30 | `../DEM_Copernicus_GLO30/` |
| Polígonos de entrenamiento y contorno de la cuenca | `../Landsat_7/`, `../Landsat_9/`, `../Sub_Cuenca/` |
| Precipitación diaria de DHIME y de 10 min de datos.gov.co (`s54a-sgyg`) | `../Datos_IDEAM/` |
| SoilGrids 2.0 | `../Datos_Suelos/SoilGrids/` |
| Hansen, WorldCover, MapBiomas y vías de OpenStreetMap | `../Datos_Referencia/` |

En los scripts de GEE hay que cambiar `projects/TU_PROYECTO/assets/Sub_Cuenca` por el recurso propio.

## Relacionado

Documental de tres minutos sobre este trabajo:
[bugalagrande-documentary](https://github.com/alberttkd/bugalagrande-documentary).

## Datos y atribuciones

- Landsat 5, 7, 8 y 9: USGS / NASA.
- Copernicus DEM GLO-30: © DLR e.V. 2010–2014 y © Airbus Defence and Space GmbH 2014–2018, provisto bajo COPERNICUS por la
  Unión Europea y la ESA; todos los derechos reservados.
- Precipitación: IDEAM (DHIME y datos.gov.co). Aquí solo se publican estadísticos derivados.
- SoilGrids 2.0: ISRIC (CC BY 4.0).
- Global Forest Change v1.12: Hansen et al. (2013), CC BY 4.0.
- ESA WorldCover 2021 v200: © ESA WorldCover project, contiene datos Copernicus Sentinel modificados (CC BY 4.0).
- MapBiomas Colombia, colección 2 (CC BY-SA 4.0).
- Vías: © colaboradores de OpenStreetMap (ODbL).

## Licencia

- **Código** (`Scripts/`, `GEE/`): [MIT](LICENSE).
- **Mapas, tablas, muestras, figuras, informes y proyecto HEC-HMS** de elaboración propia:
  [CC BY 4.0](LICENSE-CC-BY-4.0.txt). Al reutilizarlos, cita al autor y este repositorio.
- **Datos de terceros:** conservan sus propias licencias, indicadas arriba, y no quedan cubiertos por las anteriores. En
  particular, las comparaciones con MapBiomas (`*MapBiomas*`, `*mapbiomas*.csv`) dependen de datos CC BY-SA 4.0, y las
  salidas de `Salidas_v3/oe2/modelado_vias/`, de datos de OpenStreetMap (ODbL).

**Autor:** Albert Johan Herrera Sánchez.
