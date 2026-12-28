# Figuras editoriales

Rutas relativas a la raíz del proyecto. Los mapas usan WGS 84 / UTM zona 18N (EPSG:32618), píxeles de 30 m, el contorno de `Salidas_v3/hidrologia/subcuencas.tif` y relieve sombreado de `../DEM_Copernicus_GLO30/DEM_GLO30_32618_grilla_stack.tif` (azimut 315°, elevación solar 45°, mezcla 28 %). La cuenca hidrológica completa y el soporte común de cobertura tienen extensiones distintas.

- **F01_area_estudio.png** — `../DEM_Copernicus_GLO30/DEM_GLO30_32618_grilla_stack.tif`, `Salidas_v3/hidrologia/subcuencas.tif`, `Salidas_v3/hidrologia/red_drenaje.tif`, `Salidas_v3/hidrologia/subcuencas.csv`, `Salidas_v3/oe2/modelado_vias/vias_osm_principales.gpkg`. Cifras — área delimitada 715,16 km² · altitud 938–3 993 m · 48,9 % del área a partir de 2 400 m.
- **F02_mapas_lulc.png** — `Salidas_v3/oe2/entradas_molusce/lulc_1986.tif`, `Salidas_v3/oe2/entradas_molusce/lulc_2001.tif`, `Salidas_v3/oe2/entradas_molusce/lulc_2025.tif`, `Salidas_v3/oe2/areas_clase.csv`. Cifras — soporte común 66 825 ha · Bosque 1986 60,19 % · Bosque 2025 70,13 %.
- **F03_concordancia.png** — `Salidas_v3/validacion/independientes/tendencia_bosque.csv`, `Salidas_v3/validacion/independientes/concordancia_bosque.csv`. Cifras — Bosque 2025 v3 70,49 % y armonizado 62,49 % · MapBiomas 36,86 % en 1986 y 45,03 % en 2023 · concordancia v3 2025–WorldCover 2021 83,47 %.
- **F04_mapas_cambio.png** — `Salidas_v3/oe2/categorias_cambio_1986_2001.tif`, `Salidas_v3/oe2/categorias_cambio_2001_2025.tif`, `Salidas_v3/oe2/trayectorias_1986_2001_2025.tif`. Cifras — recuperación de bosque 1986–2001 4 606,02 ha · recuperación de bosque 2001–2025 9 274,68 ha · estable en las tres fechas 69,12 %.
- **F05_flujos.png** — `Salidas_v3/oe2/matriz_1986_2001_ha.csv`, `Salidas_v3/oe2/matriz_2001_2025_ha.csv`. Cifras — área por fecha 66 825 ha · Pastos → Bosque 2001–2025 8 494,11 ha · Bosque → Pastos 1986–2001 5 082,30 ha.
- **F06_componentes_intensidad.png** — `Salidas_v3/oe2/componentes_clase.csv`, `Salidas_v3/oe2/intensidad_intervalo.csv`, `Salidas_v3/oe2/intensidad_categoria.csv`. Cifras — intensidad 1986–2001 (15 años) 1,218 % anual · 2001–2025 (24 años) 0,883 % anual · referencia uniforme 1,012 % anual.
- **F07_cambio_altitud.png** — `Salidas_v3/oe2/cambio_por_altitud.csv`. Cifras — 0–1 200 m, cambió 23,20 % en 1986–2001 · 0–1 200 m, cambió 73,67 % en 2001–2025 · 0–1 200 m, cambió 71,91 % en 1986–2025.
- **F08_molusce_validacion.png** — `Salidas_v3/oe2/modelado/validacion_vs_azar.csv`, `Salidas_v3/oe2/entradas_molusce/lulc_2001.tif`, `Salidas_v3/oe2/entradas_molusce/lulc_2025.tif`, `Salidas_v3/oe2/modelado/sim_val_LR_oraculo.tif`, `Salidas_v3/oe2/modelado/potencial_val_LR_41.tif`, `Salidas_v3/oe2/modelado_vias/validacion_vs_azar.csv`. Cifras — LR oráculo FoM 20,27 % · azar para esa cuota 12,03 % · persistencia 78,8 % correcto, FoM 0 %.
- **F09_escenarios_2040.png** — `Salidas_v3/oe2/entradas_molusce/lulc_2025.tif`, `Salidas_v3/oe2/modelado/sim_proy_LR_2040.tif`, `Salidas_v3/markov/sim_2040_A.tif`, `Salidas_v3/oe2/modelado/areas_2040_comparacion.csv`. Cifras — Bosque 2025 observado: 70,13 % · Bosque 2040 MOLUSCE LR: 74,37 % · Bosque 2040 CA-Markov A: 74,45 %.
- **F10_hidrologia.png** — `Salidas_v3/hidrologia/subcuencas.tif`, `Salidas_v3/hidrologia/subcuencas.csv`, `Salidas_v3/hidrologia/hietogramas_diseno.csv`, `Salidas_v3/hidrologia/hms_hidrogramas_salida.csv`. Cifras — 9 subcuencas · lluvia Tr 100 media ponderada por área 128,8 mm en 24 h · pico Tr 100 3 849 m³/s en 1986 y 3 760 m³/s en 2025.
- **F11_oe4_sensibilidad.png** — `Salidas_v3/hidrologia/cn_1986.tif`, `Salidas_v3/hidrologia/cn_2025.tif`, `Salidas_v3/hidrologia/oe4/criticas_2025.tif`, `Salidas_v3/hidrologia/oe3_sensibilidad.csv`, `Salidas_v3/hidrologia/oe4/informe_oe4.md`. Cifras — ΔCN medio −0,65 · área con escorrentía alta y en aumento 6,4 % · Δ del pico por cobertura −2,29 %.
- **F12_dv_fuentes.png** — `Salidas_v3/hidrologia/oe4/escorrentia_mapbiomas.csv`, `Salidas_v3/hidrologia/oe4/informe_oe4.md`. Cifras — v3 −2,3 % y armonizado −0,3 % · MapBiomas −1,6 % · Hansen ≈ +1,1 %.
- **F13_scs_cn_concepto.png** — `Salidas_v3/hidrologia/cn_cuenca.csv`, `Salidas_v3/hidrologia/subcuencas.csv`, `Salidas_v3/hidrologia/hietogramas_diseno.csv`. Cifras — CN medio 1986 75,34 · CN medio 2025 74,69 · lluvia Tr 100 ponderada por área 128,8 mm.
- **F14_componentes_concepto.png** — ejemplo didáctico de 36 celdas definido en `Scripts/34_figuras_editoriales.py`. Cifras — 11 celdas persisten · ganancia 5 y pérdida 3 celdas · neto +2, intercambio 6 celdas.

## Precisiones para los pies

- F03. Hansen usa el umbral del 30 % de cobertura arbórea. Los años de referencia y los soportes por par varían. La concordancia global mide acuerdo entre mapas.
- F05. Cada conjunto de cintas representa una transición entre dos fechas. Las matrices no identifican las trayectorias individuales en las tres fechas.
- F06. Las áreas acumuladas y las intensidades anuales se muestran con sus respectivas unidades. En c, la línea discontinua indica la intensidad del intervalo S. Ganancia y pérdida se refieren al área final e inicial de cada clase, respectivamente.
- F08. El mapa toma la cuota LR con mayor FoM, la oráculo. Las celdas del potencial corresponden a pastos de 2001. El azar conserva las cantidades de transición de cada simulación.
- F09. Los dos escenarios 2040 se restringen al soporte de 2025 para reproducir los porcentajes del CSV.
- F10 y F13. La lluvia de cuenca se calcula ponderando los bloques de 10 min de cada subcuenca por su área. En F10 los hidrogramas conservan los caudales simulados con cada hietograma local de HEC-HMS.
- F11. La categoría de escorrentía alta se define con Q/P ≥ 0,58 (cuartil superior original). El contraste con la regla de grupos hidrológicos de la propuesta reduce el pico 18,56 % con base 1986 y 19,89 % con base 2025. El efecto de la cobertura se calcula de 1986 a 2025.
- F12. El volumen se estima con SCS-CN distribuido. El punto de Hansen es aproximado y supone que los píxeles con pérdida pasan a pastos.

## Datos no disponibles

- F11. Las salidas de HEC-HMS consultadas contienen una sola variante de grupos hidrológicos, la de la propuesta. La figura incluye sus dos corridas de referencia y omite la rama positiva.
