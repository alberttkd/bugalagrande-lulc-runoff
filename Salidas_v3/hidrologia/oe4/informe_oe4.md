# OE4: impacto del cambio de cobertura 1986–2025 en el volumen y el caudal de escorrentía

Fecha: 2026-12-05.
- **Script:** `Scripts/27_impacto_cobertura.py`. Usa los resultados de HEC-HMS del OE3 (scripts 21 a 26).
- **Salidas:** `Salidas_v3/hidrologia/oe4/`.
- **Objetivo de la propuesta:** analizar cómo los cambios de uso y cobertura entre 1990 y 2025 inciden en el volumen y los caudales de escorrentía superficial, cuantificando las variaciones atribuibles a las transformaciones del paisaje. Para ello, la sección 2.4 pide CN, Q, ΔCN, ΔQ y el cambio principal en cada fecha.

## 1. Respuesta corta
- **Resultado neto.** Entre 1986 y 2025 la cobertura cambió en el 24 % de la cuenca, pero el efecto neto sobre la escorrentía de diseño es pequeño y negativo:
  - CN de la cuenca: −0,65 unidades;
  - caudal pico Tr 100: −88 m³/s (−2,3 %);
  - volumen Tr 100: −1,06 hm³ (−2,2 %).
- **La reducción se explica por bosque nuevo.**
  - Pastos → Bosque (9 285 ha) quita 1,59 hm³.
  - Bosque → Pastos (3 664 ha) suma 0,63 hm³.
  - El resto de transiciones apenas pesa. Las transiciones de signo contrario se compensan.
- **El cambio medido no se distingue del error de los mapas.**
  - Dos mapas del mismo año 2025, clasificados de forma distinta (v3 y armonizado), discrepan en el 14 % de los píxeles.
  - Solo esa discrepancia produce −0,95 hm³, casi lo mismo que el cambio 1986→2025 (−1,10 hm³ en el cálculo distribuido).
  - Con el mapa 2025 armonizado, el efecto neto queda en −0,3 % del volumen y −0,6 % del pico.
- **Conclusión para la tesis.** Con los mapas actuales, sin validar, no se puede atribuir una variación de escorrentía a las transformaciones del paisaje. Lo que sí se puede afirmar:
  1. no hay evidencia de que el cambio de cobertura haya aumentado la escorrentía de diseño;
  2. el crecimiento urbano es despreciable a escala de cuenca: del 0,08 % al 0,17 %, unas 70 ha;
  3. cualquier efecto real es menor que el error de clasificación.

  El escenario del ejemplo de la propuesta (−40 % de bosque, +30 % de urbano, +700 m³/s) no se observa.

## 2. Tabla en el formato de la propuesta (sección 2.4)
Q y volumen provienen de HEC-HMS (caudal directo en la salida, 715 km²). La propuesta decía 1990; se usó la imagen de 1986.

| Año | CN | Q Tr 50 (m³/s) | Q Tr 100 (m³/s) | V Tr 100 (hm³) | % Bosque | % Pastos | % Urbano | % Cultivo | % Páramo | ΔCN | ΔQ Tr 100 | Cambio principal |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1986 | 75,34 | 3 235 | 3 849 | 47,13 | 61,1 | 30,5 | 0,08 | 1,8 | 5,8 | — | — | — |
| 2025 | 74,69 | 3 146 | 3 760 | 46,08 | 70,6 | 20,8 | 0,17 | 2,5 | 5,5 | −0,65 | −88 m³/s (−2,3 %) | Pastos → Bosque |
| 2025 armonizado | 75,22 | 3 211 | 3 827 | 46,99 | 62,6 | 28,6 | 0,09 | 2,6 | 5,7 | −0,12 | −22 m³/s (−0,6 %) | Pastos → Bosque |

Archivo: `tabla_propuesta.csv`. El agua ocupa entre el 0,4 % y el 0,7 %.

## 3. Atribución por transición (1986 → 2025, Tr 100)
**Cómo se calcula el aporte:**
- El ΔCN de la cuenca es exactamente la suma del ΔCN de cada píxel dividida por el número de píxeles, porque el CN de cada subcuenca es la media de sus píxeles.
- El volumen se calcula por píxel: escorrentía SCS con la lluvia de diseño de 24 h de su subcuenca. Este cálculo distribuido da 66,9 mm en 1986, frente a 65,9 mm del modelo agregado de HEC-HMS; los cambios relativos coinciden (−2,3 %).

| Transición | Área (ha) | ΔCN medio | Aporte al ΔCN de la cuenca | Aporte al ΔV (mil m³) |
|---|---|---|---|---|
| Pastos → Bosque | 9 285 | −7,5 | −0,97 | −1 587 |
| Bosque → Pastos | 3 664 | +7,6 | +0,39 | +631 |
| Cultivo → Bosque | 879 | −12,0 | −0,15 | −274 |
| Pastos → Cultivo | 1 246 | +5,0 | +0,09 | +167 |
| Agua → Bosque | 151 | −21,0 | −0,04 | −85 |
| Páramo → Bosque | 633 | +6,0 | +0,05 | +57 |
| **Todas las que cambian (24 % de la cuenca)** | 16 970 | | −0,65 | aumentos +967, disminuciones −2 068, **neto −1 102** |

Detalle completo en `transiciones_1986_2025.csv`. Con el mapa armonizado, `transiciones_1986_2025arm.csv` da:
- ganancia de bosque: −1 310 mil m³;
- pérdida de bosque: +1 155 mil m³;
- neto: −147 mil m³.

Es decir, ganancia y pérdida casi se anulan. Figura: `fig_oe4_transiciones.png`.

## 4. Por subcuenca (Tr 100)
| Subcuenca | ΔBosque (p.p.) | ΔCN | ΔQ pico (v3) | ΔQ pico (armonizado) |
|---|---|---|---|---|
| SC01 | +5,7 | −0,30 | −1,7 % | −1,0 % |
| SC02 | +8,6 | −0,79 | −4,6 % | −4,0 % |
| SC03 | +5,9 | −0,27 | −1,1 % | −0,9 % |
| SC04 | +1,2 | −0,22 | −1,3 % | −1,1 % |
| SC05 | +4,7 | −0,22 | −0,9 % | −0,3 % |
| SC06 | +10,1 | −0,49 | −2,3 % | −1,4 % |
| SC07 | +4,1 | −0,23 | −0,7 % | +0,4 % |
| SC08 | +10,6 | −0,78 | −2,6 % | −0,2 % |
| SC09 | +19,9 | −1,33 | −3,7 % | +0,2 % |

- **Las diferencias entre mapas se concentran en SC09 y SC08**, la parte baja y media de la cuenca:
  - con el mapa v3, SC09 gana 20 puntos de bosque y su pico baja 3,7 %;
  - con el armonizado, su pico sube 0,2 %.

  Es la misma zona donde el diagnóstico del bosque encontró el sesgo de la clasificación v3 (bosque y cultivo ligados a la altura a través del DEM).
- **SC02**, cabecera alta, es la única subcuenca donde ambos mapas coinciden en una reducción apreciable: −4,0 % a −4,6 %.

Archivo: `subcuencas_cambio.csv`.

## 5. Áreas críticas de escorrentía (proyección de la propuesta)
`criticas_2025.tif` y `fig_oe4_mapas.png` muestran cuatro categorías (umbral de cambio: 5 mm):

| Categoría | % de la cuenca |
|---|---|
| Escorrentía alta en 2025: coeficiente Q/P ≥ 0,58, cuartil superior | 19,4 |
| Escorrentía alta y además en aumento desde 1986 | 6,4 |
| Aumento de más de 5 mm, sin ser alta | 1,9 |
| Disminución de más de 5 mm | 15,4 |

Las zonas altas y en aumento se agrupan en el fondo de SC09 y en la franja media de SC07 y SC08. Todas están sobre suelos de grupo D. En 2025 son pastos (63 %) y cultivos (26 %), según la clasificación v3 sin nubes rellenadas.

La categoría de escorrentía alta depende sobre todo de los suelos y de la lluvia de diseño, no del cambio. Es el producto más robusto para priorizar áreas. Las categorías de aumento o disminución heredan el error de los mapas.

## 6. Límites
1. **Exactitud de los mapas (OE1) sin evaluar.** Las muestras de `Salidas_v3/validacion/*.gpkg` siguen sin etiquetar. La comparación entre los dos mapas de 2025 es solo un indicador del error: no lo reemplaza.
2. **Caudales sin calibrar ni validar.** El OE3 se cerró sin datos de El Placer. Las cifras absolutas (unos 3 800 m³/s) son indicativas; las comparaciones relativas usan el mismo modelo y la misma lluvia.
3. **El CN solo responde a la clase de cobertura.**
   - Las tablas del TR-55 no distinguen bosque secundario de primario, ni el estado de los pastos.
   - Cambios de manejo dentro de una misma clase (compactación, sobrepastoreo) no se ven.
4. **La regla de grupos hidrológicos y el ajuste por pendiente** cambian el pico entre −20 % y +21 % (OE3). Esto afecta los valores absolutos, pero apenas el signo y el tamaño relativo del ΔQ entre fechas, que en todas las variantes queda entre −2 % y −4 %.
5. **Fechas:** 1986 en lugar de 1990. La conclusión no cambia, porque la serie 1986–2001–2025 tampoco muestra aumento: el pico Tr 100 de 2001 es de 3 871 m³/s.

## 7. Reproducibilidad
```
.venv/Scripts/python.exe Scripts/27_impacto_cobertura.py
```
Requiere las salidas de los scripts 22 (`cn_<mapa>.tif`), 23–24 (lluvia de diseño) y 25 (`hms_resultados.csv`).
Parámetros: Tr = 100 y umbral de cambio de 5 mm, ambos al inicio del script.

## 8. Actualización con referencias independientes (OE1, 2026-12-05)
Ver `Salidas_v3/validacion/independientes/informe_oe1_concordancia.md`. Se compararon los mapas propios con Hansen GFC v1.12, ESA WorldCover 2021 y MapBiomas Colombia colección 2 (1986, 2001, 2023).

**Lo que dicen las referencias sobre el bosque (datos observados):**
- La ganancia de bosque 2001→2025 de los mapas propios (10 205 ha) es, sobre todo, un cambio de etiqueta en mosaicos con árboles:
  - el 63 % de esos píxeles ya tenía cobertura arbórea ≥ 30 % en 2000 según Hansen;
  - solo el 6 % (2001) y el 14 % (2023) son bosque según MapBiomas.
- MapBiomas muestra **+8 pp de bosque entre 1986 y 2023**, la mayor parte antes de 2001 (36,9 → 42,8 → 45,0 %).
- Hansen registra pérdida de cobertura arbórea en el 4,2 % de la cuenca entre 2001 y 2024. Casi no registra ganancia, porque solo la mide entre 2000 y 2012.

**Volumen Tr 100 con distintas fuentes de cobertura** (`escorrentia_mapbiomas.csv`, script 29). Mismo cálculo SCS distribuido, suelos y lluvia del OE3:

| Cobertura usada | ΔCN de la cuenca | ΔV Tr 100 |
|---|---|---|
| Mapas propios, 1986→2025 (v3) | −0,65 | −2,3 % |
| Mapas propios, 1986→2025 armonizado | −0,12 | −0,3 % |
| MapBiomas, 1986→2023 | −0,41 | −1,6 % |
| Solo la pérdida de Hansen 2001–2024, convertida en pasto | ≈ +0,3 | ≈ +1,1 % |

El valor de MapBiomas está algo inflado: su mapa de 1986 tiene un 1,6 % de "otra área sin vegetación" con CN alto que no reaparece después.

**Interpretación.**
- La conclusión de este informe se mantiene: con cualquier fuente, el efecto del cambio de cobertura sobre el volumen de diseño está entre −2,3 % y +1,1 %. Eso es mucho menos que el ±20 % que mueven las decisiones de método.
- Tres de las cuatro estimaciones dan una leve reducción, coherente con la recuperación de bosque anterior a 2001 que muestra MapBiomas. El signo más probable es, por tanto, una leve disminución, aunque no está confirmado.
- La atribución por transición de la sección 3 (Pastos→Bosque como cambio dominante) debe leerse con cautela: buena parte de esa transición en 2001→2025 es reclasificación de mosaicos arbolados, no reforestación.
