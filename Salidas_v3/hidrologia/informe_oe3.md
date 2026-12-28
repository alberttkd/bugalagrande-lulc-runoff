# OE3: escorrentía de diseño en la cuenca del río Bugalagrande, cobertura 1986 frente a 2025

Fecha: 2026-12-05. Modelo: HEC-HMS 4.14, ejecutado por línea de comandos.
Scripts: 21 a 26 en `Scripts/`. Todas las salidas están en `Salidas_v3/hidrologia/`.

## 1. Respuesta corta
Con la misma lluvia de diseño, cambiar la cobertura de 1986 a la de 2025 reduce el caudal pico en la salida un 2,3 % (Tr 100: de 3 849 a 3 760 m³/s) y la lámina escurrida un 2,3 % (de 65,9 a 64,4 mm).

Ese cambio es pequeño y su signo no es fiable. La cobertura de 2025 da menos escorrentía porque tiene más bosque mapeado, y buena parte de esa ganancia de bosque es un artefacto de la clasificación (`Salidas_v3/calidad/diagnostico_bosque.md`). Con el mapa 2025 armonizado, la diferencia baja a −0,6 %.

Las decisiones de método pesan entre 6 y 9 veces más que la cobertura:

| Decisión | Cambio en el caudal pico Tr 100 |
|---|---|
| Regla de grupos hidrológicos del suelo | −20 % |
| Ajuste del CN por pendiente | +21 % |
| Fórmula del tiempo de retardo | −15 % |

**Conclusión para la tesis:** con los datos disponibles, el cambio de cobertura 1986–2025 no produce un cambio de escorrentía distinguible de la incertidumbre del método. Es un resultado válido, pero no confirma la hipótesis de partida (pérdida de bosque → más escorrentía).

## 2. Método
| Componente | Elección | Fuente o estado |
|---|---|---|
| Subcuencas | 9 subcuencas (umbral de 40 km²) y 4 tramos; DEM Copernicus GLO-30; cuenca de 715 km² | Script 21. Desviación: la propuesta indicaba ALOS PALSAR 12,5 m |
| Suelos | SoilGrids 2.0, textura 0–30 cm, grupo hidrológico según TR-55, apéndice A | Verificado en el TR-55 (USDA-SCS 1986), p. A-1 |
| Número de curva | Tablas 2-2a/b/c del TR-55, condición de humedad media | Verificado en el TR-55, pp. 2-5 a 2-7 |
| Pérdidas | SCS-CN con Ia = 0,2·S, 0 % impermeable | HEC-HMS reproduce la ecuación SCS analítica con un error < 0,002 % (`hms_control_volumen.csv`) |
| Transformación | Hidrograma unitario SCS; retardo = 0,6·Tc de Kirpich | Kirpich se dedujo en cuencas agrícolas pequeñas, por lo que aquí es una extrapolación (ver §4) |
| Tránsito | Muskingum-Cunge, sección trapecial: n = 0,045, ancho de fondo = 1,5·√A (A en km²), talud 1:1; caudal índice en dos pasadas | Parámetros **supuestos**: no hay secciones medidas |
| Lluvia en 24 h | Máximos anuales de 8 estaciones IDEAM (34 a 46 años válidos), Gumbel por momentos, Thiessen por subcuenca | Script 23 |
| Distribución temporal | Cocientes de duración de 163 tormentas (P24 ≥ 30 mm) registradas cada 10 min en La Graciosa y La Sirena; bloque alterno de 24 h con pico centrado | Script 24. Factor de día fijo F = 1,05 medido localmente (no se usa el 1,13 de la literatura, que no está verificado). Sin reducción por área (ARF = 1) |
| Simulación | 48 h, paso de 5 min, sin flujo base | `hms/Bugalagrande_OE3/` |

Lluvia de diseño en 24 h según Thiessen (× F = 1,05):

| | Mínimo | Máximo |
|---|---|---|
| Tr 50 | 86 mm (SC01) | 140 mm (SC07) |
| Tr 100 | 95 mm (SC01) | 153 mm (SC07) |

En la mediana de las tormentas, la hora más lluviosa concentra el 52 % de la lluvia de 24 h.

## 3. Resultados en la salida (caudal directo)
| Modelo | Q pico Tr 50 (m³/s) | Q pico Tr 100 (m³/s) | Lámina Tr 100 (mm) | Volumen Tr 100 (hm³) |
|---|---|---|---|---|
| Cobertura 1986 | 3 235 | 3 849 | 65,9 | 47,1 |
| Cobertura 2001 | 3 259 | 3 871 | 66,2 | 47,3 |
| Cobertura 2025 | 3 146 | 3 760 | 64,4 | 46,1 |
| 2025 armonizada | 3 211 | 3 827 | 65,7 | 47,0 |
| 2040 A–D (exploratorio) | 3 103–3 189 | 3 718–3 802 | 63,8–65,3 | 45,6–46,7 |
| Sensibilidad 2025, CN ajustado por pendiente | 3 882 | 4 559 | 74,3 | 53,1 |
| Sensibilidad 2025, grupo hidrológico de la propuesta | 2 460 | 3 013 | 53,4 | 38,2 |
| Sensibilidad 2025, retardo NRCS | 2 715 | 3 209 | 64,4 | 46,1 |

- **Por subcuenca:** el cambio 1986→2025 del pico Tr 100 va de −0,7 % (SC07) a −4,6 % (SC02). Ninguna subcuenca aumenta.
- **Pico en la salida:** ocurre 14,5 h después del inicio de la tormenta, es decir, 2,5 h después del pico de lluvia.
- **Figura:** `fig_oe3_hidrogramas.png`. **Tablas:** `oe3_resumen_salida.csv`, `oe3_sensibilidad.csv`, `hms_resultados.csv` (todos los elementos y corridas).

## 4. Plausibilidad y límites
1. **Los caudales absolutos parecen altos y no están validados.**
   - 3 760 m³/s en 715 km² equivale a 5,3 m³/s/km².
   - Aún no hay caudales observados para contrastarlos. La estación limnimétrica **El Placer (0026107180)** está dentro de la cuenca (SC09); sus caudales máximos anuales permitirían una comparación de orden de magnitud.
   - Mientras no exista esa validación, los valores absolutos no deben usarse para diseño. Lo defendible es la **comparación relativa** entre coberturas.
2. **Causas probables de la sobreestimación:**
   - Kirpich da retardos muy cortos (23–128 min) en subcuencas de 11–185 km² con fuerte pendiente.
   - La tormenta de diseño cae a la vez y con la misma forma en todas las subcuencas, sin reducción por área.
   - El hietograma de bloque alterno concentra la lluvia en el centro.

   Las tres hacen subir el pico.
3. **Tránsito:** las celeridades índice resultantes (8–10 m/s) son altas, así que los tramos casi no atenúan. Los parámetros del canal son supuestos.
4. **Datos de 10 min:**
   - Solo hay dos estaciones, con registros cortos y con huecos: La Graciosa 2019–2026 (57 % de datos) y La Sirena 2017–2023 (41 %).
   - Los cocientes de duración se tomaron por tormentas, no por máximos anuales. La dispersión entre tormentas es grande (figura `fig_idf_hietograma.png`).
5. **El CN no representa bien estos suelos.**
   - El 79 % de la cuenca es franco arcilloso (grupo D en el TR-55). Los suelos andinos de ceniza volcánica suelen infiltrar más de lo que indica su textura.
   - La propuesta asigna el franco arcilloso al grupo C, lo que da −20 % en el pico.
   - Falta contrastar con el estudio de suelos del IGAC.
6. **Pendiente del CN:** la ecuación (2) de la propuesta sale ilegible en el PDF. Se usó Williams (1995), verificada en la documentación de SWAT 2009, ec. 2:1.1.12, solo como sensibilidad.
7. **Pendientes de verificar en la fuente:**
   - la ecuación de retardo del NRCS (NEH 630, cap. 15);
   - los coeficientes regionales IDF de Vargas y Díaz-Granados (1998), que no se usaron;
   - la cita de SoilGrids (DOI 10.5194/soil-7-217-2021).
8. **Desviaciones frente a la propuesta:**
   - año 1986 en lugar de 1990;
   - Copernicus GLO-30 en lugar de ALOS PALSAR;
   - grupos hidrológicos según el TR-55 en lugar de la regla de la propuesta;
   - lámina de 24 h móvil (factor local 1,05).

## 5. Cierre del OE3 y trabajo futuro
El OE3 se cierra el 2026-12-05 **sin validación con caudales observados**, por decisión del autor. En consecuencia:
- el modelo no está calibrado ni validado, y sus caudales absolutos son indicativos;
- el resultado que se reporta es la **comparación relativa** entre coberturas con el mismo modelo y la misma lluvia;
- la falta de validación debe declararse como limitación en la tesis.

Quedan como trabajo futuro y como decisiones abiertas:
1. **Validación con El Placer (0026107180).**
   - Datos: caudales máximos anuales y medios diarios, desde DHIME.
   - Uso: validar el orden de magnitud y, si hay eventos con lluvia de 10 min simultánea, calibrar el retardo y el CN.
2. **Decisiones metodológicas abiertas:**
   - la regla de grupos hidrológicos (TR-55 o la de la propuesta);
   - el método de tiempo de concentración;
   - la forma correcta de la ecuación (2).
3. **Exactitud de los mapas (OE1).** Hay que etiquetar `Salidas_v3/validacion/*.gpkg`. Sin ella no se puede afirmar que la diferencia de CN entre 1986 y 2025 (0,65 unidades) supere el error de clasificación.

## 6. Reproducibilidad
- **Orden de ejecución:**

  ```
  .venv/Scripts/python.exe Scripts/21_subcuencas.py
  .venv/Scripts/python.exe Scripts/22_cn_subcuencas.py
  .venv/Scripts/python.exe Scripts/23_precipitacion.py
  .venv/Scripts/python.exe Scripts/24_idf_hietograma.py
  .venv/Scripts/python.exe Scripts/25_hms_proyecto.py
  .venv/Scripts/python.exe Scripts/26_figuras_oe3.py
  ```

- El script 25 escribe el proyecto, la lluvia en DSS y el guion Jython (`correr_hms.py`), y luego llama a `HEC-HMS.cmd -script`.
- El proyecto `hms/Bugalagrande_OE3/Bugalagrande_OE3.hms` también se puede abrir en la interfaz de HEC-HMS para revisarlo.
- **Datos de entrada:**
  - DHIME, diarios, en `Datos_IDEAM/DHIME/`;
  - datos.gov.co `s54a-sgyg`, cada 10 min, en `Datos_IDEAM/datos_gov_10min/`;
  - SoilGrids en `Datos_Suelos/SoilGrids/`.
