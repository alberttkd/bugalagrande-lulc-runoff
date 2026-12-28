# OE1: concordancia de los mapas LULC con productos independientes

Fecha: 2026-12-05.
Scripts: `Scripts/28_referencias_independientes.py` y, para el efecto hidrológico, `Scripts/29_escorrentia_mapbiomas.py`.
Salidas: en esta carpeta y en `Salidas_v3/hidrologia/oe4/escorrentia_mapbiomas.csv`.

**Estado.** Esto no es una evaluación de exactitud en sentido estricto. La exactitud formal exige etiquetar las muestras estratificadas de `Salidas_v3/validacion/puntos_validacion_P*.gpkg` (4 107 puntos); el autor decidió no hacerlo por ahora. Aquí se mide cuánto coinciden los mapas con otros tres productos, que tienen sus propios errores y definiciones de bosque.

## 1. Referencias usadas
| Producto | Fechas | Resolución original | Uso |
|---|---|---|---|
| ESA WorldCover v200 (tesela N03W078) | 2021 | 10 m (moda a 30 m) | Bosque/no bosque y 5 clases |
| Hansen Global Forest Change v1.12 (tesela 10N_080W) | 2000, 2024 | ~30 m | Bosque/no bosque. Bosque 2000 = cobertura arbórea ≥ 30 %; bosque 2024 = bosque 2000 menos pérdida 2001–2024 |
| MapBiomas Colombia, **colección 2** (integración) | 1986, 2001, 2023 | 30 m | Bosque/no bosque y 5 clases |

- **MapBiomas.**
  - Se exportó con `GEE/04_mapbiomas_referencia.js`. El recurso de la colección 3 no estaba accesible en Earth Engine, así que el script usó la colección 2, cuyo último año es 2023.
  - Los códigos que aparecen en la cuenca (3, 9, 11, 13, 21, 23, 24, 25, 27, 30, 33) se interpretaron con la leyenda verificada de la colección 3, que usa los mismos números. La leyenda propia de la colección 2 no se revisó.
- **Lectura de WorldCover y Hansen:** solo la ventana de la cuenca (1,7 MB en `Datos_Referencia/`).
- **Comparación:** en todos los píxeles de la cuenca (715 km²), sin muestreo, excluyendo nubes.

## 2. Resultados
### Bosque / no bosque
| Mapa | Referencia | Concordancia | Kappa | % bosque mapa | % bosque ref. | Bosque del mapa que es bosque en la ref. | Bosque de la ref. que es bosque en el mapa |
|---|---|---|---|---|---|---|---|
| 1986 | MapBiomas 1986 | 73,5 % | 0,50 | 60,9 | 36,5 | 58 % | 97 % |
| 2001 | MapBiomas 2001 | 80,9 % | 0,63 | 59,1 | 42,3 | 70 % | 97 % |
| 2001 | Hansen 2000 | 82,7 % | 0,62 | 59,1 | 73,1 | 97 % | 79 % |
| 2025 | MapBiomas 2023 | 71,6 % | 0,46 | 70,5 | 45,1 | 62 % | 97 % |
| 2025 | Hansen 2024 | 81,6 % | 0,56 | 70,5 | 69,3 | 86 % | 88 % |
| 2025 | WorldCover 2021 | 83,5 % | 0,62 | 70,5 | 67,1 | 86 % | 90 % |
| 2025 armonizado | MapBiomas 2023 | 77,7 % | 0,57 | 62,5 | 44,4 | 68 % | 95 % |
| 2025 armonizado | Hansen 2024 | 81,7 % | 0,60 | 62,5 | 68,9 | 90 % | 82 % |
| 2025 armonizado | WorldCover 2021 | 82,0 % | 0,61 | 62,5 | 66,5 | 89 % | 84 % |

Hansen y WorldCover cuentan como bosque toda cobertura arbórea, incluidos el café con sombrío y los rastrojos altos. MapBiomas los deja en su clase "mosaico de agricultura o pasto". Por eso la proporción de bosque va del 37 % al 73 % según el producto.

Nuestro "Bosque" queda entre ambas definiciones:
- contiene casi todo el bosque de MapBiomas (95–97 %);
- coincide en 86–90 % con el bosque de Hansen y WorldCover.

### Cinco clases (concordancia global)
| Mapa | WorldCover 2021 | MapBiomas (año cercano) |
|---|---|---|
| 1986 | — | 70 % |
| 2001 | — | 79 % |
| 2025 | 80 % | 71 % |
| 2025 armonizado | 79 % | 76 % |

Matrices completas en `matriz_*.csv` y concordancia por clase en `concordancia_5clases.csv`.

**Agua** está muy sobrestimada: solo el 2–6 % del agua del mapa es agua en las referencias. Probablemente son píxeles mixtos de cauce, playa y ribera. **Urbano** está subestimado: 0,1–0,2 % frente a 0,4–0,6 % en las referencias recientes. Ambas suman menos del 1 % de la cuenca.

### Tendencia del bosque según cada fuente (`tendencia_bosque.csv`, `fig_bosque_fuentes.png`)
| Fuente | ~1986 | ~2000–2001 | ~2021–2025 | Cambio |
|---|---|---|---|---|
| Mapa propio v3 | 60,9 % | 59,1 % | 70,5 % | −1,8 pp hasta 2001, **+11,4 pp** de 2001 a 2025 |
| Mapa propio, 2025 armonizado | — | — | 62,5 % | +3,4 pp de 2001 a 2025 |
| MapBiomas | 36,9 % | 42,8 % | 45,0 % (2023) | **+5,9 pp hasta 2001**, +2,2 pp de 2001 a 2023 |
| Hansen (cobertura ≥ 30 %) | — | 73,1 % | 69,1 % (2024) | −4,2 pp de pérdida 2001–2024; la ganancia posterior a 2012 no se registra |
| WorldCover | — | — | 67,1 % (2021) | sin serie |

### ¿Qué son los píxeles que nuestros mapas dan como bosque ganado entre 2001 y 2025 (10 205 ha)?
| Referencia | Fracción que es bosque |
|---|---|
| Hansen 2000 (cobertura arbórea ≥ 30 %) | 63 % |
| WorldCover 2021 | 60 % |
| MapBiomas 2001 | 6 % |
| MapBiomas 2023 | 14 % |

## 3. Interpretación
1. **Concordancia moderada.**
   - Bosque/no bosque: 72–84 % según la referencia, con kappa de 0,46 a 0,63.
   - El mapa de 1986 es el que menos concuerda (73,5 % con MapBiomas).
   - Las referencias no permiten elegir entre el mapa 2025 v3 y el armonizado: el v3 concuerda mejor con WorldCover, y el armonizado con MapBiomas.
2. **La ganancia de bosque 2001→2025 de los mapas propios es, sobre todo, un cambio de etiqueta en mosaicos con árboles.**
   - Dos tercios de esos píxeles ya tenían cobertura arbórea en 2000 (Hansen).
   - Pero casi ninguno es bosque para MapBiomas, ni en 2001 (6 %) ni en 2023 (14 %).
   - Son, con alta probabilidad, café con sombrío, sistemas agroforestales o rastrojos: coberturas intermedias que el mapa de 2001 puso en Pastos y el de 2025 en Bosque. Esto concuerda con el diagnóstico anterior (cambio de sensor y ROIs de bosque sesgados) y precisa dónde ocurre.
3. **Lo que sí parece real es una recuperación moderada del bosque, concentrada antes de 2001.**
   - MapBiomas, la única serie independiente que empieza en 1986, muestra +8 pp de bosque entre 1986 y 2023, la mayor parte entre 1986 y 2001.
   - Hansen muestra pérdida de cobertura arbórea del 4,2 % de la cuenca desde 2001, pero no registra la regeneración posterior a 2012.
   - Los productos independientes no coinciden en el signo del cambio después de 2001. Ninguno muestra la pérdida fuerte de bosque que motivó la hipótesis.

## 4. Consecuencias para OE3 y OE4
Volumen de escorrentía Tr 100 con el mismo cálculo SCS distribuido (suelos, tablas CN y lluvia del OE3) y distintas fuentes de cobertura:

| Cobertura usada | ΔCN de la cuenca | ΔV Tr 100 |
|---|---|---|
| Mapas propios, 1986→2025 | −0,65 | −2,3 % |
| Mapas propios, 1986→2025 armonizado | −0,12 | −0,3 % |
| MapBiomas, 1986→2023 | −0,41 | −1,6 % |
| Escenario solo con la pérdida de Hansen 2001–2024, convertida en pasto | ≈ +0,3 | ≈ +1,1 % |

- **El efecto se mantiene pequeño con cualquier fuente.**
  - Va de −2,3 % a +1,1 % del volumen.
  - Tres de las cuatro estimaciones dan una leve reducción, coherente con la recuperación de bosque que muestra MapBiomas.
  - Ninguna se acerca al ±20 % que mueven las decisiones de método (grupo hidrológico, ajuste por pendiente, tiempo de retardo).
- **Advertencia sobre el 1986 de MapBiomas:** tiene un 1,6 % de "otra área sin vegetación" que no reaparece después. Ese área recibe un CN alto y exagera algo la reducción de escorrentía con MapBiomas.
- **Conclusión del OE4, reforzada:** a escala de cuenca, el cambio de cobertura 1986–2025 tuvo un efecto de pocos puntos porcentuales sobre la escorrentía de diseño, probablemente una leve reducción. Es menor que la incertidumbre del método y que el error de los mapas.

## 5. Pendiente
1. **Exactitud formal** (opcional): etiquetar una submuestra de `puntos_validacion_P*.gpkg`. Se puede preparar una herramienta de etiquetado con fichas por punto.
2. **Colección 3 de MapBiomas:** si se consigue (por la carpeta de Drive de MapBiomas o un recurso de Earth Engine actualizado), basta con reemplazar el GeoTIFF y volver a correr los scripts 28 y 29.

## Referencias de los productos (verificar las citas antes de incluirlas en la tesis)
- Zanaga, D. et al. (2022). *ESA WorldCover 10 m 2021 v200*. Zenodo. https://doi.org/10.5281/zenodo.7254221
- Hansen, M. C. et al. (2013). High-resolution global maps of 21st-century forest cover change. *Science*, 342, 850–853. Datos: GFC-2024-v1.12.
- MapBiomas Colombia, colección 2: recurso de Earth Engine `projects/mapbiomas-public/assets/colombia/collection2/mapbiomas_colombia_collection2_integration_v1`. Leyenda consultada: "Leyenda y paleta de colores, Colección 3 – MapBiomas Colombia".
