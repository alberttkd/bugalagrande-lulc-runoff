# ¿Por qué aumenta el Bosque en Bugalagrande? Diagnóstico (2026-12-05)

Script: `Scripts/18_diagnostico_bosque.py` (resultados numéricos en `diagnostico_bosque.json`).
Mapas: v3 (`clas_<P>_svm_filtrado.tif`, variante espectral + DEM). **Todo es preliminar**: las muestras de
validación independientes siguen sin etiquetar, así que ninguna cifra de área tiene todavía intervalo de confianza.

## 1. Lo que dicen los mapas
| Variante | 1986 | 2001 | 2025 |
|---|---|---|---|
| v3 topo (recomendada) | 60,0 % (41 397 ha) | 57,9 % (39 879 ha) | 69,8 % (48 792 ha) |
| v3 solo espectral | 46,2 % | 51,1 % | 62,3 % |

- 1986→2001 (v3 topo): pérdida bruta 6 375 ha, ganancia bruta 5 121 ha → **pérdida neta**; 1 730 ha de la pérdida en pendientes > 30°.
- 2001→2025 (soporte común): ganancia bruta 10 638 ha, pérdida bruta 2 488 ha (429 ha en pendientes > 30°).
  Origen de la ganancia: Pastos 8 267 ha, Agua 945 ha, Cultivo 776 ha, Páramo 636 ha.

## 2. Pruebas de artefacto (2001→2025)
| Prueba | Resultado | Lectura |
|---|---|---|
| Mismo clasificador (RF entrenado solo con ROIs 2001) sin normalizar | +12 177 ha | el aumento no depende solo de haber cambiado de ROIs |
| Mismo clasificador + normalización IR-MAD 2025→2001 | **+3 835 ha** | ~70 % del aumento desaparece al igualar radiometría entre sensores |
| NDVI de píxeles estables (misma clase en 1986, 2001 y 2025) | Pastos +0,069; Bosque +0,030; Páramo +0,027 | desplazamiento sistemático hacia "más verde" en 2025 (sensor OLI, fecha/estación o lluvia del compuesto) |
| Coeficientes IR-MAD (2001 = a + b·2025) | visibles b ≈ 1,28–1,31; NIR 1,02; SWIR1 1,17 | el compuesto 2025 es más oscuro en el visible: empuja pastos hacia la firma de bosque |
| Cota de las muestras de Bosque | mediana 2001: 2 888 m; 2025: 2 417 m | con la elevación como predictor, el modelo 2001 aprendió "bosque = alto": el bosque de media ladera de 2001 tiende a salir como Pastos |
| Cota de la ganancia | mediana 1 882 m (bosque estable 2 331 m); 2 947 ha bajo 1 200 m | la ganancia se concentra justo donde faltaban ROIs de bosque en 2001 y en el fondo del valle (sospechoso) |
| Agua→Bosque | 945 ha | artefacto: el Agua de 2001 en laderas era un error conocido (auditoría de calidad) |
| Distancia al bosque de 2001 | 54 % a ≤ 60 m; 82 % a ≤ 150 m | ganancia en bordes: compatible con regeneración real **y** con desplazamiento de bordes por píxeles mixtos |
| NDVI de la ganancia en 2025 | p50 0,8 (bosque estable 0,8) | espectralmente parecida al bosque; no distingue rastrojo alto, café con sombra, guadua o plantación |

Límites de la prueba IR-MAD: no convergió en 40 iteraciones, solo 648 píxeles pseudoinvariantes de 250 000 y el 84 % son
Bosque, así que la normalización está anclada en el bosque y puede sobrecorregir otras coberturas. Por eso +3 835 ha es
una cota orientativa, no una estimación.

## 3. Conclusión de los datos
- Una parte grande del +10 000 ha es **artefacto metodológico**: diferencia radiométrica TM/ETM+ vs OLI, ROIs de bosque
  2001 sesgados hacia la parte alta combinados con el DEM como predictor, y errores de Agua/Páramo en 2001.
- Queda probablemente una **ganancia neta modesta** (orden de miles de ha, no diez mil), concentrada en bordes de bosque
  existente y laderas medias: compatible con regeneración secundaria en potreros abandonados.
- El periodo 1986→2001 sí muestra **pérdida neta** en la versión recomendada, con más de 1 700 ha perdidas en pendientes > 30°.

## 4. Literatura (metadatos verificados en OpenAlex; contenido solo donde se leyó)
- Sánchez-Cuervo, Aide, Clark & Etter (2012), *PLoS ONE*, doi:10.1371/journal.pone.0043943 — resumen leído: Colombia
  2001–2010, ganancia neta de vegetación leñosa, tendencia de recuperación "inesperada" sobre todo en los Andes, en
  gran parte vegetación leñosa mixta/plantaciones.
- Aide et al. (2013), *Biotropica*, doi:10.1111/j.1744-7429.2012.00908.x — deforestación y reforestación en América
  Latina 2001–2010 (no leído en detalle).
- Nanni et al. (2019), *Global Environmental Change*, doi:10.1016/j.gloenvcha.2018.12.001 — tipología de focos de
  reforestación neotropical (no leído en detalle).
- Sánchez-Cuervo & Aide (2013), *Ecosystems* 16(6):1052–1070, doi:10.1007/s10021-013-9667-y — conflicto armado,
  desplazamiento y abandono de tierras vs cambio de cobertura (acceso cerrado; solo título y palabras clave verificados).
- Bruijnzeel (2004), *Agric. Ecosyst. Environ.*, doi:10.1016/j.agee.2004.01.015 — hidrología de bosques tropicales
  (acceso cerrado; **no leído**, no citar su contenido todavía).

Hipótesis locales sin fuente verificada aún: crisis cafetera tras 1989, abandono rural por el conflicto, áreas
protegidas/programas de la CVC, expansión de guadua o plantaciones.

## 5. Implicaciones para la hipótesis bosque → erosión → inundaciones
Un aumento neto de bosque a escala de subcuenca **no refuta** la hipótesis:
1. La pérdida ocurrió antes (1986→2001) y en laderas fuertes; la respuesta sedimentaria puede retrasarse.
2. Lo que importa es **dónde** se pierde (pendientes > 30°, franjas riparias, cabeceras), no el balance neto.
3. Bosque secundario joven no equivale a bosque maduro en estructura de suelo e infiltración (interpretación propia).
4. Las inundaciones dependen también de lluvias extremas, ocupación del valle y cambios del cauce.

Para contrastarla hacen falta datos fuera de los mapas: caudales y sedimentos del IDEAM, eventos (UNGRD/DesInventar),
lluvia (CHIRPS), un modelo de erosión tipo RUSLE con el factor C de los mapas, y comparación independiente con Hansen GFC
o MapBiomas Colombia.
