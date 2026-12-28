# Corrección del procesamiento de imágenes Landsat — Sub_Cuenca

Fecha: 2026-06-10. Carpeta autocontenida: todos los insumos corregidos, scripts y reportes del reprocesamiento están aquí; los archivos originales del proyecto no fueron modificados.

## 1. Diagnóstico

La dificultad para clasificar las coberturas no se debía únicamente a la nubosidad de la zona, sino a cuatro defectos verificables en los stacks de la carpeta `2025/`:

1. **NoData sin declarar.** Los rásteres contenían el valor de relleno -9999 pero el metadato NoData estaba vacío. SCP, Orfeo o scikit-learn interpretan ese valor como reflectancia válida, lo que corrompe las firmas espectrales de entrenamiento y la clasificación. Es la causa principal del fallo.
2. **Valores físicamente inválidos.** Reflectancias > 1 por saturación o nubes sin enmascarar (en 1990, las bandas SR_B1–B5 compartían un máximo idéntico de 1.60).
3. **Índices contaminados.** NDVI de hasta 3.11 (1986), resultado de calcular índices sobre píxeles inválidos.
4. **Huecos internos de nubes sin rellenar**: 2,9 % (1986), 3,7 % (1990), 0,7 % (2015) y 0,2 % (2025) del área de la cuenca.

En el flujo GEE anterior, dos decisiones limitaban el resultado: el filtro `CLOUD_COVER < 40–45 %` por escena (descarta escenas parcialmente útiles, crítico en zonas tropicales) y el esquema "imagen base + complementarias" con mediana banda a banda, que genera espectros sintéticos sin coherencia entre bandas.

## 2. Contenido

```
Correccion_Procesamiento/
├── GEE/
│   ├── 01_inventario_escenas.js    Nubosidad efectiva sobre el AOI por período
│   └── 02_composite_medoid.js      Composite medoid corregido (3 períodos)
├── Scripts/
│   ├── 01_reparar_stacks.py        Repara los 4 stacks existentes
│   ├── 02_validar_stacks.py        Control de calidad (CSV + quicklooks)
│   └── 03_clasificacion_svm.py     SVM reproducible con evaluación
├── Stacks_Corregidos/              4 stacks reparados, listos para clasificar
├── Reportes/                       reporte_QA_stacks.csv + quicklooks PNG
└── README.md
```

## 3. Stacks corregidos (uso inmediato)

`Stacks_Corregidos/` contiene los cuatro stacks con NoData = -9999 declarado, float32, píxeles inválidos anulados de forma homogénea en las 11 bandas e índices recalculados a partir de bandas limpias. Son utilizables directamente en QGIS/SCP y Orfeo. La reparación local no rellena los huecos internos de nubes; para eliminarlos es necesario re-exportar desde GEE (sección 4).

## 4. Re-exportación desde GEE (solución definitiva)

`GEE/02_composite_medoid.js` implementa el flujo corregido: usa todas las escenas del período sin filtro por escena, enmascara por píxel (bits Fill, Dilated, Cirrus, Cloud, Shadow del QA_PIXEL, saturación QA_RADSAT y rango físico [0,1]) con buffer de 90 m, y compone por **medoid** (Flood, 2013), que selecciona por píxel una observación real espectralmente coherente —requisito para clasificación— en lugar de la mediana banda a banda. Exporta float32 en EPSG:32618 con NoData declarado, más una capa N_OBS (observaciones válidas por píxel) como respaldo metodológico.

Períodos definidos según el criterio acordado (extremo antiguo, intermedio de validación, extremo reciente):

| Período | Sensores | Ventana | Rol |
|---------|----------|---------|-----|
| P1986 | Landsat 5 TM | 1984–1988 | Extremo antiguo (inicio del archivo L5) |
| P2001 | Landsat 5 TM + Landsat 7 ETM+ (SLC-on) | 1999–2003(may) | Intermedio de validación |
| P2025 | Landsat 8+9 OLI | 2024–2026 | Extremo reciente |

**Nota sobre el período intermedio (censo del 2026-06-11):** la intención inicial era ~2005 (punto medio exacto 1986–2025), pero el censo de disponibilidad ejecutado en GEE demostró que el archivo L5 sobre la cuenca no contiene ninguna escena entre 2002 y 2006 (L5 dependía de estaciones receptoras en tierra y la recepción para esta zona se interrumpió). El composite L5 2003–2007 resultó con 18 % de cobertura y 1 observación/píxel: inutilizable. El intermedio se reubicó en 2001, donde existen ~50 escenas L7 SLC-on (sin franjas; el fallo SLC ocurrió el 2003-05-31) más ~27 L5 (81 totales, 65 retenidas tras filtros, mediana de ~11 observaciones/píxel). TM y ETM+ comparten bandas SR_B1–B5/B7 y son espectralmente casi idénticos, por lo que su fusión es estándar. Los intervalos resultantes (15 y 24 años) son asimétricos; en el modelo de cambio las tasas se anualizan y la asimetría debe declararse en el manuscrito como limitación menor.

Procedimiento: ejecutar primero `01_inventario_escenas.js` por período y revisar el CSV; luego `02_composite_medoid.js`, verificar en el mapa la capa "Huecos residuales" y la fracción impresa en consola, ajustar la ventana temporal si fuese necesario y exportar. Si tras usar todo el archivo persisten huecos en P1986, las opciones son ampliar la ventana (costo: mayor incertidumbre temporal, debe reportarse en el artículo) o declarar esos píxeles como "sin dato" en el análisis de cambio.

## 5. Clasificación

`Scripts/03_clasificacion_svm.py` reproduce el SVM (kernel RBF) con partición estratificada 70/30, estandarización, búsqueda de C y gamma por validación cruzada (5 particiones), y reporta exactitud global, kappa, F1 por clase y matriz de confusión:

```
python 03_clasificacion_svm.py stack_LT05_1986_corregido.tif rois.shp clase
```

Los ROIs deben ser polígonos con campo entero de clase. Si se prefiere SCP u Orfeo, los stacks corregidos funcionan sin pasos adicionales; la ventaja del script es la reproducibilidad y las métricas listas para el artículo. La exactitud reportada en el manuscrito debe calcularse con muestras independientes de las de entrenamiento.

## 6. Notas para el manuscrito

El reprocesamiento es defendible metodológicamente con tres argumentos: (a) enmascaramiento por píxel con QA_PIXEL/QA_RADSAT de Collection 2 Level-2 en lugar de filtros por escena; (b) composite medoid, estándar en cartografía LULC multitemporal en zonas nubosas por preservar la coherencia espectral (Flood, N. 2013. *Seasonal composite Landsat TM/ETM+ images using the medoid. Remote Sensing*, 5(12), 6481–6500); (c) trazabilidad completa: inventario de escenas, N_OBS por píxel y reporte QA. Verificar el inventario de P1986: la densidad del archivo L5 en los años ochenta para esta escena puede obligar a ensanchar la ventana, decisión que debe quedar documentada.
