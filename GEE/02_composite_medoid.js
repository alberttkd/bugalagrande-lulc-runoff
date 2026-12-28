// =============================================================================
// 02 - COMPOSITE MEDOID MULTITEMPORAL ROBUSTO A NUBES (Landsat C2 L2)
// Proyecto: Análisis multitemporal LULC - Sub_Cuenca
//
// CORRECCIONES RESPECTO AL FLUJO ANTERIOR:
//  1. Sin filtro CLOUD_COVER por escena: se usan TODAS las escenas del período
//     y el filtrado se hace POR PÍXEL (clave en zonas de nubosidad persistente).
//  2. Máscara QA completa: Fill, Dilated, Cirrus, Cloud, Shadow + saturación
//     radiométrica (QA_RADSAT) + rango físico válido (0-1 tras escalar).
//  3. Composite MEDOID en lugar de mediana/mosaico: selecciona por píxel una
//     observación real (preserva la coherencia espectral entre bandas, requisito
//     para clasificar; la mediana banda a banda genera espectros sintéticos).
//  4. Exportación con NoData = -9999 DECLARADO en el GeoTIFF, float32,
//     EPSG:32618 (consistente con los stacks del proyecto).
//  5. Índices espectrales calculados SOBRE el composite limpio.
//
// Uso: elegir PERIODO, ejecutar, revisar capa 'Huecos residuales' y exportar.
// =============================================================================

// ---------------------------- PARÁMETROS -------------------------------------
var PERIODO = 'P1986'; // <-- CAMBIAR: 'P1986' | 'P2005' | 'P2025'

var PERIODOS = {
  // Extremo antiguo: archivo L5 inicia ~1984 en esta zona; ventana amplia
  // centrada en 1986 para garantizar cobertura total del AOI.
  P1986: { colecciones: ['LANDSAT/LT05/C02/T1_L2'],
           inicio: '1984-01-01', fin: '1988-12-31', sensor: 'TM' },
  // Intermedio de validación (~punto medio 1986-2025).
  P2005: { colecciones: ['LANDSAT/LT05/C02/T1_L2'],
           inicio: '2003-01-01', fin: '2007-12-31', sensor: 'TM' },
  // Extremo reciente: L8+L9 combinados (revisita efectiva de 8 días).
  P2025: { colecciones: ['LANDSAT/LC08/C02/T1_L2', 'LANDSAT/LC09/C02/T1_L2'],
           inicio: '2024-06-01', fin: '2026-06-01', sensor: 'OLI' }
};

var BUFFER_NUBES_M = 90;     // buffer alrededor de nubes/sombras (m)
var ESCALA = 30;             // resolución (m)
var NODATA = -9999;          // valor de relleno, declarado en el GeoTIFF
var CRS_SALIDA = 'EPSG:32618';

var aoi = ee.FeatureCollection('projects/TU_PROYECTO/assets/Sub_Cuenca');
var cfg = PERIODOS[PERIODO];

// ----------------- ARMONIZACIÓN DE BANDAS (TM vs OLI) ------------------------
// Nombres comunes para que los 3 períodos tengan estructura idéntica.
var BANDAS = {
  TM:  { src: ['SR_B1','SR_B2','SR_B3','SR_B4','SR_B5','SR_B7'] },
  OLI: { src: ['SR_B2','SR_B3','SR_B4','SR_B5','SR_B6','SR_B7'] }
};
var NOMBRES = ['BLUE','GREEN','RED','NIR','SWIR1','SWIR2'];

// --------------------- MÁSCARA Y ESCALADO POR IMAGEN -------------------------
function preparar(image) {
  var qa = image.select('QA_PIXEL');
  // Bits Collection 2 QA_PIXEL: 0=Fill, 1=Dilated, 2=Cirrus, 3=Cloud, 4=Shadow
  var invalido = qa.bitwiseAnd(1 << 0).neq(0)
    .or(qa.bitwiseAnd(1 << 1).neq(0))
    .or(qa.bitwiseAnd(1 << 2).neq(0))
    .or(qa.bitwiseAnd(1 << 3).neq(0))
    .or(qa.bitwiseAnd(1 << 4).neq(0));

  // Buffer espacial: bordes de nube suelen quedar contaminados
  var radioPix = Math.max(1, Math.round(BUFFER_NUBES_M / ESCALA));
  invalido = invalido.focal_max({radius: radioPix, kernelType: 'circle',
                                 units: 'pixels'});

  // Saturación radiométrica (cualquier banda saturada invalida el píxel:
  // evita los máximos idénticos tipo 1.60 detectados en el stack de 1990)
  var saturado = image.select('QA_RADSAT').neq(0);

  // Escalado a reflectancia superficial
  var sr = image.select(cfg.sensor === 'TM' ? BANDAS.TM.src : BANDAS.OLI.src)
                .multiply(0.0000275).add(-0.2)
                .rename(NOMBRES);

  // Rango físico: reflectancia fuera de [0, 1] es artefacto
  var rangoValido = sr.reduce(ee.Reducer.min()).gte(0)
               .and(sr.reduce(ee.Reducer.max()).lte(1));

  return sr.updateMask(invalido.not())
           .updateMask(saturado.not())
           .updateMask(rangoValido)
           .copyProperties(image, ['system:time_start']);
}

// ---------------------------- COLECCIÓN --------------------------------------
var col = ee.ImageCollection(cfg.colecciones[0]);
for (var i = 1; i < cfg.colecciones.length; i++) {
  col = col.merge(ee.ImageCollection(cfg.colecciones[i]));
}
col = col.filterBounds(aoi.geometry())
         .filterDate(cfg.inicio, cfg.fin)
         .map(preparar);

print('Período:', PERIODO, '| Escenas usadas (sin filtro de escena):', col.size());
print('IDs:', col.aggregate_array('system:index'));

// ---------------------------- MEDOID ------------------------------------------
// Medoid (Flood, 2013): por píxel, la observación real cuya firma espectral
// minimiza la distancia euclidiana a la mediana de la serie.
function medoid(coleccion) {
  var mediana = coleccion.median();
  var conDist = coleccion.map(function(img) {
    var dist = img.subtract(mediana).pow(2)
                  .reduce(ee.Reducer.sum()).multiply(-1)
                  .rename('neg_dist');
    return img.addBands(dist);
  });
  return conDist.qualityMosaic('neg_dist').select(NOMBRES);
}

var compuesto = medoid(col).clip(aoi.geometry());

// Conteo de observaciones válidas por píxel (respaldo metodológico del artículo)
var nObs = col.select('NIR').count().rename('N_OBS').clip(aoi.geometry());

// ---------------------------- ÍNDICES -----------------------------------------
var ndvi  = compuesto.normalizedDifference(['NIR','RED']).rename('NDVI');
var ndwi  = compuesto.normalizedDifference(['GREEN','NIR']).rename('NDWI');
var mndwi = compuesto.normalizedDifference(['GREEN','SWIR1']).rename('MNDWI');
var ndbi  = compuesto.normalizedDifference(['SWIR1','NIR']).rename('NDBI');
var savi  = compuesto.expression(
  '1.5 * (NIR - RED) / (NIR + RED + 0.5)',
  {NIR: compuesto.select('NIR'), RED: compuesto.select('RED')}).rename('SAVI');

var stack = compuesto.addBands([ndvi, ndwi, mndwi, ndbi, savi]).toFloat();

// ---------------------------- DIAGNÓSTICO -------------------------------------
var huecos = stack.select('NIR').mask().not().selfMask();
Map.centerObject(aoi, 11);
Map.addLayer(compuesto, {bands: ['RED','GREEN','BLUE'], min: 0, max: 0.25},
             'Composite medoid ' + PERIODO);
Map.addLayer(nObs, {min: 0, max: 30, palette: ['red','yellow','green']},
             'N observaciones válidas/píxel');
Map.addLayer(huecos, {palette: ['magenta']}, 'Huecos residuales');

var pctHuecos = huecos.unmask(0).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: aoi.geometry(),
  scale: ESCALA, maxPixels: 1e10});
print('Fracción de huecos residuales en el AOI (0-1):', pctHuecos);

// ---------------------------- EXPORTACIÓN -------------------------------------
// NoData -9999 DECLARADO en el GeoTIFF (corrección clave del flujo anterior).
Export.image.toDrive({
  image: stack.unmask(NODATA),
  description: 'stack_medoid_' + PERIODO,
  folder: 'GEE_Exports_Correccion',
  region: aoi.geometry(),
  scale: ESCALA,
  crs: CRS_SALIDA,
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF',
  formatOptions: {cloudOptimized: true, noData: NODATA}
});

Export.image.toDrive({
  image: nObs.toInt16().unmask(0),
  description: 'nobs_' + PERIODO,
  folder: 'GEE_Exports_Correccion',
  region: aoi.geometry(),
  scale: ESCALA,
  crs: CRS_SALIDA,
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF'
});
