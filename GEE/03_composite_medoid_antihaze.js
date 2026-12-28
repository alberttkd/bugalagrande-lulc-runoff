// =============================================================================
// 03 - COMPOSITE MEDOID CON FILTRO ANTI-HAZE (HOT) - Landsat C2 L2
// Proyecto: Análisis multitemporal LULC - Sub_Cuenca
//
// PROBLEMA QUE RESUELVE:
//   En TM (L5) el QA_PIXEL no detecta bruma/cirrus fino (TM carece de banda
//   cirrus de 1.38 µm; el bit 2 solo es operativo en OLI). Al componer por
//   píxel (medoid), los píxeles brumosos no enmascarados generan parches de
//   "opacidad" junto a zonas limpias -> discontinuidades espectrales
//   artificiales que confunden al clasificador.
//
// SOLUCIÓN (dos niveles):
//   A. POR PÍXEL: Haze Optimized Transformation (Zhang et al., 2002):
//        HOT = BLUE - k·RED   (k = 0.5)
//      La bruma dispersa más en azul que en rojo -> HOT alto = píxel brumoso.
//      El umbral es RELATIVO a cada escena: HOT_norm = HOT - p5(HOT en AOI),
//      lo que autocalibra la "línea clara" por imagen. Se enmascara
//      HOT_norm > DELTA_HOT.
//   B. POR ESCENA: inventario del HOT medio en el AOI por imagen. Escenas con
//      bruma generalizada (HOT_MEDIO_NORM > UMBRAL_ESCENA) se excluyen por
//      completo (la máscara por píxel no es fiable cuando todo está brumoso,
//      pues el p5 ya queda contaminado).
//
//   El medoid se calcula después, solo con observaciones limpias.
//
// USO: elegir PERIODO, ejecutar, revisar:
//   1) Tabla 'Inventario HOT por escena' en consola.
//   2) Capas 'Medoid SIN anti-haze' vs 'Medoid CON anti-haze' (comparar parches).
//   3) 'Huecos residuales' y fracción en consola (el anti-haze reduce
//      observaciones; verificar que no abra huecos nuevos).
//   4) Ajustar DELTA_HOT (más bajo = más agresivo) y re-ejecutar si hace falta.
//   5) Exportar.
// =============================================================================

// ---------------------------- PARÁMETROS -------------------------------------
var PERIODO = 'P2001'; // <-- CAMBIAR: 'P1986' | 'P2001' | 'P2025'

// NOTA (censo 2026-06-11): el archivo L5 sobre la cuenca NO tiene escenas
// entre 2002 y 2006 (y solo 2 en 2007), de modo que un composite centrado en
// 2005 con L5 es inviable (cobertura 18 %, 1 obs/píxel). El período intermedio
// se fijó en 2001: L7 ETM+ SLC-on (sin franjas, hasta 2003-05-31) + L5 TM.
// L5 y L7 comparten nomenclatura de bandas SR_B1..SR_B5, SR_B7.
var PERIODOS = {
  P1986: { colecciones: ['LANDSAT/LT05/C02/T1_L2'],
           inicio: '1984-01-01', fin: '1988-12-31', sensor: 'TM' },
  P2001: { colecciones: ['LANDSAT/LT05/C02/T1_L2', 'LANDSAT/LE07/C02/T1_L2'],
           inicio: '1999-01-01', fin: '2003-05-31', sensor: 'TM' },
  P2025: { colecciones: ['LANDSAT/LC08/C02/T1_L2', 'LANDSAT/LC09/C02/T1_L2'],
           inicio: '2024-06-01', fin: '2026-06-01', sensor: 'OLI' }
};

var DELTA_HOT      = 0.04;  // tolerancia de bruma por píxel (reflectancia).
                            // 0.03 agresivo | 0.04 equilibrado | 0.06 laxo
var UMBRAL_ESCENA  = 0.08;  // HOT medio normalizado para descartar escena entera
var K_HOT          = 0.5;   // pendiente de la línea clara BLUE vs RED
var BUFFER_NUBES_M = 90;
var ESCALA         = 30;
var NODATA         = -9999;
var CRS_SALIDA     = 'EPSG:32618';

var aoi = ee.FeatureCollection('projects/TU_PROYECTO/assets/Sub_Cuenca');
var cfg = PERIODOS[PERIODO];

var BANDAS = {
  TM:  ['SR_B1','SR_B2','SR_B3','SR_B4','SR_B5','SR_B7'],
  OLI: ['SR_B2','SR_B3','SR_B4','SR_B5','SR_B6','SR_B7']
};
var NOMBRES = ['BLUE','GREEN','RED','NIR','SWIR1','SWIR2'];

// --------------------- MÁSCARA BASE (QA) Y ESCALADO --------------------------
function prepararBase(image) {
  var qa = image.select('QA_PIXEL');
  var invalido = qa.bitwiseAnd(1 << 0).neq(0)
    .or(qa.bitwiseAnd(1 << 1).neq(0))
    .or(qa.bitwiseAnd(1 << 2).neq(0))
    .or(qa.bitwiseAnd(1 << 3).neq(0))
    .or(qa.bitwiseAnd(1 << 4).neq(0));
  var radioPix = Math.max(1, Math.round(BUFFER_NUBES_M / ESCALA));
  invalido = invalido.focal_max({radius: radioPix, kernelType: 'circle',
                                 units: 'pixels'});
  var saturado = image.select('QA_RADSAT').neq(0);

  var sr = image.select(BANDAS[cfg.sensor])
                .multiply(0.0000275).add(-0.2)
                .rename(NOMBRES);
  var rangoValido = sr.reduce(ee.Reducer.min()).gte(0)
               .and(sr.reduce(ee.Reducer.max()).lte(1));

  return sr.updateMask(invalido.not())
           .updateMask(saturado.not())
           .updateMask(rangoValido)
           .copyProperties(image, ['system:time_start', 'system:index']);
}

// --------------------- NIVEL A: HOT POR PÍXEL --------------------------------
// HOT autocalibrado por escena: resta el p5 del HOT dentro del AOI (proxy de
// la condición atmosférica más limpia presente en esa imagen).
function aplicarAntiHaze(image) {
  var hot = image.select('BLUE')
                 .subtract(image.select('RED').multiply(K_HOT))
                 .rename('HOT');
  var p = hot.reduceRegion({
    reducer: ee.Reducer.percentile([5]).combine(ee.Reducer.mean(), '', true),
    geometry: aoi.geometry(), scale: ESCALA, maxPixels: 1e10, bestEffort: true
  });
  var p5 = ee.Number(ee.Algorithms.If(p.get('HOT_p5'), p.get('HOT_p5'), 0));
  var media = ee.Number(ee.Algorithms.If(p.get('HOT_mean'), p.get('HOT_mean'), 99));

  var hotNorm = hot.subtract(ee.Image.constant(p5));
  return image.updateMask(hotNorm.lte(DELTA_HOT))
              .set({'HOT_MEDIO_NORM': media.subtract(p5),
                    'FECHA': image.date().format('YYYY-MM-dd')});
}

// ---------------------------- COLECCIÓN --------------------------------------
var col = ee.ImageCollection(cfg.colecciones[0]);
for (var i = 1; i < cfg.colecciones.length; i++) {
  col = col.merge(ee.ImageCollection(cfg.colecciones[i]));
}
col = col.filterBounds(aoi.geometry())
         .filterDate(cfg.inicio, cfg.fin)
         .map(prepararBase)
         .map(aplicarAntiHaze);

// --------------------- NIVEL B: FILTRO POR ESCENA ----------------------------
var colLimpia = col.filter(ee.Filter.lt('HOT_MEDIO_NORM', UMBRAL_ESCENA));

print('=== INVENTARIO HOT POR ESCENA (' + PERIODO + ') ===');
print('Escenas totales:', col.size(),
      '| Tras filtro de escena (HOT_MEDIO_NORM < ' + UMBRAL_ESCENA + '):',
      colLimpia.size());
print('Inventario HOT por escena:',
      col.reduceColumns(ee.Reducer.toList(2), ['FECHA', 'HOT_MEDIO_NORM']));

// ---------------------------- MEDOID ------------------------------------------
function medoid(coleccion) {
  var mediana = coleccion.select(NOMBRES).median();
  return coleccion.map(function(img) {
    var dist = img.select(NOMBRES).subtract(mediana).pow(2)
                  .reduce(ee.Reducer.sum()).multiply(-1).rename('neg_dist');
    return img.addBands(dist);
  }).qualityMosaic('neg_dist').select(NOMBRES);
}

var compuesto    = medoid(colLimpia).clip(aoi.geometry());
var compuestoRef = medoid(col).clip(aoi.geometry());   // referencia SIN anti-haze
var nObs = colLimpia.select('NIR').count().rename('N_OBS').clip(aoi.geometry());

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
var visRGB = {bands: ['RED','GREEN','BLUE'], min: 0, max: 0.25};
Map.centerObject(aoi, 11);
Map.addLayer(compuestoRef, visRGB, 'Medoid SIN anti-haze (referencia)', false);
Map.addLayer(compuesto, visRGB, 'Medoid CON anti-haze');
Map.addLayer(nObs, {min: 0, max: 20, palette: ['red','yellow','green']},
             'N observaciones válidas/píxel', false);

var huecos = stack.select('NIR').mask().not().selfMask();
Map.addLayer(huecos, {palette: ['magenta']}, 'Huecos residuales');

huecos.unmask(0).reduceRegion({
  reducer: ee.Reducer.mean(), geometry: aoi.geometry(),
  scale: ESCALA, maxPixels: 1e10}).evaluate(function(d){
    print('Huecos residuales tras anti-haze: ' + (100 * d.NIR).toFixed(2) + ' %');
  });

// ---------------------------- EXPORTACIÓN -------------------------------------
Export.image.toDrive({
  image: stack.unmask(NODATA),
  description: 'stack_medoid_antihaze_' + PERIODO,
  folder: 'GEE_Exports_Correccion',
  region: aoi.geometry(), scale: ESCALA, crs: CRS_SALIDA,
  maxPixels: 1e13, fileFormat: 'GeoTIFF',
  formatOptions: {cloudOptimized: true, noData: NODATA}
});

Export.image.toDrive({
  image: nObs.toInt16().unmask(0),
  description: 'nobs_antihaze_' + PERIODO,
  folder: 'GEE_Exports_Correccion',
  region: aoi.geometry(), scale: ESCALA, crs: CRS_SALIDA,
  maxPixels: 1e13, fileFormat: 'GeoTIFF'
});

// --- Listado legible del inventario HOT (se imprime ordenado por fecha) ----
// NOTA: HOT=99.000 [EXCLUIDA] significa escena SIN píxeles válidos en el AOI
// tras la máscara QA (totalmente nublada o sin cobertura), no bruma medida.
col.reduceColumns(ee.Reducer.toList(2), ['FECHA','HOT_MEDIO_NORM']).get('list')
   .evaluate(function(L){
     L.sort(function(a,b){ return a[0] < b[0] ? -1 : 1; });
     print('--- HOT_MEDIO_NORM por escena (umbral escena=' + UMBRAL_ESCENA + ') ---');
     L.forEach(function(p){
       print(p[0] + ' | HOT=' + Number(p[1]).toFixed(3) +
             (p[1] >= UMBRAL_ESCENA ? '  [EXCLUIDA]' : ''));
     });
   });
