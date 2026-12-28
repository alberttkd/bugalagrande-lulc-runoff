// =============================================================================
// 01 - INVENTARIO DE ESCENAS LANDSAT POR PERÍODO (nubosidad real sobre el AOI)
// Proyecto: Análisis multitemporal LULC - Sub_Cuenca
// Propósito: cuantificar la nubosidad EFECTIVA dentro del AOI (no la de la
//            escena completa) para justificar la ventana temporal del composite.
// Uso: copiar en el Code Editor de GEE, elegir PERIODO y ejecutar.
// =============================================================================

// ---------------------------- PARÁMETROS -------------------------------------
// Períodos del análisis: extremo antiguo, intermedio de validación, extremo reciente
var PERIODOS = {
  P1986: { colecciones: ['LANDSAT/LT05/C02/T1_L2'],
           inicio: '1984-01-01', fin: '1988-12-31' },
  P2005: { colecciones: ['LANDSAT/LT05/C02/T1_L2'],
           inicio: '2003-01-01', fin: '2007-12-31' },
  P2025: { colecciones: ['LANDSAT/LC08/C02/T1_L2', 'LANDSAT/LC09/C02/T1_L2'],
           inicio: '2024-01-01', fin: '2026-06-01' }
};

var PERIODO = 'P1986'; // <-- CAMBIAR AQUÍ: 'P1986' | 'P2005' | 'P2025'

var aoi = ee.FeatureCollection('projects/TU_PROYECTO/assets/Sub_Cuenca');

// ---------------------------- COLECCIÓN --------------------------------------
var cfg = PERIODOS[PERIODO];
var col = ee.ImageCollection(cfg.colecciones[0]);
for (var i = 1; i < cfg.colecciones.length; i++) {
  col = col.merge(ee.ImageCollection(cfg.colecciones[i]));
}
col = col.filterBounds(aoi.geometry()).filterDate(cfg.inicio, cfg.fin);

// NOTA METODOLÓGICA: no se aplica filtro por CLOUD_COVER de escena.
// En zonas tropicales de nubosidad persistente, una escena 80 % nublada
// puede aportar píxeles limpios sobre el AOI. El filtro se hace por píxel
// en el script 02; aquí solo se inventaría.

// ------------------- NUBOSIDAD EFECTIVA DENTRO DEL AOI -----------------------
function fraccionNubosaAOI(image) {
  var qa = image.select('QA_PIXEL');
  // Bits Collection 2: 0=Fill, 1=Dilated, 2=Cirrus, 3=Cloud, 4=Shadow
  var nube = qa.bitwiseAnd(1 << 1).neq(0)
    .or(qa.bitwiseAnd(1 << 2).neq(0))
    .or(qa.bitwiseAnd(1 << 3).neq(0))
    .or(qa.bitwiseAnd(1 << 4).neq(0));
  var fill = qa.bitwiseAnd(1 << 0).neq(0);

  var areaPix = ee.Image.pixelArea();
  var stats = ee.Image.cat([
      areaPix.updateMask(nube.and(fill.not())).rename('area_nube'),
      areaPix.updateMask(fill.not()).rename('area_obs'),
      areaPix.rename('area_total')
    ]).reduceRegion({
      reducer: ee.Reducer.sum(),
      geometry: aoi.geometry(),
      scale: 30,
      maxPixels: 1e10
    });

  var pctNube = ee.Number(stats.get('area_nube'))
      .divide(ee.Number(stats.get('area_obs')).max(1)).multiply(100);
  var pctObs = ee.Number(stats.get('area_obs'))
      .divide(ee.Number(stats.get('area_total')).max(1)).multiply(100);

  return image.set({
    'NUBE_AOI_PCT': pctNube,       // % nuboso dentro del AOI observado
    'AOI_OBSERVADO_PCT': pctObs,   // % del AOI cubierto por la escena (sin fill)
    'FECHA': image.date().format('YYYY-MM-dd')
  });
}

var inventario = col.map(fraccionNubosaAOI);

print('Período:', PERIODO, cfg.inicio, '→', cfg.fin);
print('Escenas disponibles:', col.size());
print('Inventario (primeras 20):',
      inventario.limit(20)
        .reduceColumns(ee.Reducer.toList(3),
                       ['FECHA', 'NUBE_AOI_PCT', 'AOI_OBSERVADO_PCT']));

// ---------------------------- EXPORTAR CSV -----------------------------------
var tabla = inventario.map(function(img) {
  return ee.Feature(null, {
    'id': img.get('system:index'),
    'fecha': img.get('FECHA'),
    'nube_aoi_pct': img.get('NUBE_AOI_PCT'),
    'aoi_observado_pct': img.get('AOI_OBSERVADO_PCT'),
    'cloud_cover_escena': img.get('CLOUD_COVER')
  });
});

Export.table.toDrive({
  collection: tabla,
  description: 'Inventario_' + PERIODO,
  folder: 'GEE_Exports_Correccion',
  fileFormat: 'CSV'
});
