// 04 - MapBiomas Colombia como referencia independiente para el OE1 (concordancia de los mapas LULC).
// Recorta la integración anual de MapBiomas Colombia a la grilla exacta de los mapas del proyecto
// (EPSG:32618, 30 m, origen 369480 E / 466620 N, 1620 columnas x 1167 filas) y la exporta a Google Drive.
//
// Uso: pegar en el Code Editor (https://code.earthengine.google.com), pulsar Run y luego, en la pestaña Tasks,
// pulsar RUN en la tarea "mapbiomas_col_bugalagrande". Descargar el GeoTIFF de Drive y guardarlo en
//   C:\Proyecto de Grado\Datos_Referencia\MapBiomas\
// sin cambiarle el nombre. Son 3 bandas (1986, 2001 y el año más reciente) de 1 byte: unos pocos MB.
//
// Recurso: se prueba primero la colección 3 y, si no existe o no es accesible, la colección 2. El nombre usado
// se imprime en la consola y queda en el nombre del archivo exportado.
// Leyenda (colección 3, "Leyenda y paleta de colores", MapBiomas Colombia): 3 Bosque, 5 Manglar, 6 Bosque inundable,
// 9 Silvicultura, 11 Formación natural no forestal inundable, 12 Formación herbácea, 13 Otra formación natural no
// forestal, 21 Mosaico de agricultura o pasto, 24 Infraestructura urbana, 25 Otra área sin vegetación,
// 29 Afloramiento rocoso, 30 Minería, 33 Río, lago u océano, 81/82 Herbazales o arbustales andinos, 27 No observado.

var CANDIDATOS = [
  'projects/mapbiomas-public/assets/colombia/collection3/mapbiomas_colombia_collection3_integration_v1',
  'projects/mapbiomas-public/assets/colombia/collection2/mapbiomas_colombia_collection2_integration_v1'
];
var asset = null;
for (var i = 0; i < CANDIDATOS.length; i++) {
  try {
    ee.data.getAsset(CANDIDATOS[i]);
    asset = CANDIDATOS[i];
    break;
  } catch (e) {
    print('No disponible: ' + CANDIDATOS[i]);
  }
}
if (asset === null) {
  throw new Error('No se encontró ningún recurso de MapBiomas Colombia. Revise el user-toolkit oficial.');
}
print('Recurso usado:', asset);

var img = ee.Image(asset);
var bandas = img.bandNames();
print('Bandas disponibles:', bandas);

// año más reciente disponible
var anios = bandas.map(function (b) { return ee.Number.parse(ee.String(b).replace('classification_', '')); });
var ultimo = ee.Number(anios.reduce(ee.Reducer.max())).int();
print('Año más reciente:', ultimo);

var sel = img.select(['classification_1986', 'classification_2001'])
  .addBands(img.select(ee.String('classification_').cat(ultimo.format())))
  .toUint8();

var grilla = ee.Geometry.Rectangle([369480, 431610, 418080, 466620], 'EPSG:32618', false);
Map.centerObject(grilla, 10);
Map.addLayer(sel.select(0), {min: 0, max: 82}, 'MapBiomas 1986', false);
Map.addLayer(grilla, {color: 'red'}, 'grilla del proyecto');

var etiqueta = asset.indexOf('collection3') > 0 ? 'c3' : 'c2';
Export.image.toDrive({
  image: sel,
  description: 'mapbiomas_col_bugalagrande',
  fileNamePrefix: 'mapbiomas_' + etiqueta + '_bugalagrande_1986_2001_ultimo',
  region: grilla,
  crs: 'EPSG:32618',
  crsTransform: [30, 0, 369480, 0, -30, 466620],
  maxPixels: 1e9,
  fileFormat: 'GeoTIFF'
});
