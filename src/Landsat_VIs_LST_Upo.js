// =====================================================
// Landsat_VIs_LST_Upo.js
// Google Earth Engine export of Landsat 8/9 Collection 2 Level-2 (L2SP)
// 30 m NDVI, EVI, MNDWI, and LST raster stacks for Upo Wetland (2019–2025;
// EPSG:32652; Manuscript Section 2.3).
// =====================================================

// =====================================================
// 1. Region of interest and study period
// =====================================================

var geometry = ee.Geometry.Rectangle(
    [128.35, 35.49, 128.47, 35.58]
);

var startDate = '2019-01-01';
var endDate = '2026-01-01';

var noDataValue = -32768;


// =====================================================
// 2. Common cloud masking
// =====================================================

var maskClouds = function(image) {

  var qa = image.select('QA_PIXEL');

  // Mask bits 0–5:
  // Fill, dilated cloud, cirrus,
  // cloud, cloud shadow, snow
  var clearSkyMask = qa.bitwiseAnd(63).eq(0);

  return image.updateMask(clearSkyMask);
};


// =====================================================
// 3. Calculate NDVI, EVI, MNDWI and LST
// =====================================================

var calculateVariables = function(image) {

  // Surface reflectance scaling
  var nir = image.select('SR_B5')
      .multiply(0.0000275).add(-0.2);

  var red = image.select('SR_B4')
      .multiply(0.0000275).add(-0.2);

  var blue = image.select('SR_B2')
      .multiply(0.0000275).add(-0.2);

  var green = image.select('SR_B3')
      .multiply(0.0000275).add(-0.2);

  var swir1 = image.select('SR_B6')
      .multiply(0.0000275).add(-0.2);


  // ---------------------------------------------------
  // NDVI
  // ---------------------------------------------------

  var ndviDenominator = nir.add(red);

  var ndvi = nir.subtract(red)
      .divide(ndviDenominator)
      .rename('NDVI');

  ndvi = ndvi.updateMask(
      ndviDenominator.abs().gt(0.000001)
  );

  ndvi = ndvi.updateMask(
      ndvi.gte(-1).and(ndvi.lte(1))
  );


  // ---------------------------------------------------
  // EVI
  // ---------------------------------------------------

  var eviDenominator = nir
      .add(red.multiply(6))
      .subtract(blue.multiply(7.5))
      .add(1);

  var evi = nir.subtract(red)
      .multiply(2.5)
      .divide(eviDenominator)
      .rename('EVI');

  evi = evi.updateMask(
      eviDenominator.abs().gt(0.000001)
  );

  // Prevent Int16 overflow
  evi = evi.updateMask(
      evi.gte(-3.2767).and(evi.lte(3.2767))
  );


  // ---------------------------------------------------
  // MNDWI: modified normalized difference water index
  // ---------------------------------------------------

  var mndwiDenominator = green.add(swir1);
  // Explicit arithmetic preserves negative reflectances that would be
  // automatically masked by Earth Engine's normalizedDifference().
  var mndwi = green.subtract(swir1)
      .divide(mndwiDenominator)
      .rename('MNDWI');

  mndwi = mndwi.updateMask(
      mndwiDenominator.abs().gt(0.000001)
  );

  // Match the NDVI export's physically bounded index convention.
  mndwi = mndwi.updateMask(
      mndwi.gte(-1).and(mndwi.lte(1))
  );


  // ---------------------------------------------------
  // Optical band saturation masking
  // ---------------------------------------------------

  var radSat = image.select('QA_RADSAT');

  // NDVI: red and NIR saturation
  var ndviSatMask = radSat
      .bitwiseAnd((1 << 3) | (1 << 4))
      .eq(0);

  // EVI: blue, red and NIR saturation
  var eviSatMask = radSat
      .bitwiseAnd((1 << 1) | (1 << 3) | (1 << 4))
      .eq(0);

  // MNDWI: green (band 3) and SWIR1 (band 6) saturation
  var mndwiSatMask = radSat
      .bitwiseAnd((1 << 2) | (1 << 5))
      .eq(0);

  ndvi = ndvi.updateMask(ndviSatMask);
  evi = evi.updateMask(eviSatMask);
  mndwi = mndwi.updateMask(mndwiSatMask);


  // ---------------------------------------------------
  // LST in degrees Celsius
  // ---------------------------------------------------

  var lst = image.select('ST_B10')
      .multiply(0.00341802)
      .add(149.0)
      .subtract(273.15)
      .rename('LST');


  // Optional LST quality control:
  // Exclude pixels with temperature uncertainty > 2 K
  //
  // var lstUncertainty = image.select('ST_QA')
  //     .multiply(0.01);
  //
  // lst = lst.updateMask(lstUncertainty.lte(2));


  // Optional LST cloud proximity masking:
  // Exclude pixels within 1 km of clouds
  //
  // var cloudDistance = image.select('ST_CDIST')
  //     .multiply(0.01);
  //
  // lst = lst.updateMask(cloudDistance.gte(1));


  // ---------------------------------------------------
  // Scale and convert to Int16
  // ---------------------------------------------------

  ndvi = ndvi.multiply(10000)
      .round().toInt16();

  evi = evi.multiply(10000)
      .round().toInt16();

  mndwi = mndwi.multiply(10000)
      .round().toInt16();

  lst = lst.multiply(100)
      .round().toInt16();


  return image.addBands([ndvi, evi, mndwi, lst]);
};


// =====================================================
// 4. Add acquisition date and unique image identifier
// =====================================================

var addDate = function(image) {

  var date = ee.Date(
      image.get('system:time_start')
  ).format('yyyyMMdd');

  var satellite = ee.String(
      image.get('SPACECRAFT_ID')
  );

  var path = ee.Number(
      image.get('WRS_PATH')
  ).format('%03d');

  var row = ee.Number(
      image.get('WRS_ROW')
  ).format('%03d');

  var bandName = ee.String('D')
      .cat(date)
      .cat('_')
      .cat(satellite)
      .cat('_P')
      .cat(path)
      .cat('_R')
      .cat(row);

  return image.set({
    'date': date,
    'band_name': bandName
  });
};


// =====================================================
// 5. Load Landsat 8 and 9 collections
// =====================================================

var landsat8 = ee.ImageCollection(
    'LANDSAT/LC08/C02/T1_L2'
);

var landsat9 = ee.ImageCollection(
    'LANDSAT/LC09/C02/T1_L2'
);

var landsatCombined = landsat8.merge(landsat9)
    .filterBounds(geometry)
    .filterDate(startDate, endDate)
    .filter(ee.Filter.inList('WRS_PATH', [114, 115]))
    .filter(ee.Filter.eq('WRS_ROW', 35))

    // Retain products containing surface temperature
    .filter(ee.Filter.eq('PROCESSING_LEVEL', 'L2SP'))

    .map(maskClouds)
    .map(calculateVariables)
    .map(addDate)
    .sort('system:time_start');


// =====================================================
// 6. Inspect the collection
// =====================================================

print('Number of images:', landsatCombined.size());

print('Acquisition dates:',
      landsatCombined.aggregate_array('date'));

print('Band names:',
      landsatCombined.aggregate_array('band_name'));


// =====================================================
// 7. Function to stack each variable
// =====================================================

var bandNames = landsatCombined
    .aggregate_array('band_name');

var createStack = function(variable) {

  var stack = landsatCombined
      .select(variable)
      .toBands()
      .rename(bandNames);

  return stack
      .unmask(noDataValue, false)
      .toInt16()
      .clip(geometry);
};

var stackedNDVI = createStack('NDVI');
var stackedEVI  = createStack('EVI');
var stackedMNDWI = createStack('MNDWI');
var stackedLST  = createStack('LST');


// =====================================================
// 8. Common export function
// =====================================================

var exportStack = function(image, variable) {

  var exportName = 'Landsat_' + variable +
      '_Stacked_Upo_2019_2025';

  Export.image.toDrive({
    image: image,
    description: exportName,
    folder: 'GEE_Exports_Raster',
    fileNamePrefix: exportName,
    region: geometry,
    crs: 'EPSG:32652',
    scale: 30,
    maxPixels: 1e13,
    fileFormat: 'GeoTIFF',
    formatOptions: {
      noData: noDataValue
    }
  });
};


// =====================================================
// 9. Export NDVI, EVI, LST, and MNDWI raster stacks
// =====================================================

exportStack(stackedNDVI, 'NDVI');
exportStack(stackedEVI, 'EVI');
exportStack(stackedLST, 'LST');
exportStack(stackedMNDWI, 'MNDWI');


// =====================================================
// 10. Visualization
// =====================================================

Map.centerObject(geometry, 12);

var example = ee.Image(landsatCombined.first());

Map.addLayer(
    example.select('NDVI').divide(10000).clip(geometry),
    {
      min: -0.2,
      max: 0.8,
      palette: ['blue', 'white', 'yellow', 'green']
    },
    'NDVI'
);

Map.addLayer(
    example.select('EVI').divide(10000).clip(geometry),
    {
      min: -0.2,
      max: 0.8,
      palette: ['blue', 'white', 'yellow', 'green']
    },
    'EVI'
);

Map.addLayer(
    example.select('MNDWI').divide(10000).clip(geometry),
    {
      min: -1,
      max: 1,
      palette: ['brown', 'white', 'blue']
    },
    'MNDWI'
);

Map.addLayer(
    example.select('LST').divide(100).clip(geometry),
    {
      min: 0,
      max: 35,
      palette: ['blue', 'cyan', 'yellow', 'orange', 'red']
    },
    'LST'
);

