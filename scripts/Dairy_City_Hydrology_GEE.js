/******************************************************************************
 * DAIRY CITY — hydrological screening of the selected core (Google Earth Engine)
 * Revision R1, Sustainable Geosciences (SUSGEO-D-26-00169).
 * Reproduces Section 4.3 / 5.3 / 5.4 and Table 5 of the revised manuscript:
 *   1. MERIT Hydro upstream area and HAND over the core (90 m)
 *   2. JRC Global Surface Water: any water ever seen in the core, and in Jul–Oct 2020
 *   3. CHIRPS daily rainfall 1981–2024: annual totals, annual maximum daily rainfall
 *   4. Gumbel (method of moments) return levels of the annual maximum
 *   5. Exports: CSV of the annual series, GeoTIFF of upa/hnd, khor channels as vectors
 * Paste into https://code.earthengine.google.com and press Run.
 ******************************************************************************/
var CRS = 'EPSG:32636';
// selected 5 x 4 km core (UTM 36N) and the wider window used for the drainage map
var core = ee.Geometry.Rectangle([430250, 1681250, 435250, 1685250], CRS, false);
var win  = ee.Geometry.Rectangle([427250, 1678250, 438250, 1688250], CRS, false);
Map.centerObject(core, 12);
Map.addLayer(core, {color: 'c2410c'}, 'Selected core');

// ---------------------------------------------------------------- 1. MERIT Hydro
var merit = ee.Image('MERIT/Hydro/v1_0_1');
var upa = merit.select('upa');          // upstream drainage area, km²
var hnd = merit.select('hnd');          // height above nearest drainage, m
var st = upa.addBands(hnd).reduceRegion({reducer: ee.Reducer.max().combine(ee.Reducer.median(), null, true),
  geometry: core, scale: 90, maxPixels: 1e9});
print('Core: max upstream area (km²) and median HAND (m)', st);
var chan = upa.gte(1).selfMask();       // khor channels, upstream area >= 1 km²
var chanHa = chan.multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(), geometry: core,
  scale: 90, maxPixels: 1e9});
print('Channel cells with upa >= 1 km² inside the core (m²)', chanHa);
var hand1 = hnd.lt(1).selfMask().multiply(ee.Image.pixelArea()).reduceRegion({reducer: ee.Reducer.sum(),
  geometry: core, scale: 90, maxPixels: 1e9});
print('HAND < 1 m inside the core (m²)', hand1);
Map.addLayer(upa.clip(win), {min: 0, max: 5, palette: ['ffffff', '7fb0d8', '174f86']}, 'MERIT upa (km²)');
Map.addLayer(chan.clip(win), {palette: ['174f86']}, 'Khor channels (upa >= 1 km²)');

// ---------------------------------------------------------------- 2. JRC Global Surface Water
var gsw = ee.Image('JRC/GSW1_4/GlobalSurfaceWater');
var everWater = gsw.select('max_extent').reduceRegion({reducer: ee.Reducer.max(), geometry: core, scale: 30, maxPixels: 1e9});
print('JRC max_extent inside the core (1 = water seen at least once, 1984–2021)', everWater);
var m2020 = ee.ImageCollection('JRC/GSW1_4/MonthlyHistory').filterDate('2020-07-01', '2020-11-01')
  .map(function (i) { return i.eq(2); }).max();
print('JRC water inside the core, Jul–Oct 2020 flood season', m2020.reduceRegion({reducer: ee.Reducer.max(),
  geometry: core, scale: 30, maxPixels: 1e9}));

// ---------------------------------------------------------------- 3. CHIRPS daily rainfall
var chirps = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY').select('precipitation');
var years = ee.List.sequence(1981, 2024);
var annual = ee.FeatureCollection(years.map(function (y) {
  var c = chirps.filter(ee.Filter.calendarRange(y, y, 'year'));
  var tot = c.sum().reduceRegion({reducer: ee.Reducer.mean(), geometry: core, scale: 5566}).get('precipitation');
  var mx = c.map(function (i) {   // core-mean daily rainfall, then the annual maximum
    return i.set('m', i.reduceRegion({reducer: ee.Reducer.mean(), geometry: core, scale: 5566}).get('precipitation'));
  }).aggregate_max('m');
  return ee.Feature(null, {year: y, annual_total_mm: tot, annual_max_daily_mm: mx});
}));
print('CHIRPS annual series over the core', annual);

// ---------------------------------------------------------------- 4. Gumbel return levels (method of moments)
var mean = ee.Number(annual.aggregate_mean('annual_max_daily_mm'));
var sd = ee.Number(annual.aggregate_total_sd('annual_max_daily_mm'));
var alpha = sd.multiply(Math.sqrt(6) / Math.PI);
var u = mean.subtract(alpha.multiply(0.5772));
var rl = ee.Dictionary.fromLists(['2', '10', '25', '50', '100'], [2, 10, 25, 50, 100].map(function (T) {
  return u.subtract(alpha.multiply(Math.log(-Math.log(1 - 1 / T))));
}));
print('Gumbel return levels of the annual maximum daily rainfall (mm)', rl);
// Expected: 2-yr 12.4, 10-yr 20.3, 25-yr 24.3, 50-yr 27.2, 100-yr 30.1 mm

// ---------------------------------------------------------------- 5. exports
Export.table.toDrive({collection: annual, description: 'DairyCity_CHIRPS_core_annual', fileFormat: 'CSV'});
Export.image.toDrive({image: upa.addBands(hnd).clip(win).toFloat(), description: 'DairyCity_MERIT_upa_hnd_core',
  region: win, crs: CRS, scale: 90, maxPixels: 1e9});
Export.table.toDrive({collection: chan.toInt().reduceToVectors({geometry: win, scale: 90, crs: CRS,
  geometryType: 'polygon', maxPixels: 1e9}), description: 'DairyCity_khor_channels_core', fileFormat: 'SHP'});
