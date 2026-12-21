/******************************************************************************
 * DAIRY CITY SITE SELECTION — Khartoum State (Google Earth Engine Code Editor)
 * GIS multi-criteria evaluation (11 criteria, AHP weights, constraints) on a
 * 250 m UTM grid. Same rules as dairy_core.py / the ArcGIS Pro toolbox.
 *
 * Paste into https://code.earthengine.google.com and press Run.
 * To use another study area replace `aoi` with your own geometry or asset.
 ******************************************************************************/

// ---------------------------------------------------------------- 0. study area
var aoi = ee.FeatureCollection('FAO/GAUL/2015/level1')
  .filter(ee.Filter.eq('ADM0_NAME', 'Sudan'))
  .filter(ee.Filter.eq('ADM1_NAME', 'Khartoum')).geometry();
var CRS = 'EPSG:32636', SCALE = 250;
var proj = ee.Projection(CRS).atScale(SCALE);
Map.centerObject(aoi, 8);

// ---------------------------------------------------------------- 1. AHP weights
// importance scores -> pairwise matrix a_ij = min(9, round(1 + 2(s_i - s_j))) for s_i >= s_j, a_ji = 1/a_ij
// -> principal eigenvector (CR = 0.013)
var W = {water: 0.1996, flood: 0.1996, market: 0.1282, road: 0.1282, heat: 0.0800, fodder: 0.0800,
         slope: 0.0497, landuse: 0.0497, soil: 0.0316, power: 0.0316, labour: 0.0218};

// ---------------------------------------------------------------- 2. inputs
var rr = function (img, red) {
  return img.reduceResolution({reducer: red || ee.Reducer.mean(), maxPixels: 1024}).reproject(proj);
};
var nas = ee.Image('NASA/NASADEM_HGT/001').select('elevation');
var dem = nas.reproject(proj);   // pyramid (mean) resampling keeps neighbourhood ops light
var slope = rr(ee.Terrain.slope(ee.Image('CGIAR/SRTM90_V4')).multiply(Math.PI / 180).tan().multiply(100));
var hand = rr(ee.Image('MERIT/Hydro/v1_0_1').select('hnd'));
var lc = ee.Image('COPERNICUS/Landcover/100m/Proba-V-C3/Global/2019');
var lulc = lc.select('discrete_classification').reproject(proj);
var urban = lc.select('urban-coverfraction').reproject(proj);
var ghsl = ee.Image(ee.ImageCollection('JRC/GHSL/P2023A/GHS_BUILT_S').filterDate('2020-01-01', '2020-12-31').first())
  .select('built_surface').divide(100).reproject(proj);
var water = ee.Image('JRC/GSW1_4/GlobalSurfaceWater').select('occurrence').unmask(0).reproject(proj);   // % occurrence
var modis = ee.ImageCollection('MODIS/061/MOD11A2').filterDate('2019-01-01', '2025-01-01').select('LST_Day_1km');
var lst = modis.mean().setDefaultProjection(modis.first().projection()).multiply(0.02).subtract(273.15)
  .resample('bilinear').reproject(proj);
var soil = ee.Image('OpenLandMap/SOL/SOL_TEXTURE-CLASS_USDA-TT_M/v02').select('b0').reproject(proj);
var roads = ee.FeatureCollection('projects/sat-io/open-datasets/GRIP4/Africa').filterBounds(aoi.buffer(20000))
  .filter(ee.Filter.inList('GP_RTP', [1, 2, 3, 4]));
var grid = ee.FeatureCollection('projects/sat-io/open-datasets/predictive-global-power-system/distribution-transmission-lines')
  .filterBounds(aoi.buffer(20000));

// ---------------------------------------------------------------- 3. factors
var dist = function (mask) {     // metres to the nearest true pixel (up to ~64 km)
  return mask.unmask(0).fastDistanceTransform(256).sqrt().multiply(SCALE).reproject(proj);
};
var waterAny = water.gte(50).or(lulc.eq(80)).or(lulc.eq(200));
var nile = waterAny.selfMask().connectedPixelCount(256, true).gte(160).unmask(0).reproject(proj);   // >= 10 km² water bodies
var distNile = dist(nile);
var nileLevel = dem.updateMask(nile).focalMin(30, 'square', 'pixels', 4).unmask(dem);  // approx. river surface
var han = dem.subtract(nileLevel).reproject(proj);
var built = urban.gte(30).or(ghsl.gte(20)).or(lulc.eq(50));
var core = built.selfMask().connectedPixelCount(512, true).gte(320).unmask(0).reproject(proj);        // >= 20 km² urban cores
var distCore = dist(core), distBuilt = dist(built);
var roadImg = ee.Image(0).byte().paint(roads, 1).reproject(proj);
var gridImg = ee.Image(0).byte().paint(grid, 1).reproject(proj);
var distRoad = dist(roadImg), distPower = dist(gridImg);
var km = ee.Projection(CRS).atScale(1000);       // focal statistics on a 1 km grid for speed
var fodder = lc.select('crops-coverfraction').reduceNeighborhood(ee.Reducer.mean(), ee.Kernel.circle(10000, 'meters'))
  .reproject(km).resample('bilinear').reproject(proj);
var labour = ee.ImageCollection('WorldPop/GP/100m/pop').filter(ee.Filter.eq('country', 'SDN'))
  .filter(ee.Filter.eq('year', 2020)).first().unmask(0)
  .reduceResolution({reducer: ee.Reducer.sum(), maxPixels: 256}).reproject(km)
  .reduceNeighborhood(ee.Reducer.sum(), ee.Kernel.circle(20000, 'meters')).reproject(km).resample('bilinear').reproject(proj);

// ---------------------------------------------------------------- 4. scores (1 - 5)
var byBreaks = function (img, breaks, scores) {          // breaks ascending
  var s = ee.Image(scores[0]);
  for (var i = 0; i < breaks.length; i++) s = s.where(img.gte(breaks[i]), scores[i + 1]);
  return s.reproject(proj);
};
var quint = function (img, higherBetter) {
  var p = img.reduceRegion({reducer: ee.Reducer.percentile([20, 40, 60, 80]), geometry: aoi, scale: 1000,
                            crs: CRS, maxPixels: 1e10, bestEffort: true});
  var v = p.values();
  var s = ee.Image(1).where(img.gte(ee.Number(v.get(0))), 2).where(img.gte(ee.Number(v.get(1))), 3)
    .where(img.gte(ee.Number(v.get(2))), 4).where(img.gte(ee.Number(v.get(3))), 5);
  return higherBetter ? s : ee.Image(6).subtract(s);
};
var S = {
  water: byBreaks(distNile.divide(1000), [1, 5, 10, 20, 35], [1, 5, 4, 3, 2, 1]),
  flood: byBreaks(han.where(distNile.gt(15000), 99), [4, 8, 12, 20], [1, 2, 3, 4, 5])
           .min(byBreaks(hand, [1, 2, 4], [1, 3, 4, 5])),
  market: byBreaks(distCore.divide(1000), [3, 10, 25, 40, 60], [1, 3, 5, 4, 2, 1]),
  road: byBreaks(distRoad.divide(1000), [1, 3, 6, 12], [5, 4, 3, 2, 1]),
  heat: quint(lst, false),
  fodder: quint(fodder, true),
  slope: byBreaks(slope, [1, 2, 4, 8], [5, 4, 3, 2, 1]),
  landuse: lulc.remap([20, 30, 40, 50, 60, 80, 90, 100, 200], [4, 5, 2, 1, 5, 1, 1, 4, 1], 1),
  soil: soil.remap([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12], [2, 2, 3, 4, 3, 5, 5, 4, 4, 3, 2, 1], 3),
  power: byBreaks(distPower.divide(1000), [2, 5, 10, 20], [5, 4, 3, 2, 1]),
  labour: quint(labour, true)
};

// ---------------------------------------------------------------- 5. constraints
var forest = lulc.gte(111).and(lulc.lte(126));
var constraint = built.or(waterAny).or(lulc.eq(90)).or(distNile.lt(1000))
  .or(han.lt(4).and(distNile.lt(15000))).or(hand.lt(1)).or(slope.gt(8))
  .or(distCore.lt(3000)).or(distBuilt.lt(1000)).or(forest);
var buildable = constraint.not().clip(aoi);

// ---------------------------------------------------------------- 6. weighted linear combination
var index = ee.Image(0);
Object.keys(W).forEach(function (k) { index = index.add(S[k].multiply(W[k])); });
index = index.reproject(proj).clip(aoi).rename('suitability_index');
// class breaks from the Python run (natural breaks of buildable cells)
var cls = ee.Image(1).where(index.gte(2.456), 2).where(index.gte(2.809), 3).where(index.gte(3.193), 4)
  .where(index.gte(3.711), 5).where(buildable.not(), 1).clip(aoi).rename('suitability_class');

// ---------------------------------------------------------------- 7. display
var pal = ['d9d9d9', 'fee08b', 'fdae61', 'a6d96a', '1a9641'];
Map.addLayer(index.updateMask(buildable), {min: 2, max: 4.6, palette: ['d7191c', 'fdae61', 'ffffbf', 'a6d96a', '1a9641']},
             'Suitability index (buildable)', false);
Map.addLayer(cls, {min: 1, max: 5, palette: pal}, 'Suitability class');
Map.addLayer(ee.Image().paint(roads, 0, 1), {palette: '555555'}, 'Main roads');
var site = ee.Geometry.Rectangle([430250, 1681250, 435250, 1685250], ee.Projection(CRS), false);
Map.addLayer(ee.Image().paint(ee.FeatureCollection([ee.Feature(site)]), 0, 3), {palette: 'd7301f'}, 'Selected Dairy City core');

var area = ee.Image.pixelArea().divide(1e6).addBands(cls).reduceRegion({
  reducer: ee.Reducer.sum().group(1, 'class'), geometry: aoi, scale: SCALE, crs: CRS, maxPixels: 1e10});
print('Suitability class areas (km²)', area);
print('AHP weights', W);

// ---------------------------------------------------------------- 8. exports
Export.image.toDrive({image: index.addBands(cls.toFloat()), description: 'DairyCity_Khartoum_suitability',
                      region: aoi, crs: CRS, scale: SCALE, maxPixels: 1e10});
var scores = ee.Image.cat(Object.keys(S).map(function (k) { return S[k].rename('score_' + k); })).toByte().clip(aoi);
Export.image.toDrive({image: scores, description: 'DairyCity_Khartoum_scores', region: aoi, crs: CRS,
                      scale: SCALE, maxPixels: 1e10});
