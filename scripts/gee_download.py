# -*- coding: utf-8 -*-
"""
gee_download.py - downloads every Dairy City input from Google Earth Engine for any study area.

Python:  python gee_download.py <boundary.geojson | "GAUL:Sudan:Khartoum"> <out_folder> <ee_project> [cell_m]

Writes 250 m GeoTIFFs on a UTM grid (dem, slope, hand, water, lst, lulc, crop, built, tree, ghsl, soil, sand, pop, ntl),
the vectors (state, localities, roads, grid .geojson) and era5_wind_monthly.json - exactly the inputs read by
run_dairy_model.py and by the ArcGIS Pro toolbox.
"""
import json
import math
import os
import sys
import time

BANDS = ["dem", "slope", "hand", "water", "lst", "lulc", "crop", "built", "tree", "ghsl", "soil", "sand", "pop", "ntl"]


def utm_epsg(lon, lat):
    return (32600 if lat >= 0 else 32700) + int((lon + 180) // 6) + 1


def recipes(ee, epsg, cell):
    P = {"crs": "EPSG:%d" % epsg, "scale": cell}
    rr = lambda img, red=None: img.reduceResolution(reducer=red or ee.Reducer.mean(), maxPixels=1024).reproject(**P)
    nas = ee.Image("NASA/NASADEM_HGT/001").select("elevation")
    s90 = ee.Image("CGIAR/SRTM90_V4").select("elevation")
    lc = ee.Image("COPERNICUS/Landcover/100m/Proba-V-C3/Global/2019")
    I16 = lambda i, s=1: i.multiply(s).round().unmask(-9999).toInt16()
    U8 = lambda i, s=1: i.multiply(s).round().clamp(0, 254).unmask(255).toUint8()
    modis = ee.ImageCollection("MODIS/061/MOD11A2").filterDate("2019-01-01", "2025-01-01").select("LST_Day_1km")
    lst = modis.mean().setDefaultProjection(modis.first().projection()).multiply(0.02).subtract(273.15).resample("bilinear")
    pop = (ee.ImageCollection("WorldPop/GP/100m/pop").filter(ee.Filter.eq("year", 2020)).mosaic()
           .setDefaultProjection(ee.ImageCollection("WorldPop/GP/100m/pop").first().projection()).unmask(0))
    return {
        "dem": I16(rr(nas)),
        "slope": U8(rr(ee.Terrain.slope(s90).multiply(math.pi / 180).tan().multiply(100)), 10),
        "hand": I16(rr(ee.Image("MERIT/Hydro/v1_0_1").select("hnd")), 10),
        "water": U8(rr(ee.Image("JRC/GSW1_4/GlobalSurfaceWater").select("occurrence").unmask(0).gte(50).multiply(100))),
        "lst": I16(lst, 10),
        "lulc": U8(rr(lc.select("discrete_classification"), ee.Reducer.mode())),
        "crop": U8(rr(lc.select("crops-coverfraction"))),
        "built": U8(rr(lc.select("urban-coverfraction"))),
        "tree": U8(rr(lc.select("tree-coverfraction"))),
        "ghsl": U8(rr(ee.Image(ee.ImageCollection("JRC/GHSL/P2023A/GHS_BUILT_S").filterDate("2020-01-01", "2020-12-31")
                                 .first()).select("built_surface").divide(100))),
        "soil": U8(ee.Image("OpenLandMap/SOL/SOL_TEXTURE-CLASS_USDA-TT_M/v02").select("b0")),
        "sand": U8(ee.Image("OpenLandMap/SOL/SOL_SAND-WFRACTION_USDA-3A1A1A_M/v02").select("b0")),
        "pop": I16(rr(pop, ee.Reducer.sum())),
        "ntl": I16(ee.ImageCollection("NOAA/VIIRS/DNB/ANNUAL_V22").filterDate("2022-01-01", "2023-01-01").first()
                   .select("average_masked").unmask(0).resample("bilinear"), 10),
    }


def grid_from_bounds(xmin, ymin, xmax, ymax, cell, buf=5000):
    x0 = math.floor((xmin - buf) / cell) * cell
    y1 = math.ceil((ymax + buf) / cell) * cell
    w = int(math.ceil((xmax + buf - x0) / cell))
    h = int(math.ceil((y1 - (ymin - buf)) / cell))
    return x0, y1, w, h


def download_image(ee, img, epsg, x0, y1, w, h, cell, path, log=print):
    import requests
    url = img.getDownloadURL({"crs": "EPSG:%d" % epsg, "crs_transform": [cell, 0, x0, 0, -cell, y1],
                              "dimensions": "%dx%d" % (w, h), "format": "GEO_TIFF"})
    for a in range(4):
        try:
            r = requests.get(url, timeout=600)
            if r.status_code == 200:
                open(path, "wb").write(r.content)
                return path
            raise RuntimeError(r.text[:300])
        except Exception as e:
            if a == 3:
                raise
            log("retry %s: %s" % (os.path.basename(path), str(e)[:150]))
            time.sleep(5 * (a + 1))


def download_all(ee, aoi_geojson, out, cell=250, log=print, epsg=None, grid=None):
    """aoi_geojson: GeoJSON geometry (EPSG:4326) of the study area.
    epsg/grid (x0, y1, w, h) may be supplied by the caller (ArcGIS toolbox); otherwise pyproj computes them."""
    os.makedirs(out, exist_ok=True)
    geom = ee.Geometry(aoi_geojson)
    if grid is None:
        from pyproj import Transformer
        b = geom.bounds().coordinates().getInfo()[0]
        lons = [p[0] for p in b]
        lats = [p[1] for p in b]
        epsg = epsg or utm_epsg(sum(lons) / len(lons), sum(lats) / len(lats))
        t = Transformer.from_crs(4326, epsg, always_xy=True)
        xs, ys = zip(*[t.transform(x, y) for x in (min(lons), max(lons)) for y in (min(lats), max(lats))])
        x0, y1, w, h = grid_from_bounds(min(xs), min(ys), max(xs), max(ys), cell)
    else:
        x0, y1, w, h = grid
    log("grid EPSG:%d  %d x %d cells of %g m" % (epsg, w, h, cell))
    R = recipes(ee, epsg, cell)
    for k in BANDS:
        log("downloading %s" % k)
        if w * h > 25e6 / (1 if k in ("lulc", "crop", "built", "tree", "ghsl", "soil", "sand", "water", "slope") else 2):
            raise RuntimeError("Grid too large for one request (%d x %d); increase the cell size." % (w, h))
        download_image(ee, R[k], epsg, x0, y1, w, h, cell, os.path.join(out, k + ".tif"), log)
    box = geom.buffer(20000).bounds()
    strip = lambda fc: {"type": "FeatureCollection",
                        "features": [{"type": "Feature", "geometry": f["geometry"], "properties": f["properties"]}
                                     for f in fc["features"]]}
    roads = (ee.FeatureCollection("projects/sat-io/open-datasets/GRIP4/Africa").filterBounds(box)
             .filter(ee.Filter.inList("GP_RTP", [1, 2, 3, 4]))
             .map(lambda f: ee.Feature(f.geometry().simplify(30), {"t": f.get("GP_RTP"), "s": f.get("GP_RSE")})))
    grid = (ee.FeatureCollection("projects/sat-io/open-datasets/predictive-global-power-system/distribution-transmission-lines")
            .filterBounds(box).map(lambda f: ee.Feature(f.geometry().simplify(50), {})))
    state = ee.FeatureCollection([ee.Feature(geom, {"name": "Study area"})])
    locs = (ee.FeatureCollection("FAO/GAUL/2015/level2").filterBounds(geom)
            .map(lambda f: ee.Feature(f.geometry().simplify(100), {"name": f.get("ADM2_NAME")})))
    for name, fc in [("roads", roads), ("grid", grid), ("state", state), ("localities", locs)]:
        log("downloading %s" % name)
        json.dump(strip(fc.getInfo()), open(os.path.join(out, name + ".geojson"), "w"))
    col = ee.ImageCollection("ECMWF/ERA5_LAND/MONTHLY_AGGR").filterDate("2015-01-01", "2025-01-01") \
        .select(["u_component_of_wind_10m", "v_component_of_wind_10m"])
    ser = col.map(lambda i: ee.Feature(None, i.reduceRegion(ee.Reducer.mean(), geom, 11132, maxPixels=1e9))
                  .set("t", i.date().format("YYYY-MM"))).getInfo()
    json.dump([[f["properties"]["t"], round(f["properties"]["u_component_of_wind_10m"], 3),
                round(f["properties"]["v_component_of_wind_10m"], 3)] for f in ser["features"]],
              open(os.path.join(out, "era5_wind_monthly.json"), "w"))
    return epsg


if __name__ == "__main__":
    import ee
    src, out, project = sys.argv[1:4]
    cell = float(sys.argv[4]) if len(sys.argv) > 4 else 250
    ee.Initialize(project=project)
    if src.startswith("GAUL:"):
        _, country, state = src.split(":")
        g = (ee.FeatureCollection("FAO/GAUL/2015/level1").filter(ee.Filter.eq("ADM0_NAME", country))
             .filter(ee.Filter.eq("ADM1_NAME", state)).geometry().getInfo())
    else:
        gj = json.load(open(src))
        g = gj["features"][0]["geometry"] if "features" in gj else gj
    download_all(ee, g, out, cell)
    print("done")
