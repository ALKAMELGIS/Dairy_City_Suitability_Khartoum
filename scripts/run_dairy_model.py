# -*- coding: utf-8 -*-
"""
run_dairy_model.py - runs the Dairy City model on rasters/vectors downloaded from Earth Engine.

Usage:  python run_dairy_model.py <raw_folder> <output_folder>

<raw_folder> holds the 250 m grids (dem, slope, hand, water, lst, lulc, crop, built, ghsl, soil, pop, ntl)
and the vectors (state, localities, roads, grid .geojson) plus era5_wind_monthly.json, exactly as produced by
gee_download.py or the toolbox.
"""
import json
import math
import os
import sys

import numpy as np
import rasterio
from rasterio import features
from shapely.geometry import shape, mapping, LineString, Point, Polygon, box
from shapely.ops import transform as shp_transform
from pyproj import Transformer

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dairy_core as dc

CITIES = {"Khartoum": (32.5599, 15.5007), "Omdurman": (32.4777, 15.6445), "Khartoum Bahri": (32.5333, 15.6333)}


def main(raw, out):
    os.makedirs(out, exist_ok=True)
    ref = rasterio.open(os.path.join(raw, "dem.tif"))
    T, crs, shp = ref.transform, ref.crs, ref.shape
    cell = T.a
    to_utm = Transformer.from_crs(4326, crs.to_epsg(), always_xy=True).transform

    def rd(name, scale=1.0, nod=None):
        a = rasterio.open(os.path.join(raw, name + ".tif")).read(1).astype("float64")
        if nod is not None:
            a[np.isin(a, nod)] = np.nan
        return a * scale

    L = {"dem": rd("dem", 1, [-32768, -9999]), "slope_pct": rd("slope", 0.1, [255]),
         "hand_m": rd("hand", 0.1, [-32768, -9999]), "water_pct": np.nan_to_num(rd("water", 1, [255])),
         "lst_c": rd("lst", 0.1, [-32768, -9999]), "lulc": np.nan_to_num(rd("lulc", 1, [255, 0])),
         "crop_pct": np.nan_to_num(rd("crop", 1, [255])), "built_pct": np.nan_to_num(rd("built", 1, [255])),
         "ghsl_pct": np.nan_to_num(rd("ghsl", 1, [255])), "soil": np.nan_to_num(rd("soil", 1, [255, 0]), nan=7),
         "pop": np.nan_to_num(rd("pop", 1, [-32768, -9999])), "ntl": np.nan_to_num(rd("ntl", 0.1, [-32768, -9999])),
         "tree_pct": np.nan_to_num(rd("tree", 1, [255]))}
    L["slope_pct"] = np.nan_to_num(L["slope_pct"], nan=0)
    L["hand_m"] = np.nan_to_num(L["hand_m"], nan=50)

    def load(name):
        g = json.load(open(os.path.join(raw, name + ".geojson")))
        return [(shp_transform(to_utm, shape(f["geometry"])), f["properties"]) for f in g["features"]]

    state = load("state")
    state_geom = state[0][0]
    roads = [(g, int(p.get("t", 4))) for g, p in load("roads")]
    grid = [g for g, _ in load("grid")]
    locs = load("localities")
    raster = lambda geoms: features.rasterize([(g, 1) for g in geoms], out_shape=shp, transform=T,
                                              all_touched=True).astype(bool)
    state_mask = features.rasterize([(state_geom, 1)], out_shape=shp, transform=T).astype(bool)
    roads_mask = raster([g for g, t in roads])
    grid_mask = raster(grid)
    L["lst_c"] = np.where(np.isfinite(L["lst_c"]), L["lst_c"], np.nanmean(L["lst_c"]))

    def rasterize_lines(coord_lists):
        geoms = [LineString(c) for c in coord_lists if len(c) >= 2]
        return raster(geoms) if geoms else np.zeros(shp, bool)

    lines = []
    for g, t in roads:
        for part in (g.geoms if g.geom_type.startswith("Multi") else [g]):
            if part.geom_type in ("LineString", "LinearRing"):
                lines.append((list(part.coords), t))
    cities_xy = {k: to_utm(*v) for k, v in CITIES.items()}
    wind = json.load(open(os.path.join(raw, "era5_wind_monthly.json")))
    res, grids, vec = dc.run_pipeline(L, cell, T.c, T.f, lines, grid_mask, state_mask, wind, cities_xy,
                                      rasterize_lines=rasterize_lines)
    res["epsg"] = crs.to_epsg()
    res["state_poly_km2"] = state_geom.area / 1e6
    site = Polygon(vec["site"])
    nearest_loc = min(locs, key=lambda g: g[0].distance(site))
    res["eia"]["locality"] = nearest_loc[1].get("name")
    for g, pp in locs:
        if g.intersects(site.centroid):
            res["eia"]["locality"] = pp.get("name")
    # ---- save everything
    np.savez_compressed(os.path.join(out, "grids.npz"), **grids)
    vec = dict(vec, site=mapping(site), access=mapping(LineString(vec["access"])),
               routes=[dict({k: v for k, v in r.items() if k != "coords"}, geometry=mapping(LineString(r["coords"])))
                       for r in vec["routes"]])
    json.dump(vec, open(os.path.join(out, "vectors.json"), "w"), default=float)
    json.dump(res, open(os.path.join(out, "results.json"), "w"), indent=1, default=float)
    return res


if __name__ == "__main__":
    r = main(sys.argv[1], sys.argv[2])
    print(json.dumps({k: r[k] for k in ["cr", "class_km2", "buildable_km2", "site", "routes", "eia"]}, indent=1,
                     default=float))
