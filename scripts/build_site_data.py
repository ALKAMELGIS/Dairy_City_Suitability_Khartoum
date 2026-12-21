"""Build the data behind the web site from the model run.

Inputs (paths given on the command line, defaults are the model output folders):
  RUN  : folder with grids.npz, results.json, vectors.json, hydro.json  (model run)
  GDB  : GeoPackage with the vector layers (EPSG:32636)
  RAS  : folder with the GeoTIFF rasters of the GIS database
Outputs (inside the repository):
  data/dairy.json          hexagons, sites, KPIs, AHP, wind, rainfall, demand
  data/layers/*.png        rasters reprojected to Web Mercator, with layers.json
  data/layers/*.geojson    simplified vector layers in WGS 84
  data/geojson/*.geojson   full-precision vector layers for download
  data/csv/*.csv           tables

python scripts/build_site_data.py RUN GDB RAS
"""
import json, os, sys, math
import numpy as np
import geopandas as gpd
import rasterio
from rasterio.warp import reproject, Resampling, calculate_default_transform
from rasterio.transform import from_origin
from shapely.geometry import Polygon, Point, LineString, mapping
from shapely.ops import nearest_points
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RUN = sys.argv[1] if len(sys.argv) > 1 else "runR"
GPK = sys.argv[2] if len(sys.argv) > 2 else "outR/GIS_Database/Vector/Dairy_City_Khartoum.gpkg"
RAS = sys.argv[3] if len(sys.argv) > 3 else "outR/GIS_Database/Rasters"
OUT = os.path.join(ROOT, "data")
LAY = os.path.join(OUT, "layers")
for d in (LAY, os.path.join(OUT, "geojson"), os.path.join(OUT, "csv")):
    os.makedirs(d, exist_ok=True)

G = np.load(os.path.join(RUN, "grids.npz"))
R = json.load(open(os.path.join(RUN, "results.json")))
V = json.load(open(os.path.join(RUN, "vectors.json")))
HY = json.load(open(os.path.join(RUN, "hydro.json")))
X0, Y1, CELL = 346500.0, 1847250.0, 250.0
NR, NC = G["state"].shape
TR = from_origin(X0, Y1, CELL, CELL)
UTM = "EPSG:32636"
KEYS = R["keys"]
W = R["weights"]
BR = R["breaks"]
POPS = R["params"]["pop_scale"]


def r4(v):
    return round(float(v), 4)


def lyr(name):
    return gpd.read_file(GPK, layer=name).to_crs(4326)


# ---------------------------------------------------------------- vectors
def cw(geom):
    """d3-geo expects clockwise exterior rings (spherical winding), the reverse of RFC 7946."""
    from shapely.geometry.polygon import orient
    from shapely.geometry import MultiPolygon
    if geom is None or geom.is_empty:
        return geom
    if geom.geom_type == "Polygon":
        return orient(geom, sign=-1.0)
    if geom.geom_type == "MultiPolygon":
        return MultiPolygon([orient(g, sign=-1.0) for g in geom.geoms])
    return geom


def save(gdf, name, tol=None, keep=None, full=True):
    g = gdf.copy()
    if keep is not None:
        g = g[keep + ["geometry"]]
    if full:
        g.to_file(os.path.join(OUT, "geojson", name + ".geojson"), driver="GeoJSON")
    if tol:
        g["geometry"] = g.geometry.simplify(tol, preserve_topology=True)
    g = g[~g.geometry.is_empty]
    g["geometry"] = g.geometry.apply(cw)
    js = json.loads(g.to_json(drop_id=True))

    def rnd(o):
        if isinstance(o, float):
            return round(o, 5)
        if isinstance(o, list):
            return [rnd(x) for x in o]
        if isinstance(o, dict):
            return {k: rnd(v) for k, v in o.items()}
        return o
    js = rnd(js)
    json.dump(js, open(os.path.join(LAY, name + ".geojson"), "w"), separators=(",", ":"))
    return len(g)


state = lyr("Study_Area")
loc = state.geometry.iloc[0]
locs = lyr("Localities")
nile = lyr("Nile_Water")
roads = lyr("Main_Roads")
power = lyr("Power_Lines")
cities = lyr("Cities")
cand = lyr("Candidate_Sites")
core = lyr("Dairy_City_Site")
zones = lyr("Master_Plan_Zones")
piv = lyr("Fodder_Pivots")
iroads = lyr("Internal_Roads")
access = lyr("Access_Road")
gate = lyr("Main_Gate")
routes = lyr("Distribution_Routes")
corr = lyr("Drainage_Corridors")
khor = lyr("Khor_Channels")
drain = lyr("Drainage_Network_State")

# Nile link: shortest line from the core edge to the White Nile (UTM, then WGS 84)
core_u = gpd.read_file(GPK, layer="Dairy_City_Site").geometry.iloc[0]
nile_pt = Point(438875, 1679875)
a, b = nearest_points(core_u.boundary, nile_pt)
link_u = LineString([a, b])
link = gpd.GeoDataFrame({"name": ["Shortest link to the White Nile"], "length_km": [round(link_u.length / 1000, 1)]},
                        geometry=[link_u], crs=UTM).to_crs(4326)

roads["class"] = roads["road_class"].str.lower()
drain["cls"] = drain["upstream_km2"].apply(lambda v: 4 if v > 2000 else 3 if v > 500 else 2 if v > 100 else 1)
VEC = [  # id, gdf, simplify tol (deg), keep, group, style, en, ar
    ("localities", locs, 0.002, ["name"], "admin", {"t": "line", "c": "#8a95a0", "w": 1, "dash": "4 3"}, "Locality boundaries", "حدود المحليات"),
    ("cities", cities, None, ["city"], "admin", {"t": "point", "c": "#16212b"}, "City centres", "مراكز المدن"),
    ("nile", nile, 0.0007, ["name"], "water", {"t": "poly", "c": "#3d8bd9", "o": 0.75}, "Nile system (JRC)", "منظومة النيل (JRC)"),
    ("drainage", drain, 0.001, ["upstream_km2", "class", "length_km", "cls"], "water", {"t": "line", "c": "#2f7fc1", "w": {"1": 0.7, "2": 1.2, "3": 1.9, "4": 2.8}, "wk": "cls"}, "Drainage network ≥ 25 km² (D8)", "شبكة التصريف ≥ 25 كم² (D8)"),
    ("khor", khor, None, ["name"], "water", {"t": "line", "c": "#1565c0", "w": 1.6}, "Khor channels in the core (MERIT)", "مجاري الخيران داخل النواة (MERIT)"),
    ("corridors", corr, None, ["name", "area_ha"], "water", {"t": "poly", "c": "#64b5f6", "o": 0.55}, "Drainage corridors, 60 m", "ممرات التصريف بعرض 60 م"),
    ("nilelink", link, None, ["name", "length_km"], "water", {"t": "line", "c": "#0b5394", "w": 2, "dash": "6 4"}, "Shortest link to the White Nile", "أقصر وصلة إلى النيل الأبيض"),
    ("roads", roads[roads["class"].isin(["primary", "secondary"])], 0.0008, ["class", "surface"], "infra", {"t": "line", "c": "#c8892a", "w": {"primary": 1.6, "secondary": 0.9}, "wk": "class"}, "Primary and secondary roads (GRIP)", "الطرق الرئيسية والثانوية (GRIP)"),
    ("power", power, 0.0008, ["type"], "infra", {"t": "line", "c": "#7b5ea7", "w": 0.9, "dash": "3 3"}, "Power lines (OSM)", "خطوط الكهرباء (OSM)"),
    ("routes", routes, 0.0005, ["city", "length_km", "time_min"], "infra", {"t": "line", "c": "#D55E00", "w": 2.4}, "Distribution routes to the three cities", "مسارات التوزيع إلى المدن الثلاث"),
    ("access", access, None, ["name", "length_km"], "infra", {"t": "line", "c": "#16212b", "w": 2}, "Access road to the main gate", "طريق الوصول إلى البوابة الرئيسية"),
    ("candidates", cand, 0.0005, ["region_id", "rank", "area_km2", "mean_index", "travel_min_market"], "model", {"t": "poly", "c": "#f6a623", "o": 0.25, "line": 1.2}, "Candidate regions (13)", "المناطق المرشحة (13)"),
    ("core", core, None, ["name", "area_ha", "mean_index", "locality"], "model", {"t": "poly", "c": "#e0301e", "o": 0.06, "line": 2.2}, "Selected 5 × 4 km core", "النواة المختارة 5 × 4 كم"),
    ("zones", zones, None, ["zone", "name", "phase", "color", "area_ha"], "model", {"t": "poly", "c": "#8e7cc3", "o": 0.85, "ck": "color"}, "Master-plan zones", "استعمالات المخطط العام"),
    ("pivots", piv, 0.0002, ["location", "area_ha", "dist_site_km"], "model", {"t": "poly", "c": "#6aa84f", "o": 0.6}, "Fodder pivots (40)", "محاور الأعلاف (40)"),
    ("iroads", iroads, None, ["name", "type", "length_km"], "model", {"t": "line", "c": "#4d5257", "w": 1.4}, "Internal roads", "الطرق الداخلية"),
]
cat_vec = []
for vid, g, tol, keep, grp, sty, en, ar in VEC:
    n = save(g, vid, tol, keep)
    cat_vec.append({"id": vid, "src": "layers/" + vid + ".geojson", "g": grp, "s": sty, "en": en, "ar": ar, "n": int(n)})
save(state, "state", 0.0015, ["state", "area_km2"])
save(gate, "gate", None, ["name"])

# ---------------------------------------------------------------- rasters to Web Mercator PNG
def warp(arr, nodata=np.nan, resamp=Resampling.nearest):
    src = arr.astype("float32")
    dst_tr, w, h = calculate_default_transform(UTM, "EPSG:3857", NC, NR, X0, Y1 - NR * CELL, X0 + NC * CELL, Y1, resolution=250)
    dst = np.full((h, w), np.nan, "float32")
    reproject(src, dst, src_transform=TR, src_crs=UTM, dst_transform=dst_tr, dst_crs="EPSG:3857",
              resampling=resamp, src_nodata=nodata, dst_nodata=np.nan)
    x0, y1 = dst_tr.c, dst_tr.f
    x1, y0 = x0 + w * dst_tr.a, y1 + h * dst_tr.e
    from pyproj import Transformer
    t = Transformer.from_crs("EPSG:3857", 4326, always_xy=True)
    lo0, la0 = t.transform(x0, y0)
    lo1, la1 = t.transform(x1, y1)
    return dst, [r4(lo0), r4(la0), r4(lo1), r4(la1)]


def hexrgb(h):
    h = h.lstrip("#")
    return [int(h[i:i + 2], 16) for i in (0, 2, 4)]


def ramp_img(a, stops, vmin, vmax, log=False):
    v = a.copy()
    if log:
        v = np.log10(np.clip(v, 1e-6, None))
        vmin, vmax = math.log10(vmin), math.log10(vmax)
    t = np.nan_to_num(np.clip((v - vmin) / (vmax - vmin), 0, 1))
    cols = np.array([hexrgb(s) for s in stops], float)
    pos = np.linspace(0, 1, len(stops))
    rgb = np.stack([np.interp(t, pos, cols[:, i]) for i in range(3)], -1)
    al = np.where(np.isnan(a), 0, 255)
    return np.dstack([rgb, al]).astype("uint8")


def cls_img(a, cmap):
    out = np.zeros(a.shape + (4,), "uint8")
    for k, c in cmap.items():
        m = a == k
        out[m, :3] = hexrgb(c)
        out[m, 3] = 255
    return out


SUITC = ["#e0301e", "#f39021", "#f6c500", "#8cc43f", "#2e9d3a"]
S = G["state"]
cat_ras = []


def add_raster(rid, arr, en, ar, grp, kind, **kw):
    a = np.where(S, arr, np.nan).astype("float32")
    if kw.get("mask") is not None:
        a = np.where(kw["mask"], a, np.nan)
    dst, b = warp(a)
    if kind == "c":
        img = ramp_img(dst, kw["stops"], kw["vmin"], kw["vmax"], kw.get("log", False))
    else:
        img = cls_img(dst, {k: c["c"] for k, c in kw["cls"].items()})
    Image.fromarray(img, "RGBA").save(os.path.join(LAY, rid + ".png"), optimize=True)
    e = {"id": rid, "en": en, "ar": ar, "g": grp, "src": "layers/" + rid + ".png", "b": b, "kind": kind}
    if kind == "c":
        e.update({"stops": kw["stops"], "lab": kw["lab"]})
    else:
        e["cls"] = [dict(c, k=int(k)) for k, c in kw["cls"].items()]
    for k in ("w", "d", "code"):
        if k in kw:
            e[k] = kw[k]
    cat_ras.append(e)


SC5 = {1: {"c": SUITC[0], "en": "1 poor", "ar": "1 ضعيف"}, 2: {"c": SUITC[1], "en": "2", "ar": "2"}, 3: {"c": SUITC[2], "en": "3", "ar": "3"},
       4: {"c": SUITC[3], "en": "4", "ar": "4"}, 5: {"c": SUITC[4], "en": "5 best", "ar": "5 الأفضل"}}
add_raster("suit_idx", G["idx"], "Suitability index (1–5)", "مؤشر الملاءمة (1–5)", "model", "c", stops=SUITC, vmin=1.8, vmax=4.6, lab=["1.8 low", "4.6 high"], mask=G["buildable"])
add_raster("suit_cls", G["cls"], "Suitability class", "فئة الملاءمة", "model", "k",
           cls={1: {"c": "#c9cfd4", "en": "1 Not suitable / constrained", "ar": "1 غير ملائمة / مقيدة"}, 2: {"c": SUITC[1], "en": "2 Low", "ar": "2 منخفضة"},
                3: {"c": SUITC[2], "en": "3 Moderate", "ar": "3 متوسطة"}, 4: {"c": SUITC[3], "en": "4 High", "ar": "4 مرتفعة"}, 5: {"c": SUITC[4], "en": "5 Very high", "ar": "5 مرتفعة جدًا"}})
CON = [("flood_prone", "#2b6cb0", "Flood-prone land", "أراضٍ معرّضة للفيضانات"), ("village_buffer", "#b08968", "Village buffer 1 km", "نطاق القرى 1 كم"),
       ("urban_core_buffer", "#8d6e63", "Urban core buffer 3 km", "نطاق المراكز الحضرية 3 كم"), ("built_up", "#4d5257", "Built-up land", "أراضٍ مبنية"),
       ("nile_riparian_buffer", "#7fb3d5", "Nile riparian strip 1 km", "الشريط الضفافي للنيل 1 كم"), ("water_or_wetland", "#1f4e79", "Water and wetland", "مياه وأراضٍ رطبة"),
       ("steep_slope", "#a0522d", "Slope above 8%", "انحدار يزيد على 8%"), ("forest", "#2e7d32", "Forest", "غابات")]
ctype = np.zeros(S.shape, "int16")
for i, (k, *_r) in reversed(list(enumerate(CON))):  # first in list wins
    ctype[G["C_" + k]] = i + 1
add_raster("constraints", np.where(ctype > 0, ctype, np.nan), "Constraints (eight rules)", "القيود (ثماني قواعد)", "model", "k",
           cls={i + 1: {"c": c, "en": en, "ar": ar} for i, (k, c, en, ar) in enumerate(CON)})
CRIT = [("water", "C1", "Proximity to Nile water", "القرب من مياه النيل", "env"), ("flood", "C2", "Flood safety", "الأمان من الفيضانات", "env"),
        ("market", "C3", "Distance to urban markets", "البعد عن الأسواق الحضرية", "soc"), ("road", "C4", "Road access", "إمكانية الوصول بالطرق", "soc"),
        ("heat", "C5", "Heat stress", "الإجهاد الحراري", "env"), ("fodder", "C6", "Fodder land within 10 km", "أراضي الأعلاف ضمن 10 كم", "env"),
        ("slope", "C7", "Slope", "الانحدار", "phy"), ("landuse", "C8", "Land-use conflict", "تعارض استخدامات الأراضي", "phy"),
        ("soil", "C9", "Soil", "التربة", "phy"), ("power", "C10", "Power grid proximity", "القرب من شبكة الكهرباء", "soc"),
        ("labour", "C11", "Labour within 20 km", "العمالة ضمن 20 كم", "soc")]
for k, code, en, ar, grp in CRIT:
    add_raster("crit_" + code, G["S_" + k], f"{code} · {en}", f"{code} · {ar}", "ahp", "k", cls=SC5, w=round(W[k], 4), d=grp, code=code)
TERR = ["#f7f4ea", "#e7dcc0", "#cdb98d", "#a98a5d", "#7a5c3b"]
add_raster("dem", G["L_dem"], "Elevation (NASADEM)", "الارتفاع (NASADEM)", "terrain", "c", stops=TERR, vmin=340, vmax=520, lab=["340 m", "520 m"])
add_raster("slope", G["L_slope_pct"], "Slope (%)", "الانحدار (%)", "terrain", "c", stops=["#fbf7ef", "#e9c46a", "#d17a22", "#8c2d04"], vmin=0, vmax=6, lab=["0%", "≥ 6%"])
add_raster("hand", G["L_hand_m"], "Height above nearest drainage, HAND (m)", "الارتفاع فوق أقرب مجرى تصريف HAND (م)", "water", "c",
           stops=["#08306b", "#2171b5", "#6baed6", "#c6dbef", "#f7fbff"], vmin=0, vmax=10, lab=["0 m", "≥ 10 m"])
add_raster("hnile", G["F_height_above_nile_m"], "Height above the Nile (m)", "الارتفاع فوق منسوب النيل (م)", "water", "c",
           stops=["#08306b", "#4292c6", "#c6dbef", "#fdf6e3", "#e6c07b"], vmin=-10, vmax=60, lab=["≤ −10 m", "≥ 60 m"])
add_raster("dwater", G["F_dist_water_m"] / 1000, "Distance to Nile water (km)", "المسافة إلى مياه النيل (كم)", "water", "c",
           stops=["#08519c", "#4292c6", "#9ecae1", "#deebf7", "#fff7ec"], vmin=0, vmax=40, lab=["0 km", "≥ 40 km"])
with rasterio.open(os.path.join(RAS, "Flow_Accumulation_km2.tif")) as r:
    fa = r.read(1).astype("float32")
    if r.nodata is not None:
        fa[fa == r.nodata] = np.nan
    assert fa.shape == S.shape
add_raster("flowacc", np.where(fa >= 1, fa, np.nan), "Flow accumulation (km², D8)", "تراكم الجريان (كم²، D8)", "water", "c",
           stops=["#c6dbef", "#6baed6", "#2171b5", "#08306b"], vmin=1, vmax=5000, log=True, lab=["1 km²", "5,000 km²"])
add_raster("lst", G["L_lst_c"], "Day land surface temperature (°C)", "درجة حرارة سطح الأرض نهارًا (°م)", "climate", "c",
           stops=["#313695", "#74add1", "#ffffbf", "#f46d43", "#a50026"], vmin=38, vmax=46, lab=["38 °C", "46 °C"])
LC = {20: ("#c8b560", "Shrubland", "شجيرات"), 30: ("#e5d48a", "Grassland", "حشائش"), 40: ("#d97a8e", "Cropland", "أراضٍ زراعية"),
      50: ("#5b5b5b", "Built-up", "مناطق مبنية"), 60: ("#f2ead8", "Bare / sparse", "أراضٍ جرداء أو متناثرة الغطاء"), 80: ("#2c7fb8", "Water", "مياه"),
      90: ("#4fa3a5", "Herbaceous wetland", "أراضٍ رطبة عشبية"), 116: ("#2e7d32", "Forest", "غابات"), 126: ("#4c9a4f", "Open forest", "غابات مفتوحة")}
add_raster("lulc", G["L_lulc"], "Land cover (CGLS-LC100 2019)", "الغطاء الأرضي (CGLS-LC100 2019)", "land", "k", cls={k: {"c": c, "en": en, "ar": ar} for k, (c, en, ar) in LC.items()})
SO = {1: ("#7a3b2e", "Clay", "طينية"), 3: ("#a0522d", "Sandy clay", "طينية رملية"), 4: ("#b5835a", "Clay loam", "طميية طينية"), 6: ("#c9a26b", "Sandy clay loam", "طميية طينية رملية"),
      7: ("#8c7b4f", "Loam", "طميية"), 9: ("#e0c48a", "Sandy loam", "طميية رملية"), 11: ("#efd9a8", "Loamy sand", "رملية طميية"), 12: ("#f8ecc9", "Sand", "رملية")}
add_raster("soil", G["L_soil"], "Soil texture (USDA)", "قوام التربة (USDA)", "land", "k", cls={k: {"c": c, "en": en, "ar": ar} for k, (c, en, ar) in SO.items()})
add_raster("crop", G["F_fodder_pct_10km"], "Cropland within 10 km (%)", "نسبة الأراضي الزراعية ضمن 10 كم (%)", "land", "c",
           stops=["#fbf8ef", "#d9ef8b", "#66bd63", "#1a9850", "#006837"], vmin=0, vmax=20, lab=["0%", "≥ 20%"])
add_raster("pop", G["L_pop"] * POPS, "Population per 250 m cell (WorldPop 2020)", "السكان لكل خلية 250 م (WorldPop 2020)", "people", "c",
           stops=["#fff5eb", "#fdae6b", "#e6550d", "#7f2704"], vmin=1, vmax=300, log=True, lab=["1", "≥ 300"], mask=G["L_pop"] > 0.05)
add_raster("ntl", G["L_ntl"], "Night lights (VIIRS)", "الإضاءة الليلية (VIIRS)", "people", "c",
           stops=["#0b1116", "#3b3f8f", "#f6a623", "#fff6c2"], vmin=0.3, vmax=60, log=True, lab=["dark", "bright"], mask=G["L_ntl"] > 0.3)
json.dump({"rasters": cat_ras, "vectors": cat_vec}, open(os.path.join(LAY, "layers.json"), "w"), ensure_ascii=False, separators=(",", ":"))

# ---------------------------------------------------------------- hexagons, 1.5 km side (about 5.8 km²)
A = 1500.0
dx, dy = math.sqrt(3) * A, 1.5 * A
xs = X0 + (np.arange(NC) + 0.5) * CELL
ys = Y1 - (np.arange(NR) + 0.5) * CELL
XX, YY = np.meshgrid(xs, ys)
# assign each cell to the nearest pointy-top hex centre (axial rounding)
q = (math.sqrt(3) / 3 * (XX - X0) - 1 / 3 * (Y1 - YY)) / A
r = (2 / 3 * (Y1 - YY)) / A
x_, z_ = q, r
y_ = -x_ - z_
rx, ry, rz = np.round(x_), np.round(y_), np.round(z_)
ddx, ddy, ddz = np.abs(rx - x_), np.abs(ry - y_), np.abs(rz - z_)
m1 = (ddx > ddy) & (ddx > ddz)
m2 = ~m1 & (ddy > ddz)
rx = np.where(m1, -ry - rz, rx)
ry = np.where(m2, -rx - rz, ry)
rz = np.where(~m1 & ~m2, -rx - ry, rz)
hq, hr = rx.astype(int), rz.astype(int)
hid = (hq + 1000) * 10000 + (hr + 1000)
ids, inv = np.unique(hid, return_inverse=True)
inv = inv.reshape(S.shape)
nh = len(ids)
cnt = np.bincount(inv.ravel(), minlength=nh)
st = np.bincount(inv.ravel(), weights=S.ravel(), minlength=nh)
Bm = G["buildable"] & S
nb = np.bincount(inv.ravel(), weights=Bm.ravel(), minlength=nh)


def hsum(a, m=None):
    a = np.nan_to_num(a.astype(float))
    if m is not None:
        a = a * m
    return np.bincount(inv.ravel(), weights=a.ravel(), minlength=nh)


pop = hsum(G["L_pop"] * POPS, S)
idxs = hsum(G["idx"], Bm)
scs = [hsum(G["S_" + k], Bm) for k in KEYS]
fl = hsum(G["C_flood_prone"], S)
cons = [hsum(G["C_" + k], S) for k, *_r in CON]
dw = hsum(G["F_dist_water_m"], S)
lst = hsum(G["L_lst_c"], S)
rg = G["regmap"]
reg_of = {}
for i in np.unique(inv[(rg > 0) & S]):
    v, c = np.unique(rg[(inv == i) & (rg > 0)], return_counts=True)
    if c.max() >= 3:
        reg_of[int(i)] = int(v[np.argmax(c)])
lnames = list(gpd.read_file(GPK, layer="Localities")["name"])
lpolys = list(gpd.read_file(GPK, layer="Localities").geometry)
from pyproj import Transformer
TW = Transformer.from_crs(UTM, 4326, always_xy=True)
hexes = []
for i, h in enumerate(ids):
    if st[i] < 0.3 * cnt[i] or st[i] < 4:
        continue
    qq, rr_ = h // 10000 - 1000, h % 10000 - 1000
    cx = X0 + A * (math.sqrt(3) * qq + math.sqrt(3) / 2 * rr_)
    cy = Y1 - A * 1.5 * rr_
    ring = []
    for k in range(7):
        ang = math.radians(60 * (k % 6) - 30)
        lo, la = TW.transform(cx + A * math.cos(ang), cy + A * math.sin(ang))
        ring.append([r4(lo), r4(la)])
    ring.reverse()  # clockwise for d3-geo
    s_n = st[i]
    bfrac = nb[i] / s_n
    e = {"g": ring, "p": int(round(pop[i])), "b": round(float(bfrac), 2), "f": round(float(fl[i] / s_n), 2),
         "d": round(float(dw[i] / s_n / 1000), 1), "t": round(float(lst[i] / s_n), 1)}
    if nb[i] >= 1:
        mi = idxs[i] / nb[i]
        e["i"] = round(float(mi), 2)
        e["s"] = [round(float(x[i] / nb[i]), 1) for x in scs]
        e["c"] = int(1 + np.searchsorted(BR, mi, side="right")) if bfrac >= 0.25 else 1
    else:
        e["c"] = 1
    cf = [c[i] / s_n for c in cons]
    if bfrac < 0.5 and max(cf) > 0:
        e["k"] = int(np.argmax(cf)) + 1
    if int(i) in reg_of:
        e["r"] = reg_of[int(i)]
    pt = Point(cx, cy)
    for j, pg in enumerate(lpolys):
        if pg.contains(pt):
            e["z"] = j
            break
    hexes.append(e)
print("hexagons", len(hexes))

# ---------------------------------------------------------------- sites, wind, KPIs
cent = gpd.read_file(GPK, layer="Candidate_Sites")
cent_w = cent.copy()
cent_w["geometry"] = cent.geometry.representative_point()
cent_w = cent_w.to_crs(4326)
regions = []
for _, rw in cent_w.sort_values("rank").iterrows():
    v = next(x for x in V["regions"] if x["id"] == int(rw["region_id"]))
    regions.append({"id": int(rw["region_id"]), "rank": int(rw["rank"]), "xy": [r4(rw.geometry.x), r4(rw.geometry.y)],
                    "a": round(float(rw["area_km2"]), 1), "i": round(float(rw["mean_index"]), 2), "tm": round(float(v["travel_min_market"])),
                    "dn": round(float(v["mean_dist_water_km"]), 1), "dr": round(float(v["mean_dist_road_km"]), 1), "lst": round(float(v["mean_lst"]), 1),
                    "fit": bool(v["site_fit"]), "fs": round(float(v["final_score"]), 2) if v.get("final_score") is not None else None})
cc = core.geometry.iloc[0].centroid
wind = V["wind"]
SEC = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"]
sm = wind["sector_months"]
eia = R["eia"]
D = {
    "loc": mapping(cw(loc.simplify(0.0015))),
    "core": {"xy": [r4(cc.x), r4(cc.y)], "g": mapping(cw(core.geometry.iloc[0])), "i": round(R["site"]["mean_index"], 2)},
    "hex": hexes,
    "loc_names": lnames,
    "regions": regions,
    "cities": [{"n": rw["city"], "xy": [r4(rw.geometry.x), r4(rw.geometry.y)]} for _, rw in cities.iterrows()],
    "routes": [{"city": x["city"], "km": x["length_km"], "min": x["time_min"]} for x in R["routes"]],
    "ahp": {"keys": KEYS, "w": [round(W[k], 4) for k in KEYS], "cr": round(R["cr"], 3), "lam": round(R["lam"], 3), "ci": round(R["ci"], 3),
            "breaks": [round(b, 3) for b in BR],
            "groups": [{"id": "env", "w": 55.93}, {"id": "soc", "w": 30.97}, {"id": "phy", "w": 13.09}],
            "M": V["M"]},
    "wind": {"sec": SEC, "months": [sm.get(s, 0) for s in SEC], "mean_from": round(wind["mean_from_deg"]), "speed": round(wind["mean_speed"], 1),
             "housing": wind["housing_bearing_deg"]},
    "rain": {"years": [x[0] for x in HY["chirps"]], "max": [x[1] for x in HY["chirps"]], "annual": [x[2] for x in HY["chirps"]], "gumbel": HY["gumbel"]},
    "demand": HY["demand_m3_day"],
    # Table S2 (±20 % weight runs, mean index of the best window) and Table S3 (Python vs Earth Engine over the core)
    "sens": [[4.132, 4.129], [4.125, 4.136], [4.105, 4.156], [4.120, 4.141], [4.156, 4.105], [4.142, 4.119],
             [4.134, 4.127], [4.121, 4.140], [4.134, 4.127], [4.133, 4.128], [4.131, 4.130]],
    "gee": [[4.11, 4.13], [4.07, 4.04], [5.00, 5.00], [4.50, 4.49], [2.69, 2.61], [3.52, 3.48], [3.81, 3.84], [5.00, 5.00], [3.52, 3.53], [3.71, 3.71], [4.00, 4.00]],
    "zones": [{"zone": z, "n": n, "a": round(a_, 1), "c": c} for z, n, a_, c in zip(zones["zone"], zones["name"], zones["area_ha"], zones["color"])],
    "kpi": {"state_km2": round(R["state_km2"]), "pop": round(R["pop_total"]), "buildable": round(R["buildable_km2"]), "build_pct": 59.8,
            "flood_km2": round(R["constraints_km2"]["flood_prone"], 1), "flood_pct": 33.4,
            "c4": round(R["class_km2"]["4"]), "c5": round(R["class_km2"]["5"]), "hi_pct": 12,
            "cls": {k: round(v, 1) for k, v in R["class_km2"].items()},
            "cons": {k: round(v, 1) for k, v in R["constraints_km2"].items()},
            "regions": len(regions), "fit": sum(1 for x in regions if x["fit"]), "core_idx": round(R["site"]["mean_index"], 2),
            "nile_km": 3.9, "demand": 87277, "fodder_pct": 95, "corr_ha": HY["corridors_ha"], "upa_max": HY["merit"]["upa_max_km2"],
            "drain_km": 3450, "lift_m": 37, "mw": 0.5, "gwh": 4.6, "fodder_ha": round(R["fodder_ha"]), "pivots": R["pivots_estate"] + 2,
            "access_km": round(R["access_road_km"], 1), "pop5": round(eia["pop_within_5km"]), "lst": round(eia["mean_lst_c"], 1),
            "slope": round(eia["mean_slope_pct"], 1), "sens_runs": 22, "sens_lo": 4.105, "sens_hi": 4.156, "gee_idx": 4.09,
            "rain_mean": 128, "q25": 4, "q100": 8},
}
json.dump(D, open(os.path.join(OUT, "dairy.json"), "w"), ensure_ascii=False, separators=(",", ":"))
print("dairy.json", os.path.getsize(os.path.join(OUT, "dairy.json")) // 1024, "KB")

# ---------------------------------------------------------------- CSV tables
import csv
def wcsv(name, head, rows):
    with open(os.path.join(OUT, "csv", name), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(head)
        w.writerows(rows)
wcsv("ahp_weights.csv", ["code", "criterion", "key", "group", "weight"], [[c, en, k, g, round(W[k], 4)] for k, c, en, ar, g in CRIT])
wcsv("ahp_matrix.csv", [""] + [c for _, c, *_ in CRIT], [[CRIT[i][1]] + [round(v, 3) for v in row] for i, row in enumerate(V["M"])])
wcsv("constraints.csv", ["constraint", "area_km2", "share_pct"], [[en, round(R["constraints_km2"][k], 1), round(R["constraints_km2"][k] / R["state_km2"] * 100, 1)] for k, c, en, ar in CON])
wcsv("suitability_classes.csv", ["class", "area_km2", "share_pct"], [[k, round(v, 1), round(v / R["state_km2"] * 100, 1)] for k, v in R["class_km2"].items()])
wcsv("candidate_regions.csv", ["rank", "region_id", "area_km2", "mean_index", "travel_min", "dist_nile_km", "dist_road_km", "mean_lst_c", "core_fits", "final_score", "lon", "lat"],
     [[x["rank"], x["id"], x["a"], x["i"], x["tm"], x["dn"], x["dr"], x["lst"], x["fit"], x["fs"], x["xy"][0], x["xy"][1]] for x in regions])
wcsv("chirps_core_annual.csv", ["year", "max_daily_mm", "annual_mm"], HY["chirps"])
wcsv("gumbel_return_levels.csv", ["return_period_years", "daily_rain_mm"], list(HY["gumbel"].items()))
wcsv("water_demand.csv", ["use", "m3_per_day"], list(HY["demand_m3_day"].items()))
wcsv("wind_sectors.csv", ["sector", "months_2015_2024"], [[s, sm.get(s, 0)] for s in SEC])
wcsv("routes.csv", ["city", "length_km", "time_min"], [[x["city"], x["length_km"], x["time_min"]] for x in R["routes"]])
wcsv("master_plan_zones.csv", ["zone", "name", "phase", "area_ha"], [[z, n, p, a_] for z, n, p, a_ in zip(zones["zone"], zones["name"], zones["phase"], zones["area_ha"])])
print("done")
