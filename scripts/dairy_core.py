# -*- coding: utf-8 -*-
"""
dairy_core.py - Dairy City site selection and master planning (pure numpy / scipy)
===============================================================================

Shared engine for the ArcGIS Pro toolbox, the Jupyter notebook and the command-line
script. It works on co-registered numpy grids (projected metres) and returns plain
numpy arrays, dictionaries and coordinate lists, so it can run inside ArcGIS Pro
(arcpy only for I/O) or in any Python 3 environment.

Main steps
  1  factor layers      distances, focal statistics, unit conversions
  2  constraints        built-up, water, wetland, Nile riparian buffer, HAND, slope, urban buffer
  3  criterion scores   eleven criteria scored 1 (poor) - 5 (best)
  4  AHP                pairwise matrix, principal eigenvector, CI, CR
  5  WLC                suitability index and five classes (natural breaks)
  6  site selection     candidate regions, ranking, best 7 x 5 km site window
  7  master plan        wind-aware zoning, fodder pivots, internal roads, gate
  8  network routes     Dijkstra on the road network to the main cities
  9  EIA screening      quantitative screening indicators of the chosen site
"""
import heapq
import math

import numpy as np
from scipy import ndimage as ndi

# ----------------------------------------------------------------------------
# Criteria (key, label, group) and default AHP importance scores
# ----------------------------------------------------------------------------
CRITERIA = [
    ("water", "Proximity to Nile water source", "Environment & resources"),
    ("flood", "Flood safety (HAND)", "Environment & resources"),
    ("market", "Distance to urban markets", "Socio-economic & access"),
    ("road", "Road access", "Socio-economic & access"),
    ("heat", "Heat stress (LST)", "Environment & resources"),
    ("fodder", "Fodder land within 10 km", "Environment & resources"),
    ("slope", "Slope", "Physical & engineering"),
    ("landuse", "Land-use conflict", "Physical & engineering"),
    ("soil", "Soil (foundations and fodder)", "Physical & engineering"),
    ("power", "Power grid proximity", "Socio-economic & access"),
    ("labour", "Labour within 20 km", "Socio-economic & access"),
]
KEYS = [c[0] for c in CRITERIA]
LABEL = {c[0]: c[1] for c in CRITERIA}
GROUP = {c[0]: c[2] for c in CRITERIA}
DEFAULT_IMPORTANCE = {"water": 5, "flood": 5, "market": 4.5, "road": 4.5, "heat": 4, "fodder": 4,
                      "slope": 3.5, "landuse": 3.5, "soil": 3, "power": 3, "labour": 2.5}
RI = {1: 0, 2: 0, 3: 0.58, 4: 0.90, 5: 1.12, 6: 1.24, 7: 1.32, 8: 1.41, 9: 1.45, 10: 1.49,
      11: 1.51, 12: 1.48, 13: 1.56, 14: 1.57, 15: 1.59}

# Copernicus CGLS-LC100 discrete classes -> land-use score (0 = constraint)
CGLS_SCORE = {20: 4, 30: 5, 40: 2, 50: 0, 60: 5, 70: 0, 80: 0, 90: 0, 100: 4, 200: 0,
              111: 1, 112: 1, 113: 1, 114: 1, 115: 1, 116: 1, 121: 1, 122: 1, 123: 1, 124: 1, 125: 1, 126: 1}
CGLS_NAMES = {20: "Shrubs", 30: "Herbaceous vegetation", 40: "Cropland", 50: "Urban / built-up", 60: "Bare / sparse",
              70: "Snow and ice", 80: "Permanent water", 90: "Herbaceous wetland", 100: "Moss and lichen",
              111: "Closed forest", 112: "Closed forest", 113: "Closed forest", 114: "Closed forest",
              115: "Closed forest", 116: "Closed forest", 121: "Open forest", 122: "Open forest", 123: "Open forest",
              124: "Open forest", 125: "Open forest", 126: "Open forest", 200: "Open sea"}
# OpenLandMap USDA texture class -> score (foundations + fodder irrigation; expansive clays penalised)
SOIL_SCORE = {1: 2, 2: 2, 3: 3, 4: 4, 5: 3, 6: 5, 7: 5, 8: 4, 9: 4, 10: 3, 11: 2, 12: 1}
SOIL_NAMES = {1: "Clay", 2: "Silty clay", 3: "Sandy clay", 4: "Clay loam", 5: "Silty clay loam",
              6: "Sandy clay loam", 7: "Loam", 8: "Silt loam", 9: "Sandy loam", 10: "Silt", 11: "Loamy sand", 12: "Sand"}

DEFAULTS = dict(
    riparian_m=1000, hand_min_m=3.0, slope_max_pct=8.0, urban_core_min_km2=20.0, urban_buffer_m=3000,
    village_buffer_m=1000, urban_frac_pct=30, water_frac_pct=50, fodder_radius_m=10000, labour_radius_m=20000,
    nile_min_km2=10.0, han_min_m=4.0, han_zone_m=15000, hand_channel_m=1.0, site_w_m=5000, site_h_m=4000, min_region_km2=20.0, fodder_target_ha=2000, pop_scale=6.25,
)

# Site programme (10,000 milking cows, ~20,000 head; areas in ha)
PROGRAMME = [
    # key, name, area_ha, nuisance (1 = odour/noise source), phase
    ("housing", "Workers' housing and community services", 150, 0, 1),
    ("admin", "Administration, training and visitor centre", 20, 0, 1),
    ("logistics", "Logistics hub, cold-chain dispatch and truck depot", 25, 0, 1),
    ("factory", "Milk processing plant (300,000 L/day) and cold stores", 40, 0, 1),
    ("feed", "Feed mill, hay barns and silage bunkers", 50, 0, 1),
    ("vet", "Veterinary, AI centre and quarantine", 15, 1, 1),
    ("water", "Water intake treatment and storage reservoirs", 15, 0, 1),
    ("solar", "Solar PV plant and 33 kV substation", 80, 0, 2),
    ("farms", "Dairy farm clusters (free-stall barns, parlours, calf units)", 300, 1, 1),
    ("manure", "Manure handling, biogas and compost plant", 40, 1, 1),
    ("lagoons", "Wastewater treatment and evaporation lagoons", 40, 1, 1),
]


# ----------------------------------------------------------------------------
# AHP
# ----------------------------------------------------------------------------
def pairwise_from_scores(keys, scores):
    n = len(keys)
    M = np.ones((n, n))
    for i in range(n):
        for j in range(n):
            d = scores[keys[i]] - scores[keys[j]]
            if d > 0:
                M[i, j] = min(9.0, round(1 + 2 * d))
            elif d < 0:
                M[i, j] = 1.0 / min(9.0, round(1 - 2 * d))
    return M


def ahp(M, tol=1e-12):
    M = np.asarray(M, float)
    n = M.shape[0]
    w = np.ones(n) / n
    for _ in range(2000):
        w2 = M @ w
        w2 /= w2.sum()
        if np.abs(w2 - w).max() < tol:
            w = w2
            break
        w = w2
    lam = float((M @ w / w).mean())
    ci = (lam - n) / (n - 1) if n > 1 else 0.0
    cr = ci / RI[n] if RI.get(n, 0) else 0.0
    cr_al = (lam - n) / ((2.7699 * n - 4.3513) - n) if n > 2 else 0.0
    return w, lam, ci, cr, cr_al


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
def disk(radius_cells):
    r = int(math.ceil(radius_cells))
    y, x = np.ogrid[-r:r + 1, -r:r + 1]
    return (x * x + y * y <= radius_cells * radius_cells).astype(float)


def focal(a, radius_m, cell, stat="mean"):
    from scipy.signal import fftconvolve
    k = disk(radius_m / cell)
    s = fftconvolve(np.nan_to_num(a), k, mode="same")
    if stat == "sum":
        return np.maximum(s, 0)
    n = fftconvolve(np.ones_like(a, float), k, mode="same")
    return s / np.maximum(n, 1e-9)


def dist_m(mask, cell):
    if not mask.any():
        return np.full(mask.shape, 1e9)
    return ndi.distance_transform_edt(~mask) * cell


def by_breaks(a, breaks, scores):
    """breaks ascending (len n-1), scores len n."""
    return np.asarray(scores)[np.digitize(a, breaks)].astype("int16")


def quantile_scores(a, valid, higher_better=True, k=5):
    q = np.quantile(a[valid], np.linspace(0, 1, k + 1)[1:-1]) if valid.any() else [0] * (k - 1)
    s = (np.digitize(a, q) + 1).astype("int16")
    return s if higher_better else (k + 1 - s).astype("int16")


def natural_breaks(values, k=5, sample=20000, seed=0):
    v = values[np.isfinite(values)]
    if v.size > sample:
        v = np.random.default_rng(seed).choice(v, sample, replace=False)
    try:
        import mapclassify
        np.random.seed(seed)            # NaturalBreaks uses k-means with random starts
        return np.asarray(mapclassify.NaturalBreaks(v, k=k, initial=20).bins[:-1], float)
    except Exception:
        return np.quantile(v, np.linspace(0, 1, k + 1)[1:-1])


# ----------------------------------------------------------------------------
# 1-3  factors, constraints and scores
# ----------------------------------------------------------------------------
def build_factors(L, cell, roads_mask, grid_mask, state_mask, P=None):
    """L: dict of raw grids (dem, slope_pct, hand_m, water_pct, lst_c, lulc, crop_pct, built_pct, ghsl_pct,
    soil, pop, ntl). Returns dict of factor grids."""
    P = dict(DEFAULTS, **(P or {}))
    F = {}
    water = (L["water_pct"] >= P["water_frac_pct"]) | np.isin(L["lulc"], [80, 200])
    F["water_mask"] = water
    # the Nile system = large connected water bodies (excludes small hafirs and ponds)
    wl, wn = ndi.label(water, structure=np.ones((3, 3)))
    wsz = ndi.sum(np.ones_like(wl), wl, index=np.arange(1, wn + 1)) * cell * cell / 1e6
    nile = np.isin(wl, np.where(wsz >= P["nile_min_km2"])[0] + 1) if wn else water
    F["nile_mask"] = nile
    F["dist_water_m"] = dist_m(nile, cell)
    # height above the nearest Nile water surface (riverine flood exposure)
    dem = np.where(np.isfinite(L["dem"]), L["dem"], np.nanmedian(L["dem"]))
    _, (ir, ic) = ndi.distance_transform_edt(~nile, return_indices=True)
    F["height_above_nile_m"] = dem - dem[ir, ic]
    built = (L["built_pct"] >= P["urban_frac_pct"]) | (L["ghsl_pct"] >= 20) | (L["lulc"] == 50)
    F["built_mask"] = built
    lab, n = ndi.label(built, structure=np.ones((3, 3)))
    sizes = ndi.sum(np.ones_like(lab), lab, index=np.arange(1, n + 1)) * cell * cell / 1e6
    core_ids = np.where(sizes >= P["urban_core_min_km2"])[0] + 1
    core = np.isin(lab, core_ids)
    if not core.any() and n:
        core = lab == (np.argmax(sizes) + 1)
    F["urban_core_mask"] = core
    F["dist_urban_core_m"] = dist_m(core, cell)
    F["dist_built_m"] = dist_m(built, cell)
    F["dist_road_m"] = dist_m(roads_mask, cell)
    F["dist_power_m"] = dist_m(grid_mask, cell)
    F["fodder_pct_10km"] = focal(np.where(state_mask | True, L["crop_pct"], 0), P["fodder_radius_m"], cell)
    F["labour_pop_20km"] = focal(L["pop"] * P["pop_scale"], P["labour_radius_m"], cell, "sum")
    return F


def build_constraints(L, F, state_mask, P=None):
    P = dict(DEFAULTS, **(P or {}))
    c = {
        "outside_study_area": ~state_mask,
        "built_up": F["built_mask"],
        "water_or_wetland": F["water_mask"] | (L["lulc"] == 90),
        "nile_riparian_buffer": F["dist_water_m"] < P["riparian_m"],
        "flood_prone": ((F["height_above_nile_m"] < P["han_min_m"]) & (F["dist_water_m"] < P["han_zone_m"]))
                       | (L["hand_m"] < P["hand_channel_m"]),
        "steep_slope": L["slope_pct"] > P["slope_max_pct"],
        "urban_core_buffer": F["dist_urban_core_m"] < P["urban_buffer_m"],
        "village_buffer": F["dist_built_m"] < P["village_buffer_m"],
        "forest": np.isin(L["lulc"], [111, 112, 113, 114, 115, 116, 121, 122, 123, 124, 125, 126]),
    }
    buildable = np.ones(state_mask.shape, bool)
    for v in c.values():
        buildable &= ~v
    return buildable, c


def score_criteria(L, F, state_mask, P=None):
    v = state_mask
    S = {}
    S["water"] = by_breaks(F["dist_water_m"] / 1000, [1, 5, 10, 20, 35], [1, 5, 4, 3, 2, 1])
    han = np.where(F["dist_water_m"] > 15000, 99, F["height_above_nile_m"])
    s_han = by_breaks(han, [4, 8, 12, 20], [1, 2, 3, 4, 5])          # riverine (Nile) flooding
    s_hand = by_breaks(L["hand_m"], [1, 2, 4], [1, 3, 4, 5])         # flash floods in khors / wadis
    S["flood"] = np.minimum(s_han, s_hand).astype("int16")
    S["market"] = by_breaks(F["dist_urban_core_m"] / 1000, [3, 10, 25, 40, 60], [1, 3, 5, 4, 2, 1])
    S["road"] = by_breaks(F["dist_road_m"] / 1000, [1, 3, 6, 12], [5, 4, 3, 2, 1])
    S["heat"] = quantile_scores(L["lst_c"], v & np.isfinite(L["lst_c"]), higher_better=False)
    S["fodder"] = quantile_scores(F["fodder_pct_10km"], v, higher_better=True)
    S["slope"] = by_breaks(L["slope_pct"], [1, 2, 4, 8], [5, 4, 3, 2, 1])
    lu = np.vectorize(lambda x: CGLS_SCORE.get(int(x), 3))(L["lulc"]).astype("int16")
    S["landuse"] = np.where(lu == 0, 1, lu).astype("int16")
    S["soil"] = np.vectorize(lambda x: SOIL_SCORE.get(int(x), 3))(L["soil"]).astype("int16")
    S["power"] = by_breaks(F["dist_power_m"] / 1000, [2, 5, 10, 20], [5, 4, 3, 2, 1])
    S["labour"] = quantile_scores(F["labour_pop_20km"], v, higher_better=True)
    return S


# ----------------------------------------------------------------------------
# 5  weighted linear combination
# ----------------------------------------------------------------------------
def wlc(S, keys, w, buildable, state_mask):
    idx = sum(float(w[i]) * S[k].astype(float) for i, k in enumerate(keys))
    idx = np.where(state_mask, idx, np.nan)
    idx_b = np.where(buildable, idx, np.nan)
    br = natural_breaks(idx_b[np.isfinite(idx_b)])
    cls = (np.digitize(idx, br) + 1).astype("int16")
    cls[~buildable] = 1
    cls[~state_mask] = 0
    return idx, cls, br


# ----------------------------------------------------------------------------
# 6  candidate regions and site window
# ----------------------------------------------------------------------------
def candidate_regions(cls, buildable, idx, cell, min_km2, min_class=4):
    good = (cls >= min_class) & buildable
    good = ndi.binary_opening(good, structure=np.ones((3, 3)))
    good = ndi.binary_closing(good, structure=np.ones((3, 3))) & buildable
    lab, n = ndi.label(good, structure=np.ones((3, 3)))
    cell_km2 = cell * cell / 1e6
    regions = []
    keep = np.zeros_like(lab)
    k = 0
    for r in range(1, n + 1):
        m = lab == r
        a = m.sum() * cell_km2
        if a < min_km2:
            continue
        k += 1
        keep[m] = k
        rows, cols = np.nonzero(m)
        regions.append({"id": k, "area_km2": float(a), "mean_index": float(np.nanmean(idx[m])),
                        "row": float(rows.mean()), "col": float(cols.mean())})
    return keep, regions


def best_window(region_mask, idx, buildable, win_r, win_c, min_inside=0.95):
    """Top-left (r, c) of the window with the highest mean index that lies inside the region."""
    inside = region_mask & buildable
    ii = np.pad(inside.astype(float), ((1, 0), (1, 0))).cumsum(0).cumsum(1)
    vv = np.pad(np.where(inside, np.nan_to_num(idx), 0), ((1, 0), (1, 0))).cumsum(0).cumsum(1)
    H, W = inside.shape
    best = None
    for r in range(0, H - win_r + 1):
        r2 = r + win_r
        cnt = ii[r2, win_c:] - ii[r, win_c:] - ii[r2, :W - win_c + 1] + ii[r, :W - win_c + 1]
        sm = vv[r2, win_c:] - vv[r, win_c:] - vv[r2, :W - win_c + 1] + vv[r, :W - win_c + 1]
        frac = cnt / (win_r * win_c)
        ok = frac >= min_inside
        if not ok.any():
            continue
        mean = np.where(ok, sm / np.maximum(cnt, 1), -1)
        c = int(np.argmax(mean))
        if best is None or mean[c] > best[0]:
            best = (float(mean[c]), r, c, float(frac[c]))
    return best


# ----------------------------------------------------------------------------
# 7  wind-aware master plan (site coordinates in metres)
# ----------------------------------------------------------------------------
def wind_stats(series):
    """series: [(month, u, v)] -> frequency-weighted flow vectors and the best housing bearing."""
    u = np.array([s[1] for s in series])
    v = np.array([s[2] for s in series])
    speed = np.hypot(u, v)
    frm = (np.degrees(np.arctan2(-u, -v)) + 360) % 360      # direction the wind blows FROM
    best, best_exp = None, None
    for b in range(0, 360, 5):                            # bearing from waste to housing
        dx, dy = math.sin(math.radians(b)), math.cos(math.radians(b))
        exp = np.sum(np.maximum(0, (u * dx + v * dy)) * speed) / np.sum(speed ** 2)
        if best_exp is None or exp < best_exp:
            best, best_exp = b, float(exp)
    sectors = {}
    for f, s in zip(frm, speed):
        sec = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"][int(((f + 22.5) % 360) // 45)]
        sectors[sec] = sectors.get(sec, 0) + 1
    return {"from_deg": frm.tolist(), "speed": speed.tolist(), "sector_months": sectors,
            "housing_bearing_deg": best, "housing_exposure": best_exp,
            "mean_from_deg": float((np.degrees(np.arctan2(-u.mean(), -v.mean())) + 360) % 360),
            "mean_speed": float(speed.mean())}


def rect(x0, y0, x1, y1):
    return [(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]


def master_plan(x0, y0, W, H, housing_bearing, gate_side, pivot_r=400.0, buffer_m=150.0):
    """Zoning of the dairy-city core (default 5 x 4 km) whose lower-left corner is (x0, y0).

    Housing goes to the corner closest to `housing_bearing` (degrees, from waste towards housing,
    chosen from the wind climatology); dairy farms, manure and lagoons go to the opposite side.
    Local coordinates a (along x) and b (along y) are measured from the housing corner.
    Returns polygons, in-site pivots (centre, radius), internal roads and the gate point.
    """
    bx, by = math.sin(math.radians(housing_bearing)), math.cos(math.radians(housing_bearing))
    fx, fy = bx >= 0, by >= 0

    def X(a):
        return x0 + (W - a if fx else a)

    def Y(b):
        return y0 + (H - b if fy else b)

    def R(a0, b0, a1, b1):
        xs = sorted([X(a0), X(a1)])
        ys = sorted([Y(b0), Y(b1)])
        return rect(xs[0], ys[0], xs[1], ys[1])

    B = buffer_m
    Z = {}
    Z["housing"] = R(B, B, B + 1200, B + 1000)                      # 120 ha + services
    Z["admin"] = R(B, B + 1100, B + 400, B + 1600)                  # 20 ha
    Z["logistics"] = R(B + 500, B + 1100, B + 1000, B + 1600)       # 25 ha
    Z["green_buffer"] = R(B + 1200, B, B + 1500, B + 1600)          # shelterbelt between housing and process
    Z["factory"] = R(B + 1600, B, B + 2400, B + 500)                # 40 ha
    Z["feed"] = R(B + 1600, B + 600, B + 2600, B + 1100)            # 50 ha
    Z["vet"] = R(B + 2700, B, B + 3000, B + 500)                    # 15 ha
    Z["water"] = R(B + 2700, B + 600, B + 3000, B + 1100)           # 15 ha
    Z["solar"] = R(B, B + 1800, B + 1100, B + 2500)                 # 77 ha
    farms = []
    for b0 in (B + 1800, B + 2500, B + 3200):
        for a0 in (B + 1600, B + 2800):
            if b0 + 500 <= H - B:
                farms.append(R(a0, b0, a0 + 1000, b0 + 500))      # 6 x 50 ha
    Z["farms"] = farms
    Z["manure"] = R(W - B - 800, H - B - 1100, W - B, H - B - 600)   # 40 ha
    Z["lagoons"] = R(W - B - 800, H - B - 500, W - B, H - B)         # 40 ha
    Z["site"] = rect(x0, y0, x0 + W, y0 + H)

    taken = [Z[k] for k in ["housing", "admin", "logistics", "green_buffer", "factory", "feed", "vet", "water",
                            "solar", "manure", "lagoons"]] + farms

    def bbox(poly):
        xs = [p[0] for p in poly]
        ys = [p[1] for p in poly]
        return min(xs), min(ys), max(xs), max(ys)

    boxes = [bbox(p) for p in taken]
    pivots = []
    step = 2 * pivot_r + 40
    yy = y0 + B + pivot_r
    while yy + pivot_r <= y0 + H - B:
        xx = x0 + B + pivot_r
        while xx + pivot_r <= x0 + W - B:
            q = (xx - pivot_r - 60, yy - pivot_r - 60, xx + pivot_r + 60, yy + pivot_r + 60)
            if all(q[2] < a or q[0] > c or q[3] < b or q[1] > d for a, b, c, d in boxes):
                pivots.append((xx, yy))
            xx += step
        yy += step
    roads = {"ring_road": [(x0 + 60, y0 + 60), (x0 + W - 60, y0 + 60), (x0 + W - 60, y0 + H - 60),
                           (x0 + 60, y0 + H - 60), (x0 + 60, y0 + 60)]}
    yb = Y(B + 1700)
    roads["spine_boulevard"] = [(x0 + 60, yb), (x0 + W - 60, yb)]
    for a in (B + 1550, B + 2700):
        roads["cross_road_%d" % int(a)] = [(X(a), y0 + 60), (X(a), y0 + H - 60)]
    if gate_side in ("W", "E"):
        gate = ({"W": x0, "E": x0 + W}[gate_side], yb)
    else:
        gate = (X(B + 1550), {"S": y0, "N": y0 + H}[gate_side])
    return {"zones": Z, "pivots": pivots, "pivot_r": pivot_r, "roads": roads, "gate": gate}


def fodder_estate(ok_mask, site_mask, T_c, T_f, cell, target_ha, pivot_r=400.0, max_km=20.0):
    """Place centre pivots (radius pivot_r) on land where every cell of the pivot square is allowed,
    nearest to the site first, until target_ha is reached. Returns list of (x, y)."""
    r_cells = int(math.ceil(pivot_r / cell))
    side = 2 * r_cells
    okf = ok_mask & ~ndi.binary_dilation(site_mask, iterations=max(1, int(200 / cell)))
    ii = np.pad(okf.astype(int), ((1, 0), (1, 0))).cumsum(0).cumsum(1)
    dist = ndi.distance_transform_edt(~site_mask) * cell
    H, W = ok_mask.shape
    cand = []
    for r in range(0, H - side, max(1, side // 2)):
        for c in range(0, W - side, max(1, side // 2)):
            cnt = ii[r + side, c + side] - ii[r, c + side] - ii[r + side, c] + ii[r, c]
            if cnt == side * side:
                d = dist[r + r_cells, c + r_cells]
                if d <= max_km * 1000:
                    cand.append((d, r, c))
    cand.sort()
    taken = np.zeros_like(ok_mask)
    out = []
    area = math.pi * pivot_r ** 2 / 1e4
    for d, r, c in cand:
        if taken[r:r + side, c:c + side].any():
            continue
        taken[max(0, r - 1):r + side + 1, max(0, c - 1):c + side + 1] = True
        out.append((T_c + (c + r_cells) * cell, T_f - (r + r_cells) * cell))
        if len(out) * area >= target_ha:
            break
    return out


# ----------------------------------------------------------------------------
# 8  network routing (Dijkstra, no external packages)
# ----------------------------------------------------------------------------
SPEED = {2: 80.0, 3: 60.0, 4: 40.0, "access": 40.0}


def build_graph(lines, snap=60.0):
    """lines: list of (coords [(x,y),...], road_type). Returns nodes array and adjacency dict."""
    key = {}
    nodes = []

    def nid(p):
        k = (round(p[0] / snap), round(p[1] / snap))
        if k not in key:
            key[k] = len(nodes)
            nodes.append(p)
        return key[k]

    adj = {}
    for coords, t in lines:
        sp = SPEED.get(t, 40.0)
        for a, b in zip(coords[:-1], coords[1:]):
            i, j = nid(a), nid(b)
            if i == j:
                continue
            d = math.hypot(b[0] - a[0], b[1] - a[1])
            tm = d / 1000.0 / sp * 60.0
            adj.setdefault(i, []).append((j, d, tm))
            adj.setdefault(j, []).append((i, d, tm))
    return np.array(nodes), adj


def connect_components(nodes, adj, max_gap=3000.0):
    """Join disconnected parts of the road graph with short links (data gaps at junctions)."""
    from scipy.spatial import cKDTree
    n = len(nodes)
    comp = -np.ones(n, int)
    c = 0
    for s in range(n):
        if comp[s] >= 0 or s not in adj:
            continue
        stack = [s]
        comp[s] = c
        while stack:
            u = stack.pop()
            for v, _, _ in adj.get(u, []):
                if comp[v] < 0:
                    comp[v] = c
                    stack.append(v)
        c += 1
    sizes = np.bincount(comp[comp >= 0])
    main = int(np.argmax(sizes))
    tree = cKDTree(nodes[comp == main])
    main_idx = np.where(comp == main)[0]
    links = 0
    for k in range(c):
        if k == main:
            continue
        idx = np.where(comp == k)[0]
        d, j = tree.query(nodes[idx])
        b = int(np.argmin(d))
        if d[b] <= max_gap:
            i, jj = int(idx[b]), int(main_idx[j[b]])
            tm = d[b] / 1000.0 / 30.0 * 60.0
            adj.setdefault(i, []).append((jj, float(d[b]), tm))
            adj.setdefault(jj, []).append((i, float(d[b]), tm))
            links += 1
    return links


def dijkstra(adj, src, weight=2):
    dist = {src: 0.0}
    prev = {}
    pq = [(0.0, src)]
    while pq:
        d, u = heapq.heappop(pq)
        if d > dist.get(u, 1e18):
            continue
        for v, ln, tm in adj.get(u, []):
            nd = d + (tm if weight == 2 else ln)
            if nd < dist.get(v, 1e18):
                dist[v] = nd
                prev[v] = u
                heapq.heappush(pq, (nd, v))
    return dist, prev


def path_to(prev, src, dst):
    p = [dst]
    while p[-1] != src:
        if p[-1] not in prev:
            return None
        p.append(prev[p[-1]])
    return p[::-1]


def path_length(adj, path):
    L = T = 0.0
    for a, b in zip(path[:-1], path[1:]):
        e = min((e for e in adj[a] if e[0] == b), key=lambda e: e[2])
        L += e[1]
        T += e[2]
    return L, T


# ----------------------------------------------------------------------------
# geometry helpers without shapely
# ----------------------------------------------------------------------------
def nearest_on_lines(lines, pt):
    """lines: list of coordinate lists; returns (distance, (x, y), line_index)."""
    best = (1e30, None, -1)
    px, py = pt
    for li, coords in enumerate(lines):
        a = np.asarray(coords, float)
        if len(a) < 2:
            continue
        p0, p1 = a[:-1], a[1:]
        d = p1 - p0
        L2 = (d ** 2).sum(1)
        t = np.clip(((px - p0[:, 0]) * d[:, 0] + (py - p0[:, 1]) * d[:, 1]) / np.where(L2 > 0, L2, 1), 0, 1)
        q = p0 + d * t[:, None]
        dist = np.hypot(q[:, 0] - px, q[:, 1] - py)
        k = int(np.argmin(dist))
        if dist[k] < best[0]:
            best = (float(dist[k]), (float(q[k, 0]), float(q[k, 1])), li)
    return best


# ----------------------------------------------------------------------------
# full pipeline (pure numpy) used by the script, the notebook and the toolbox
# ----------------------------------------------------------------------------
def run_pipeline(L, cell, x0, y1, roads, grid_mask, state_mask, wind_series, cities_xy,
                 keys=None, importance=None, P=None, rasterize_lines=None, log=print):
    """
    L            dict of grids (see build_factors) on a north-up grid with upper-left corner (x0, y1)
    roads        list of (coords, road_type) in the grid CRS (GRIP4 types 1-4)
    grid_mask    power-line raster mask
    state_mask   study-area mask
    wind_series  [(month, u, v)] from ERA5-Land
    cities_xy    {name: (x, y)} market centres in the grid CRS (first one is used for ranking)
    rasterize_lines(list_of_coords) -> bool mask   (I/O layer supplies it: rasterio or arcpy)
    """
    P = dict(DEFAULTS, **(P or {}))
    keys = keys or KEYS
    importance = dict(DEFAULT_IMPORTANCE, **(importance or {}))
    H, W = state_mask.shape
    roads_mask = rasterize_lines([c for c, t in roads])
    major_mask = rasterize_lines([c for c, t in roads if t <= 3])
    log("factors and constraints")
    F = build_factors(L, cell, roads_mask, grid_mask, state_mask, P)
    buildable, C = build_constraints(L, F, state_mask, P)
    S = score_criteria(L, F, state_mask, P)
    M = pairwise_from_scores(keys, importance)
    w, lam, ci, cr, cr_al = ahp(M)
    log("AHP CR = %.4f" % cr)
    idx, cls, br = wlc(S, keys, w, buildable, state_mask)
    cell_km2 = cell * cell / 1e6
    res = {"cell_m": cell, "state_km2": float(state_mask.sum() * cell_km2), "keys": keys,
           "weights": {k: float(w[i]) for i, k in enumerate(keys)}, "lam": lam, "ci": ci, "cr": cr, "cr_al": cr_al,
           "breaks": br.tolist(), "buildable_km2": float((buildable & state_mask).sum() * cell_km2),
           "constraints_km2": {k: float((v & state_mask).sum() * cell_km2) for k, v in C.items()},
           "class_km2": {str(c): float((cls == c).sum() * cell_km2) for c in range(1, 6)},
           "pop_total": float((L["pop"] * P["pop_scale"])[state_mask].sum()), "params": P}

    log("candidate regions")
    regmap, regions = candidate_regions(cls, buildable, idx, cell, P["min_region_km2"], 4)
    res["candidate_class_used"] = 4
    if not regions:
        regmap, regions = candidate_regions(cls, buildable, idx, cell, P["min_region_km2"], 3)
        res["candidate_class_used"] = 3
    if not regions:
        raise RuntimeError("No candidate region of at least %g km2 was found." % P["min_region_km2"])

    from scipy.spatial import cKDTree
    lines = [(list(map(tuple, c)), t) for c, t in roads if len(c) >= 2]
    nodes, adj = build_graph(lines)
    res["graph_links_added"] = connect_components(nodes, adj)
    tree = cKDTree(nodes)
    city_node = {k: int(tree.query(v)[1]) for k, v in cities_xy.items()}
    first_city = list(cities_xy)[0]
    kdist, _ = dijkstra(adj, city_node[first_city])
    xy = lambda r, c: (x0 + (c + 0.5) * cell, y1 - (r + 0.5) * cell)
    for R in regions:
        m = regmap == R["id"]
        x, y = xy(R["row"], R["col"])
        d, j = tree.query((x, y))
        R.update(x=x, y=y, road_gap_km=float(d / 1000),
                 travel_min_market=float(kdist.get(int(j), 1e9) + d / 1000 / 30 * 60),
                 mean_lst=float(np.nanmean(L["lst_c"][m])), mean_dist_water_km=float(F["dist_water_m"][m].mean() / 1000),
                 mean_dist_road_km=float(F["dist_road_m"][m].mean() / 1000))
        per = m.sum() - ndi.binary_erosion(m).sum()
        R["compactness"] = float(4 * math.pi * m.sum() / max(per, 1) ** 2)
    nrm = lambda a: (a - a.min()) / (a.max() - a.min()) if a.max() > a.min() else np.ones_like(a)
    ai = np.array([r["mean_index"] for r in regions])
    tt = np.array([r["travel_min_market"] for r in regions])
    ar = np.array([r["area_km2"] for r in regions])
    cp = np.array([r["compactness"] for r in regions])
    sc = 0.55 * nrm(ai) + 0.25 * (1 - nrm(np.minimum(tt, 240))) + 0.10 * nrm(np.minimum(ar, 300)) + 0.10 * nrm(cp)
    for r, s in zip(regions, sc):
        r["rank_score"] = float(s)
    regions.sort(key=lambda r: -r["rank_score"])
    for i, r in enumerate(regions):
        r["rank"] = i + 1

    log("placing the %g x %g m core" % (P["site_w_m"], P["site_h_m"]))
    major_dist = dist_m(major_mask, cell)
    wr, wc = int(P["site_h_m"] / cell), int(P["site_w_m"] / cell)
    for R in regions:
        m = regmap == R["id"]
        bw = None
        for thr in (1.0, 0.98, 0.95):
            bw = best_window(m, idx, buildable & (major_dist > 150), wr, wc, thr)
            if bw:
                break
        R["site_fit"] = bool(bw)
        if bw:
            R["window_mean"], R["window_r"], R["window_c"], R["window_inside"] = bw
    fit = [R for R in regions if R["site_fit"]]
    if not fit:
        raise RuntimeError("No candidate region can hold the %g x %g m core; reduce the core size." %
                           (P["site_w_m"], P["site_h_m"]))
    wm = np.array([R["window_mean"] for R in fit])
    for R, v in zip(fit, nrm(wm)):
        R["final_score"] = float(0.5 * v + 0.5 * R["rank_score"])
    best = max(fit, key=lambda R: R["final_score"])
    for R in regions:
        R["selected"] = R is best
    r0, c0 = best["window_r"], best["window_c"]
    sx0, sy1 = x0 + c0 * cell, y1 - r0 * cell
    sx1, sy0 = sx0 + wc * cell, sy1 - wr * cell
    res["site"] = {"x0": sx0, "y0": sy0, "x1": sx1, "y1": sy1, "inside_fraction": best["window_inside"],
                   "region_id": best["id"], "region_rank": best["rank"],
                   "mean_index": float(np.nanmean(idx[r0:r0 + wr, c0:c0 + wc]))}

    log("master plan, fodder estate and routes")
    wind = wind_stats(wind_series)
    res["wind"] = {k: v for k, v in wind.items() if k not in ("from_deg", "speed")}
    major_lines = [c for c, t in lines if t <= 3] or [c for c, t in lines]
    cx, cy = (sx0 + sx1) / 2, (sy0 + sy1) / 2
    _, pr, _ = nearest_on_lines(major_lines, (cx, cy))
    dxr, dyr = pr[0] - cx, pr[1] - cy
    gate_side = ("E" if dxr > 0 else "W") if abs(dxr) > abs(dyr) else ("N" if dyr > 0 else "S")
    plan = master_plan(sx0, sy0, sx1 - sx0, sy1 - sy0, wind["housing_bearing_deg"], gate_side)
    site_mask = np.zeros((H, W), bool)
    site_mask[r0:r0 + wr, c0:c0 + wc] = True
    fodder_ok = (state_mask & ~C["built_up"] & ~C["water_or_wetland"] & ~C["flood_prone"] & ~C["forest"] &
                 ~C["urban_core_buffer"] & (L["slope_pct"] <= 5) & ~C["nile_riparian_buffer"])
    in_site_ha = len(plan["pivots"]) * math.pi * plan["pivot_r"] ** 2 / 1e4
    plan["estate_pivots"] = fodder_estate(fodder_ok, site_mask, x0, y1, cell, P["fodder_target_ha"] - in_site_ha,
                                          plan["pivot_r"])
    res["pivots_in_site"] = len(plan["pivots"])
    res["pivots_estate"] = len(plan["estate_pivots"])
    res["fodder_ha"] = (res["pivots_in_site"] + res["pivots_estate"]) * math.pi * plan["pivot_r"] ** 2 / 1e4
    gd, gp, _ = nearest_on_lines(major_lines, plan["gate"])
    access = [tuple(plan["gate"]), gp]
    res["gate_side"] = gate_side
    res["access_road_km"] = gd / 1000
    gnode = len(nodes)
    jn = int(tree.query(gp)[1])
    tm = gd / 1000 / 40 * 60
    adj.setdefault(gnode, []).append((jn, gd, tm))
    adj.setdefault(jn, []).append((gnode, gd, tm))
    allnodes = np.vstack([nodes, [plan["gate"]]])
    _, prev = dijkstra(adj, gnode)
    routes = []
    for city, cn in city_node.items():
        p = path_to(prev, gnode, cn)
        if p is None:
            continue
        Lm, Tm = path_length(adj, p)
        routes.append({"city": city, "length_km": round(Lm / 1000, 1), "time_min": round(Tm, 0),
                       "coords": [tuple(map(float, allnodes[i])) for i in p]})
    res["routes"] = [{k: v for k, v in r.items() if k != "coords"} for r in routes]

    sm = site_mask
    dsite = dist_m(sm, cell)
    ring5, ring10 = (dsite <= 5000) & ~sm, (dsite <= 10000) & ~sm
    lu_v, lu_c = np.unique(L["lulc"][sm], return_counts=True)
    so_v, so_c = np.unique(L["soil"][sm], return_counts=True)
    res["eia"] = {
        "site_area_ha": float((sx1 - sx0) * (sy1 - sy0) / 1e4),
        "mean_lst_c": float(np.nanmean(L["lst_c"][sm])), "state_mean_lst_c": float(np.nanmean(L["lst_c"][state_mask])),
        "min_hand_m": float(L["hand_m"][sm].min()), "mean_slope_pct": float(L["slope_pct"][sm].mean()),
        "dist_nile_km": float(F["dist_water_m"][sm].min() / 1000),
        "dist_urban_core_km": float(F["dist_urban_core_m"][sm].min() / 1000),
        "dist_village_km": float(F["dist_built_m"][sm].min() / 1000),
        "cropland_ha": float((L["crop_pct"][sm] / 100).sum() * cell * cell / 1e4),
        "tree_cover_ha": float((L.get("tree_pct", np.zeros_like(idx))[sm] / 100).sum() * cell * cell / 1e4),
        "pop_within_5km": float((L["pop"][ring5] * P["pop_scale"]).sum()),
        "pop_within_10km": float((L["pop"][ring10] * P["pop_scale"]).sum()),
        "landcover_share": {CGLS_NAMES.get(int(v), str(int(v))): round(float(c) / sm.sum() * 100, 1) for v, c in zip(lu_v, lu_c)},
        "soil_share": {SOIL_NAMES.get(int(v), str(int(v))): round(float(c) / sm.sum() * 100, 1) for v, c in zip(so_v, so_c)},
        "fodder_pct_10km": float(F["fodder_pct_10km"][sm].mean()),
        "dist_power_km": float(F["dist_power_m"][sm].min() / 1000),
        "dist_road_km": float(F["dist_road_m"][sm].min() / 1000),
    }
    grids = dict(idx=idx, cls=cls, buildable=buildable, regmap=regmap, state=state_mask, site_mask=site_mask)
    grids.update({"S_" + k: v for k, v in S.items()})
    grids.update({"F_" + k: v for k, v in F.items() if isinstance(v, np.ndarray)})
    grids.update({"C_" + k: v for k, v in C.items()})
    grids.update({"L_" + k: v for k, v in L.items()})
    vec = {"regions": regions, "site": [(sx0, sy0), (sx1, sy0), (sx1, sy1), (sx0, sy1), (sx0, sy0)], "plan": plan,
           "access": access, "routes": routes, "M": M.tolist(), "wind": wind}
    return res, grids, vec
