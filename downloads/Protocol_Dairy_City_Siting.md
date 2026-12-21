---
title: "Protocol: siting a dairy city with open Earth Engine data, AHP and hydrological screening"
subtitle: "Supporting protocol for SUSGEO-D-26-00169 (revision R1)"
---

# 1. Purpose and scope

This protocol describes, step by step, how the dairy-city site in Khartoum State was selected and planned, so that the work can be repeated for the same area or another one. Each step names the input, the operation, the parameters and the output, and points to the script or tool that runs it.

# 2. Study area and grid

1. Boundary: FAO GAUL 2015 level 1, Khartoum State (21,812 km²).
2. Projection: WGS 84 / UTM zone 36N (EPSG:32636).
3. Grid: 250 m cells, origin x = 346,500 m, y = 1,847,250 m, 693 columns × 1,228 rows. Continuous layers are aggregated by their mean, land cover by its mode.

# 3. Data download (raw data)

Run `gee_download.py` (or tool 1 *Set up Google Earth Engine* and tool 3 of the toolbox). The layers are written to `01_Raw_Data/Earth_Engine_250m`.

| Layer | Earth Engine asset | Use |
| --- | --- | --- |
| Elevation | NASA/NASADEM_HGT/001 | Height above the Nile, drainage network |
| Slope | CGIAR/SRTM90_V4 | Slope criterion and constraint |
| HAND and upstream area | MERIT/Hydro/v1_0_1 | Flood-prone constraint, khor channels |
| Surface water | JRC/GSW1_4 | Nile system, flood check |
| Rainfall | UCSB-CHG/CHIRPS/DAILY | Design storm |
| Land cover | COPERNICUS/Landcover/100m/Proba-V-C3/Global (2019) | Land use, cropland, forest |
| Built-up | JRC/GHSL/P2023A/GHS_BUILT_S (2020) | Urban cores and villages |
| Heat | MODIS/061/MOD11A2 (2019–2024) | Heat stress |
| Soil | OpenLandMap/SOL/SOL_TEXTURE-CLASS_USDA-TT_M/v02 | Soil |
| Population | WorldPop/GP/100m/pop (2020) | Labour |
| Wind | ECMWF/ERA5_LAND/MONTHLY_AGGR (2015–2024) | Master-plan zoning |
| Roads | GRIP4 Africa | Road access and routing |
| Power | Predicted power grid (Arderne et al., 2020) | Power |

# 4. Criteria and scores

Eleven criteria are scored 1 (poor) to 5 (best) by the rules in Table 2 of the article and `T01_Criteria_and_scoring.csv`. Distance criteria use fixed breaks; heat, fodder and labour use state-wide quintiles; the market score peaks 10–25 km from the urban cores.

# 5. AHP weights

1. Give each criterion an importance score *s* (water 5, flood 5, market 4.5, road 4.5, heat 4, fodder 4, slope 3.5, land use 3.5, soil 3, power 3, labour 2.5).
2. Build the pairwise matrix: *a_ij* = min{9, round[1 + 2(*s_i* − *s_j*)]} when *s_i* ≥ *s_j*, and *a_ij* = 1/*a_ji* otherwise.
3. Weights are the principal eigenvector; check CI = (λmax − n)/(n − 1) and CR = CI/RI with RI = 1.51 for n = 11. Accept CR < 0.10 (result: CR = 0.013).
4. The Excel workbooks in `02_Methods_and_Protocols/AHP` repeat the calculation (single-level matrix and a hierarchical version in four sheets).

# 6. Constraints

Eight constraints remove land: built-up land, water and wetland, a 1 km riparian strip, flood-prone land (height above the Nile < 4 m within 15 km of the river, or HAND < 1 m), slope > 8%, 3 km around urban cores, 1 km around villages, and forest.

# 7. Suitability and site selection

1. Suitability S = Σ *w_i* *x_i* on buildable cells; Jenks natural breaks give classes 2–5 (class 1 = constrained).
2. Classes 4–5 are cleaned by morphological opening and closing and grouped into regions of at least 20 km².
3. Regions are ranked by 0.55 × mean index + 0.25 × travel time to the nearest city + 0.10 × area + 0.10 × compactness.
4. A 5 × 4 km window (2,000 ha) is moved across all regions; it qualifies when at least 95% of its cells are buildable and it stays 150 m from primary and secondary roads. No window in the state is 100% buildable, which is why the 5% tolerance is needed.

# 8. Hydrological screening

1. Core (90 m): MERIT Hydro upstream area ≥ 1 km² marks khor channels; a corridor of 60 m on each side is kept free of buildings, waste stores and lagoons. Run `Dairy_City_Hydrology_GEE.js` or tool 4 of the toolbox.
2. Surface water: JRC Global Surface Water max extent (1984–2021) and the monthly history for July–October 2020.
3. Design storm: annual maximum of the core-mean daily CHIRPS rainfall, 1981–2024, fitted with a Gumbel distribution by the method of moments.
4. Runoff: SCS curve number 86 (bare sandy loam, hydrologic soil group B), Kirpich time of concentration (L = 4 km, slope 1.6%), one-hour burst and a triangular unit hydrograph.
5. State drainage network: NASADEM at 250 m, pits and depressions filled, Nile burned in by 15 m, D8 flow direction and accumulation (pysheds, `drainage_network_state.py`, or ArcGIS Spatial Analyst in tool 4); channels with catchments ≥ 25 km² are kept and classed at 100, 500 and 2,000 km².

# 9. Master plan, routes and water demand

1. Zones: six 50 ha farm clusters, milk plant, feed mill, manure and biogas, lagoons, water treatment, housing, administration, veterinary centre, logistics, solar plant and a 48 ha shelterbelt, laid out by the ERA5-Land wind (processing and farms downwind of housing) and placed off the drainage corridors.
2. Routes: least-time paths from the main gate to the three city centres on GRIP4 roads at 80, 60 and 40 km/h (Dijkstra).
3. Water demand: 15,000 m³ per hectare per year for fodder, 150 L per day per head and per resident, 1.5 L of water per litre of milk.

# 10. Checks

1. Sensitivity: each weight ±20% with the others rescaled (22 runs).
2. Platform check: the Earth Engine script repeats the model and is compared with the Python results over the core.
3. Environmental screening: ten indicators rated low, medium or high, each with a mitigation measure (Table S4).

# 11. Outputs

Geodatabase layers and rasters (`03_Processed_Data`), result tables, the seven maps (`05_Maps_PDF`) and the article figures (`06_Journal_Figures`).
