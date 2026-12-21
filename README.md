# Siting a Dairy Production City · Khartoum State, Sudan

**Siting a Dairy Production City: A GIS-Based Multi-Criteria Spatial Suitability Assessment in Khartoum State, Sudan**
Mohamed A. Alkamel¹\*, Abdalgader Hmza Ibrahem Hmza², Eiman Eisa Ahmed Elhaj³

¹ Senior GIS Specialist, Khartoum, Sudan · ² Survey Engineer and GIS Specialist, Khartoum, Sudan · ³ Assistant Professor, Khartoum, Sudan
\* Corresponding author: Alkamelgis@gmail.com · ORCID [0009-0006-9050-8714](https://orcid.org/0009-0006-9050-8714)

**Live site:** https://alkamelgis.github.io/Dairy_City_Suitability_Khartoum/ (English and Arabic, `?lang=ar`)

Khartoum State lost most of its dairy herd in the war that began in April 2023. Eleven criteria weighted by AHP (CR = 0.013) and eight constraints, led by a flood rule that combines height above the Nile with HAND, show that only **12%** of the state is highly or very highly suitable for a dairy city. The selected **5 × 4 km core** in Um Badda has a mean index of **4.10 / 5**, lies **3.9 km** from the White Nile and reaches all three cities within **55 min**. Its khors are kept as **154 ha** of drainage corridors; water demand is about **87,300 m³/day**, 95% of it for fodder. The work supports **SDG 2** and **SDG 6**.

| Page | What it is |
|---|---|
| [`/`](index.html) | Landing page with an animated hexagon map |
| [`/story/`](story/) | A guided story in seventeen steps (English and Arabic) |
| [`/web/`](web/) | Interactive map: hexagon layers, 26 rasters, 16 vector layers, live satellite layers, candidate regions, the core and its plan, **live AHP re-weighting**, and a water panel |
| [`/data/`](data/) | GeoJSON layers, CSV tables, AHP workbook, GIS database, Earth Engine code, ArcGIS Pro toolbox |
| [`/paper/`](paper/) | Highlights, abstract (English and Arabic), hydrology table, figures, citation |

## Rebuild the site data

```bash
pip install numpy geopandas rasterio pyproj shapely pillow
python scripts/build_site_data.py <run folder> <Dairy_City_Khartoum.gpkg> <Rasters folder>
```

The model itself: `scripts/gee_download.py` (inputs from Google Earth Engine) → `scripts/run_dairy_model.py` (uses `scripts/dairy_core.py`).

## Deploy

GitHub Pages from GitHub Actions (`.github/workflows/pages.yml`). In the repository: *Settings → Pages → Source: GitHub Actions*.

## Licence

Code MIT · data, maps and text CC BY 4.0. Input datasets keep their providers' licences.
