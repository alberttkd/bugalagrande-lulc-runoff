# -*- coding: utf-8 -*-
"""33 - Vías de OpenStreetMap como variables explicativas para el modelado MOLUSCE (script 31 --vias).

Insumo: Datos_Referencia/OSM/vias_osm_bugalagrande.json, respuesta de Overpass API (way["highway"] en la caja de la
grilla + 0,005°), descargada el 2026-12-06 (marca osm_base en el propio archivo). Datos © colaboradores de
OpenStreetMap, licencia ODbL.
Se ejecuta con python -I y la ruta del JSON como argumento (archivo externo tratado como dato).

Clases:
  principales  motorway, trunk, primary, secondary, tertiary (y sus *_link)
  todas        las anteriores + unclassified, residential, living_street, service, track, road
  (se excluyen senderos y vías peatonales: path, footway, steps, cycleway, bridleway, pedestrian, y las
   proposed/construction/abandoned)
Salidas (grilla EPSG:32618, 30 m): Salidas_v3/oe2/modelado_vias/{factor_distancia_vias_principales_m.tif,
factor_distancia_vias_todas_m.tif, vias_osm_resumen.csv, vias_osm_principales.gpkg}
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from scipy.ndimage import distance_transform_edt
from shapely.geometry import LineString, mapping
from shapely.ops import transform as stransform
from pyproj import Transformer

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; ENT = V3 / "oe2" / "entradas_molusce"
OUT = V3 / "oe2" / "modelado_vias"; OUT.mkdir(exist_ok=True)
src = Path(sys.argv[1])
PRINC = {"motorway", "trunk", "primary", "secondary", "tertiary"}
PRINC |= {c + "_link" for c in PRINC}
OTRAS = {"unclassified", "residential", "living_street", "service", "track", "road"}

d = json.load(open(src, encoding="utf-8"))
osm_base = d.get("osm3s", {}).get("timestamp_osm_base")
tr = Transformer.from_crs(4326, 32618, always_xy=True)
with rasterio.open(ENT / "lulc_1986.tif") as s:
    perfil = s.profile; soporte = s.read(1) > 0
geo = {"principales": [], "todas": []}; filas = []
for e in d["elements"]:
    if e.get("type") != "way" or "geometry" not in e:
        continue
    h = e.get("tags", {}).get("highway", "")
    if h not in PRINC and h not in OTRAS:
        continue
    ln = LineString([(p["lon"], p["lat"]) for p in e["geometry"]])
    if ln.length == 0:
        continue
    g = stransform(tr.transform, ln)
    geo["todas"].append(g)
    if h in PRINC:
        geo["principales"].append(g)
    filas.append({"highway": h, "km": g.length / 1000, "superficie": e.get("tags", {}).get("surface", "")})

res = pd.DataFrame(filas).groupby("highway").agg(tramos=("km", "size"), km=("km", "sum")).sort_values("km", ascending=False)
res["grupo"] = np.where(res.index.isin(PRINC), "principales", "secundarias/locales")
res.round(1).to_csv(OUT / "vias_osm_resumen.csv", encoding="utf-8-sig")

pf = dict(perfil, dtype="float32", nodata=-9999.0, compress="lzw")
diag = {"fuente": str(src.name), "osm_base": osm_base, "tramos_usados": len(filas)}
for k, gs in geo.items():
    m = rasterize(((mapping(g), 1) for g in gs), out_shape=soporte.shape, transform=perfil["transform"],
                  fill=0, all_touched=True, dtype="uint8") > 0
    dist = distance_transform_edt(~m) * 30.0
    with rasterio.open(OUT / f"factor_distancia_vias_{k}_m.tif", "w", **pf) as o:
        o.write(np.where(soporte, dist, -9999.0).astype("float32"), 1)
    diag[k] = {"km_total": round(sum(g.length for g in gs) / 1000, 1), "pixeles_via_en_cuenca": int((m & soporte).sum()),
               "dist_media_cuenca_m": round(float(dist[soporte].mean()), 1),
               "dist_p90_cuenca_m": round(float(np.percentile(dist[soporte], 90)), 1)}
try:
    import geopandas as gpd
    gpd.GeoDataFrame(geometry=geo["principales"], crs=32618).to_file(OUT / "vias_osm_principales.gpkg", driver="GPKG")
except Exception as ex:  # el gpkg es solo para figuras
    diag["gpkg_error"] = str(ex)
json.dump(diag, open(OUT / "vias_osm_diag.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print(json.dumps(diag, ensure_ascii=False, indent=1)); print(res.round(1).head(15))
