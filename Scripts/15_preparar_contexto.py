# -*- coding: utf-8 -*-
"""15 - Insumos de contexto para los renders avanzados de Blender.

Salidas en Salidas_v2/blender/insumos/:
  dem_contexto.npy   (sin el interior de la cuenca, límite retraído 90 m) DSM Copernicus GLO-30 remuestreado a 90 m (EPSG:32618, bilineal) en la extensión
                     de la cuenca + búfer de 30 km; metadatos en contexto.json
  contorno_3d.json   anillo exterior del límite de la cuenca (x, y en km en el marco de Blender, z en m)
  anclas.json        puntos de anotación derivados del DEM (cota máxima, salida de la cuenca,
                     valle del río Cauca = zona baja y plana al oeste de la salida)
Marco de Blender (igual que 13/16): 1 unidad = 1 km, origen en el centro de la grilla de los stacks.
Uso: python 15_preparar_contexto.py
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):  # evita la base PROJ de PostGIS del sistema (incompatible)
    os.environ.pop(_v, None)
from pathlib import Path
import json
import numpy as np
import rasterio
import geopandas as gpd
from rasterio.merge import merge
from rasterio.warp import reproject, Resampling
from rasterio.transform import from_origin

RAIZ = Path(__file__).resolve().parents[1]
PROY = RAIZ.parent
INS = RAIZ / "Salidas_v2" / "blender" / "insumos"
meta = json.load(open(INS / "meta.json"))
H, W, RES, X0, Y0 = meta["H"], meta["W"], meta["res_m"], meta["x0"], meta["y0"]
CX, CY = X0 + W * RES / 2, Y0 - H * RES / 2          # centro de la grilla (m) = origen de Blender
BUF, RC = 30000.0, 90.0

# ---- DEM de contexto
teselas = sorted((PROY / "DEM_Copernicus_GLO30" / "teselas").glob("*.tif"))
srcs = [rasterio.open(t) for t in teselas]
mos, tr = merge(srcs); crs_src = srcs[0].crs
[s.close() for s in srcs]
cx0, cy1 = X0 - BUF, Y0 + BUF
cw = int(round((W * RES + 2 * BUF) / RC)); ch = int(round((H * RES + 2 * BUF) / RC))
ctr = from_origin(cx0, cy1, RC, RC)
ctx = np.full((ch, cw), np.nan, dtype="float32")
reproject(mos[0].astype("float32"), ctx, src_transform=tr, src_crs=crs_src, dst_transform=ctr,
          dst_crs="EPSG:32618", resampling=Resampling.bilinear, dst_nodata=np.nan)
# hueco bajo la cuenca (límite retraído 90 m): evita que el yeso atraviese la superficie de 30 m
from rasterio.features import rasterize as _ras
_aoi = gpd.read_file(PROY / "Sub_Cuenca" / "SubCuencas_ZE.shp").to_crs(32618).geometry.make_valid().union_all()
_hueco = _ras([(_aoi.buffer(-90), 1)], out_shape=ctx.shape, transform=ctr, fill=0).astype(bool)
ctx[_hueco] = np.nan
np.save(INS / "dem_contexto.npy", ctx)
json.dump({"x0": cx0, "y0": cy1, "res_m": RC, "H": ch, "W": cw, "buffer_m": BUF,
           "z_min": float(np.nanmin(ctx)), "z_max": float(np.nanmax(ctx)), "crs": "EPSG:32618",
           "origen_blender_m": [CX, CY]}, open(INS / "contexto.json", "w"), indent=2)
print("contexto", ctx.shape, np.nanmin(ctx), np.nanmax(ctx))

# ---- contorno 3D
with rasterio.open(PROY / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif") as d:
    dem = d.read(1); dtr = d.transform
aoi = gpd.read_file(PROY / "Sub_Cuenca" / "SubCuencas_ZE.shp").to_crs(32618)
geom = aoi.geometry.make_valid().union_all()
poly = max(geom.geoms, key=lambda g: g.area) if hasattr(geom, "geoms") else geom
ring = poly.exterior.simplify(15)
pts = []
for x, y in ring.coords:
    c, r = ~dtr * (x, y)
    r, c = int(np.clip(r, 0, H - 1)), int(np.clip(c, 0, W - 1))
    z = float(dem[max(r - 1, 0):r + 2, max(c - 1, 0):c + 2].max())  # máximo local: la línea no se hunde
    pts.append([(x - CX) / 1000, (y - CY) / 1000, z])
json.dump(pts, open(INS / "contorno_3d.json", "w"))
print("contorno", len(pts), "vértices")

# ---- anclas de anotación (todas derivadas del DEM)
def a_blender(r, c, z):
    x, y = dtr * (c + 0.5, r + 0.5)
    return [(x - CX) / 1000, (y - CY) / 1000, float(z)]

from rasterio.features import rasterize
mask = rasterize([(poly, 1)], out_shape=(H, W), transform=dtr, fill=0).astype(bool)
dm = np.where(mask & (dem > -1000), dem, np.nan)
rmax, cmax = np.unravel_index(np.nanargmax(dm), dm.shape)
rmin, cmin = np.unravel_index(np.nanargmin(dm), dm.shape)
anclas = {"cota_max": a_blender(rmax, cmax, dm[rmax, cmax]),
          "salida": a_blender(rmin, cmin, dm[rmin, cmin])}
# valle del Cauca: píxel de contexto más bajo y plano a 4–12 km al oeste/suroeste de la salida
sx, sy = dtr * (cmin + 0.5, rmin + 0.5)
best = None
for dx in np.arange(-12000, -3000, 600):
    for dy in np.arange(-6000, 6001, 600):
        c, r = ~ctr * (sx + dx, sy + dy)
        r, c = int(r), int(c)
        if 2 <= r < ch - 2 and 2 <= c < cw - 2:
            win = ctx[r - 2:r + 3, c - 2:c + 3]
            if np.isfinite(win).all():
                score = win.mean() + 5 * win.std()
                if best is None or score < best[0]:
                    best = (score, sx + dx, sy + dy, float(win.mean()))
anclas["valle_cauca"] = [(best[1] - CX) / 1000, (best[2] - CY) / 1000, best[3]]
json.dump(anclas, open(INS / "anclas.json", "w"), indent=2)
print("anclas", json.dumps(anclas))
