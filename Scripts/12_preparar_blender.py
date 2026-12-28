# -*- coding: utf-8 -*-
"""12 - Insumos para render 3D en Blender (DEM + texturas por periodo).

Salidas en Salidas_v2/blender/insumos/:
  dem_ds.npy      DEM Copernicus GLO-30 (m) remuestreado cada DS píxeles, NaN fuera de la cuenca
  mascara_ds.npy  máscara de la cuenca (AOI rasterizada) en la grilla reducida
  meta.json       tamaño, resolución, factor DS y extensión EPSG:32618
  tex_real_<P>.png   color real (RED-GREEN-BLUE) con estiramiento 1–99 % y gamma; huecos de nubes
                     dentro de la cuenca rellenados con el vecino válido más cercano (solo cosmético)
  tex_clas_<P>.png   clasificación SVM filtrada; sin dato dentro de la cuenca = gris
Uso: python 12_preparar_blender.py [v2|v3]   (versión de la clasificación; por defecto v3)
"""
from pathlib import Path
import json, sys
import numpy as np
import rasterio
import geopandas as gpd
from rasterio.features import rasterize
from scipy.ndimage import distance_transform_edt
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parents[1]
PROY = RAIZ.parent
OUT = RAIZ / "Salidas_v2" / "blender" / "insumos"
OUT.mkdir(parents=True, exist_ok=True)
DS = 1
VERSION = sys.argv[1] if len(sys.argv) > 1 else "v3"
COL = {0: (189, 189, 189), 1: (27, 94, 32), 2: (21, 101, 192), 3: (176, 141, 87),
       4: (156, 204, 101), 5: (216, 27, 96), 6: (253, 216, 53)}

with rasterio.open(PROY / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif") as d:
    dem = d.read(1).astype("float32")
    tr, crs, H, W = d.transform, d.crs, d.height, d.width
aoi = gpd.read_file(PROY / "Sub_Cuenca" / "SubCuencas_ZE.shp").to_crs(crs)
mask = rasterize([(g, 1) for g in aoi.geometry], out_shape=(H, W), transform=tr, fill=0,
                 all_touched=True, dtype="uint8").astype(bool)

dem_ds = np.where(mask, dem, np.nan)[::DS, ::DS]
np.save(OUT / "dem_ds.npy", dem_ds)
np.save(OUT / "mascara_ds.npy", mask[::DS, ::DS])
json.dump({"H": H, "W": W, "DS": DS, "res_m": tr.a, "x0": tr.c, "y0": tr.f,
           "z_min": float(np.nanmin(dem_ds)), "z_max": float(np.nanmax(dem_ds)), "crs": "EPSG:32618",
           "clasificacion_version": VERSION},
          open(OUT / "meta.json", "w"), indent=2)


def rellenar(arr, validos):
    idx = distance_transform_edt(~validos, return_distances=False, return_indices=True)
    return arr[tuple(idx)]


for per in ["P1986", "P2001", "P2025"]:
    with rasterio.open(RAIZ / "Descargas" / f"stack_medoid_antihaze_{per}.tif") as s:
        desc = list(s.descriptions)
        rgb = np.stack([s.read(desc.index(b) + 1) for b in ["RED", "GREEN", "BLUE", "NIR"]]).astype("float32")
        nod = s.nodata
    val = np.isfinite(rgb).all(0) & ~np.isclose(rgb, nod).any(0)
    rgb = np.stack([rellenar(b, val) for b in rgb])
    # sustracción de objeto oscuro por banda (p0.5 dentro de la cuenca): quita el sesgo aditivo de bruma
    rgb = np.stack([b - np.percentile(b[val & mask], 0.5) for b in rgb])
    # color natural: verde con 7 % de NIR, estiramiento COMÚN a las tres bandas (conserva el balance)
    r, g, b = rgb[0], 0.93 * rgb[1] + 0.07 * rgb[3], rgb[2]
    hi = np.percentile(np.stack([r, g, b])[:, val & mask], 99.8)
    out = np.clip(np.dstack([r, g, b]) / hi, 0, 1) ** (1 / 1.2)
    out[~mask] = 0.12
    plt.imsave(OUT / f"tex_real_{per}.png", out)

    with rasterio.open(RAIZ / f"Salidas_{VERSION}" / "clasificacion" / f"clas_{per}_svm_filtrado.tif") as s:
        c = s.read(1)
    tex = np.zeros((H, W, 3), dtype="uint8")
    for k, v in COL.items():
        tex[c == k] = v
    tex[~mask] = (30, 30, 30)
    plt.imsave(OUT / f"tex_clas_{per}.png", tex)
    print("ok", per)
print("ok insumos", OUT)
