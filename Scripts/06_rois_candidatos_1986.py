# -*- coding: utf-8 -*-
"""06 - ROIs CANDIDATOS NO SUPERVISADOS PARA 1986 (k-means -> poligonos)
Genera subclusters espectrales sobre el stack 1986 corregido para que el
autor los etiquete (campo 'clase' 1..6) en QGIS sobre el composite RGB.
Coincide con el flujo subclases->merge del proyecto."""
import os, json
import numpy as np, rasterio
from rasterio.features import shapes
import geopandas as gpd
from shapely.geometry import shape

RAIZ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
STACK = os.path.join(RAIZ, "Correccion_Procesamiento", "Descargas", "stack_medoid_antihaze_P1986.tif")
DIR = os.path.join(RAIZ, "Correccion_Procesamiento", "Entrenamiento_1986")
os.makedirs(DIR, exist_ok=True)
K = 15            # subclusters espectrales (el autor los agrupa en 6)
SEM = 42
MAX_FIT = 120000  # muestra para ajustar k-means
AREA_MIN_PX, AREA_MAX_PX = 6, 1500   # filtra parches diminutos y mezclas grandes
POR_CLUSTER = 10  # poligonos candidatos por subcluster

with rasterio.open(STACK) as src:
    datos = src.read().astype("float32")
    perfil, transform, crs, nodata = src.profile, src.transform, src.crs, src.nodata
nb, alto, ancho = datos.shape
X = datos.reshape(nb, -1).T
valido = ~(np.isclose(X, nodata).any(axis=1) | np.isnan(X).any(axis=1))

from sklearn.preprocessing import StandardScaler
from sklearn.cluster import MiniBatchKMeans
Xv = X[valido]
scaler = StandardScaler().fit(Xv)
Xs = scaler.transform(Xv)
rng = np.random.default_rng(SEM)
fit_idx = rng.choice(Xs.shape[0], min(MAX_FIT, Xs.shape[0]), replace=False)
km = MiniBatchKMeans(n_clusters=K, random_state=SEM, batch_size=4096, n_init=10)
km.fit(Xs[fit_idx])
lab = km.predict(Xs) + 1   # 1..K

clus = np.zeros(X.shape[0], dtype="int32")
clus[valido] = lab
clus2d = clus.reshape(alto, ancho)

# raster de clusters
perfil_c = perfil.copy()
perfil_c.update(count=1, dtype="int32", nodata=0, compress="lzw")
ruta_clus = os.path.join(DIR, "subclusters_1986.tif")
with rasterio.open(ruta_clus, "w", **perfil_c) as d:
    d.write(clus2d, 1)

# vectorizar y muestrear poligonos candidatos
polys = []
for geom, val in shapes(clus2d, mask=(clus2d > 0), transform=transform):
    if val == 0:
        continue
    g = shape(geom)
    area_px = g.area / (abs(transform.a) * abs(transform.e))
    if AREA_MIN_PX <= area_px <= AREA_MAX_PX:
        # compacidad: area/perimetro^2 (mayor = mas compacto/homogeneo)
        comp = g.area / (g.length ** 2 + 1e-9)
        polys.append({"cluster": int(val), "area_px": int(area_px),
                      "compacidad": comp, "geometry": g})

gdf = gpd.GeoDataFrame(polys, crs=crs)
# por cluster, los mas compactos
sel = (gdf.sort_values("compacidad", ascending=False)
          .groupby("cluster").head(POR_CLUSTER).copy())
sel["clase"] = 0   # <-- el autor rellena 1..6 en QGIS
sel = sel[["cluster", "area_px", "clase", "geometry"]].reset_index(drop=True)
ruta_shp = os.path.join(DIR, "ROIs_candidatos_1986.shp")
sel.to_file(ruta_shp)

print("Subclusters raster:", ruta_clus)
print("ROIs candidatos:", ruta_shp, "| poligonos:", len(sel))
print("Poligonos por cluster:", json.dumps({int(k): int(v) for k, v in sel["cluster"].value_counts().sort_index().items()}))

# quicklook: composite RGB + centroides de candidatos coloreados por cluster
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
desc_idx = {d: i for i, d in enumerate(perfil.get("descriptions", []) or [])}
with rasterio.open(STACK) as src:
    descs = list(src.descriptions)
ri = [descs.index(b) for b in (["SR_B3","SR_B2","SR_B1"] if "SR_B1" in descs else ["RED","GREEN","BLUE"])] \
     if any(x in descs for x in ["SR_B1","RED"]) else [2,1,0]
rgb = np.stack([datos[i] for i in ri], -1)
rgb = np.clip(rgb/0.25, 0, 1); rgb[~valido.reshape(alto,ancho)] = 1
fig, ax = plt.subplots(figsize=(10,8)); ax.imshow(rgb)
cen = sel.geometry.centroid
import matplotlib.cm as cm
cols = cm.get_cmap("tab20", K)
for c in range(1, K+1):
    m = sel["cluster"] == c
    xs = [(p.x - transform.c)/transform.a for p in cen[m]]
    ys = [(p.y - transform.f)/transform.e for p in cen[m]]
    ax.scatter(xs, ys, s=14, color=cols(c-1), label=f"c{c}")
ax.set_title("ROIs candidatos 1986 (centroides por subcluster) sobre composite")
ax.legend(ncol=5, fontsize=7, loc="lower left"); ax.axis("off")
fig.savefig(os.path.join(DIR, "ROIs_candidatos_1986.png"), dpi=130, bbox_inches="tight")
print("FIN_OK")
