# -*- coding: utf-8 -*-
"""04 - PILOTO SVM P2001 (ver copia en Correccion_Procesamiento/Scripts)"""
import os, sys, zipfile, json
import numpy as np
import rasterio

RAIZ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
STACK = os.path.join(RAIZ, "Correccion_Procesamiento", "Descargas", "stack_medoid_antihaze_P2001.tif")
SCPX = os.path.join(RAIZ, "L7", "Entrenamiento", "taining.scpx")
DIR_SALIDA = os.path.join(RAIZ, "Correccion_Procesamiento", "Clasificacion")
CAMPO = "macroclass_id"
MAX_POR_CLASE = 3000
SEMILLA = 42

os.makedirs(DIR_SALIDA, exist_ok=True)
log = open(os.path.join(DIR_SALIDA, "metricas_P2001_piloto.txt"), "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); log.write(s + "\n"); log.flush()

import geopandas as gpd
from rasterio.features import rasterize
with zipfile.ZipFile(SCPX) as z:
    z.extract("geometry.gpkg", "/tmp/scpx_piloto")
rois = gpd.read_file("/tmp/scpx_piloto/geometry.gpkg")

with rasterio.open(STACK) as src:
    datos = src.read().astype("float32")
    perfil, transform, crs = src.profile, src.transform, src.crs
    nodata = src.nodata
if rois.crs != crs:
    rois = rois.to_crs(crs)

clases_orig = sorted(int(c) for c in rois[CAMPO].unique())
TABLA_CLASES = {int(c): i + 1 for i, c in enumerate(clases_orig)}
P("Tabla de clases (codigo_scp -> codigo_mapa):", json.dumps(TABLA_CLASES))

nb, alto, ancho = datos.shape
ras = rasterize(
    [(geom, TABLA_CLASES[int(c)]) for geom, c in zip(rois.geometry, rois[CAMPO])],
    out_shape=(alto, ancho), transform=transform, fill=0, dtype="int32")

X_img = datos.reshape(nb, -1).T
valido = ~(np.isclose(X_img, nodata).any(axis=1) | np.isnan(X_img).any(axis=1))
y_img = ras.reshape(-1)
sel = (y_img > 0) & valido
X, y = X_img[sel], y_img[sel]
P("Pixeles validos por clase:", json.dumps({int(c): int((y == c).sum()) for c in np.unique(y)}))

rng = np.random.default_rng(SEMILLA)
keep = np.hstack([rng.choice(np.flatnonzero(y == c), min(MAX_POR_CLASE, (y == c).sum()), replace=False) for c in np.unique(y)])
X, y = X[keep], y[keep]

from sklearn.model_selection import GridSearchCV, train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.metrics import accuracy_score, cohen_kappa_score, confusion_matrix, classification_report

X_tr, X_te, y_tr, y_te = train_test_split(X, y, test_size=0.3, stratify=y, random_state=SEMILLA)
grid = GridSearchCV(
    make_pipeline(StandardScaler(), SVC(kernel="rbf", cache_size=512)),
    {"svc__C": [10, 100], "svc__gamma": ["scale", 0.1]},
    cv=3, n_jobs=-1)
grid.fit(X_tr, y_tr)
P("Hiperparametros:", json.dumps(grid.best_params_), "CV=%.4f" % grid.best_score_)

y_pred = grid.predict(X_te)
P("Exactitud global (30%% reservado): %.4f" % accuracy_score(y_te, y_pred))
P("Kappa de Cohen: %.4f" % cohen_kappa_score(y_te, y_pred))
P("Matriz de confusion (filas=referencia):")
P(confusion_matrix(y_te, y_pred))
P(classification_report(y_te, y_pred, zero_division=0))

mapa = np.zeros(X_img.shape[0], dtype="uint8")
idx = np.flatnonzero(valido)
for ini in range(0, idx.size, 200000):
    ii = idx[ini:ini + 200000]
    mapa[ii] = grid.predict(X_img[ii])
    P("  clasificado %d/%d" % (min(ini + 200000, idx.size), idx.size))

salida_tif = os.path.join(DIR_SALIDA, "svm_P2001_piloto.tif")
perfil.update(count=1, dtype="uint8", nodata=0, compress="lzw", tiled=True)
with rasterio.open(salida_tif, "w", **perfil) as dst:
    dst.write(mapa.reshape(alto, ancho), 1)
P("Mapa:", salida_tif)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
m2 = mapa.reshape(alto, ancho)
cmap = ListedColormap(["white", "#2e7d32", "#9e9d24", "#e91e63", "#3f51b5"])
fig, ax = plt.subplots(figsize=(9, 7))
ax.imshow(m2, cmap=cmap, vmin=0, vmax=4, interpolation="nearest")
ax.set_title("Piloto SVM P2001 (mapa 1..4 = scp " + json.dumps(TABLA_CLASES) + ")")
ax.axis("off")
fig.savefig(os.path.join(DIR_SALIDA, "svm_P2001_piloto.png"), dpi=130, bbox_inches="tight")
P("FIN_OK")
log.close()
