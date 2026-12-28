# -*- coding: utf-8 -*-
"""05 - SVM parametrizado (stack corregido + ROIs por epoca). 6 clases.
Uso: python 05_svm_parametrizado.py <stack.tif> <rois> <campo_clase> <etiqueta>
La exactitud que reporta es INTERNA (autocorrelada); la del articulo sale de
los puntos de validacion independientes (script 07)."""
import os, sys, json
import numpy as np, rasterio
import geopandas as gpd
from rasterio.features import rasterize

STACK, ROIS, CAMPO, ETIQUETA = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
RAIZ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DIR = os.path.join(RAIZ, "Correccion_Procesamiento", "Clasificacion")
os.makedirs(DIR, exist_ok=True)
NOMBRES = {1: "Bosque", 2: "Agua", 3: "Paramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
SEM, MAXC = 42, 4000

log = open(os.path.join(DIR, "metricas_" + ETIQUETA + ".txt"), "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    log.write(s + "\n")
    log.flush()

rois = gpd.read_file(ROIS)
vals = sorted(int(v) for v in rois[CAMPO].dropna().unique())
remap = {v: i + 1 for i, v in enumerate(vals)}
rois["_cls"] = rois[CAMPO].astype(int).map(remap)
CAMPO = "_cls"

with rasterio.open(STACK) as src:
    datos = src.read().astype("float32")
    perfil = src.profile
    transform, crs, nodata = src.transform, src.crs, src.nodata
if rois.crs != crs:
    rois = rois.to_crs(crs)

nb, alto, ancho = datos.shape
ras = rasterize([(g, int(c)) for g, c in zip(rois.geometry, rois[CAMPO])],
                out_shape=(alto, ancho), transform=transform, fill=0, dtype="int32")
X_img = datos.reshape(nb, -1).T
valido = ~(np.isclose(X_img, nodata).any(axis=1) | np.isnan(X_img).any(axis=1))
y_img = ras.reshape(-1)
sel = (y_img > 0) & valido
X, y = X_img[sel], y_img[sel]
P(ETIQUETA, "| px entrenamiento por clase:",
  json.dumps({NOMBRES.get(int(c), str(c)): int((y == c).sum()) for c in np.unique(y)}))

rng = np.random.default_rng(SEM)
keep = np.hstack([rng.choice(np.flatnonzero(y == c), min(MAXC, (y == c).sum()), replace=False)
                  for c in np.unique(y)])
X, y = X[keep], y[keep]

from sklearn.model_selection import GridSearchCV, train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.metrics import accuracy_score, cohen_kappa_score, confusion_matrix, classification_report

Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.3, stratify=y, random_state=SEM)
grid = GridSearchCV(make_pipeline(StandardScaler(), SVC(kernel="rbf", cache_size=512)),
                    {"svc__C": [10], "svc__gamma": ["scale"]}, cv=3, n_jobs=-1)
grid.fit(Xtr, ytr)
P("Hiperparametros:", json.dumps(grid.best_params_), "CV=%.4f" % grid.best_score_)
yp = grid.predict(Xte)
P("Exactitud INTERNA (autocorrelada, NO reportable): %.4f" % accuracy_score(yte, yp))
P("Kappa interno: %.4f" % cohen_kappa_score(yte, yp))
P("Matriz confusion (filas=ref):")
P(confusion_matrix(yte, yp))
P(classification_report(yte, yp, zero_division=0))

mapa = np.zeros(X_img.shape[0], dtype="uint8")
idx = np.flatnonzero(valido)
for i in range(0, idx.size, 200000):
    ii = idx[i:i + 200000]
    mapa[ii] = grid.predict(X_img[ii])
    P("  pred %d/%d" % (min(i + 200000, idx.size), idx.size))

perfil.update(count=1, dtype="uint8", nodata=0, compress="lzw", tiled=True)
with rasterio.open(os.path.join(DIR, "svm_" + ETIQUETA + ".tif"), "w", **perfil) as d:
    d.write(mapa.reshape(alto, ancho), 1)
tot = (mapa > 0).sum()
P("Distribucion del mapa:",
  json.dumps({NOMBRES[c]: round(100 * (mapa == c).sum() / tot, 1) for c in range(1, 7)}))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
COL = {1: "#2e7d32", 2: "#3f51b5", 3: "#c79a4b", 4: "#33ff33", 5: "#e84db0", 6: "#e6e63c"}
cmap = ListedColormap(["#ffffff"] + [COL[i] for i in range(1, 7)])
fig, ax = plt.subplots(figsize=(9, 7))
ax.imshow(mapa.reshape(alto, ancho), cmap=cmap, vmin=0, vmax=6, interpolation="nearest")
ax.set_title("SVM " + ETIQUETA + " (6 clases)")
ax.axis("off")
handles = [Patch(facecolor=COL[i], label=NOMBRES[i]) for i in range(1, 7)]
ax.legend(handles=handles, loc="lower left", fontsize=8, framealpha=0.9)
fig.savefig(os.path.join(DIR, "svm_" + ETIQUETA + ".png"), dpi=130, bbox_inches="tight")
P("FIN_OK")
log.close()
