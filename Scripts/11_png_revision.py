# -*- coding: utf-8 -*-
"""11 - PNG de revisión visual por periodo (composite vs clasificación SVM filtrada).

Salidas en Salidas_v2/png/:
  revision_<P>.png          composite falso color (SWIR1-NIR-RED) | clasificación sobre sombreado
  revision_<P>_color_real.png  composite color real (RED-GREEN-BLUE) | clasificación
  comparacion_periodos.png  las tres clasificaciones lado a lado con % de área
EPSG:32618, 30 m. Uso: python 11_png_revision.py [v2|v3]   (por defecto v2)
"""
from pathlib import Path
import sys
import numpy as np
import rasterio
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, LightSource
from matplotlib.patches import Patch, Rectangle

RAIZ = Path(__file__).resolve().parents[1]
PROY = RAIZ.parent
VERSION = sys.argv[1] if len(sys.argv) > 1 else "v2"
SAL = RAIZ / f"Salidas_{VERSION}"
OUT = SAL / "png"
OUT.mkdir(parents=True, exist_ok=True)
DEM = PROY / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif"
AOI = PROY / "Sub_Cuenca" / "SubCuencas_ZE.shp"
PERIODOS = {"P1986": "1984–1988 · Landsat 5 TM",
            "P2001": "1999–2003 · Landsat 5 TM + 7 ETM+",
            "P2025": "2024–2026 · Landsat 8/9 OLI"}
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
COL = {1: "#1b5e20", 2: "#1565c0", 3: "#b08d57", 4: "#9ccc65", 5: "#d81b60", 6: "#fdd835"}
CMAP = ListedColormap([COL[i] for i in range(1, 7)])

aoi = gpd.read_file(AOI).to_crs(32618)
with rasterio.open(DEM) as d:
    dem = d.read(1, masked=True).filled(np.nan)
    tr = d.transform
H, W = dem.shape
ext = (tr.c, tr.c + tr.a * W, tr.f + tr.e * H, tr.f)
ls = LightSource(azdeg=315, altdeg=45)
hill = ls.hillshade(np.nan_to_num(dem, nan=np.nanmean(dem)), vert_exag=2, dx=30, dy=30)


def estirar(arr, mask):
    v = arr[mask]
    lo, hi = np.percentile(v, 2), np.percentile(v, 98)
    return np.nan_to_num(np.clip((arr - lo) / (hi - lo + 1e-9), 0, 1), nan=0.0)


def composite(per, bandas):
    with rasterio.open(RAIZ / "Descargas" / f"stack_medoid_antihaze_{per}.tif") as s:
        desc = list(s.descriptions)
        arr = np.stack([s.read(desc.index(b) + 1) for b in bandas]).astype("float32")
        nod = s.nodata
    mask = np.isfinite(arr).all(axis=0) & ~np.isclose(arr, nod).any(axis=0)
    rgb = np.dstack([estirar(a, mask) for a in arr])
    rgba = np.dstack([rgb, mask.astype("float32")])
    return rgba


def clasif(per):
    with rasterio.open(SAL / "clasificacion" / f"clas_{per}_svm_filtrado.tif") as s:
        c = s.read(1)
    return c


def adornos(ax):
    aoi.boundary.plot(ax=ax, color="black", linewidth=0.8)
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(""); ax.set_ylabel("")
    # barra de escala 10 km
    x0, y0 = ext[0] + 0.05 * (ext[1] - ext[0]), ext[2] + 0.05 * (ext[3] - ext[2])
    for i in range(2):
        ax.add_patch(Rectangle((x0 + i * 5000, y0), 5000, 600,
                               facecolor="black" if i == 0 else "white", edgecolor="black", lw=0.6))
    ax.text(x0, y0 + 900, "0", fontsize=7, ha="center")
    ax.text(x0 + 10000, y0 + 900, "10 km", fontsize=7, ha="center")
    # norte
    xn, yn = ext[1] - 0.06 * (ext[1] - ext[0]), ext[3] - 0.12 * (ext[3] - ext[2])
    ax.annotate("N", xy=(xn, yn + 2500), xytext=(xn, yn), ha="center", fontsize=10, weight="bold",
                arrowprops=dict(arrowstyle="-|>", color="black", lw=1.2))


def panel_clas(ax, c, titulo):
    ax.imshow(hill, cmap="gray", extent=ext, vmin=0, vmax=1)
    m = np.ma.masked_equal(c, 0)
    ax.imshow(m, cmap=CMAP, vmin=0.5, vmax=6.5, extent=ext, alpha=0.82, interpolation="nearest")
    adornos(ax)
    tot = (c > 0).sum()
    hs = [Patch(facecolor=COL[i], label=f"{NOM[i]}  {100 * (c == i).sum() / tot:.1f} %") for i in range(1, 7)]
    ax.legend(handles=hs, loc="upper left", fontsize=7.5, framealpha=0.9, title="Clase · % área", title_fontsize=7.5)
    ax.set_title(titulo, fontsize=10)


for per, sub in PERIODOS.items():
    c = clasif(per)
    for nombre, bandas, etiqueta in [("", ["SWIR1", "NIR", "RED"], "Falso color SWIR1-NIR-RED"),
                                     ("_color_real", ["RED", "GREEN", "BLUE"], "Color real RGB")]:
        fig, axs = plt.subplots(1, 2, figsize=(15, 6.2), constrained_layout=True)
        axs[0].imshow(hill, cmap="gray", extent=ext, vmin=0, vmax=1)
        axs[0].imshow(composite(per, bandas), extent=ext, interpolation="nearest")
        adornos(axs[0]); axs[0].set_title(f"{etiqueta} (medoid, estiramiento 2–98 %)", fontsize=10)
        panel_clas(axs[1], c, "Clasificación SVM (filtro de mayoría 3×3)")
        fig.suptitle(f"Subcuenca del río Bugalagrande — {per} ({sub})", fontsize=13, weight="bold")
        fig.text(0.995, 0.005, "WGS 84 / UTM 18N (EPSG:32618) · 30 m · Sombreado: Copernicus GLO-30 · "
                 f"Versión {VERSION} · Revisión visual preliminar, exactitud no validada", ha="right", fontsize=7, color="#444")
        fig.savefig(OUT / f"revision_{per}{nombre}.png", dpi=150)
        plt.close(fig)
        print("ok", f"revision_{per}{nombre}.png")

fig, axs = plt.subplots(1, 3, figsize=(21, 6.4), constrained_layout=True)
for ax, (per, sub) in zip(axs, PERIODOS.items()):
    panel_clas(ax, clasif(per), f"{per} · {sub}")
fig.suptitle(f"Subcuenca del río Bugalagrande — cobertura y uso del suelo (SVM {VERSION}, preliminar)", fontsize=14, weight="bold")
fig.text(0.995, 0.005, "EPSG:32618 · 30 m · Exactitud pendiente de muestra de validación independiente",
         ha="right", fontsize=7, color="#444")
fig.savefig(OUT / "comparacion_periodos.png", dpi=150)
print("ok comparacion_periodos.png")
