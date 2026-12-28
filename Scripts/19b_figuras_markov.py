# -*- coding: utf-8 -*-
"""19b - Figuras de la simulación Markov 2040 (lee las salidas de 19_markov_2040.py).
  fig_trayectorias_2040.png  múltiplos pequeños por clase: observado 1986–2025 y escenarios A–D hasta 2040
  fig_mapas_2040.png         mapas 2025 (v3 y armonizado) y 2040 por escenario
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; MK = V3 / "markov"
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
COL = {1: "#1b5e20", 2: "#1565c0", 3: "#b08d57", 4: "#9ccc65", 5: "#d81b60", 6: "#fdd835"}
# paleta categórica validada (dataviz, modo claro): azul, naranja, aqua, amarillo — con etiqueta directa al final
ESC_COL = {"A": "#257de0", "B": "#f47230", "C": "#00b894", "D": "#f2a600"}
ESC_NOM = {"A": "A · tendencia 2001–2025", "B": "B · tendencia 1986–2001", "C": "C · tendencia 1986–2025",
           "D": "D · 2001–2025 armonizado"}
TINTA, TINTA2, REJ = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.family": "Segoe UI", "font.size": 10, "axes.edgecolor": "#bdbdbd",
                     "axes.labelcolor": TINTA2, "xtick.color": TINTA2, "ytick.color": TINTA2})

proy = pd.read_csv(MK / "proyeccion_markov_2025_2040.csv", encoding="utf-8-sig")
obs = pd.read_csv(MK / "estados_observados.csv", encoding="utf-8-sig")

# ------------------------------------------------------------------ trayectorias
fig, axs = plt.subplots(2, 3, figsize=(15, 8.6), dpi=200)
for ax, k in zip(axs.ravel(), [1, 4, 3, 6, 2, 5]):
    c = NOM[k]
    ax.axvspan(2025, 2041.5, color="#f5f5f5", zorder=0, lw=0)
    o = obs[(obs.serie == "v3") & (obs.clase == c)].sort_values("anio")
    ax.plot(o.anio, o.porcentaje, color=TINTA, lw=2, marker="o", ms=6, zorder=3, solid_capstyle="round")
    oh = obs[(obs.serie == "armonizado") & (obs.clase == c)].sort_values("anio")
    ax.plot(oh.anio, oh.porcentaje, color=TINTA2, lw=1.2, ls=":", marker="o", ms=6, mfc="white", mec=TINTA2, zorder=3)
    finales = []
    for e in "ABCD":
        p = proy[(proy.escenario == e) & (proy.clase == c)].sort_values("anio")
        ax.plot(p.anio, p.porcentaje, color=ESC_COL[e], lw=2, zorder=4, solid_capstyle="round")
        ax.plot(p.anio.iloc[-1], p.porcentaje.iloc[-1], "o", ms=5, color=ESC_COL[e], mec="white", mew=1.5, zorder=5)
        finales.append([p.porcentaje.iloc[-1], e])
    # etiquetas directas al final, separadas para que no choquen
    finales.sort(); lo, hi = ax.get_ylim(); sep = (hi - lo) * 0.075; y_prev = -1e9
    for v, e in finales:
        y = max(v, y_prev + sep); y_prev = y
        ax.text(2041.2, y, f"{e}  {v:.1f} %", va="center", fontsize=8.5, color=TINTA)
    ax.set_title(c, loc="left", fontsize=12.5, color=TINTA, fontweight="semibold")
    ax.set_xlim(1983, 2047.5); ax.set_xticks([1986, 2001, 2025, 2040])
    ax.yaxis.grid(True, color=REJ, lw=0.8); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_ylabel("% del área válida")
leg = [Line2D([], [], color=TINTA, lw=2, marker="o", label="Observado (mapas v3)"),
       Line2D([], [], color=TINTA2, lw=1.2, ls=":", marker="o", mfc="white", label="Observado armonizado (base de D)")]
leg += [Line2D([], [], color=ESC_COL[e], lw=2, label=ESC_NOM[e]) for e in "ABCD"]
fig.legend(handles=leg, loc="lower center", ncol=6, frameon=False, fontsize=9.5, bbox_to_anchor=(0.5, -0.005))
fig.suptitle("Bugalagrande · proyección de cobertura y uso del suelo a 2040 con cadenas de Markov",
             x=0.012, ha="left", fontsize=15, color=TINTA, fontweight="semibold", y=0.995)
fig.text(0.012, 0.945, "Cada panel tiene su propia escala vertical. Zona sombreada = proyección. Resultados preliminares: "
         "mapas sin validación independiente y la validación retrospectiva no supera a la persistencia.",
         fontsize=9.5, color=TINTA2)
fig.tight_layout(rect=(0, 0.045, 1, 0.94))
fig.savefig(MK / "fig_trayectorias_2040.png", facecolor="white"); plt.close(fig)

# ------------------------------------------------------------------ mapas
def leer(p):
    with rasterio.open(p) as s:
        return s.read(1)
from scipy.ndimage import uniform_filter
AGUA_OK = leer(MK / "agua_plausible.tif") == 1
def limpiar_agua(m):                      # misma restricción del Agua que el script 19 (máscara del 19d)
    m = m.copy(); malo = (m == 2) & ~AGUA_OK
    for w in (7, 15, 31):
        if not malo.any():
            break
        frec = np.stack([uniform_filter((m == k).astype("float32"), w) if k != 2 else np.zeros(m.shape, "float32")
                         for k in range(1, 7)])
        mejor = frec.argmax(0) + 1; hay = frec.max(0) > 0
        m[malo & hay] = mejor[malo & hay]; malo = (m == 2) & ~AGUA_OK
    m[malo] = 1
    return m
paneles = [("2025 · observado (v3)", limpiar_agua(leer(V3 / "clasificacion" / "clas_P2025_svm_filtrado.tif"))),
           ("2040 · A · tendencia 2001–2025", leer(MK / "sim_2040_A.tif")),
           ("2040 · B · tendencia 1986–2001", leer(MK / "sim_2040_B.tif")),
           ("2040 · C · tendencia 1986–2025", leer(MK / "sim_2040_C.tif")),
           ("2025 · armonizado (base de D)", limpiar_agua(leer(V3 / "calidad" / "armonizado_rf_P2025.tif"))),
           ("2040 · D · 2001–2025 armonizado", leer(MK / "sim_2040_D.tif"))]
cuenca = paneles[0][1] > 0
for _, m in paneles:
    cuenca |= m > 0
from scipy.ndimage import binary_fill_holes
cuenca = binary_fill_holes(cuenca)                 # los huecos de nube quedan dentro de la cuenca (gris)
fil, colm = np.where(cuenca)
r0, r1, c0, c1 = max(0, fil.min() - 5), fil.max() + 6, max(0, colm.min() - 5), colm.max() + 6
cmap = ListedColormap(["#d9d9d9"] + [COL[k] for k in range(1, 7)])
fig, axs = plt.subplots(2, 3, figsize=(15, 8.4), dpi=220)
for ax, (tit, m) in zip(axs.ravel(), paneles):
    z = m[r0:r1, c0:c1].astype(float)
    z[(z == 0) & cuenca[r0:r1, c0:c1]] = 0          # sin dato dentro de la cuenca → gris
    z[~cuenca[r0:r1, c0:c1]] = np.nan
    ax.imshow(np.ma.masked_invalid(z), cmap=cmap, vmin=-0.5, vmax=6.5, interpolation="nearest")
    ax.set_title(tit, loc="left", fontsize=11.5, color=TINTA, fontweight="semibold")
    ax.set_axis_off()
    b = m[r0:r1, c0:c1]; v = b > 0
    ax.text(1.0, 0.99, f"Bosque {100 * (b[v] == 1).mean():.1f} %" "\n" f"Pastos {100 * (b[v] == 4).mean():.1f} %",
            transform=ax.transAxes, fontsize=10, color=TINTA2, va="top", ha="right", linespacing=1.4)
ley = [Patch(color=COL[k], label=NOM[k]) for k in range(1, 7)] + [Patch(color="#d9d9d9", label="Sin dato (nubes)")]
fig.legend(handles=ley, loc="lower center", ncol=7, frameon=False, fontsize=10, bbox_to_anchor=(0.5, 0.0))
fig.suptitle("Bugalagrande · mapas simulados a 2040 (Markov + asignación espacial por potencial de transición)",
             x=0.012, ha="left", fontsize=15, color=TINTA, fontweight="semibold", y=0.995)
fig.text(0.012, 0.947, "Cuotas de cambio de Markov; ubicación según Random Forest calibrado 2001→2025; Agua restringida al corredor fluvial (DEM). "
         "Escenarios exploratorios, no predicciones.", fontsize=9.5, color=TINTA2)
fig.tight_layout(rect=(0, 0.04, 1, 0.94))
fig.savefig(MK / "fig_mapas_2040.png", facecolor="white"); plt.close(fig)
print("ok figuras")
