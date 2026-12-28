# -*- coding: utf-8 -*-
"""32 - Figuras y línea base aleatoria del modelado MOLUSCE (script 31).

Línea base aleatoria: para cada simulación de validación se toman las transiciones i→j que MOLUSCE realmente hizo
(tabla 2001 → simulado) y se reparten al azar entre los píxeles de la clase i (sin repetir píxel), 30 veces.
Si el modelo no supera esa figura de mérito, su ubicación del cambio no aporta información.
Salidas: Salidas_v3/oe2/modelado/{validacion_vs_azar.csv, fig_oe2_molusce_validacion.png, fig_oe2_molusce_2040.png,
          areas_2040_comparacion.csv}
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import rasterio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from scipy.ndimage import binary_erosion

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; ENT = V3 / "oe2" / "entradas_molusce"; OUT = V3 / "oe2" / ("modelado_vias" if "--vias" in sys.argv else "modelado")
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}; K = list(NOM)
COL = {1: "#1b5e20", 2: "#1565c0", 3: "#b08d57", 4: "#9ccc65", 5: "#d81b60", 6: "#fdd835"}
TINTA, TINTA2, REJ = "#1f1f1f", "#6b6b6b", "#e6e6e6"
plt.rcParams.update({"font.family": "Segoe UI", "font.size": 9, "axes.edgecolor": "#bdbdbd", "axes.labelcolor": TINTA2,
                     "xtick.color": TINTA2, "ytick.color": TINTA2, "savefig.dpi": 200})
def leer(p):
    with rasterio.open(p) as s:
        return s.read(1)
m01, m25 = leer(ENT / "lulc_2001.tif"), leer(ENT / "lulc_2025.tif")
soporte = m01 > 0; N = int(soporte.sum())
res = json.load(open(OUT / "molusce_modelado.json", encoding="utf-8"))
val = pd.read_csv(OUT / "validacion_molusce.csv", encoding="utf-8-sig")
sims = {k.replace("val_", ""): np.where(soporte & (leer(OUT / v["archivo"]) == 0), m01, leer(OUT / v["archivo"]))
        for k, v in res["simulaciones"].items() if k.startswith("val_")}

def fom(ini, ref, sim):
    obs = (ini != ref) & soporte; pre = (ini != sim) & soporte
    hits = (obs & pre & (sim == ref)).sum(); den = (obs | pre).sum()
    return 100 * hits / den if den else 0.0

# ---------------------------------------------------------------- línea base aleatoria
rng = np.random.default_rng(2026)
idx = {c: np.flatnonzero((m01 == c) & soporte) for c in K}
filas = []
for k, s in sims.items():
    T = np.bincount((m01[soporte].astype(int) - 1) * 6 + s[soporte].astype(int) - 1, minlength=36).reshape(6, 6)
    foms = []
    for _ in range(30):
        r = m01.copy().ravel()
        for i, c in enumerate(K):
            perm = rng.permutation(idx[c]); pos = 0
            for j, d in enumerate(K):
                if i != j and T[i, j] > 0:
                    r[perm[pos:pos + T[i, j]]] = d; pos += T[i, j]
        foms.append(fom(m01, m25, r.reshape(m01.shape)))
    fila = val[val.simulacion == k].iloc[0]
    filas.append({"simulacion": k, "cambio_simulado_pct": fila.cambio_simulado_pct, "FoM_modelo_pct": fila.figura_de_merito_pct,
                  "FoM_azar_media_pct": float(np.mean(foms)), "FoM_azar_min_pct": float(np.min(foms)), "FoM_azar_max_pct": float(np.max(foms)),
                  "correcto_modelo_pct": fila.correcto_total_pct,
                  "correcto_persistencia_pct": float(val[val.simulacion.str.startswith("persistencia")].correcto_total_pct.iloc[0])})
azar = pd.DataFrame(filas); azar.round(3).to_csv(OUT / "validacion_vs_azar.csv", index=False, encoding="utf-8-sig")
print(azar.round(2).to_string(index=False))

# ---------------------------------------------------------------- utilidades de mapa
fi, ci = np.where(soporte)
r0, r1 = max(fi.min() - 5, 0), min(fi.max() + 6, soporte.shape[0]); c0, c1 = max(ci.min() - 5, 0), min(ci.max() + 6, soporte.shape[1])
rec = lambda a_: a_[r0:r1, c0:c1]
with rasterio.open(V3 / "hidrologia" / "subcuencas.tif") as s_:
    cuenca = s_.read(1) > 0
borde = cuenca & ~binary_erosion(cuenca)
def contorno(ax):
    ax.imshow(rec(np.where(borde, 1.0, np.nan)), cmap=ListedColormap([TINTA]), interpolation="nearest"); ax.set_axis_off()
cm_cls = ListedColormap([COL[k] for k in K])
def mapa_clases(ax, m, titulo):
    a_ = m.astype(float); a_[~soporte] = np.nan
    ax.imshow(rec(a_), cmap=cm_cls, vmin=0.5, vmax=6.5, interpolation="nearest"); contorno(ax)
    ax.set_title(titulo, loc="left", fontsize=10.5, color=TINTA)

# ---------------------------------------------------------------- figura de validación
mejor = azar.sort_values("FoM_modelo_pct", ascending=False).iloc[0].simulacion
s = sims[mejor]
obs = (m01 != m25) & soporte; pre = (m01 != s) & soporte
vm = np.full(m01.shape, np.nan)
vm[soporte] = 0
vm[obs & pre & (s == m25)] = 1; vm[obs & pre & (s != m25)] = 2; vm[obs & ~pre] = 3; vm[~obs & pre & soporte] = 4
CV = {0: ("Persistencia correcta", "#ececec"), 1: ("Acierto (cambio bien ubicado)", "#257de0"),
      2: ("Cambio en el sitio, clase errada", "#7b4fbf"), 3: ("Omisión (cambió y no se simuló)", "#f47230"),
      4: ("Falsa alarma (se simuló y no cambió)", "#b3001b")}
fig = plt.figure(figsize=(14, 10.5))
gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1])
ax = fig.add_subplot(gs[0, 0])
ax.imshow(rec(vm), cmap=ListedColormap([CV[k][1] for k in CV]), vmin=-0.5, vmax=4.5, interpolation="nearest"); contorno(ax)
ax.set_title(f"Validación del cambio 2001→2025, mejor simulación ({mejor})", loc="left", fontsize=10.5, color=TINTA)
ax.legend(handles=[Patch(color=CV[k][1], label=f"{CV[k][0]} ({100 * np.nansum(vm == k) / N:.1f} %)") for k in CV],
          loc="lower left", fontsize=7.5, frameon=True, framealpha=0.9, edgecolor="none")
ax = fig.add_subplot(gs[0, 1])
modelo_pot = mejor.split("_")[0]
pp = OUT / f"potencial_val_{modelo_pot}_41.tif"
if pp.exists():
    pot = leer(pp).astype(float); pot[~soporte | (m01 != 4)] = np.nan
    im = ax.imshow(rec(pot), cmap="viridis", vmin=0, vmax=100, interpolation="nearest"); contorno(ax)
    fig.colorbar(im, ax=ax, shrink=0.6, label="potencial (0–100)")
ax.set_title(f"Potencial de transición Pastos→Bosque ({modelo_pot}, calibrado 1986→2001)", loc="left", fontsize=10.5, color=TINTA)
ax = fig.add_subplot(gs[1, :])
orden = list(azar.simulacion)
x = np.arange(len(orden)); w = 0.36
ax.bar(x - w / 2, azar.FoM_modelo_pct, w, color="#257de0", label="MOLUSCE")
ax.bar(x + w / 2, azar.FoM_azar_media_pct, w, color="#bdbdbd", label="misma cantidad ubicada al azar (media de 30)")
ax.errorbar(x + w / 2, azar.FoM_azar_media_pct, yerr=[azar.FoM_azar_media_pct - azar.FoM_azar_min_pct, azar.FoM_azar_max_pct - azar.FoM_azar_media_pct],
            fmt="none", ecolor=TINTA2, capsize=3, lw=1)
for xi, v, c in zip(x, azar.FoM_modelo_pct, azar.cambio_simulado_pct):
    ax.text(xi - w / 2, v + 0.3, f"{v:.1f}", ha="center", fontsize=8, color=TINTA)
    ax.text(xi, -1.6, f"cambio simulado {c:.1f} %", ha="center", fontsize=7.5, color=TINTA2)
ax.set_xticks(x); ax.set_xticklabels([o.replace("_", " · ") for o in orden]); ax.set_ylim(-2.5, max(azar.FoM_modelo_pct.max(), azar.FoM_azar_max_pct.max()) * 1.25 + 1)
ax.axhline(0, color=TINTA, lw=0.8); ax.yaxis.grid(True, color=REJ); ax.set_axisbelow(True)
ax.set_ylabel("figura de mérito (%)"); ax.legend(fontsize=8, frameon=False, loc="upper right")
ax.set_title(f"Figura de mérito del cambio simulado 2001→2025 (persistencia: 0 %; cambio observado {100 * obs.sum() / N:.1f} % de la cuenca)",
             loc="left", fontsize=10.5, color=TINTA)
for s_ in ("top", "right"):
    ax.spines[s_].set_visible(False)
fig.suptitle("Bugalagrande · OE2, modelado con MOLUSCE: calibración 1986→2001, validación contra 2025 (mapas sin validar)",
             x=0.01, ha="left", fontsize=12.5)
fig.tight_layout(); fig.savefig(OUT / "fig_oe2_molusce_validacion.png", facecolor="white"); plt.close(fig)

# ---------------------------------------------------------------- figura 2040
k40 = sorted([k for k in res["simulaciones"] if k.startswith("proy_")], key=lambda k: "LR" not in k)   # LR primero (mejor validación)
if k40:
    s40 = leer(OUT / res["simulaciones"][k40[0]]["archivo"]); s40 = np.where(soporte & (s40 == 0), m25, s40)
    mk = V3 / "markov" / "areas_mapas_2040.csv"
    comp = pd.DataFrame({"2025": [100 * ((m25 == c) & soporte).sum() / N for c in K],
                         f"2040 MOLUSCE ({k40[0].split('_')[1]})": [100 * ((s40 == c) & soporte).sum() / N for c in K]}, index=[NOM[c] for c in K])
    if mk.exists():
        with rasterio.open(V3 / "markov" / "sim_2040_A.tif") as s_:
            mA = s_.read(1)
        comp["2040 CA-Markov A (script 19)"] = [100 * ((mA == c) & soporte).sum() / N for c in K]
    comp.round(2).to_csv(OUT / "areas_2040_comparacion.csv", encoding="utf-8-sig")
    fig = plt.figure(figsize=(14, 9.5)); gs = fig.add_gridspec(2, 3, height_ratios=[1.3, 1])
    mapa_clases(fig.add_subplot(gs[0, 0]), m25, "2025 (mapa v3)")
    mapa_clases(fig.add_subplot(gs[0, 1]), s40, f"2040 simulado con MOLUSCE ({k40[0].split('_')[1]})")
    ax = fig.add_subplot(gs[0, 2])
    ch = np.full(m01.shape, np.nan); ch[soporte] = 0
    for c in K:
        ch[soporte & (s40 != m25) & (s40 == c)] = c
    ax.imshow(rec(np.where(ch == 0, np.nan, ch)), cmap=cm_cls, vmin=0.5, vmax=6.5, interpolation="nearest")
    ax.imshow(rec(np.where(ch == 0, 1.0, np.nan)), cmap=ListedColormap(["#ececec"]), interpolation="nearest", zorder=0); contorno(ax)
    ax.set_title(f"Píxeles que cambian 2025→2040 ({100 * np.nansum(ch > 0) / N:.1f} %), color = clase nueva", loc="left", fontsize=10.5, color=TINTA)
    ax = fig.add_subplot(gs[1, :])
    xs = np.arange(len(K)); nc = comp.shape[1]; w = 0.8 / nc
    tonos = ["#9e9e9e", "#257de0", "#f47230"]
    for j, col_ in enumerate(comp.columns):
        ax.bar(xs + (j - (nc - 1) / 2) * w, comp[col_], w, color=tonos[j], label=col_)
        for xi, v in zip(xs, comp[col_]):
            ax.text(xi + (j - (nc - 1) / 2) * w, v + 0.6, f"{v:.1f}", ha="center", fontsize=7.5, color=TINTA)
    ax.set_xticks(xs); ax.set_xticklabels(comp.index); ax.set_ylabel("% de la cuenca analizada")
    ax.yaxis.grid(True, color=REJ); ax.set_axisbelow(True); ax.legend(fontsize=8, frameon=False)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    fig.suptitle("Bugalagrande · escenario 2040 con MOLUSCE (calibrado 2001→2025; exploratorio, no predicción)", x=0.01, ha="left", fontsize=12.5)
    fig.legend(handles=[Patch(color=COL[k], label=NOM[k]) for k in K], loc="upper right", ncol=6, fontsize=8, frameon=False)
    fig.tight_layout(); fig.savefig(OUT / "fig_oe2_molusce_2040.png", facecolor="white"); plt.close(fig)
    print(comp.round(2).to_string())
