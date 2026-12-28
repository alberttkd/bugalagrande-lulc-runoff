# -*- coding: utf-8 -*-
"""14 - Maqueta los renders 3D de Blender (título, leyenda, créditos).

Entrada:  Salidas_v2/blender/render/3D_<P>_<color_real|clasificacion>.png
Salida:   Salidas_v2/blender/final/3D_<P>_<...>_maquetado.png  (+ tríptico por tipo)
Uso: python 14_maquetar_renders.py
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

RAIZ = Path(__file__).resolve().parents[1]
REN = RAIZ / "Salidas_v2" / "blender" / "render"
FIN = RAIZ / "Salidas_v2" / "blender" / "final"
FIN.mkdir(parents=True, exist_ok=True)
SUB = {"P1986": "1984–1988 · Landsat 5 TM", "P2001": "1999–2003 · Landsat 5 TM + 7 ETM+",
       "P2025": "2024–2026 · Landsat 8/9 OLI"}
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
COL = {1: "#1b5e20", 2: "#1565c0", 3: "#b08d57", 4: "#9ccc65", 5: "#d81b60", 6: "#fdd835"}
TIPOS = {"color_real": "Color natural Landsat (composite medoid)",
         "clasificacion": "Cobertura y uso del suelo (SVM)"}
CRED = ("Relieve: Copernicus DEM GLO-30 (© DLR/Airbus, ESA) · Imágenes: USGS Landsat Collection 2 L2 · "
        "Exageración vertical ×1,6 · Vista oblicua desde el noroeste · Render: Blender Cycles")


def maquetar(img, per, tipo, ax):
    ax.imshow(img); ax.axis("off")
    ax.text(0.02, 0.215, "Subcuenca del río Bugalagrande", transform=ax.transAxes, fontsize=20,
            weight="bold", color="#1d1d1d", va="top")
    ax.text(0.02, 0.155, f"{per} · {SUB[per]}", transform=ax.transAxes, fontsize=13, color="#333", va="top")
    ax.text(0.02, 0.115, TIPOS[tipo], transform=ax.transAxes, fontsize=11, color="#555", va="top")
    if tipo == "clasificacion":
        hs = [Patch(facecolor=COL[i], edgecolor="none", label=NOM[i]) for i in range(1, 7)]
        hs.append(Patch(facecolor="#bdbdbd", edgecolor="none", label="Sin dato (nubes)"))
        ax.legend(handles=hs, loc="lower right", fontsize=10, frameon=True, framealpha=0.85,
                  title="Clase (preliminar, sin validar)", title_fontsize=9)
    ax.text(0.99, 0.012, CRED, transform=ax.transAxes, fontsize=6.5, color="#555", ha="right")


for tipo in TIPOS:
    hechos = []
    for per in SUB:
        f = REN / f"3D_{per}_{tipo}.png"
        if not f.exists():
            continue
        img = plt.imread(f)
        h, w = img.shape[:2]
        fig = plt.figure(figsize=(w / 200, h / 200), dpi=200)
        ax = fig.add_axes([0, 0, 1, 1]); maquetar(img, per, tipo, ax)
        fig.savefig(FIN / f"3D_{per}_{tipo}_maquetado.png", dpi=200); plt.close(fig)
        hechos.append((per, img)); print("ok", f.name)
    if len(hechos) == 3:
        fig, axs = plt.subplots(1, 3, figsize=(30, 6.2), dpi=130)
        for ax, (per, img) in zip(axs, hechos):
            ax.imshow(img); ax.axis("off"); ax.set_title(f"{per} · {SUB[per]}", fontsize=15)
        fig.suptitle(f"Subcuenca del río Bugalagrande — {TIPOS[tipo]}", fontsize=20, weight="bold")
        if tipo == "clasificacion":
            hs = [Patch(facecolor=COL[i], label=NOM[i]) for i in range(1, 7)]
            fig.legend(handles=hs, loc="lower center", ncol=6, fontsize=12, frameon=False)
        fig.text(0.995, 0.01, CRED, ha="right", fontsize=8, color="#555")
        fig.savefig(FIN / f"triptico_{tipo}.png", bbox_inches="tight"); plt.close(fig)
        print("ok triptico", tipo)
