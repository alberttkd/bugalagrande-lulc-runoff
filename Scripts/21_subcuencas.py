# -*- coding: utf-8 -*-
"""21 - Delimitación de subcuencas y parámetros morfométricos para el modelo HEC-HMS (OE3).

DEM: Copernicus GLO-30 en la grilla de los mapas LULC (EPSG:32618, 30 m). La propuesta indicaba ALOS PALSAR 12,5 m;
se usa GLO-30 por coherencia con los mapas (desviación a declarar).
Pasos: relleno priority-flood → D8 → acumulación → salida = celda de máxima acumulación dentro del área de estudio
→ red (área drenada >= A_RED) → salidas de subcuenca aguas arriba de cada confluencia donde llegan >= 2 tributarios
con área >= A_SUB → etiquetado → parámetros (área, cota, pendiente, cauce más largo, Tc de Kirpich) y topología
subcuenca → unión → tramo → unión.
Salidas: Salidas_v3/hidrologia/{subcuencas.tif, red_drenaje.tif, subcuencas.csv, tramos.csv, fig_subcuencas.png}
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import binary_fill_holes

sys.path.insert(0, str(Path(__file__).parent))
import hidro_utils as hu

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; OUT = V3 / "hidrologia"; OUT.mkdir(exist_ok=True)
CEL = 30.0; A_RED = 5.0; A_SUB = float(os.environ.get("A_SUB", 40.0))

with rasterio.open(RAIZ.parent / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif") as d:
    dem = d.read(1).astype("float64"); perfil = d.profile
dem[dem < -1000] = np.nan
area_est = np.zeros(dem.shape, bool)
for p in ("P1986", "P2001", "P2025"):
    with rasterio.open(V3 / "clasificacion" / f"clas_{p}_svm_filtrado.tif") as s:
        area_est |= s.read(1) > 0
area_est = binary_fill_holes(area_est)

lleno = hu.rellenar(dem); mejor = hu.d8(lleno, CEL)
acc = hu.acumulacion(lleno, mejor) * CEL * CEL / 1e6            # km²
dst = hu.destino(mejor); nf, nc = dem.shape
salida = int(np.argmax(np.where(area_est, acc, -1).ravel()))
red = (acc >= A_RED)

# salidas de subcuenca: celdas tributarias (>= A_SUB) que llegan a una misma confluencia
accr = acc.ravel(); entra = {}
for p in np.flatnonzero((accr >= A_SUB) & (dst >= 0)):
    entra.setdefault(int(dst[p]), []).append(int(p))
salidas = [salida] + [p for q, ps in entra.items() if len(ps) >= 2 for p in ps]
lab = hu.etiquetar(lleno, mejor, {p: i + 1 for i, p in enumerate(salidas)})
cuenca = hu.etiquetar(lleno, mejor, {salida: 1}) == 1
lab[~cuenca] = 0
# descartar salidas que quedan fuera de la cuenca de estudio y renumerar de aguas arriba a aguas abajo
ids = [i + 1 for i, p in enumerate(salidas) if cuenca.ravel()[p]]
Lsal = hu.longitud_a_salida(lleno, mejor, np.where(cuenca, 1, 0), CEL)  # distancia a la salida general
orden = sorted(ids, key=lambda i: -Lsal.ravel()[salidas[i - 1]])
nuevo = {old: k + 1 for k, old in enumerate(orden)}
lab = np.vectorize(lambda v: nuevo.get(v, 0))(lab) if lab.max() < 2000 else lab
sal_de = {nuevo[i]: salidas[i - 1] for i in ids}

L = hu.longitud_a_salida(lleno, mejor, lab, CEL)
gy, gx = np.gradient(dem, CEL); pend = np.hypot(gx, gy) * 100       # %
filas, tramos = [], []
for k in sorted(sal_de):
    m = lab == k; p = sal_de[k]; zf = dem.ravel()[p]
    Lmax = L[m].max(); ptop = np.flatnonzero(m.ravel())[np.argmax(L[m])]
    S = max((dem.ravel()[ptop] - zf) / max(Lmax, CEL), 1e-4)
    tc_kirpich_h = 0.0195 * Lmax ** 0.77 * S ** -0.385 / 60          # Kirpich (1940), L en m, S en m/m → min
    q = dst[p]; aguas_abajo = int(lab.ravel()[q]) if q >= 0 else 0
    filas.append({"subcuenca": f"SC{k:02d}", "id": k, "area_km2": m.sum() * CEL * CEL / 1e6,
                  "cota_media_m": float(np.nanmean(dem[m])), "cota_salida_m": float(zf),
                  "pend_media_pct": float(np.nanmean(pend[m])), "cauce_largo_km": Lmax / 1000,
                  "pend_cauce_mm": S, "tc_kirpich_h": tc_kirpich_h,
                  "x_salida": perfil["transform"][2] + (p % nc + 0.5) * CEL,
                  "y_salida": perfil["transform"][5] - (p // nc + 0.5) * CEL,
                  "drena_a": f"SC{aguas_abajo:02d}" if aguas_abajo else "SALIDA", "area_drenada_km2": float(accr[p])})
    if aguas_abajo:
        tramos.append({"receptora": aguas_abajo, "tributaria": f"SC{k:02d}", "q": int(q), "zf": float(zf)})
sub = pd.DataFrame(filas)
# un tramo por confluencia: de la unión de los tributarios (celda q) a la salida de la subcuenca receptora
tr = []
for rec, g in pd.DataFrame(tramos).groupby("receptora"):
    q = int(g.q.iloc[0]); lt = L.ravel()[q] + CEL; zt = dem.ravel()[sal_de[rec]]; zq = dem.ravel()[q]
    tr.append({"tramo": f"R{rec:02d}", "union_aguas_arriba": f"J{rec:02d}_conf", "recibe": " + ".join(g.tributaria),
               "union_aguas_abajo": f"J{rec:02d}_sal", "longitud_km": lt / 1000,
               "pendiente_mm": max((zq - zt) / lt, 1e-4)})
tr = pd.DataFrame(tr)
sub.round(4).to_csv(OUT / "subcuencas.csv", index=False, encoding="utf-8-sig")
tr.round(4).to_csv(OUT / "tramos.csv", index=False, encoding="utf-8-sig")
prof = dict(perfil, dtype="uint8", count=1, nodata=0, compress="lzw")
with rasterio.open(OUT / "subcuencas.tif", "w", **prof) as o:
    o.write(lab.astype("uint8"), 1)
with rasterio.open(OUT / "red_drenaje.tif", "w", **prof) as o:
    o.write((red & cuenca).astype("uint8"), 1)
np.save(OUT / "acumulacion_km2.npy", acc.astype("float32"))
inter = (cuenca & area_est).sum(); union = (cuenca | area_est).sum()
diag = {"A_RED_km2": A_RED, "A_SUB_km2": A_SUB, "area_cuenca_dem_km2": float(cuenca.sum() * CEL * CEL / 1e6),
        "area_estudio_mapas_km2": float(area_est.sum() * CEL * CEL / 1e6), "IoU_cuenca_dem_vs_mapas": float(inter / union),
        "n_subcuencas": int(len(sub))}
json.dump(diag, open(OUT / "subcuencas_diag.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False)
print(json.dumps(diag, indent=1)); print(sub.round(2).to_string(index=False)); print(tr.round(3).to_string(index=False))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fil, col = np.where(cuenca | area_est); r0, r1, c0, c1 = fil.min(), fil.max() + 1, col.min(), col.max() + 1
fig, ax = plt.subplots(figsize=(13, 9), dpi=150)
z = np.where(lab > 0, lab, np.nan)[r0:r1, c0:c1]
ax.imshow(z, cmap="tab20", interpolation="nearest", alpha=0.55)
ax.contour((area_est & ~cuenca)[r0:r1, c0:c1], levels=[0.5], colors="red", linewidths=0.6)
rr = np.where(red & cuenca, 1.0, np.nan)[r0:r1, c0:c1]
ax.imshow(rr, cmap="Blues_r", vmin=0, vmax=1, interpolation="nearest")
for _, s in sub.iterrows():
    m = lab[r0:r1, c0:c1] == s.id; yy, xx = np.where(m)
    ax.text(xx.mean(), yy.mean(), s.subcuenca, ha="center", va="center", fontsize=8, weight="bold")
ax.set_title(f"Subcuencas para HEC-HMS (umbral {A_SUB:.0f} km²; red ≥ {A_RED:.0f} km²). Rojo: área de estudio fuera de la cuenca DEM",
             loc="left", fontsize=10)
ax.set_axis_off(); fig.tight_layout(); fig.savefig(OUT / "fig_subcuencas.png", facecolor="white")
