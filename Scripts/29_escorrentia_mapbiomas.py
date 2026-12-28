# -*- coding: utf-8 -*-
"""29 - OE4 con un mapa independiente: escorrentía de diseño Tr 100 (SCS distribuido) con MapBiomas Colombia
1986, 2001 y 2023 en lugar de los mapas propios, con los mismos suelos (hsg.tif), tablas CN y lluvia del OE3/OE4.

Equivalencias de clase MapBiomas → clase CN del proyecto (supuesto explícito):
  3 Bosque, 5, 6, 49, 9 Silvicultura → Bosque; 21 Mosaico de agricultura o pasto, 14, 35, 74 → Pastos (CN de pasto
  en condición regular; el mosaico no distingue pasto de cultivo ni de café con sombrío); 10-13, 29, 32, 50, 81, 82
  formaciones naturales no boscosas → Páramo; 26, 31, 33, 34 → Agua; 22-25, 30, 68, 75 → Urbano. 27 (no observado) se
  rellena con la clase válida más cercana.
Salidas: Salidas_v3/hidrologia/oe4/escorrentia_mapbiomas.csv
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
import glob
import json
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import distance_transform_edt

RAIZ = Path(__file__).resolve().parents[1]
HI = RAIZ / "Salidas_v3" / "hidrologia"; OUT = HI / "oe4"
CN_TAB = {1: [30, 98, 30, 49, 77, 67], 2: [55, 98, 48, 69, 85, 78], 3: [70, 98, 65, 79, 90, 85], 4: [77, 98, 73, 84, 92, 89]}
MB_A_PROPIO = {1: [3, 5, 6, 49, 9], 4: [14, 21, 35, 74], 3: [10, 11, 12, 13, 29, 32, 50, 81, 82], 2: [26, 31, 33, 34],
               5: [22, 23, 24, 25, 30, 68, 75]}
TR = 100

def leer(p, b=1):
    with rasterio.open(p) as s:
        return s.read(b)
lab = leer(HI / "subcuencas.tif"); cuenca = lab > 0; N = int(cuenca.sum())
hsg = leer(HI / "hsg.tif")
F = json.load(open(HI / "idf_diag.json", encoding="utf-8"))["F_intervalo_fijo_mediana"]
p24 = pd.read_csv(HI / "p24_subcuencas_thiessen.csv", encoding="utf-8-sig", index_col=0)
P = np.zeros(lab.shape)
for sc, v in p24[f"P24_Tr{TR}"].items():
    P[lab == int(sc[2:])] = v * F
def scs(Pmm, CN):
    S = 25400.0 / CN - 254.0
    return np.where(Pmm > 0.2 * S, (Pmm - 0.2 * S) ** 2 / (Pmm + 0.8 * S), 0.0)

f = sorted(glob.glob(str(RAIZ.parent / "Datos_Referencia" / "MapBiomas" / "*.tif")))[0]
with rasterio.open(f) as s:
    bandas = {d.replace("classification_", ""): s.read(i + 1) for i, d in enumerate(s.descriptions)}
filas, Q = [], {}
for anio, m in bandas.items():
    c = np.zeros(m.shape, "uint8")
    for k, cods in MB_A_PROPIO.items():
        c[np.isin(m, cods)] = k
    _, (fi, ci) = distance_transform_edt(c == 0, return_indices=True); c = c[fi, ci]
    cn = np.zeros(m.shape)
    for g in (1, 2, 3, 4):
        for k in range(1, 7):
            cn[(hsg == g) & (c == k)] = CN_TAB[g][k - 1]
    q = scs(P, np.where(cuenca, cn, 50.0)) * cuenca; Q[anio] = q
    fila = {"fuente": "MapBiomas", "anio": anio, "CN_cuenca": float(cn[cuenca].mean()), "Q_Tr100_mm": float(q[cuenca].mean()),
            "V_Tr100_hm3": float(q[cuenca].sum() * 900 / 1e9)}
    for k, n in {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos/mosaico", 5: "Urbano"}.items():
        fila[f"pct_{n}"] = 100 * float((c[cuenca] == k).mean())
    filas.append(fila)
r = pd.DataFrame(filas)
base = r.iloc[0]
r["dCN_vs_1986"] = r.CN_cuenca - base.CN_cuenca
r["dV_vs_1986_pct"] = 100 * (r.V_Tr100_hm3 / base.V_Tr100_hm3 - 1)
# referencia: mapas propios con el mismo cálculo (script 27)
t27 = pd.read_csv(OUT / "tabla_propuesta.csv", encoding="utf-8-sig", index_col=0)
for k in ("1986", "2025", "2025arm"):
    r.loc[len(r)] = {"fuente": "mapa propio", "anio": k, "CN_cuenca": t27.loc[k, "CN_cuenca"],
                     "Q_Tr100_mm": t27.loc[k, "Q_distribuido_Tr100_mm"], "pct_Bosque": t27.loc[k, "pct_Bosque"],
                     "dCN_vs_1986": t27.loc[k, "CN_cuenca"] - t27.loc["1986", "CN_cuenca"],
                     "dV_vs_1986_pct": 100 * (t27.loc[k, "Q_distribuido_Tr100_mm"] / t27.loc["1986", "Q_distribuido_Tr100_mm"] - 1)}
r.round(3).to_csv(OUT / "escorrentia_mapbiomas.csv", index=False, encoding="utf-8-sig")
pd.set_option("display.width", 200)
print(r.round(2).to_string(index=False))
