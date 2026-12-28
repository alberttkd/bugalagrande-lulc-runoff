# -*- coding: utf-8 -*-
"""20 - Sensibilidad ILUSTRATIVA del Número de Curva (SCS-CN) a los mapas LULC observados y simulados a 2040.

No sustituye la modelación HEC-HMS de la propuesta: suelo uniforme (dos grupos hidrológicos, B y C, como banda),
sin ajuste por pendiente, sin hietograma IDF. Sirve para saber si las diferencias entre mapas/escenarios son
hidrológicamente relevantes en el orden de magnitud.

CN por clase (USDA-NRCS TR-55, 2.ª ed., 1986; condición antecedente media, Ia = 0,2S):
  Bosque   Woods, good                              (tabla 2-2c, p. 2-7)   B 55  C 70
  Pastos   Pasture/grassland/range, fair            (tabla 2-2c, p. 2-7)   B 69  C 79
  Páramo   Brush-weed-grass mixture, good           (tabla 2-2c, p. 2-7)   B 48  C 65
  Cultivo  Row crops, straight row, good            (tabla 2-2b, p. 2-6)   B 78  C 85
  Urbano   Residential 1/8 acre or less (65 % imp.) (tabla 2-2a, p. 2-5)   B 85  C 90
  Agua     convención habitual de lámina de agua (no está en TR-55)          98
La asignación clase→fila TR-55 es una decisión del autor y debe calibrarse; la del Páramo es la más incierta.
Escorrentía directa: Q = (P - 0,2S)² / (P + 0,8S), S = 25400/CN - 254 (mm), para P = 100 mm (lluvia ilustrativa).
Los mapas observados se usan con la misma restricción del Agua que la simulación (script 19 / 19d).
Salida: Salidas_v3/markov/sensibilidad_cn.csv
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import uniform_filter

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; MK = V3 / "markov"
CN = {"B": {1: 55, 2: 98, 3: 48, 4: 69, 5: 85, 6: 78}, "C": {1: 70, 2: 98, 3: 65, 4: 79, 5: 90, 6: 85}}
P_MM = 100.0
with rasterio.open(MK / "agua_plausible.tif") as s:
    OK = s.read(1) == 1

def leer(p):
    with rasterio.open(p) as s:
        return s.read(1)

def limpiar_agua(m):                      # idéntica a la del script 19
    m = m.copy(); malo = (m == 2) & ~OK
    for w in (7, 15, 31):
        if not malo.any():
            break
        frec = np.stack([uniform_filter((m == k).astype("float32"), w) if k != 2 else np.zeros(m.shape, "float32")
                         for k in range(1, 7)])
        mejor = frec.argmax(0) + 1; hay = frec.max(0) > 0
        m[malo & hay] = mejor[malo & hay]; malo = (m == 2) & ~OK
    m[malo] = 1
    return m

def q_mm(cn):
    S = 25400.0 / cn - 254.0
    return np.where(P_MM > 0.2 * S, (P_MM - 0.2 * S) ** 2 / (P_MM + 0.8 * S), 0.0)

mapas = {"1986 observado (v3)": limpiar_agua(leer(V3 / "clasificacion" / "clas_P1986_svm_filtrado.tif")),
         "2001 observado (v3)": limpiar_agua(leer(V3 / "clasificacion" / "clas_P2001_svm_filtrado.tif")),
         "2025 observado (v3)": limpiar_agua(leer(V3 / "clasificacion" / "clas_P2025_svm_filtrado.tif")),
         "2025 armonizado": limpiar_agua(leer(V3 / "calidad" / "armonizado_rf_P2025.tif"))}
for e in "ABCD":
    mapas[f"2040 escenario {e}"] = leer(MK / f"sim_2040_{e}.tif")
filas = []
for nombre, m in mapas.items():
    v = m > 0
    fila = {"mapa": nombre, "bosque_pct": 100 * (m[v] == 1).mean(), "pastos_pct": 100 * (m[v] == 4).mean()}
    for g, tabla in CN.items():
        cnmap = np.zeros(m.shape, "float32")
        for k, c in tabla.items():
            cnmap[m == k] = c
        fila[f"CN_pond_{g}"] = cnmap[v].mean()
        fila[f"Q_mm_{g}"] = float(q_mm(cnmap[v]).mean())          # Q por píxel y luego promedio (no Q del CN medio)
    filas.append(fila)
df = pd.DataFrame(filas)
ref = df[df.mapa == "2025 observado (v3)"].iloc[0]
for g in CN:
    df[f"dQ_vs_2025_{g}_pct"] = 100 * (df[f"Q_mm_{g}"] / ref[f"Q_mm_{g}"] - 1)
df.round(2).to_csv(MK / "sensibilidad_cn.csv", index=False, encoding="utf-8-sig")
print(df.round(1).to_string(index=False))
