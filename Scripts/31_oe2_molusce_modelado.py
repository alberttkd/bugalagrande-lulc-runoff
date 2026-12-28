# -*- coding: utf-8 -*-
"""31 - OE2, modelado espacio-temporal con MOLUSCE: potencial de transición (red neuronal y regresión logística),
simulación por autómata celular, validación retrospectiva contra 2025 y proyección a 2040.

Diseño
  Insumos: mapas de la base común del script 30 (Salidas_v3/oe2/entradas_molusce/lulc_<año>.tif) y tres variables
  explicativas estáticas en la misma grilla: altitud y pendiente (DEM Copernicus GLO-30) y distancia a la red de
  drenaje (hidrologia/red_drenaje.tif, script 21). No hay capa de vías ni de centros poblados en el proyecto.
  1. Validación retrospectiva: se calibra con 1986→2001, se simula desde 2001 y se compara con el mapa 2025.
     El simulador de MOLUSCE mueve en cada iteración los píxeles i→j de la tabla que recibe; se prueban tres cuotas:
       estandar   la tabla 1986→2001 de MOLUSCE (lo que hace la interfaz con 1 iteración: 15 años de cambio)
       ajustada   P(1986→2001)^(24/15) aplicada al estado 2001 (cantidad esperada en 24 años, Markov)
       oraculo    las cantidades observadas 2001→2025 (aísla la capacidad de ubicar el cambio)
     Métricas: kappa, kappa de histograma y de ubicación y porcentaje correcto de MOLUSCE; figura de mérito
     y aciertos, omisiones, falsas alarmas y errores de clase sobre el cambio.
     Línea base: persistencia (el mapa 2001 como predicción de 2025).
  2. Proyección: se calibra con 2001→2025, se simula desde 2025 con cuotas P(2001→2025)^(15/24) (15 años, 2040).
Salidas: Salidas_v3/oe2/modelado/
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
import json
import subprocess
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from scipy.linalg import fractional_matrix_power
from scipy.ndimage import distance_transform_edt

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; HI = V3 / "hidrologia"; ENT = V3 / "oe2" / "entradas_molusce"
VIAS = "--vias" in sys.argv          # añade distancia a vías OSM (script 33)
OUT = V3 / "oe2" / ("modelado_vias" if VIAS else "modelado"); OUT.mkdir(exist_ok=True)
QGIS_PY = Path(r"C:\Program Files\QGIS 4.2.2\bin\python-qgis.bat")
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}; K = list(NOM)
CEL_HA = 0.09
PRUEBA = "--prueba" in sys.argv          # corrida corta para depurar
PARAM = dict(semilla=2026, vecindad=1, muestreo="Stratified", muestras=600 if PRUEBA else 6000,
             ann_ocultas=[10], ann_epocas=3 if PRUEBA else 300, ann_lrate=0.1, ann_momentum=0.05, lr_maxiter=100)

def leer(p):
    with rasterio.open(p) as s:
        return s.read(1), s.profile
m86, perfil = leer(ENT / "lulc_1986.tif"); m01 = leer(ENT / "lulc_2001.tif")[0]; m25 = leer(ENT / "lulc_2025.tif")[0]
soporte = m86 > 0; N = int(soporte.sum())

# ---------------------------------------------------------------- factores
dem = leer(RAIZ.parent / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif")[0].astype("float64")
gy, gx = np.gradient(dem, 30.0)
pend = np.degrees(np.arctan(np.hypot(gx, gy)))
red = leer(HI / "red_drenaje.tif")[0] > 0
dist_red = distance_transform_edt(~red) * 30.0
pf = dict(perfil, dtype="float32", nodata=-9999.0, compress="lzw")
FACT = {"altitud_m": dem, "pendiente_grados": pend, "distancia_drenaje_m": dist_red}
rutas_f = []
for n_, a_ in FACT.items():
    p_ = OUT / f"factor_{n_}.tif"
    with rasterio.open(p_, "w", **pf) as o:
        o.write(np.where(soporte, a_, -9999.0).astype("float32"), 1)
    rutas_f.append(str(p_))
if VIAS:  # distancia a vías principales y a cualquier vía (OSM 2026, anacrónica para 1986→2001)
    rutas_f += [str(OUT / "factor_distancia_vias_principales_m.tif"), str(OUT / "factor_distancia_vias_todas_m.tif")]

# ---------------------------------------------------------------- cuotas
def tabla(a, b):
    return np.bincount((a[soporte].astype(int) - 1) * 6 + b[soporte].astype(int) - 1, minlength=36).reshape(6, 6)
def potencia(P, r):
    Q = np.real(fractional_matrix_power(P, r)); corr = float(np.abs(np.minimum(Q, 0)).max())
    Q = np.clip(Q, 0, None); return Q / Q.sum(1, keepdims=True), corr
def cuotas(P, estado):
    n_i = np.array([(estado[soporte] == k).sum() for k in K])
    C = np.floor(P * n_i[:, None]).astype(int)
    return {f"{K[i]}-{K[j]}": int(C[i, j]) for i in range(6) for j in range(6) if i != j and C[i, j] > 0}, C
T8601, T0125 = tabla(m86, m01), tabla(m01, m25)
P8601 = T8601 / T8601.sum(1, keepdims=True); P0125 = T0125 / T0125.sum(1, keepdims=True)
P_aj, corr_aj = potencia(P8601, 24 / 15); P_40, corr_40 = potencia(P0125, 15 / 24)
cu_aj, C_aj = cuotas(P_aj, m01); cu_40, C_40 = cuotas(P_40, m25)
cu_or = {f"{K[i]}-{K[j]}": int(T0125[i, j]) for i in range(6) for j in range(6) if i != j and T0125[i, j] > 0}
cu_std = {f"{K[i]}-{K[j]}": int(T8601[i, j]) for i in range(6) for j in range(6) if i != j}
pd.DataFrame([{"variante": v, "pixeles_cambio": sum(c.values()), "pct_cuenca": 100 * sum(c.values()) / N}
              for v, c in (("estandar (1986→2001, 15 años)", cu_std), ("ajustada (24 años)", cu_aj),
                           ("oraculo (observado 2001→2025)", cu_or), ("proyeccion 2025→2040", cu_40))]
             ).round(2).to_csv(OUT / "cuotas_resumen.csv", index=False, encoding="utf-8-sig")

e = lambda k: str(ENT / f"lulc_{k}.tif")
modelos = ["ANN"] if PRUEBA else ["ANN", "LR"]
cfg = dict(PARAM, salida=str(OUT), factores=rutas_f, bloques=[
    dict(nombre="val", modelos=modelos, inicial=e("1986"), final=e("2001"), estado_sim=e("2001"), referencia=e("2025"),
         potenciales=[[4, 1], [1, 4]],
         variantes=[dict(nombre="estandar", cuotas=None), dict(nombre="ajustada", cuotas=cu_aj), dict(nombre="oraculo", cuotas=cu_or)]),
    dict(nombre="proy", modelos=["LR", "ANN"], inicial=e("2001"), final=e("2025"), estado_sim=e("2025"), referencia=None,
         potenciales=[[4, 1], [1, 4]], variantes=[dict(nombre="2040", cuotas=cu_40)])])
if PRUEBA:
    cfg["bloques"] = cfg["bloques"][:1]
json.dump(cfg, open(OUT / "molusce_config.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)

env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV")}
r = subprocess.run([str(QGIS_PY), str(RAIZ / "Scripts" / "31b_molusce_modelado.py"), str(OUT / "molusce_config.json")],
                   capture_output=True, text=True, env=env)
open(OUT / "molusce_log.txt", "w", encoding="utf-8").write(r.stdout + "\n--- stderr ---\n" + r.stderr)
print(r.stdout[-3000:]); assert r.returncode == 0, r.stderr[-4000:]
res = json.load(open(OUT / "molusce_modelado.json", encoding="utf-8"))

# ---------------------------------------------------------------- métricas de validación
def metricas(ini, ref, sim):
    s = soporte
    obs = (ini != ref) & s; pre = (ini != sim) & s
    hits = obs & pre & (sim == ref); wrong = obs & pre & (sim != ref)
    miss = obs & ~pre; fa = ~obs & pre & s
    den = hits.sum() + wrong.sum() + miss.sum() + fa.sum()
    return {"cambio_observado_pct": 100 * obs.sum() / N, "cambio_simulado_pct": 100 * pre.sum() / N,
            "aciertos_pct": 100 * hits.sum() / N, "error_de_clase_pct": 100 * wrong.sum() / N,
            "omisiones_pct": 100 * miss.sum() / N, "falsas_alarmas_pct": 100 * fa.sum() / N,
            "figura_de_merito_pct": 100 * hits.sum() / den if den else 0.0,
            "correcto_total_pct": 100 * ((sim == ref) & s).sum() / N}
filas = [dict(simulacion="persistencia (2001 = 2025)", **res["persistencia_val"], **metricas(m01, m25, m01))]
for k, v in res["simulaciones"].items():
    if not k.startswith("val_"):
        continue
    sim = leer(OUT / v["archivo"])[0]
    sim = np.where(soporte & (sim == 0), m01, sim)        # píxeles sin predicción quedan como en 2001
    filas.append(dict(simulacion=k.replace("val_", ""), **{x: v[x] for x in ("kappa", "kappa_histo", "kappa_loc", "correctness_pct")},
                      **metricas(m01, m25, sim)))
val = pd.DataFrame(filas); val.round(3).to_csv(OUT / "validacion_molusce.csv", index=False, encoding="utf-8-sig")

# áreas por clase: observadas y simuladas
areas = {"2001": m01, "2025 observado": m25}
for k, v in res["simulaciones"].items():
    areas[k] = leer(OUT / v["archivo"])[0]
ar = pd.DataFrame({k: [100 * int(((a_ == c) & soporte).sum()) / N for c in K] for k, a_ in areas.items()}, index=[NOM[c] for c in K])
ar.round(2).to_csv(OUT / "areas_simuladas_pct.csv", encoding="utf-8-sig")
# cuotas pedidas frente a transiciones que el simulador de MOLUSCE realmente hizo
CU = {"val_ANN_estandar": cu_std, "val_ANN_ajustada": cu_aj, "val_ANN_oraculo": cu_or, "val_LR_estandar": cu_std,
      "val_LR_ajustada": cu_aj, "val_LR_oraculo": cu_or, "proy_LR_2040": cu_40, "proy_ANN_2040": cu_40}
filas_r = []
for k, v in res["simulaciones"].items():
    ini = m25 if k.startswith("proy") else m01
    sim = leer(OUT / v["archivo"])[0]; sim = np.where(soporte & (sim == 0), ini, sim)
    T = tabla(ini, sim)
    for key, n in CU[k].items():
        i, j = (int(x) for x in key.split("-"))
        filas_r.append({"simulacion": k, "transicion": f"{NOM[i]}→{NOM[j]}", "pedido_ha": n * CEL_HA,
                        "realizado_ha": T[K.index(i), K.index(j)] * CEL_HA})
rz = pd.DataFrame(filas_r); rz["realizado_pct_del_pedido"] = 100 * rz.realizado_ha / rz.pedido_ha
rz.round(2).to_csv(OUT / "cuotas_pedidas_vs_realizadas.csv", index=False, encoding="utf-8-sig")
print(rz.groupby("simulacion")[["pedido_ha", "realizado_ha"]].sum().round(0))
diag = {"pixeles": N, "correccion_potencia_ajustada": corr_aj, "correccion_potencia_2040": corr_40,
        "modelos": res["modelos"], "parametros": PARAM}
json.dump(diag, open(OUT / "modelado_diag.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=str)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(val.round(2).to_string(index=False)); print(ar.round(2).to_string())
