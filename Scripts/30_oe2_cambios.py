# -*- coding: utf-8 -*-
"""30 - OE2: transformaciones de cobertura 1986-2001-2025 con matrices de cambio (MOLUSCE) y mapas temáticos.

Propuesta (sección 2.2): matrices de cambio con el complemento MOLUSCE de QGIS y mapas temáticos de las transiciones.
Pasos:
  1. Base común. Mapas v3 1986, 2001 y 2025 y armonizados 2001 y 2025, con el mismo preprocesamiento del agua que
     los scripts 22 y 27 (agua fuera del corredor fluvial reasignada). Solo se usan los píxeles de la cuenca válidos
     (sin nube) en los cinco mapas, para que todas las matrices sumen la misma área. Se escriben como GeoTIFF de una
     banda (nodata 0) en Salidas_v3/oe2/entradas_molusce/, listos para abrir en MOLUSCE.
  2. Tabulación cruzada con el propio código de MOLUSCE (script 30b, Python de QGIS) y verificación contra numpy.
  3. Componentes del cambio por clase (Pontius et al. 2004): ganancia, pérdida, persistencia, cambio neto e
     intercambio; y del paisaje (Pontius y Santacruz 2014): cantidad, intercambio y desplazamiento.
  4. Análisis de intensidad (Aldwaik y Pontius 2012) en los niveles de intervalo, categoría y transición.
  5. Mapas temáticos del cambio (categorías de transición) y de trayectorias 1986→2001→2025; diagrama de flujos.
Salidas: Salidas_v3/oe2/
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
import json
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import uniform_filter

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; MK = V3 / "markov"; HI = V3 / "hidrologia"
OUT = V3 / "oe2"; ENT = OUT / "entradas_molusce"; OUT.mkdir(exist_ok=True); ENT.mkdir(exist_ok=True)
QGIS_PY = Path(r"C:\Program Files\QGIS 4.2.2\bin\python-qgis.bat")
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
K = list(NOM)
CEL_HA = 0.09
MAPAS = {"1986": V3 / "clasificacion" / "clas_P1986_svm_filtrado.tif",
         "2001": V3 / "clasificacion" / "clas_P2001_svm_filtrado.tif",
         "2025": V3 / "clasificacion" / "clas_P2025_svm_filtrado.tif",
         "2001arm": V3 / "calidad" / "armonizado_rf_P2001.tif",
         "2025arm": V3 / "calidad" / "armonizado_rf_P2025.tif"}
ANIO = {"1986": 1986, "2001": 2001, "2025": 2025, "2001arm": 2001, "2025arm": 2025}
PARES = [("1986", "2001"), ("2001", "2025"), ("1986", "2025"), ("2001arm", "2025arm"),
         ("2001", "2001arm"), ("2025", "2025arm")]          # los dos últimos: mismo año, distinto procesamiento

# ---------------------------------------------------------------- 1. base común
def leer(p):
    with rasterio.open(p) as s:
        return s.read(1), s.profile
lab, perfil = leer(HI / "subcuencas.tif"); cuenca = lab > 0
AGUA_OK = leer(MK / "agua_plausible.tif")[0] == 1
def limpiar_agua(m):          # idéntico a los scripts 22 y 27
    m = m.copy(); malo = (m == 2) & ~AGUA_OK
    for w in (7, 15, 31):
        if not malo.any():
            break
        frec = np.stack([uniform_filter((m == k).astype("float32"), w) if k != 2 else np.zeros(m.shape, "float32") for k in range(1, 7)])
        mejor = frec.argmax(0) + 1; hay = frec.max(0) > 0
        m[malo & hay] = mejor[malo & hay]; malo = (m == 2) & ~AGUA_OK
    m[malo] = 1
    return m
crudo = {k: leer(p)[0] for k, p in MAPAS.items()}
agua_reasignada = {k: int(((crudo[k] == 2) & ~AGUA_OK & cuenca).sum()) for k in MAPAS}
mapas = {k: limpiar_agua(m) for k, m in crudo.items()}
validos_v3 = cuenca & np.logical_and.reduce([mapas[k] > 0 for k in ("1986", "2001", "2025")])
soporte = validos_v3 & np.logical_and.reduce([mapas[k] > 0 for k in ("2001arm", "2025arm")])
N = int(soporte.sum()); AREA_HA = N * CEL_HA
pf = dict(perfil, dtype="uint8", nodata=0, compress="lzw", count=1)
for k, m in mapas.items():
    with rasterio.open(ENT / f"lulc_{k}.tif", "w", **pf) as o:
        o.write(np.where(soporte, m, 0).astype("uint8"), 1)
        o.update_tags(1, **{f"clase_{c}": n for c, n in NOM.items()})
print(f"cuenca {int(cuenca.sum())} px; válidos en los 3 v3 {int(validos_v3.sum())}; soporte común {N} px = {AREA_HA:,.0f} ha")

# ---------------------------------------------------------------- 2. MOLUSCE
JS = OUT / "molusce_tabulacion.json"
env = {k: v for k, v in os.environ.items() if k not in ("PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV")}
r = subprocess.run([str(QGIS_PY), str(RAIZ / "Scripts" / "30b_molusce_tabulacion.py"), str(ENT), str(JS)]
                   + [f"{a}:{b}" for a, b in PARES], capture_output=True, text=True, env=env)
print(r.stdout[-2000:]); assert r.returncode == 0, r.stderr[-3000:]
mol = json.load(open(JS, encoding="utf-8"))

def tabla(a, b):
    x, y = mapas[a][soporte].astype(int), mapas[b][soporte].astype(int)
    return np.bincount((x - 1) * 6 + (y - 1), minlength=36).reshape(6, 6)
T = {}; verif = {}
for a, b in PARES:
    t = tabla(a, b); m = mol["pares"][f"{a}:{b}"]
    assert m["clases_inicial"] == K and m["clases_final"] == K, (a, b, m["clases_inicial"], m["clases_final"])
    verif[f"{a}:{b}"] = int(np.abs(np.array(m["tabla_pixeles"]) - t).max())
    T[(a, b)] = t
assert max(verif.values()) == 0, verif

def guardar_matrices(a, b):
    m = mol["pares"][f"{a}:{b}"]; nombres = [NOM[k] for k in K]
    ha = pd.DataFrame(np.array(m["tabla_pixeles"]) * CEL_HA, index=nombres, columns=nombres)
    ha.index.name = f"{a} \\ {b}"
    ha["Total " + a] = ha.sum(axis=1); ha.loc["Total " + b] = ha.sum(axis=0)
    ha.round(2).to_csv(OUT / f"matriz_{a}_{b}_ha.csv", encoding="utf-8-sig")
    pr = pd.DataFrame(m["matriz_transicion"], index=nombres, columns=nombres); pr.index.name = f"{a} \\ {b}"
    pr.round(4).to_csv(OUT / f"matriz_{a}_{b}_transicion.csv", encoding="utf-8-sig")
    # MOLUSCE da el área en unidades del SRC al cuadrado (unidad "metre" → m²); aquí se pasa a hectáreas
    assert m["unidad"] == "metre" and m["area_pixel"] == 900.0
    ha_ = lambda v: np.array(v) / 1e4
    ac = pd.DataFrame({"clase": nombres, f"{a} (ha)": ha_(m["area_inicial"]), f"{b} (ha)": ha_(m["area_final"]),
                       "Δ (ha)": ha_(m["delta"]), f"{a} %": m["pct_inicial"], f"{b} %": m["pct_final"], "Δ (puntos %)": m["delta_pct"]})
    ac.round(4).to_csv(OUT / f"cambios_area_{a}_{b}.csv", index=False, encoding="utf-8-sig")
for a, b in PARES:
    guardar_matrices(a, b)

# áreas por fecha
areas = pd.DataFrame({k: [CEL_HA * int(((mapas[k] == c) & soporte).sum()) for c in K] for k in MAPAS}, index=[NOM[c] for c in K])
areas_pct = 100 * areas / AREA_HA
pd.concat({"ha": areas, "pct": areas_pct}, axis=1).round(2).to_csv(OUT / "areas_clase.csv", encoding="utf-8-sig")

# ---------------------------------------------------------------- 3. componentes del cambio
filas_c, filas_p = [], []
for (a, b), t in T.items():
    g = t.sum(0) - np.diag(t); l = t.sum(1) - np.diag(t)
    for i, c in enumerate(K):
        filas_c.append({"par": f"{a}→{b}", "clase": NOM[c], "area_inicial_ha": t[i].sum() * CEL_HA, "area_final_ha": t[:, i].sum() * CEL_HA,
                        "persistencia_ha": t[i, i] * CEL_HA, "ganancia_ha": g[i] * CEL_HA, "perdida_ha": l[i] * CEL_HA,
                        "cambio_neto_ha": (g[i] - l[i]) * CEL_HA, "intercambio_ha": 2 * min(g[i], l[i]) * CEL_HA,
                        "cambio_total_ha": (g[i] + l[i]) * CEL_HA})
    total = t.sum() - np.trace(t)
    cantidad = np.abs(g - l).sum() / 2
    exch = sum(2 * min(t[i, j], t[j, i]) for i in range(6) for j in range(i + 1, 6))
    filas_p.append({"par": f"{a}→{b}", "años": ANIO[b] - ANIO[a], "cambio_total_pct": 100 * total / N,
                    "cantidad_pct": 100 * cantidad / N, "intercambio_pct": 100 * exch / N,
                    "desplazamiento_pct": 100 * (total - cantidad - exch) / N, "persistencia_pct": 100 * np.trace(t) / N})
comp = pd.DataFrame(filas_c); comp.round(2).to_csv(OUT / "componentes_clase.csv", index=False, encoding="utf-8-sig")
paisaje = pd.DataFrame(filas_p); paisaje.round(3).to_csv(OUT / "componentes_paisaje.csv", index=False, encoding="utf-8-sig")

# ---------------------------------------------------------------- 4. análisis de intensidad
def intensidad(intervalos, etiqueta):
    """intervalos: lista de (a, b). Devuelve tablas de los niveles de intervalo, categoría y transición."""
    dur_total = ANIO[intervalos[-1][1]] - ANIO[intervalos[0][0]]
    cambios = [T[p].sum() - np.trace(T[p]) for p in intervalos]
    U = 100 * sum(cambios) / N / dur_total
    f_int, f_cat, f_tr = [], [], []
    for (a, b), ch in zip(intervalos, cambios):
        t = T[(a, b)]; d = ANIO[b] - ANIO[a]; S = 100 * ch / N / d
        f_int.append({"serie": etiqueta, "intervalo": f"{ANIO[a]}–{ANIO[b]}", "años": d, "cambio_pct_paisaje": 100 * ch / N,
                      "S_intensidad_anual_pct": S, "U_uniforme_pct": U, "ritmo": "rápido" if S > U else "lento"})
        ini, fin = t.sum(1), t.sum(0); g = fin - np.diag(t); l = ini - np.diag(t)
        for i, c in enumerate(K):
            G = 100 * g[i] / fin[i] / d; L = 100 * l[i] / ini[i] / d
            f_cat.append({"serie": etiqueta, "intervalo": f"{ANIO[a]}–{ANIO[b]}", "clase": NOM[c], "ganancia_ha": g[i] * CEL_HA,
                          "G_intensidad_ganancia_pct": G, "perdida_ha": l[i] * CEL_HA, "L_intensidad_perdida_pct": L, "S_pct": S,
                          "ganancia": "activa" if G > S else "latente", "perdida": "activa" if L > S else "latente"})
        # transición: ganancia de n desde i (relativa al área de i al inicio); pérdida de m hacia j (área de j al final)
        for n in (1, 4, 5, 6):                       # ganancias de Bosque, Pastos, Urbano, Cultivo
            jn = K.index(n); W = 100 * g[jn] / (N - ini[jn]) / d
            for i, c in enumerate(K):
                if i == jn:
                    continue
                R = 100 * t[i, jn] / ini[i] / d
                f_tr.append({"serie": etiqueta, "intervalo": f"{ANIO[a]}–{ANIO[b]}", "tipo": f"ganancia de {NOM[n]}", "otra_clase": NOM[c],
                             "transicion_ha": t[i, jn] * CEL_HA, "intensidad_pct": R, "uniforme_pct": W,
                             "lectura": "la busca" if R > W else "la evita"})
        for m_ in (1, 3):                            # pérdidas de Bosque y Páramo
            im = K.index(m_); V = 100 * l[im] / (N - fin[im]) / d
            for j, c in enumerate(K):
                if j == im:
                    continue
                Q = 100 * t[im, j] / fin[j] / d
                f_tr.append({"serie": etiqueta, "intervalo": f"{ANIO[a]}–{ANIO[b]}", "tipo": f"pérdida de {NOM[m_]}", "otra_clase": NOM[c],
                             "transicion_ha": t[im, j] * CEL_HA, "intensidad_pct": Q, "uniforme_pct": V,
                             "lectura": "la busca" if Q > V else "la evita"})
    return pd.DataFrame(f_int), pd.DataFrame(f_cat), pd.DataFrame(f_tr)
ii, ic, it = intensidad([("1986", "2001"), ("2001", "2025")], "v3")
ii.round(3).to_csv(OUT / "intensidad_intervalo.csv", index=False, encoding="utf-8-sig")
ic.round(3).to_csv(OUT / "intensidad_categoria.csv", index=False, encoding="utf-8-sig")
it.round(3).to_csv(OUT / "intensidad_transicion.csv", index=False, encoding="utf-8-sig")

# ---------------------------------------------------------------- 5. mapas temáticos
B, A, PA, P, U_, C = 1, 2, 3, 4, 5, 6
CAT = {1: ("Pérdida de bosque (a pastos, cultivo o urbano)", "#f47230"),
       2: ("Recuperación de bosque (desde pastos o cultivo)", "#257de0"),
       3: ("Pastos → cultivo", "#7b4fbf"),
       4: ("Expansión urbana", "#b3001b"),
       5: ("Cambios en el límite bosque–páramo", "#8c6d46"),
       6: ("Otros cambios (agua, cultivo → pastos, ...)", "#9e9e9e")}
def categorias(x, y):
    c = np.zeros(x.shape, "uint8"); cambio = (x != y) & (x > 0) & (y > 0)
    c[cambio] = 6
    c[cambio & ((x == PA) | (y == PA))] = 5
    c[cambio & (x == P) & (y == C)] = 3
    c[cambio & np.isin(x, [P, C]) & (y == B)] = 2
    c[cambio & (x == B) & np.isin(y, [P, C, U_])] = 1
    c[cambio & (y == U_)] = 4
    c[(x == y) & (x > 0)] = 9                        # persistencia
    return c
cats, filas_cat = {}, []
for a, b in [("1986", "2001"), ("2001", "2025"), ("1986", "2025"), ("2001arm", "2025arm")]:
    x = np.where(soporte, mapas[a], 0); y = np.where(soporte, mapas[b], 0)
    cats[(a, b)] = categorias(x, y)
    with rasterio.open(OUT / f"transicion_{a}_{b}.tif", "w", **dict(pf, dtype="uint8")) as o:
        o.write(np.where(soporte, x * 10 + y, 0).astype("uint8"), 1)      # código origen·10 + destino
    with rasterio.open(OUT / f"categorias_cambio_{a}_{b}.tif", "w", **pf) as o:
        o.write(cats[(a, b)], 1)
    for k_, (n_, _) in list(CAT.items()) + [(9, ("Sin cambio", ""))]:
        filas_cat.append({"par": f"{a}→{b}", "categoria": n_, "ha": CEL_HA * int((cats[(a, b)] == k_).sum()),
                          "pct_cuenca": 100 * int((cats[(a, b)] == k_).sum()) / N})
pd.DataFrame(filas_cat).round(2).to_csv(OUT / "categorias_cambio.csv", index=False, encoding="utf-8-sig")

x, y, z = (np.where(soporte, mapas[k], 0) for k in ("1986", "2001", "2025"))
tray = np.zeros(x.shape, "uint8")
TRAY = {1: ("Estable", "#e3e3e3"), 2: ("Cambio solo en 1986–2001", "#257de0"), 3: ("Cambio solo en 2001–2025", "#f47230"),
        4: ("Cambia y vuelve a la clase de 1986", "#b3001b"), 5: ("Dos cambios distintos", "#1f1f1f")}
tray[soporte & (x == y) & (y == z)] = 1
tray[soporte & (x != y) & (y == z)] = 2
tray[soporte & (x == y) & (y != z)] = 3
tray[soporte & (x != y) & (z == x)] = 4
tray[soporte & (x != y) & (y != z) & (z != x)] = 5
assert (tray[soporte] > 0).all()
with rasterio.open(OUT / "trayectorias_1986_2001_2025.tif", "w", **pf) as o:
    o.write(tray, 1)
tr_tab = pd.DataFrame([{"trayectoria": n_, "ha": CEL_HA * int((tray == k_).sum()), "pct_cuenca": 100 * int((tray == k_).sum()) / N}
                       for k_, (n_, _) in TRAY.items()])
tr_tab.round(2).to_csv(OUT / "trayectorias.csv", index=False, encoding="utf-8-sig")
# reversiones por par de clases (las más frecuentes)
rev = pd.Series(list(zip(x[tray == 4], y[tray == 4]))).value_counts().head(8)
rev_tab = pd.DataFrame([{"trayectoria": f"{NOM[p_]} → {NOM[q_]} → {NOM[p_]}", "ha": v * CEL_HA, "pct_cuenca": 100 * v / N}
                        for (p_, q_), v in rev.items()])
rev_tab.round(2).to_csv(OUT / "reversiones_principales.csv", index=False, encoding="utf-8-sig")

# cambio por franja de altitud (DEM Copernicus GLO-30 en la grilla del proyecto)
with rasterio.open(RAIZ.parent / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif") as s_:
    dem = s_.read(1)
filas_alt = []
for lo, hi in [(0, 1200), (1200, 1800), (1800, 2400), (2400, 6000)]:
    m_ = soporte & (dem >= lo) & (dem < hi); n_ = int(m_.sum())
    for (a, b), cc in cats.items():
        if a.endswith("arm"):
            continue
        fila = {"franja_m": f"{lo}–{hi}", "par": f"{a}→{b}", "ha_franja": n_ * CEL_HA, "pct_cuenca": 100 * n_ / N}
        for k_, (n2, _) in CAT.items():
            fila[n2] = 100 * int(((cc == k_) & m_).sum()) / n_
        fila["Cambia (total)"] = 100 * int(((cc > 0) & (cc < 9) & m_).sum()) / n_
        filas_alt.append(fila)
alt = pd.DataFrame(filas_alt); alt.round(2).to_csv(OUT / "cambio_por_altitud.csv", index=False, encoding="utf-8-sig")

# ---------------------------------------------------------------- diagnóstico
diag = {"pixeles_cuenca": int(cuenca.sum()), "pixeles_soporte_comun": N, "area_soporte_ha": AREA_HA,
        "pct_cuenca_excluida": 100 * (1 - N / int(cuenca.sum())),
        "pct_excluida_por_nubes_v3": 100 * (1 - int(validos_v3.sum()) / int(cuenca.sum())),
        "agua_reasignada_px": agua_reasignada, "molusce_version": mol["molusce_version"],
        "molusce_unidad_area": mol["pares"]["1986:2001"]["unidad"], "dif_max_molusce_vs_numpy_px": verif,
        "duraciones_anios": {f"{a}-{b}": ANIO[b] - ANIO[a] for a, b in PARES}}
json.dump(diag, open(OUT / "oe2_diag.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)

# ================================================================ figuras
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from scipy.ndimage import binary_erosion
TINTA, TINTA2, REJ = "#1f1f1f", "#6b6b6b", "#e6e6e6"
COL = {1: "#1b5e20", 2: "#1565c0", 3: "#b08d57", 4: "#9ccc65", 5: "#d81b60", 6: "#fdd835"}
plt.rcParams.update({"font.family": "Segoe UI", "font.size": 9, "axes.edgecolor": "#bdbdbd", "axes.labelcolor": TINTA2,
                     "xtick.color": TINTA2, "ytick.color": TINTA2, "savefig.dpi": 200})
fi, ci = np.where(cuenca)      # la cuenca toca el borde de la grilla: recorte limitado al ráster
r0, r1 = max(fi.min() - 5, 0), min(fi.max() + 6, cuenca.shape[0]); c0, c1 = max(ci.min() - 5, 0), min(ci.max() + 6, cuenca.shape[1])
rec = lambda a_: a_[r0:r1, c0:c1]
borde = cuenca & ~binary_erosion(cuenca)
def contorno(ax):
    ax.imshow(rec(np.where(borde, 1.0, np.nan)), cmap=ListedColormap([TINTA]), interpolation="nearest")
    ax.imshow(rec(np.where(cuenca & ~soporte, 1.0, np.nan)), cmap=ListedColormap(["#ffffff"]), interpolation="nearest")
    ax.set_axis_off()

# --- figura 1: mapas de categorías de cambio y de trayectorias
fig, axs = plt.subplots(2, 2, figsize=(13, 11.5))
cm = ListedColormap([CAT[k_][1] for k_ in range(1, 7)] + ["#ececec"] * 3)
for ax, (a, b) in zip(axs.flat[:3], [("1986", "2001"), ("2001", "2025"), ("1986", "2025")]):
    c_ = cats[(a, b)].astype(float); c_[c_ == 0] = np.nan
    ax.imshow(rec(c_), cmap=cm, vmin=0.5, vmax=9.5, interpolation="nearest"); contorno(ax)
    pct_c = 100 * ((cats[(a, b)] > 0) & (cats[(a, b)] < 9)).sum() / N
    ax.set_title(f"{a} → {b}: cambia el {pct_c:.1f} % de la cuenca", loc="left", fontsize=11, color=TINTA)
ax = axs[1, 0]
ax.legend(handles=[Patch(color=CAT[k_][1], label=CAT[k_][0]) for k_ in CAT] + [Patch(color="#ececec", label="Sin cambio")],
          loc="lower left", fontsize=7.5, frameon=True, framealpha=0.9, edgecolor="none")
ax = axs[1, 1]
t_ = tray.astype(float); t_[t_ == 0] = np.nan
ax.imshow(rec(t_), cmap=ListedColormap([TRAY[k_][1] for k_ in TRAY]), vmin=0.5, vmax=5.5, interpolation="nearest"); contorno(ax)
ax.set_title("Trayectorias 1986 → 2001 → 2025", loc="left", fontsize=11, color=TINTA)
ax.legend(handles=[Patch(color=TRAY[k_][1], label=f"{TRAY[k_][0]} ({tr_tab.pct_cuenca[k_ - 1]:.1f} %)") for k_ in TRAY],
          loc="lower left", fontsize=7.5, frameon=True, framealpha=0.9, edgecolor="none")
fig.suptitle("Bugalagrande · OE2, cambios de cobertura (mapas v3 sin validar; blanco = nubes excluidas)", x=0.01, ha="left", fontsize=12.5)
fig.tight_layout(); fig.savefig(OUT / "fig_oe2_mapas_cambio.png", facecolor="white"); plt.close(fig)

# --- figura 2: ganancias y pérdidas por clase, e intensidad
fig, axs = plt.subplots(2, 2, figsize=(13, 9), gridspec_kw={"height_ratios": [1.15, 1]})
for ax, (a, b) in zip(axs[0], [("1986", "2001"), ("2001", "2025")]):
    d_ = comp[comp.par == f"{a}→{b}"].set_index("clase").loc[[NOM[k_] for k_ in K]]
    yy = np.arange(6)[::-1]
    ax.barh(yy, d_.ganancia_ha / 1000, color="#257de0", height=0.62, label="Ganancia")
    ax.barh(yy, -d_.perdida_ha / 1000, color="#f47230", height=0.62, label="Pérdida")
    ax.plot(d_.cambio_neto_ha / 1000, yy, "D", color=TINTA, ms=5, label="Cambio neto")
    for y_, gv, lv, nv in zip(yy, d_.ganancia_ha, d_.perdida_ha, d_.cambio_neto_ha):
        ax.text(gv / 1000 + 0.15, y_, f"+{gv:,.0f}".replace(",", " "), va="center", fontsize=7.5, color=TINTA2)
        ax.text(-lv / 1000 - 0.15, y_, f"−{lv:,.0f}".replace(",", " "), va="center", ha="right", fontsize=7.5, color=TINTA2)
    ax.set_yticks(yy); ax.set_yticklabels(d_.index); ax.axvline(0, color=TINTA, lw=0.8)
    ax.set_xlim(-12, 12.5); ax.xaxis.grid(True, color=REJ); ax.set_axisbelow(True)
    ax.set_xlabel("miles de ha"); ax.set_title(f"{a} → {b} ({ANIO[b] - ANIO[a]} años)", loc="left", fontsize=11, color=TINTA)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
axs[0, 1].legend(loc="lower right", fontsize=8, frameon=False)
ax = axs[1, 0]
xs = np.arange(len(ii)); ax.bar(xs, ii.S_intensidad_anual_pct, width=0.5, color=["#257de0", "#f47230"])
ax.axhline(ii.U_uniforme_pct.iloc[0], color=TINTA, ls="--", lw=1)
ax.text(1.32, ii.U_uniforme_pct.iloc[0], f"uniforme\n{ii.U_uniforme_pct.iloc[0]:.2f} %/año", va="center", fontsize=8, color=TINTA)
for x_, v in zip(xs, ii.S_intensidad_anual_pct):
    ax.text(x_, v + 0.02, f"{v:.2f} %/año", ha="center", fontsize=8.5, color=TINTA)
ax.set_xticks(xs); ax.set_xticklabels(ii.intervalo); ax.set_xlim(-0.6, 1.9)
ax.set_ylabel("cambio anual (% de la cuenca)"); ax.yaxis.grid(True, color=REJ); ax.set_axisbelow(True)
ax.set_title("Intensidad por intervalo", loc="left", fontsize=11, color=TINTA)
for s_ in ("top", "right"):
    ax.spines[s_].set_visible(False)
ax = axs[1, 1]
w = 0.2; base = np.arange(6)
for j_, (iv, col_g, col_l) in enumerate([("1986–2001", "#9cc3f0", "#f9b998"), ("2001–2025", "#257de0", "#f47230")]):
    d_ = ic[ic.intervalo == iv].set_index("clase").loc[[NOM[k_] for k_ in K]]
    ax.bar(base + (j_ * 2 - 1.5) * w, d_.G_intensidad_ganancia_pct, w, color=col_g, label=f"ganancia {iv}")
    ax.bar(base + (j_ * 2 - 0.5) * w, d_.L_intensidad_perdida_pct, w, color=col_l, label=f"pérdida {iv}")
    S_ = d_.S_pct.iloc[0]
    ax.hlines(S_, -0.5, 5.5, color=TINTA if j_ else TINTA2, ls="--" if j_ else ":", lw=1)
    ax.text(5.55, S_, f"S {iv}", va="center", fontsize=7.5, color=TINTA2)
ax.set_xticks(base); ax.set_xticklabels([NOM[k_] for k_ in K]); ax.set_ylabel("% anual del área de la clase")
ax.set_xlim(-0.6, 6.4); ax.yaxis.grid(True, color=REJ); ax.set_axisbelow(True)
ax.legend(fontsize=7.5, frameon=False, ncol=2, loc="upper left")
ax.set_title("Intensidad por clase (barra sobre la línea S = clase activa)", loc="left", fontsize=11, color=TINTA)
for s_ in ("top", "right"):
    ax.spines[s_].set_visible(False)
fig.suptitle("Bugalagrande · OE2, componentes del cambio y análisis de intensidad (mapas v3 sin validar)", x=0.01, ha="left", fontsize=12.5)
fig.tight_layout(); fig.savefig(OUT / "fig_oe2_componentes_intensidad.png", facecolor="white"); plt.close(fig)

# --- figura 3: diagrama de flujos 1986 → 2001 → 2025
fig, ax = plt.subplots(figsize=(12, 7.5))
fechas = ["1986", "2001", "2025"]; X = [0, 1, 2]; ANCHO = 0.07; HUECO = 0.012 * N
orden = [1, 4, 6, 3, 2, 5]
def pos_columna(k):
    y0, pos = 0.0, {}
    for c in orden:
        h = int(((mapas[k] == c) & soporte).sum()); pos[c] = [y0, y0 + h]; y0 += h + HUECO
    return pos
P_ = {k: pos_columna(k) for k in fechas}
s_ = lambda u: u * u * (3 - 2 * u)
uu = np.linspace(0, 1, 60)
for (a, b), xa, xb in [(("1986", "2001"), 0, 1), (("2001", "2025"), 1, 2)]:
    t = T[(a, b)]; sal = {c: P_[a][c][0] for c in orden}; lle = {c: P_[b][c][0] for c in orden}
    for i in orden:
        for j in orden:
            v = t[K.index(i), K.index(j)]
            if v == 0:
                continue
            y0a, y0b = sal[i], lle[j]; sal[i] += v; lle[j] += v
            xx = xa + ANCHO / 2 + (xb - xa - ANCHO) * uu
            lo = y0a + (y0b - y0a) * s_(uu); hi = lo + v
            ax.fill_between(xx, lo, hi, color=COL[i], alpha=0.35 if i == j else 0.6, lw=0)
def y_etiquetas(k, sep=0.03 * N):
    """Centros de las barras, separados al menos `sep` para que las etiquetas de clases pequeñas no se pisen."""
    ys = [(P_[k][c][0] + P_[k][c][1]) / 2 for c in orden]
    for n_ in range(1, len(ys)):
        ys[n_] = max(ys[n_], ys[n_ - 1] + sep)
    return dict(zip(orden, ys))
for k, x_ in zip(fechas, X):
    ye = y_etiquetas(k)
    for c in orden:
        y0, y1 = P_[k][c]
        ax.add_patch(plt.Rectangle((x_ - ANCHO / 2, y0), ANCHO, y1 - y0, color=COL[c], lw=0))
        pct = 100 * (y1 - y0) / N
        if x_ == 0:
            ax.text(x_ - ANCHO / 2 - 0.02, ye[c], f"{NOM[c]}  {pct:.1f} %", ha="right", va="center", fontsize=9, color=TINTA)
        elif x_ == 2:
            ax.text(x_ + ANCHO / 2 + 0.02, ye[c], f"{pct:.1f} %  {NOM[c]}", ha="left", va="center", fontsize=9, color=TINTA)
        elif pct > 1.5:
            ax.text(x_, (y0 + y1) / 2, f"{pct:.1f}", ha="center", va="center", fontsize=8, color="white" if c in (1, 2) else TINTA)
    ax.text(x_, -0.03 * N, k, ha="center", va="top", fontsize=12, color=TINTA, fontweight="semibold")
ax.set_xlim(-0.55, 2.55); ax.set_ylim(N * 1.12, -0.08 * N); ax.set_axis_off()
ax.set_title("Flujos entre coberturas, % de la cuenca (franjas claras = persistencia; mapas v3 sin validar)",
             loc="left", fontsize=11.5, color=TINTA)
fig.tight_layout(); fig.savefig(OUT / "fig_oe2_flujos.png", facecolor="white"); plt.close(fig)

pd.set_option("display.width", 220)
print(areas_pct.round(2)); print(paisaje.round(2).to_string(index=False)); print(ii.round(3).to_string(index=False))
print(ic.round(3).to_string(index=False)); print(tr_tab.round(2).to_string(index=False)); print(rev_tab.round(2).to_string(index=False))
print(pd.DataFrame(filas_cat).round(2).to_string(index=False)); print(json.dumps(diag, ensure_ascii=False, indent=1))
