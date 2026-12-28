# -*- coding: utf-8 -*-
"""28 - OE1: concordancia de los mapas LULC con productos independientes (no es exactitud en sentido estricto).

Referencias (recortes a la grilla del proyecto, EPSG:32618, 30 m; se guardan en Datos_Referencia/):
  - ESA WorldCover 10 m 2021 v200, tesela N03W078 (Zanaga et al. 2022; CC-BY 4.0). Remuestreo por moda a 30 m.
  - Hansen Global Forest Change 2024 v1.12, tesela 10N_080W (Hansen et al. 2013): treecover2000 (promedio),
    lossyear y gain (vecino más cercano). Bosque 2000 = cobertura arbórea >= UMBRAL_TC %; bosque 2024 = bosque 2000
    sin pérdida 2001-2024 (la ganancia solo existe para 2000-2012 y no se suma).
  - MapBiomas Colombia (si existe Datos_Referencia/MapBiomas/*.tif, exportado con GEE/04_mapbiomas_referencia.js).
Lectura parcial por HTTP (/vsicurl/): solo se transfiere la ventana de la cuenca.
Comparación en toda la cuenca (población completa, sin error de muestreo), excluyendo nubes de cada mapa:
  - Bosque / no bosque frente a las tres referencias.
  - Cinco clases agregadas frente a WorldCover y MapBiomas: Bosque, Natural no boscosa (Páramo), Agropecuaria
    (Pastos + Cultivo), Agua, Urbana/sin vegetación. WorldCover no separa pasto de herbazal natural: su clase 30
    (pastizal) y 20 (arbustal) se asignan a Natural no boscosa por encima de COTA_PARAMO m y a Agropecuaria debajo
    (supuesto explícito).
  - Destino en las referencias de los píxeles que el mapa propio da como ganancia de bosque 1986→2025.
Salidas: Salidas_v3/validacion/independientes/{concordancia_bosque.csv, concordancia_5clases.csv,
          matriz_<mapa>_<ref>.csv, ganancia_bosque_destino.csv, tendencia_bosque.csv, ref_diag.json, fig_*.png}
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
import json
import glob
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import from_bounds
from rasterio.warp import reproject, Resampling, transform_bounds
from scipy.ndimage import distance_transform_edt, uniform_filter

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; MK = V3 / "markov"; HI = V3 / "hidrologia"
REF = RAIZ.parent / "Datos_Referencia"; REF.mkdir(exist_ok=True)
OUT = V3 / "validacion" / "independientes"; OUT.mkdir(parents=True, exist_ok=True)
UMBRAL_TC = 30
COTA_PARAMO = 3200
URL = {"worldcover": "https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_N03W078_Map.tif",
       "treecover2000": "https://storage.googleapis.com/earthenginepartners-hansen/GFC-2024-v1.12/Hansen_GFC-2024-v1.12_treecover2000_10N_080W.tif",
       "lossyear": "https://storage.googleapis.com/earthenginepartners-hansen/GFC-2024-v1.12/Hansen_GFC-2024-v1.12_lossyear_10N_080W.tif",
       "gain": "https://storage.googleapis.com/earthenginepartners-hansen/GFC-2024-v1.12/Hansen_GFC-2024-v1.12_gain_10N_080W.tif"}
REMUESTREO = {"worldcover": Resampling.mode, "treecover2000": Resampling.average, "lossyear": Resampling.nearest,
              "gain": Resampling.nearest}

with rasterio.open(HI / "subcuencas.tif") as s:
    lab = s.read(1); perfil = s.profile
cuenca = lab > 0
with rasterio.open(RAIZ.parent / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif") as d:
    dem = d.read(1).astype("float64")

# ---------------------------------------------------------------- recortes de referencia
os.environ.update({"GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR", "CPL_VSIL_CURL_ALLOWED_EXTENSIONS": ".tif",
                   "GDAL_HTTP_MAX_RETRY": "4", "GDAL_HTTP_RETRY_DELAY": "2"})
t = perfil["transform"]; H, W = lab.shape
bx = (t[2], t[5] + H * t[4], t[2] + W * t[0], t[5])
ref = {}
for k, u in URL.items():
    f = REF / f"{k}_grilla_bugalagrande.tif"
    if not f.exists():
        with rasterio.open("/vsicurl/" + u) as s:
            b = transform_bounds(perfil["crs"], s.crs, *bx, densify_pts=21)
            b = (b[0] - 0.01, b[1] - 0.01, b[2] + 0.01, b[3] + 0.01)
            win = from_bounds(*b, transform=s.transform).round_offsets().round_lengths()
            a = s.read(1, window=win); tw = s.window_transform(win)
            dst = np.zeros(lab.shape, a.dtype)
            reproject(a, dst, src_transform=tw, src_crs=s.crs, dst_transform=t, dst_crs=perfil["crs"],
                      resampling=REMUESTREO[k], src_nodata=None)
        with rasterio.open(f, "w", **dict(perfil, dtype=dst.dtype.name, nodata=None, compress="lzw")) as o:
            o.write(dst, 1)
        print(f"{k}: ventana {win.width}x{win.height} px leída de {u}")
    with rasterio.open(f) as s:
        ref[k] = s.read(1)
mb = sorted(glob.glob(str(REF / "MapBiomas" / "*.tif")))
MB = {}
if mb:
    with rasterio.open(mb[0]) as s:
        assert s.transform == t and s.shape == lab.shape, "MapBiomas no está en la grilla del proyecto"
        desc = s.descriptions
        for i in range(s.count):
            nombre = (desc[i] or f"b{i + 1}").replace("classification_", "")
            MB[nombre] = s.read(i + 1)
    print("MapBiomas:", Path(mb[0]).name, list(MB))

# ---------------------------------------------------------------- mapas propios (agua limpiada como en el script 22)
def leer(p):
    with rasterio.open(p) as s:
        return s.read(1)
AGUA_OK = leer(MK / "agua_plausible.tif") == 1
def limpiar_agua(m):
    m = m.copy(); malo = (m == 2) & ~AGUA_OK
    for w in (7, 15, 31):
        if not malo.any():
            break
        frec = np.stack([uniform_filter((m == k).astype("float32"), w) if k != 2 else np.zeros(m.shape, "float32") for k in range(1, 7)])
        mejor = frec.argmax(0) + 1; hay = frec.max(0) > 0
        m[malo & hay] = mejor[malo & hay]; malo = (m == 2) & ~AGUA_OK
    m[malo] = 1
    return m
MAPAS = {"1986": V3 / "clasificacion" / "clas_P1986_svm_filtrado.tif", "2001": V3 / "clasificacion" / "clas_P2001_svm_filtrado.tif",
         "2025": V3 / "clasificacion" / "clas_P2025_svm_filtrado.tif", "2025arm": V3 / "calidad" / "armonizado_rf_P2025.tif"}
mapas = {k: limpiar_agua(leer(p)) for k, p in MAPAS.items()}       # 0 = nube/sin dato: se excluye

# ---------------------------------------------------------------- referencias en clases comunes
C5 = {1: "Bosque", 2: "Natural no boscosa", 3: "Agropecuaria", 4: "Agua", 5: "Urbana/sin vegetación"}
PROPIO_A_C5 = {1: 1, 3: 2, 4: 3, 6: 3, 2: 4, 5: 5}
def a_c5_propio(m):
    out = np.zeros(m.shape, "uint8")
    for a, b in PROPIO_A_C5.items():
        out[m == a] = b
    return out
alto = dem >= COTA_PARAMO
wc = ref["worldcover"]
wc5 = np.zeros(lab.shape, "uint8")
wc5[wc == 10] = 1
wc5[np.isin(wc, [20, 30]) & alto] = 2; wc5[np.isin(wc, [20, 30]) & ~alto] = 3
wc5[np.isin(wc, [90, 100])] = 2
wc5[wc == 40] = 3; wc5[wc == 80] = 4; wc5[np.isin(wc, [50, 60])] = 5
MB_A_C5 = {1: [3, 5, 6, 49, 9], 2: [10, 11, 12, 13, 29, 32, 50, 81, 82], 3: [14, 21, 35, 74], 4: [26, 31, 33, 34],
           5: [22, 23, 24, 25, 30, 68, 75]}
def a_c5_mb(m):
    out = np.zeros(m.shape, "uint8")
    for b, cods in MB_A_C5.items():
        out[np.isin(m, cods)] = b
    return out
bosque_ref = {"Hansen 2000 (tc≥30 %)": ref["treecover2000"] >= UMBRAL_TC}
lossy = ref["lossyear"]
bosque_ref["Hansen 2024 (2000 − pérdida)"] = bosque_ref["Hansen 2000 (tc≥30 %)"] & ~((lossy >= 1) & (lossy <= 24))
bosque_ref["WorldCover 2021"] = wc == 10
clases_ref = {"WorldCover 2021": wc5}
for anio, m in MB.items():
    bosque_ref[f"MapBiomas {anio}"] = np.isin(m, MB_A_C5[1])
    clases_ref[f"MapBiomas {anio}"] = a_c5_mb(m)
valido_ref = {k: cuenca.copy() for k in bosque_ref}
valido_ref["WorldCover 2021"] = cuenca & (wc > 0)
for anio, m in MB.items():
    valido_ref[f"MapBiomas {anio}"] = cuenca & (m > 0) & (m != 27)

# pares mapa propio ↔ referencia de fecha cercana
PARES = [("2001", "Hansen 2000 (tc≥30 %)"), ("2025", "Hansen 2024 (2000 − pérdida)"), ("2025arm", "Hansen 2024 (2000 − pérdida)"),
         ("2025", "WorldCover 2021"), ("2025arm", "WorldCover 2021")]
if MB:
    ult = max(MB, key=lambda s: int(s) if s.isdigit() else 0)
    PARES += [("1986", "MapBiomas 1986"), ("2001", "MapBiomas 2001"), ("2025", f"MapBiomas {ult}"), ("2025arm", f"MapBiomas {ult}")]
PARES = [(a, b) for a, b in PARES if b in bosque_ref]

# ---------------------------------------------------------------- concordancia bosque / no bosque
fb = []
for mp, rf in PARES:
    v = valido_ref[rf] & (mapas[mp] > 0)
    p = (mapas[mp] == 1)[v]; r = bosque_ref[rf][v]
    oa = float((p == r).mean())
    pe = p.mean() * r.mean() + (1 - p.mean()) * (1 - r.mean())
    fb.append({"mapa": mp, "referencia": rf, "pixeles": int(v.sum()), "concordancia_global": oa,
               "kappa": (oa - pe) / (1 - pe), "pct_bosque_mapa": 100 * p.mean(), "pct_bosque_ref": 100 * r.mean(),
               "bosque_mapa_que_es_bosque_ref": float(r[p].mean()), "bosque_ref_que_es_bosque_mapa": float(p[r].mean())})
fb = pd.DataFrame(fb); fb.round(4).to_csv(OUT / "concordancia_bosque.csv", index=False, encoding="utf-8-sig")

# ---------------------------------------------------------------- cinco clases
f5 = []
for mp, rf in PARES:
    if rf not in clases_ref:
        continue
    v = valido_ref[rf] & (mapas[mp] > 0) & (clases_ref[rf] > 0)
    p = a_c5_propio(mapas[mp])[v]; r = clases_ref[rf][v]
    mat = pd.crosstab(pd.Series(p, name="mapa").map(C5), pd.Series(r, name="referencia").map(C5)) * 0.09
    mat.round(1).to_csv(OUT / f"matriz_{mp}_{rf.replace(' ', '_')}.csv", encoding="utf-8-sig")
    fila = {"mapa": mp, "referencia": rf, "concordancia_global": float((p == r).mean())}
    for c, n in C5.items():
        fila[f"pct_mapa_{n}"] = 100 * float((p == c).mean()); fila[f"pct_ref_{n}"] = 100 * float((r == c).mean())
        fila[f"conc_usuario_{n}"] = float((r[p == c] == c).mean()) if (p == c).any() else np.nan
        fila[f"conc_productor_{n}"] = float((p[r == c] == c).mean()) if (r == c).any() else np.nan
    f5.append(fila)
f5 = pd.DataFrame(f5); f5.round(4).to_csv(OUT / "concordancia_5clases.csv", index=False, encoding="utf-8-sig")

# ---------------------------------------------------------------- ganancia de bosque 1986→2025 del mapa propio
gan = cuenca & (mapas["1986"] > 1) & (mapas["2025"] == 1)
per = cuenca & (mapas["1986"] == 1) & (mapas["2025"] > 1)
gan01 = cuenca & (mapas["2001"] > 1) & (mapas["2025"] == 1)
gd = []
for nombre, msk in (("ganancia 1986→2025 (mapa propio)", gan), ("pérdida 1986→2025 (mapa propio)", per),
                    ("ganancia 2001→2025 (mapa propio)", gan01)):
    fila = {"grupo": nombre, "area_ha": float(msk.sum() * 0.09)}
    for rf, b in bosque_ref.items():
        v = msk & valido_ref[rf]
        fila[f"es_bosque_en_{rf}"] = float(b[v].mean()) if v.any() else np.nan
    fila["es_bosque_en_mapa_2025arm"] = float((mapas["2025arm"][msk] == 1).mean())
    gd.append(fila)
gd = pd.DataFrame(gd); gd.round(4).to_csv(OUT / "ganancia_bosque_destino.csv", index=False, encoding="utf-8-sig")

# ---------------------------------------------------------------- tendencia de la proporción de bosque
td = []
for k, m in mapas.items():
    v = cuenca & (m > 0); td.append({"fuente": "mapa propio", "serie": k, "pct_bosque": 100 * float((m[v] == 1).mean())})
for rf, b in bosque_ref.items():
    v = valido_ref[rf]; td.append({"fuente": rf.split(" ")[0], "serie": rf, "pct_bosque": 100 * float(b[v].mean())})
for u in (50, 75):                                             # sensibilidad al umbral de cobertura arbórea
    td.append({"fuente": "Hansen", "serie": f"Hansen 2000 (tc≥{u} %)", "pct_bosque": 100 * float((ref["treecover2000"] >= u)[cuenca].mean())})
td = pd.DataFrame(td); td.round(2).to_csv(OUT / "tendencia_bosque.csv", index=False, encoding="utf-8-sig")
diag = {"umbral_treecover_pct": UMBRAL_TC, "cota_paramo_m": COTA_PARAMO, "mapbiomas": Path(mb[0]).name if mb else None,
        "urls": URL, "ganancia_hansen_2000_2012_pct_cuenca": 100 * float((ref["gain"][cuenca] > 0).mean()),
        "perdida_hansen_2001_2024_pct_cuenca": 100 * float(((lossy >= 1) & (lossy <= 24))[cuenca].mean())}
json.dump(diag, open(OUT / "ref_diag.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False)
pd.set_option("display.width", 250)
print(fb.round(3).to_string(index=False))
print(f5[["mapa", "referencia", "concordancia_global"] + [c for c in f5.columns if c.startswith(("pct_", "conc_usuario"))]].round(2).T.to_string())
print(gd.round(3).T.to_string()); print(td.round(1).to_string(index=False)); print(json.dumps(diag, indent=1, ensure_ascii=False)[:600])

# ---------------------------------------------------------------- figura: proporción de bosque por fuente y año
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
AZUL, NARANJA, VERDE, MORADO, GRIS, TINTA = "#257de0", "#f47230", "#2f9e5b", "#8a5cd0", "#8a8a8a", "#1f1f1f"
P = td.set_index("serie").pct_bosque
fig, ax = plt.subplots(figsize=(10, 5.5), dpi=150)
ax.plot([1986, 2001, 2025], [P["1986"], P["2001"], P["2025"]], "-o", color=AZUL, lw=2, ms=7, label="mapa propio v3")
ax.plot([2025], [P["2025arm"]], "s", color=AZUL, mfc="white", mew=2, ms=8, label="mapa propio 2025 armonizado")
ax.vlines(2000, P["Hansen 2000 (tc≥75 %)"], P["Hansen 2000 (tc≥30 %)"], color=NARANJA, lw=6, alpha=0.35)
ax.plot([2000, 2024], [P["Hansen 2000 (tc≥30 %)"], P["Hansen 2024 (2000 − pérdida)"]], "-^", color=NARANJA, lw=2, ms=7,
        label="Hansen GFC (cobertura arbórea ≥ 30 %; barra: umbral 75–30 %)")
ax.plot([2021], [P["WorldCover 2021"]], "D", color=VERDE, ms=8, label="ESA WorldCover 2021")
mbs = sorted([(int(k.split()[1]), v) for k, v in P.items() if k.startswith("MapBiomas")])
if mbs:
    ax.plot([a for a, _ in mbs], [v for _, v in mbs], "-v", color=MORADO, lw=2, ms=7, label="MapBiomas Colombia")
for x, y in ((1986, P["1986"]), (2001, P["2001"]), (2025, P["2025"])):
    ax.annotate(f"{y:.0f} %", (x, y), xytext=(6, -12), textcoords="offset points", fontsize=8, color=TINTA)
ax.set_xlim(1983, 2028); ax.set_ylim(30, 80); ax.set_ylabel("Bosque en la cuenca (%)"); ax.grid(alpha=0.3)
ax.legend(frameon=False, fontsize=8, loc="upper left")
ax.set_title("Proporción de bosque según el mapa propio y productos independientes (definiciones de bosque distintas)",
             loc="left", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "fig_bosque_fuentes.png", facecolor="white")
