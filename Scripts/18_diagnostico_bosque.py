# -*- coding: utf-8 -*-
"""18 - ¿Por qué aumenta el Bosque? Diagnóstico de artefacto vs cambio real (mapas v3).

Pruebas
  A. Dónde ocurre la ganancia 2001→2025 (cota, pendiente, distancia al bosque de 2001).
  B. NDVI de píxeles estables en los tres periodos (misma clase): desplazamiento sistemático entre sensores.
  C. NDVI de los píxeles que "ganan" bosque frente al bosque estable (¿bosque maduro o vegetación secundaria?).
  D. Clasificador ÚNICO (Random Forest entrenado solo con las muestras de P2001) aplicado a P2001 y a P2025,
     con y sin normalización radiométrica relativa IR-MAD (Canty & Nielsen 2008) de P2025 hacia P2001
     sobre píxeles pseudoinvariantes. Mide cuánto del aumento depende de cambiar de clasificador/ROIs/sensor.
  E. Distribución altitudinal de las muestras de Bosque de cada periodo.
Salida: Salidas_v3/calidad/diagnostico_bosque.md (+ .json). Uso: python 18_diagnostico_bosque.py
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
from pathlib import Path
import json
import numpy as np
import rasterio
import geopandas as gpd
from scipy import linalg, stats
from scipy.ndimage import distance_transform_edt, uniform_filter
from sklearn.ensemble import RandomForestClassifier

RAIZ = Path(__file__).resolve().parents[1]
PROY = RAIZ.parent
V3 = RAIZ / "Salidas_v3"
SEM = 42
rng = np.random.default_rng(SEM)
HA = 0.09
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
R = {}

def leer_stack(p):
    with rasterio.open(RAIZ / "Descargas" / f"stack_medoid_antihaze_{p}.tif") as s:
        a = s.read().astype("float32"); nod = s.nodata
    a[np.isclose(a, nod)] = np.nan
    return a
def leer_mapa(p):
    with rasterio.open(V3 / "clasificacion" / f"clas_{p}_svm_filtrado.tif") as s:
        return s.read(1)

S = {p: leer_stack(p) for p in ("P2001", "P2025")}
M = {p: leer_mapa(p) for p in ("P1986", "P2001", "P2025")}
with rasterio.open(PROY / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif") as d:
    dem = d.read(1).astype("float32"); dem[dem < -1000] = np.nan
gy, gx = np.gradient(dem, 30.0)
pend = np.degrees(np.arctan(np.hypot(gx, gy)))
NDVI = {p: S[p][6] for p in S}            # banda 7 = NDVI
valido = (M["P2001"] > 0) & (M["P2025"] > 0) & np.isfinite(NDVI["P2001"]) & np.isfinite(NDVI["P2025"])

# ---------------- A. dónde ocurre la ganancia
gan = valido & (M["P2001"] != 1) & (M["P2025"] == 1)
per = valido & (M["P2001"] == 1) & (M["P2025"] != 1)
est = valido & (M["P1986"] == 1) & (M["P2001"] == 1) & (M["P2025"] == 1)
dist = distance_transform_edt(M["P2001"] != 1) * 30.0     # m al bosque 2001 más cercano
def q(a): return [round(float(x), 1) for x in np.nanpercentile(a, [10, 50, 90])]
R["A"] = {
    "ganancia_ha": round(gan.sum() * HA, 1), "perdida_ha": round(per.sum() * HA, 1),
    "ganancia_por_origen_ha": {NOM[c]: round(((M["P2001"] == c) & gan).sum() * HA, 1) for c in (2, 3, 4, 5, 6)},
    "cota_p10_50_90": {"ganancia": q(dem[gan]), "bosque_estable": q(dem[est]), "perdida": q(dem[per])},
    "pendiente_p10_50_90": {"ganancia": q(pend[gan]), "bosque_estable": q(pend[est])},
    "ganancia_a_dist_bosque2001_pct": {f"<= {d} m": round(100 * (dist[gan] <= d).mean(), 1) for d in (60, 150, 300, 1000)},
    "ganancia_por_franja_ha": {f"{a}-{b} m": round((gan & (dem >= a) & (dem < b)).sum() * HA, 1)
                               for a, b in [(0, 1200), (1200, 1800), (1800, 2400), (2400, 3000), (3000, 5000)]},
}

# ---------------- B. NDVI de píxeles estables (misma clase en los tres periodos)
R["B"] = {}
for c in (1, 3, 4):
    m = valido & (M["P1986"] == c) & (M["P2001"] == c) & (M["P2025"] == c)
    d = NDVI["P2025"][m] - NDVI["P2001"][m]
    R["B"][NOM[c]] = {"n": int(m.sum()), "ndvi_2001_med": round(float(np.median(NDVI["P2001"][m])), 3),
                      "ndvi_2025_med": round(float(np.median(NDVI["P2025"][m])), 3),
                      "delta_med": round(float(np.median(d)), 3), "delta_p25_p75": q(d)[0:3:2]}

# ---------------- C. NDVI de la ganancia frente al bosque estable
R["C"] = {"ndvi_2001_ganancia": q(NDVI["P2001"][gan]), "ndvi_2025_ganancia": q(NDVI["P2025"][gan]),
          "ndvi_2025_bosque_estable": q(NDVI["P2025"][est]), "ndvi_2001_pastos_estables":
          q(NDVI["P2001"][valido & (M["P1986"] == 4) & (M["P2001"] == 4) & (M["P2025"] == 4)])}

# ---------------- D. IR-MAD (P2025 -> P2001) + clasificador único
B6 = slice(0, 6)
X = S["P2001"][B6].reshape(6, -1).T; Y = S["P2025"][B6].reshape(6, -1).T
ok = np.isfinite(X).all(1) & np.isfinite(Y).all(1) & valido.ravel()
idx = rng.choice(np.flatnonzero(ok), min(250000, ok.sum()), replace=False)
x, y = X[idx].astype("float64"), Y[idx].astype("float64")
w = np.ones(len(idx)); rho_prev = None
for it in range(40):
    sw = w.sum(); mx = (w @ x) / sw; my = (w @ y) / sw
    xc, yc = x - mx, y - my
    sxx = (xc * w[:, None]).T @ xc / sw; syy = (yc * w[:, None]).T @ yc / sw; sxy = (xc * w[:, None]).T @ yc / sw
    r2, A = linalg.eigh(sxy @ linalg.solve(syy, sxy.T), sxx)
    rho = np.sqrt(np.clip(r2, 0, 1)); Bm = linalg.solve(syy, sxy.T @ A); Bm /= np.sqrt(np.diag(Bm.T @ syy @ Bm))
    s = np.sign(np.diag(A.T @ sxy @ Bm)); Bm *= s
    mad = xc @ A - yc @ Bm; var = np.clip(2 * (1 - rho), 1e-6, None)
    chi = (mad ** 2 / var).sum(1); w = 1 - stats.chi2.cdf(chi, 6)
    if rho_prev is not None and np.max(np.abs(rho - rho_prev)) < 1e-5:
        break
    rho_prev = rho
inv = w > 0.95                                                 # pseudoinvariantes (sin cambio, p > 0,95)
coef = []
for b in range(6):                                             # regresión ortogonal 2001 = a + b·2025
    xs, ys = y[inv, b], x[inv, b]
    sx, sy, sxy_ = np.var(xs), np.var(ys), np.cov(xs, ys)[0, 1]
    bb = (sy - sx + np.sqrt((sy - sx) ** 2 + 4 * sxy_ ** 2)) / (2 * sxy_); aa = ys.mean() - bb * xs.mean()
    coef.append((float(aa), float(bb)))
inv_cls = M["P2001"].ravel()[idx][inv]
R["D_irmad"] = {"iteraciones": it + 1, "rho_canonicas": [round(float(v), 4) for v in rho],
                "n_pseudoinvariantes": int(inv.sum()),
                "pseudoinvariantes_por_clase_2001_pct": {NOM[c]: round(100 * float((inv_cls == c).mean()), 1) for c in range(1, 7)},
                "coeficientes_2001_igual_a_mas_b_por_2025": {n: [round(a_, 5), round(b_, 4)] for n, (a_, b_) in
                    zip(["BLUE", "GREEN", "RED", "NIR", "SWIR1", "SWIR2"], coef)}}

def indices(r6):
    bl, g, r, n, s1, s2 = r6
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.stack([bl, g, r, n, s1, s2, (n - r) / (n + r), (g - n) / (g + n), (g - s1) / (g + s1),
                         (s1 - n) / (s1 + n), 1.5 * (n - r) / (n + r + 0.5)])
S25n = indices(np.stack([coef[b][0] + coef[b][1] * S["P2025"][b] for b in range(6)]))
topo = np.stack([dem, pend])
def feats(cube):
    return np.concatenate([cube, topo]).reshape(13, -1).T

g01 = gpd.read_file(V3 / "entrenamiento" / "muestras_P2001.gpkg")
F01 = feats(S["P2001"])
ii = (g01["fila"].values * S["P2001"].shape[2] + g01["columna"].values)
Xtr, ytr = F01[ii], g01["clase"].values
okt = np.isfinite(Xtr).all(1); Xtr, ytr = Xtr[okt], ytr[okt]
keep = np.hstack([rng.choice(np.flatnonzero(ytr == c), min(3000, (ytr == c).sum()), replace=False) for c in np.unique(ytr)])
rf = RandomForestClassifier(500, class_weight="balanced_subsample", n_jobs=-1, random_state=SEM).fit(Xtr[keep], ytr[keep])
def bosque_ha(cube):
    F = feats(cube); m = valido.ravel() & np.isfinite(F).all(1)
    p = np.zeros(F.shape[0], dtype=np.uint8); p[m] = rf.predict(F[m])
    return round((p == 1).sum() * HA, 1), p
b01, p01 = bosque_ha(S["P2001"]); b25raw, p25raw = bosque_ha(S["P2025"]); b25n, p25n = bosque_ha(S25n)
v3_01 = round(((M["P2001"] == 1) & valido).sum() * HA, 1); v3_25 = round(((M["P2025"] == 1) & valido).sum() * HA, 1)
R["D_bosque_ha_soporte_comun"] = {
    "v3 (modelos y ROIs propios de cada periodo)": [v3_01, v3_25, round(v3_25 - v3_01, 1)],
    "RF unico (ROIs 2001) sin normalizar": [b01, b25raw, round(b25raw - b01, 1)],
    "RF unico (ROIs 2001) + IR-MAD 2025->2001": [b01, b25n, round(b25n - b01, 1)],
}

# ---------------- E. cota de las muestras de Bosque por periodo
R["E_cota_muestras_bosque_p10_50_90"] = {}
for p in ("P1986", "P2001", "P2025"):
    g = gpd.read_file(V3 / "entrenamiento" / f"muestras_{p}.gpkg"); g = g[g["clase"] == 1]
    R["E_cota_muestras_bosque_p10_50_90"][p] = q(dem[g["fila"].values, g["columna"].values])

# ---------------- mapas armonizados (RF único, ROIs 2001; P2025 normalizado IR-MAD) con la misma moda 3×3 que v3
from scipy.ndimage import convolve
def moda3(raw):
    counts = np.stack([convolve((raw == c).astype(np.uint8), np.ones((3, 3), np.uint8), mode="constant") for c in range(1, 7)])
    unique = (counts == counts.max(0)).sum(0) == 1
    return np.where((raw > 0) & unique, counts.argmax(0) + 1, raw).astype(np.uint8)
with rasterio.open(V3 / "clasificacion" / "clas_P2001_svm_filtrado.tif") as s:
    perf = s.profile
for nombre, p in (("P2001", p01), ("P2025", p25n)):
    with rasterio.open(V3 / "calidad" / f"armonizado_rf_{nombre}.tif", "w", **perf) as o:
        o.write(moda3(p.reshape(M["P2001"].shape)), 1)

json.dump(R, open(V3 / "calidad" / "diagnostico_bosque.json", "w", encoding="utf-8"), ensure_ascii=False, indent=2)
print(json.dumps(R, ensure_ascii=False, indent=1))
