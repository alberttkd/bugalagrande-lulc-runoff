# -*- coding: utf-8 -*-
"""19 - Simulación de cobertura y uso del suelo a 2040: cadenas de Markov + asignación espacial (tipo CA-Markov).

Mapas: v3 (`clas_<P>_svm_filtrado.tif`, 1986 / 2001 / 2025) y, como sensibilidad, los mapas armonizados del script 18
(RF único con ROIs 2001 y P2025 normalizado con IR-MAD hacia P2001).

0. Restricción física del Agua (máscara del script 19d): el Agua fuera del corredor fluvial se reasigna a la clase
   vecina dominante en los mapas de entrada, y la asignación solo crea Agua dentro del corredor.
1. Matrices de transición observadas (soporte común de cada par de fechas, sin nubes) y escaladas al horizonte
   2025→2040 (15 años) con potencia fraccionaria de matriz P^(15/T); se corrigen y documentan las entradas negativas.
   Escenarios:  A  tendencia 2001–2025 (T = 24)   B  tendencia 1986–2001 (T = 15, sin escalar)
                C  tendencia larga 1986–2025 (T = 39)   D  2001–2025 con radiometría armonizada (sensibilidad).
2. Validación retrospectiva de cantidades: 2001 + B^(24/15) → 2025 (y 1986 + A^(15/24) → 2001) frente a lo observado
   y frente a la hipótesis nula de persistencia.
3. Asignación espacial: por clase de origen, un Random Forest estima P(clase final | variables explicativas)
   (cota, pendiente, orientación, fracción de cada clase en 7×7 píxeles, distancia a cada clase); las cuotas de cada
   transición i→j vienen de Markov y se asignan de forma voraz a los píxeles con mayor potencial (sin repetir píxel).
   Validación: modelo calibrado con 1986→2001 que simula 2025 desde 2001; figura de mérito (Pontius) frente a
   una asignación aleatoria con las mismas cuotas.
Salidas: Salidas_v3/markov/ (CSV, GeoTIFF de 2040 por escenario, figuras PNG, informe .md).
Uso: python 19_markov_2040.py
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
from pathlib import Path
import json
import numpy as np
import pandas as pd
import rasterio
from scipy.linalg import fractional_matrix_power
from scipy.ndimage import distance_transform_edt, uniform_filter
from sklearn.ensemble import RandomForestClassifier

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"
OUT = V3 / "markov"; OUT.mkdir(exist_ok=True)
SEM = 42
HA = 0.09
K = 6
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
COL = {1: "#1b5e20", 2: "#1565c0", 3: "#b08d57", 4: "#9ccc65", 5: "#d81b60", 6: "#fdd835"}
ANIOS_PROY = [2025, 2030, 2035, 2040]


def leer(p):
    with rasterio.open(p) as s:
        return s.read(1), s.profile

m86, PERF = leer(V3 / "clasificacion" / "clas_P1986_svm_filtrado.tif")
m01, _ = leer(V3 / "clasificacion" / "clas_P2001_svm_filtrado.tif")
m25, _ = leer(V3 / "clasificacion" / "clas_P2025_svm_filtrado.tif")
h01, _ = leer(V3 / "calidad" / "armonizado_rf_P2001.tif")
h25, _ = leer(V3 / "calidad" / "armonizado_rf_P2025.tif")
with rasterio.open(RAIZ.parent / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif") as d:
    dem = d.read(1).astype("float32")
dem[dem < -1000] = np.nan
cuenca = (m86 > 0) | (m01 > 0) | (m25 > 0)
AREA_CUENCA = cuenca.sum() * HA

# ---------------------------------------------------------------- 0. restricción física del Agua (script 19d)
# El Agua fuera del corredor fluvial (DEM: red D8, distancia, pendiente y altura sobre el cauce) es error de
# clasificación (sombras, confusión espectral). Se reasigna a la clase no-Agua dominante en la vecindad antes de
# estimar las matrices, y la asignación espacial solo puede crear Agua dentro del corredor.
with rasterio.open(OUT / "agua_plausible.tif") as s:
    AGUA_OK = s.read(1) == 1

def limpiar_agua(m):
    m = m.copy(); malo = (m == 2) & ~AGUA_OK
    for ventana in (7, 15, 31):
        if not malo.any():
            break
        frec = np.stack([uniform_filter((m == k).astype("float32"), ventana) if k != 2 else
                         np.zeros(m.shape, "float32") for k in range(1, K + 1)])
        mejor = frec.argmax(0) + 1; hay = frec.max(0) > 0
        m[malo & hay] = mejor[malo & hay]; malo = (m == 2) & ~AGUA_OK
    m[malo] = 1
    return m

agua_reasignada = {}
for nombre in ("m86", "m01", "m25", "h01", "h25"):
    antes = globals()[nombre]; despues = limpiar_agua(antes)
    agua_reasignada[nombre] = {"agua_antes_px": int((antes == 2).sum()), "agua_reasignada_px": int(((antes == 2) & (despues != 2)).sum()),
                               "destino": {NOM[k]: int(((antes == 2) & (despues == k)).sum()) for k in range(1, K + 1) if k != 2}}
    globals()[nombre] = despues


# ---------------------------------------------------------------- 1. Markov
def conteo(a, b):
    v = (a > 0) & (b > 0)
    C = np.zeros((K, K))
    np.add.at(C, (a[v].astype(int) - 1, b[v].astype(int) - 1), 1)
    return C

def prob(C):
    return C / C.sum(1, keepdims=True)

def potencia(P, r):
    """P^r con potencia fraccionaria; anula negativos/imaginarios y renormaliza filas. Devuelve la corrección máxima."""
    if abs(r - round(r)) < 1e-9:
        return np.linalg.matrix_power(P, int(round(r))), 0.0
    Q = fractional_matrix_power(P, r)
    imag = float(np.abs(np.imag(Q)).max()); Q = np.real(Q)
    neg = float(max(0.0, -Q.min()))
    Q = np.clip(Q, 0, None); Q /= Q.sum(1, keepdims=True)
    return Q, max(neg, imag)

def estado(m):
    c = np.array([(m == k).sum() for k in range(1, K + 1)], float)
    return c / c.sum()

ESC = {
    "A": dict(nombre="Tendencia 2001–2025", C=conteo(m01, m25), T=24, base=m25),
    "B": dict(nombre="Tendencia 1986–2001", C=conteo(m86, m01), T=15, base=m25),
    "C": dict(nombre="Tendencia larga 1986–2025", C=conteo(m86, m25), T=39, base=m25),
    "D": dict(nombre="2001–2025 armonizado (sensibilidad)", C=conteo(h01, h25), T=24, base=h25),
}
filas, mats, info = [], {}, {}
for e, d in ESC.items():
    P = prob(d["C"]); anual, c_an = potencia(P, 1 / d["T"]); P15, c15 = potencia(P, 15 / d["T"])
    mats[e] = dict(P=P, anual=anual, P15=P15)
    info[e] = {"correccion_max_P15": round(c15, 5), "correccion_max_anual": round(c_an, 5),
               "pixeles_soporte": int(d["C"].sum())}
    s0 = estado(d["base"])
    for t in ANIOS_PROY:
        Q, _ = potencia(P, (t - 2025) / d["T"])
        s = s0 @ Q
        for k in range(K):
            filas.append({"escenario": e, "nombre": d["nombre"], "anio": t, "clase": NOM[k + 1],
                          "porcentaje": 100 * s[k], "area_ha_cuenca": s[k] * AREA_CUENCA})
    # distribución estacionaria (vector propio izquierdo de valor 1)
    w, v = np.linalg.eig(anual.T); st = np.real(v[:, np.argmin(np.abs(w - 1))]); st /= st.sum()
    info[e]["estacionaria_pct"] = {NOM[k + 1]: round(100 * st[k], 1) for k in range(K)}
    for nom_m, M_ in (("observada_intervalo", P), ("anual", anual), ("2025_2040", P15)):
        pd.DataFrame(M_, index=[NOM[k] for k in range(1, K + 1)], columns=[NOM[k] for k in range(1, K + 1)]) \
          .round(5).to_csv(OUT / f"matriz_{e}_{nom_m}.csv", encoding="utf-8-sig")

proy = pd.DataFrame(filas)
obs = []
for anio, m in ((1986, m86), (2001, m01), (2025, m25)):
    s = estado(m)
    obs += [{"serie": "v3", "anio": anio, "clase": NOM[k + 1], "porcentaje": 100 * s[k]} for k in range(K)]
for anio, m in ((2001, h01), (2025, h25)):
    s = estado(m)
    obs += [{"serie": "armonizado", "anio": anio, "clase": NOM[k + 1], "porcentaje": 100 * s[k]} for k in range(K)]
obs = pd.DataFrame(obs)
proy.round(3).to_csv(OUT / "proyeccion_markov_2025_2040.csv", index=False, encoding="utf-8-sig")
obs.round(3).to_csv(OUT / "estados_observados.csv", index=False, encoding="utf-8-sig")


# ---------------------------------------------------------------- 2. validación de cantidades
def desacuerdo_cantidad(a, b):
    return 50 * np.abs(a - b).sum()          # % del área

val = []
s86, s01, s25 = estado(m86), estado(m01), estado(m25)
QB, _ = potencia(mats["B"]["P"], 24 / 15)
QA, _ = potencia(mats["A"]["P"], 15 / 24)
for etiqueta, pred, real, nula in (("2001 + B^(24/15) → 2025", s01 @ QB, s25, s01),
                                   ("1986 + A^(15/24) → 2001", s86 @ QA, s01, s86)):
    val.append({"prueba": etiqueta, "desacuerdo_cantidad_markov_pct": desacuerdo_cantidad(pred, real),
                "desacuerdo_cantidad_persistencia_pct": desacuerdo_cantidad(nula, real),
                **{f"pred_{NOM[k+1]}": 100 * pred[k] for k in range(K)},
                **{f"obs_{NOM[k+1]}": 100 * real[k] for k in range(K)}})
val_q = pd.DataFrame(val)
val_q.round(2).to_csv(OUT / "validacion_cantidades.csv", index=False, encoding="utf-8-sig")


# ---------------------------------------------------------------- 3. asignación espacial
gy, gx = np.gradient(dem, 30.0)
pend = np.degrees(np.arctan(np.hypot(gx, gy)))
asp = np.arctan2(-gx, gy)

def variables(m):
    """Variables explicativas a la fecha inicial m (cada fila = un píxel)."""
    v = m > 0
    capas = [dem, pend, np.cos(asp), np.sin(asp)]
    den = uniform_filter(v.astype("float32"), 7)
    for k in range(1, K + 1):
        capas.append(uniform_filter((m == k).astype("float32"), 7) / np.maximum(den, 1e-3))
    for k in range(1, K + 1):
        capas.append(np.log1p(distance_transform_edt(m != k) * 30.0) if (m == k).any() else np.full(m.shape, 12.0))
    return np.nan_to_num(np.stack(capas).reshape(len(capas), -1).T, nan=0.0)

def entrenar(m1, m2, n_max=80000):
    """Un RF por clase de origen: P(clase en t2 | variables en t1)."""
    rng = np.random.default_rng(SEM)
    X = variables(m1); a = m1.ravel(); b = m2.ravel(); v = (a > 0) & (b > 0)
    modelos = {}
    for i in range(1, K + 1):
        idx = np.flatnonzero(v & (a == i))
        if len(idx) == 0:
            continue
        idx = rng.choice(idx, min(n_max, len(idx)), replace=False)
        y = b[idx]
        if len(np.unique(y)) == 1:
            modelos[i] = ("constante", int(y[0])); continue
        rf = RandomForestClassifier(200, min_samples_leaf=10, max_features="sqrt", n_jobs=-1, random_state=SEM)
        modelos[i] = ("rf", rf.fit(X[idx], y))
    return modelos

def potenciales(modelos, m):
    """Matriz (n_pix, K) con P(j | x) para los píxeles válidos de m (0 fuera)."""
    X = variables(m); a = m.ravel(); Pm = np.zeros((a.size, K), "float32")
    for i, (tipo, mod) in modelos.items():
        idx = np.flatnonzero(a == i)
        if len(idx) == 0:
            continue
        if tipo == "constante":
            Pm[idx, mod - 1] = 1.0; continue
        pr = mod.predict_proba(X[idx])
        for c_i, c in enumerate(mod.classes_):
            Pm[idx, int(c) - 1] = pr[:, c_i]
    return Pm

def asignar(m, Pm, cuotas, aleatorio=False, semilla=SEM):
    """Asignación voraz: recorre candidatos (píxel, j) de mayor a menor potencial y cambia el píxel si queda cupo i→j."""
    a = m.ravel(); out = a.copy(); rng = np.random.default_rng(semilla)
    pix, dst, sc = [], [], []
    for i in range(1, K + 1):
        idx = np.flatnonzero(a == i)
        for j in range(1, K + 1):
            if j == i or cuotas[i - 1, j - 1] <= 0 or len(idx) == 0:
                continue
            cand = idx[AGUA_OK.ravel()[idx]] if j == 2 else idx      # el Agua solo puede aparecer en el corredor
            if len(cand) == 0:
                continue
            pix.append(cand); dst.append(np.full(len(cand), j, np.uint8))
            sc.append(rng.random(len(cand)) if aleatorio else Pm[cand, j - 1] + rng.random(len(cand)) * 1e-6)
    if not pix:
        return out.reshape(m.shape)
    pix = np.concatenate(pix); dst = np.concatenate(dst); sc = np.concatenate(sc)
    orden = np.argsort(-sc, kind="stable")
    resto = cuotas.astype(np.int64).copy(); hecho = np.zeros(a.size, bool)
    for p, j in zip(pix[orden], dst[orden]):
        if hecho[p]:
            continue
        i = a[p]
        if resto[i - 1, j - 1] > 0:
            out[p] = j; hecho[p] = True; resto[i - 1, j - 1] -= 1
    return out.reshape(m.shape)

def cuotas_markov(m, Q):
    N = np.array([(m == k).sum() for k in range(1, K + 1)], float)
    c = np.rint(N[:, None] * Q).astype(np.int64); np.fill_diagonal(c, 0)
    return c

def figura_merito(m1, obs, sim):
    v = (m1 > 0) & (obs > 0) & (sim > 0)
    co, cs = (obs != m1) & v, (sim != m1) & v
    H = (co & cs & (sim == obs)).sum(); W = (co & cs & (sim != obs)).sum()
    Mi = (co & ~cs).sum(); F = (~co & cs).sum()
    acuerdo = ((sim == obs) & v).sum() / v.sum(); acuerdo_nulo = ((m1 == obs) & v).sum() / v.sum()
    return {"FoM_pct": 100 * H / max(1, H + W + Mi + F), "aciertos": int(H), "clase_errada": int(W),
            "omisiones": int(Mi), "falsas_alarmas": int(F),
            "acuerdo_global_pct": 100 * acuerdo, "acuerdo_global_persistencia_pct": 100 * acuerdo_nulo}

# 3a. validación: calibrado con 1986→2001, simula 2025 desde 2001
mod_val = entrenar(m86, m01)
Pm01 = potenciales(mod_val, m01)
v0125 = (m01 > 0) & (m25 > 0)
m01v = np.where(v0125, m01, 0)
cuota_real = conteo(m01, m25).astype(np.int64); np.fill_diagonal(cuota_real, 0)
val_e = []
for etiqueta, cuo in (("cuotas observadas (solo asignación)", cuota_real),
                      ("cuotas Markov B^(24/15) (modelo completo)", cuotas_markov(m01v, QB))):
    sim = asignar(m01v, Pm01, cuo)
    r = figura_merito(m01v, m25, sim)
    fr = [figura_merito(m01v, m25, asignar(m01v, Pm01, cuo, aleatorio=True, semilla=s))["FoM_pct"] for s in range(5)]
    val_e.append({"prueba": etiqueta, **r, "FoM_aleatorio_media_pct": float(np.mean(fr)),
                  "FoM_aleatorio_rango_pct": [float(min(fr)), float(max(fr))]})
val_esp = pd.DataFrame(val_e)
val_esp.round(3).to_csv(OUT / "validacion_espacial.csv", index=False, encoding="utf-8-sig")

# 3b. simulación 2040
prof = dict(PERF, dtype="uint8", count=1, nodata=0, compress="lzw")
mod_v3 = entrenar(m01, m25)
Pm25 = potenciales(mod_v3, m25)
sims = {}
for e in ("A", "B", "C"):
    sims[e] = asignar(m25, Pm25, cuotas_markov(m25, mats[e]["P15"]))
mod_h = entrenar(h01, h25)
sims["D"] = asignar(h25, potenciales(mod_h, h25), cuotas_markov(h25, mats["D"]["P15"]))
for e, s in sims.items():
    with rasterio.open(OUT / f"sim_2040_{e}.tif", "w", **prof) as o:
        o.write(s.astype(np.uint8), 1)

areas_sim = pd.DataFrame([{"escenario": e, "clase": NOM[k], "porcentaje_mapa": 100 * (s == k).sum() / (s > 0).sum()}
                          for e, s in sims.items() for k in range(1, K + 1)])
areas_sim.round(3).to_csv(OUT / "areas_mapas_2040.csv", index=False, encoding="utf-8-sig")
json.dump({"area_cuenca_ha": round(AREA_CUENCA, 1), "escenarios": info, "agua_reasignada": agua_reasignada}, open(OUT / "resumen.json", "w", encoding="utf-8"),
          ensure_ascii=False, indent=2)

print("== correcciones / estacionaria"); print(json.dumps(info, ensure_ascii=False, indent=1))
print("== validación cantidades"); print(val_q[["prueba", "desacuerdo_cantidad_markov_pct", "desacuerdo_cantidad_persistencia_pct"]].round(2).to_string())
print("== validación espacial"); print(val_esp.round(2).to_string())
print("== proyección 2040 (%)")
print(proy[proy.anio == 2040].pivot(index="clase", columns="escenario", values="porcentaje").round(1).to_string())
print("== observado (%)"); print(obs.pivot_table(index="clase", columns=["serie", "anio"], values="porcentaje").round(1).to_string())
