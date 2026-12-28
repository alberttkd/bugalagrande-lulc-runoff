# -*- coding: utf-8 -*-
"""27 - OE4: impacto de los cambios de cobertura 1986-2025 sobre el número de curva, el volumen y el caudal.

Propuesta (sección 2.4): para cada fecha, CN, caudal pico Q, % de coberturas, ΔCN, ΔQ y el cambio principal.
Aquí se añade la atribución del cambio a cada transición de cobertura y el mapa de áreas críticas.
Pasos:
  1. Mapas 1986, 2025 y 2025 armonizado con el mismo preprocesamiento del script 22 (agua fuera del corredor fluvial
     reasignada; nubes rellenadas con la clase válida más cercana) y el CN por píxel del script 22 (cn_<mapa>.tif).
  2. Tabla por fecha en el formato de la propuesta, con Q y volumen de HEC-HMS (script 25).
  3. Matriz de transición 1986→2025 dentro de la cuenca y aporte de cada transición al ΔCN de la cuenca
     (ΔCN_cuenca = Σ ΔCN_píxel / N, exacto porque el CN de subcuenca es la media de píxeles).
  4. Escorrentía SCS por píxel (Ia = 0,2·S) con la lluvia de diseño de 24 h de su subcuenca (Thiessen × F) para
     Tr 100: ΔQ en mm por píxel y aporte de cada transición al cambio de volumen. Es un cálculo distribuido; HEC-HMS
     usa CN promedio por subcuenca, por eso sus valores difieren algo (se reportan ambos).
  5. Áreas críticas: píxeles con coeficiente de escorrentía Q/P alto en 2025 (cuartil superior de la cuenca) y píxeles
     cuya escorrentía aumentó o disminuyó más de UMBRAL_DQ mm.
Salidas: Salidas_v3/hidrologia/oe4/{tabla_propuesta.csv, subcuencas_cambio.csv, transiciones_<par>.csv,
          dq_tr100_1986_2025.tif, criticas_2025.tif, oe4_diag.json, fig_oe4_mapas.png, fig_oe4_transiciones.png}
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
import json
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import distance_transform_edt, uniform_filter

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; MK = V3 / "markov"; HI = V3 / "hidrologia"; OUT = HI / "oe4"; OUT.mkdir(exist_ok=True)
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
CEL_HA = 0.09
UMBRAL_DQ = 5.0     # mm
TR = 100

with rasterio.open(HI / "subcuencas.tif") as s:
    lab = s.read(1); perfil = s.profile
cuenca = lab > 0; N = int(cuenca.sum())

# ---------------------------------------------------------------- mapas (preprocesamiento idéntico al script 22)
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
def rellenar_nubes(m):
    _, (fi, ci) = distance_transform_edt(m == 0, return_indices=True)
    return np.where(m == 0, m[fi, ci], m)
ORIG = {"1986": V3 / "clasificacion" / "clas_P1986_svm_filtrado.tif", "2025": V3 / "clasificacion" / "clas_P2025_svm_filtrado.tif",
        "2025arm": V3 / "calidad" / "armonizado_rf_P2025.tif"}
mapas, nubes, cn = {}, {}, {}
for k, p in ORIG.items():
    m = limpiar_agua(leer(p)); nubes[k] = (m == 0) & cuenca
    mapas[k] = rellenar_nubes(m); cn[k] = leer(HI / f"cn_{k}.tif").astype("float64")
    # coherencia con el script 22: el CN guardado corresponde a esta clase en cada píxel
    assert (cn[k][cuenca] > 0).all()

# ---------------------------------------------------------------- lluvia de diseño por píxel (subcuenca)
F = json.load(open(HI / "idf_diag.json", encoding="utf-8"))["F_intervalo_fijo_mediana"]
p24 = pd.read_csv(HI / "p24_subcuencas_thiessen.csv", encoding="utf-8-sig", index_col=0)
P = np.zeros(lab.shape)
for sc, v in p24[f"P24_Tr{TR}"].items():
    P[lab == int(sc[2:])] = v * F
def scs(Pmm, CN):
    S = 25400.0 / CN - 254.0
    return np.where(Pmm > 0.2 * S, (Pmm - 0.2 * S) ** 2 / (Pmm + 0.8 * S), 0.0)
Q = {k: scs(P, np.where(cuenca, c, 50.0)) * cuenca for k, c in cn.items()}

# ---------------------------------------------------------------- 1. tabla en el formato de la propuesta
hms = pd.read_csv(HI / "hms_resultados.csv", encoding="utf-8-sig")
sal = hms[hms.elemento == "Salida"].set_index(["modelo", "Tr"])
filas = []
for k, m in mapas.items():
    f = {"mapa": k, "CN_cuenca": float(cn[k][cuenca].mean())}
    for c, n in NOM.items():
        f[f"pct_{n}"] = 100 * float((m[cuenca] == c).mean())
    for T in (50, 100):
        f[f"Qpico_Tr{T}_m3s"] = sal.loc[(f"CN_{k}", T), "Qpico_m3s"]
        f[f"vol_Tr{T}_hm3"] = sal.loc[(f"CN_{k}", T), "lamina_salida_mm"] * N * 900 / 1e9
    f["Q_distribuido_Tr100_mm"] = float(Q[k][cuenca].mean())
    f["nubes_rellenadas_pct"] = 100 * float(nubes[k].sum() / N)
    filas.append(f)
tabla = pd.DataFrame(filas).set_index("mapa")
for k in ("2025", "2025arm"):
    for col in ("CN_cuenca", "Qpico_Tr50_m3s", "Qpico_Tr100_m3s", "vol_Tr100_hm3", "Q_distribuido_Tr100_mm"):
        tabla.loc[k, f"d_{col}"] = tabla.loc[k, col] - tabla.loc["1986", col]
        tabla.loc[k, f"d_{col}_pct"] = 100 * (tabla.loc[k, col] / tabla.loc["1986", col] - 1)

# ---------------------------------------------------------------- 2. transiciones y atribución
def transiciones(a, b):
    ma, mb = mapas[a][cuenca], mapas[b][cuenca]
    dcn = (cn[b] - cn[a])[cuenca]; dq = (Q[b] - Q[a])[cuenca]
    t = pd.DataFrame({"de": ma, "a": mb, "dcn": dcn, "dq": dq})
    g = t.groupby(["de", "a"]).agg(pixeles=("dcn", "size"), dCN_medio=("dcn", "mean"), aporte_dCN=("dcn", "sum"),
                                    dQ_medio_mm=("dq", "mean"), aporte_dV=("dq", "sum")).reset_index()
    g["de"] = g.de.map(NOM); g["a"] = g.a.map(NOM)
    g["area_ha"] = g.pixeles * CEL_HA; g["pct_cuenca"] = 100 * g.pixeles / N
    g["aporte_dCN"] = g.aporte_dCN / N                                # unidades de CN de la cuenca
    g["aporte_dV_hm3"] = g.aporte_dV * 900 / 1e9                     # mm·píxel → hm³
    g["aporte_dV_pct_del_total"] = 100 * g.aporte_dV / t.dq.sum() if t.dq.sum() != 0 else np.nan
    g = g.drop(columns=["aporte_dV"]).sort_values("aporte_dV_hm3", key=np.abs, ascending=False)
    g.round(4).to_csv(OUT / f"transiciones_{a}_{b}.csv", index=False, encoding="utf-8-sig")
    return g
tr = {("1986", "2025"): transiciones("1986", "2025"), ("1986", "2025arm"): transiciones("1986", "2025arm"),
      ("2025arm", "2025"): transiciones("2025arm", "2025")}
g = tr[("1986", "2025")]; cambio = g[g.de != g.a]
resumen_tr = {}
for par, gg in tr.items():
    c = gg[gg.de != gg.a]
    resumen_tr["→".join(par)] = {
        "pct_cuenca_que_cambia": float(c.pct_cuenca.sum()),
        "dV_total_hm3": float(gg.aporte_dV_hm3.sum()),
        "dV_ganancia_bosque_hm3": float(c[c.a == "Bosque"].aporte_dV_hm3.sum()),
        "dV_perdida_bosque_hm3": float(c[c.de == "Bosque"].aporte_dV_hm3.sum()),
        "dV_bruto_aumentos_hm3": float(c[c.aporte_dV_hm3 > 0].aporte_dV_hm3.sum()),
        "dV_bruto_disminuciones_hm3": float(c[c.aporte_dV_hm3 < 0].aporte_dV_hm3.sum()),
        "transicion_principal": f"{c.iloc[0].de} → {c.iloc[0].a}" if len(c) else None}
principal = resumen_tr["1986→2025"]["transicion_principal"]
tabla.loc["2025", "cambio_principal"] = principal
tabla.loc["2025arm", "cambio_principal"] = resumen_tr["1986→2025arm"]["transicion_principal"]
tabla.round(3).to_csv(OUT / "tabla_propuesta.csv", encoding="utf-8-sig")

# ---------------------------------------------------------------- 3. por subcuenca
sub = pd.read_csv(HI / "subcuencas.csv", encoding="utf-8-sig")
hs = hms[(hms.tipo == "Subbasin")].set_index(["modelo", "Tr", "elemento"])
fs = []
for s in sub.itertuples():
    mk = lab == s.id
    f = {"subcuenca": s.subcuenca, "area_km2": s.area_km2}
    for k in ("1986", "2025", "2025arm"):
        f[f"CN_{k}"] = float(cn[k][mk].mean())
        f[f"pct_Bosque_{k}"] = 100 * float((mapas[k][mk] == 1).mean())
        f[f"Qpico_Tr100_{k}"] = hs.loc[(f"CN_{k}", 100, s.subcuenca), "Qpico_m3s"]
        f[f"lamina_Tr100_{k}"] = hs.loc[(f"CN_{k}", 100, s.subcuenca), "lamina_salida_mm"]
    f["dCN"] = f["CN_2025"] - f["CN_1986"]; f["dBosque_pp"] = f["pct_Bosque_2025"] - f["pct_Bosque_1986"]
    f["dQpico_pct"] = 100 * (f["Qpico_Tr100_2025"] / f["Qpico_Tr100_1986"] - 1)
    f["dCN_arm"] = f["CN_2025arm"] - f["CN_1986"]
    f["dQpico_arm_pct"] = 100 * (f["Qpico_Tr100_2025arm"] / f["Qpico_Tr100_1986"] - 1)
    f["pct_area_dQ_mas5mm"] = 100 * float(((Q["2025"] - Q["1986"])[mk] > UMBRAL_DQ).mean())
    f["pct_area_dQ_menos5mm"] = 100 * float(((Q["2025"] - Q["1986"])[mk] < -UMBRAL_DQ).mean())
    fs.append(f)
subc = pd.DataFrame(fs)
subc.round(3).to_csv(OUT / "subcuencas_cambio.csv", index=False, encoding="utf-8-sig")

# ---------------------------------------------------------------- 4. rásteres y áreas críticas
dq = np.where(cuenca, Q["2025"] - Q["1986"], np.nan)
coef = np.where(cuenca, Q["2025"] / np.where(P > 0, P, 1), np.nan)
q75 = float(np.nanpercentile(coef, 75))
crit = np.zeros(lab.shape, "uint8")
crit[cuenca & (coef >= q75)] = 1                              # generación alta de escorrentía en 2025
crit[cuenca & (dq > UMBRAL_DQ)] = 2                           # aumentó más de UMBRAL_DQ mm
crit[cuenca & (coef >= q75) & (dq > UMBRAL_DQ)] = 3            # alta y en aumento
crit[cuenca & (dq < -UMBRAL_DQ)] = 4                          # disminuyó más de UMBRAL_DQ mm
pf = dict(perfil, dtype="float32", nodata=np.nan, compress="lzw")
with rasterio.open(OUT / "dq_tr100_1986_2025.tif", "w", **pf) as o:
    o.write(dq.astype("float32"), 1)
with rasterio.open(OUT / "criticas_2025.tif", "w", **dict(perfil, dtype="uint8", nodata=0, compress="lzw")) as o:
    o.write(crit, 1)
crit_tab = {nom: float(100 * (crit[cuenca] == v).mean()) for v, nom in
            ((1, "alta_2025"), (2, "aumento"), (3, "alta_y_aumento"), (4, "disminucion"))}
# ruido de referencia: mismo año, distinta radiometría (2025 vs 2025 armonizado)
dq_ruido = (Q["2025"] - Q["2025arm"])[cuenca]
diag = {"Tr": TR, "F": F, "umbral_dQ_mm": UMBRAL_DQ, "coef_escorrentia_p75": q75, "areas_criticas_pct": crit_tab,
        "transiciones": resumen_tr,
        "pct_pixeles_que_cambian_entre_2025_y_2025arm": 100 * float((mapas["2025"] != mapas["2025arm"])[cuenca].mean()),
        "pct_pixeles_que_cambian_1986_2025": 100 * float((mapas["2025"] != mapas["1986"])[cuenca].mean()),
        "media_abs_dQ_mm": {"1986→2025": float(np.abs(dq[cuenca]).mean()), "2025arm→2025 (ruido)": float(np.abs(dq_ruido).mean())},
        "nubes_rellenadas_pct": {k: 100 * float(v.sum() / N) for k, v in nubes.items()}}
json.dump(diag, open(OUT / "oe4_diag.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False)
pd.set_option("display.width", 220)
print(tabla.T.round(2).to_string())
print(json.dumps(diag, indent=1, ensure_ascii=False))
print(cambio.head(12).round(3).to_string(index=False))
print(subc[["subcuenca", "dCN", "dBosque_pp", "dQpico_pct", "dCN_arm", "dQpico_arm_pct", "pct_area_dQ_mas5mm", "pct_area_dQ_menos5mm"]].round(2).to_string(index=False))

# ---------------------------------------------------------------- figuras
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, TwoSlopeNorm
AZUL, NARANJA, GRIS, TINTA = "#257de0", "#f47230", "#8a8a8a", "#1f1f1f"
fil, col = np.where(cuenca); r0, r1, c0, c1 = fil.min(), fil.max() + 1, col.min(), col.max() + 1
borde = np.zeros(lab.shape, bool)
for k in np.unique(lab[cuenca]):
    m = lab == k; borde |= m & ~(np.roll(m, 1, 0) & np.roll(m, -1, 0) & np.roll(m, 1, 1) & np.roll(m, -1, 1))
recorte = lambda a: a[r0:r1, c0:c1]
def contorno(ax):
    ax.imshow(recorte(np.where(borde, 1.0, np.nan)), cmap=ListedColormap([TINTA]), interpolation="nearest")
    for s in sub.itertuples():
        yy, xx = np.where(recorte(lab == s.id)); ax.text(xx.mean(), yy.mean(), s.subcuenca, fontsize=7, ha="center", color=TINTA)
    ax.set_axis_off()
fig, axs = plt.subplots(1, 3, figsize=(18, 6.4), dpi=150)
div = LinearSegmentedColormap.from_list("div", [AZUL, "#f2f2f2", NARANJA])
ax = axs[0]; d = recorte(np.where(cuenca, cn["2025"] - cn["1986"], np.nan))
im = ax.imshow(d, cmap=div, norm=TwoSlopeNorm(0, -25, 25), interpolation="nearest"); contorno(ax)
fig.colorbar(im, ax=ax, shrink=0.7, label="ΔCN (2025 − 1986)")
ax.set_title(f"Cambio del número de curva. Cuenca: {tabla.loc['2025', 'd_CN_cuenca']:+.2f}", loc="left", fontsize=10)
ax = axs[1]; im = ax.imshow(recorte(dq), cmap=div, norm=TwoSlopeNorm(0, -40, 40), interpolation="nearest"); contorno(ax)
fig.colorbar(im, ax=ax, shrink=0.7, label="ΔQ Tr 100 (mm)")
ax.set_title(f"Cambio de escorrentía por píxel, Tr {TR} (SCS distribuido)", loc="left", fontsize=10)
ax = axs[2]
cm = ListedColormap(["#cfc8bb", NARANJA, "#b3001b", AZUL])
im = ax.imshow(recorte(np.where(crit > 0, crit, np.nan)), cmap=cm, vmin=0.5, vmax=4.5, interpolation="nearest"); contorno(ax)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=c_, label=f"{l} ({crit_tab[k_]:.1f} %)") for c_, l, k_ in
                   (("#cfc8bb", "escorrentía alta en 2025 (Q/P ≥ p75)", "alta_2025"), (NARANJA, f"aumentó > {UMBRAL_DQ:.0f} mm", "aumento"),
                    ("#b3001b", "alta y en aumento", "alta_y_aumento"), (AZUL, f"disminuyó > {UMBRAL_DQ:.0f} mm", "disminucion"))],
          loc="lower left", fontsize=7, frameon=False)
ax.set_title("Áreas críticas de escorrentía", loc="left", fontsize=10)
fig.suptitle("Bugalagrande · OE4, efecto del cambio de cobertura 1986 → 2025 (mapas sin validar; ver informe)", x=0.01, ha="left", fontsize=12)
fig.tight_layout(); fig.savefig(OUT / "fig_oe4_mapas.png", facecolor="white")

fig, ax = plt.subplots(figsize=(10, 5.5), dpi=150)
top = cambio.head(10).iloc[::-1]
ax.barh(range(len(top)), top.aporte_dV_hm3 * 1000, color=[NARANJA if v > 0 else AZUL for v in top.aporte_dV_hm3], height=0.6)
for i, (v, a) in enumerate(zip(top.aporte_dV_hm3 * 1000, top.area_ha)):
    ax.text(v + (8 if v > 0 else -8), i, f"{v:+.0f} mil m³ · {a:,.0f} ha".replace(",", " "), va="center",
            ha="left" if v > 0 else "right", fontsize=7, color=TINTA)
ax.set_yticks(range(len(top))); ax.set_yticklabels([f"{a} → {b}" for a, b in zip(top.de, top.a)], fontsize=8)
ax.axvline(0, color=TINTA, lw=0.8); ax.grid(alpha=0.3, axis="x")
lim = np.abs(top.aporte_dV_hm3 * 1000).max() * 1.5; ax.set_xlim(-lim, lim)
ax.set_xlabel(f"Aporte al cambio de volumen de escorrentía Tr {TR} (miles de m³)")
ax.set_title(f"Transiciones 1986 → 2025 que más cambian el volumen. Neto: {resumen_tr['1986→2025']['dV_total_hm3'] * 1000:+.0f} mil m³",
             loc="left", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "fig_oe4_transiciones.png", facecolor="white")
