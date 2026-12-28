# -*- coding: utf-8 -*-
"""24 - Cocientes de duración, curvas IDF y hietogramas de diseño (bloque alterno) por subcuenca (OE3).

Datos sub-diarios: precipitación de estaciones automáticas IDEAM publicadas en datos.gov.co (conjunto s54a-sgyg),
descargadas el 2026-12-05:
  2636700098 HACIENDA LA GRACIOSA - AUT (Bugalagrande, 1005 m; paso 10 min; 2019-2026)
  0026125503 LA SIRENA - AUT (Sevilla, 1519 m; paso 5 min; 2017-2023)
Método (cocientes locales; no se usa una IDF regional porque no se tienen los coeficientes verificados):
  1. Serie regular de 10 min (las de 5 min se suman por pares; un hueco anula el intervalo). Valores < 0 o
     > LIM_10MIN mm se tratan como faltantes.
  2. Eventos: ventanas móviles de 24 h sin huecos, separadas >= 24 h, con P24 >= P24_MIN mm (los registros tienen
     muchos huecos: solo 3 estación-años tienen >= 80 % de datos, insuficiente para máximos anuales).
  3. En cada evento R(d) = máx. lámina en d minutos dentro de la ventana / P24 (d = 10 ... 1440); se toma la mediana.
     Factor de intervalo fijo F = P24 móvil / máx. día pluviométrico 07:00-07:00 que se solapa con la ventana
     (como el pluviómetro convencional; solo días completos), mediana por evento.
  4. Se ajusta R(d) = (d/1440)·((1440 + c)/(d + c))^n (forma de IDF i = k/(d + c)^n normalizada a 24 h).
  5. P24 de diseño por subcuenca = P24 Gumbel (Thiessen, script 23) × F × ARF (ARF = 1: no se reduce por área
     porque no se verificó una fuente de factores de reducción; queda como parámetro).
  6. Hietograma de 24 h con paso de 10 min por bloque alterno, pico centrado.
Salidas: Salidas_v3/hidrologia/{lluvia_10min_resumen.csv, cocientes_duracion.csv, idf_subcuencas.csv,
          hietogramas_diseno.csv, idf_diag.json, fig_idf_hietograma.png}
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
import json
import warnings
warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

RAIZ = Path(__file__).resolve().parents[1]
D10 = RAIZ.parent / "Datos_IDEAM" / "datos_gov_10min"
HI = RAIZ / "Salidas_v3" / "hidrologia"
LIM_10MIN = 50.0          # mm en 10 min; por encima se trata como error de registro
P24_MIN = 30.0            # mm: umbral de evento (ventana de 24 h)
ARF = 1.0
DT = 10                   # min
DUR = np.arange(DT, 1441, DT)
DUR_TAB = [10, 20, 30, 60, 120, 180, 360, 720, 1440]
EST = {"2636700098": "Hacienda La Graciosa", "0026125503": "La Sirena"}

# ---------------------------------------------------------------- lectura y serie regular de 10 min
series, resumen = {}, []
for cod, nom in EST.items():
    x = pd.read_csv(D10 / f"{cod}.csv", dtype={"codigoestacion": str})
    x["t"] = pd.to_datetime(x.fechaobservacion)
    x["mm"] = pd.to_numeric(x.valorobservado, errors="coerce")
    n0 = len(x)
    x = x.drop_duplicates("t").sort_values("t").set_index("t")
    paso = int(pd.Series(x.index).diff().dt.total_seconds().div(60).mode().iloc[0])
    malos = (x.mm < 0) | (x.mm > (LIM_10MIN if paso == 10 else LIM_10MIN / 2))
    x.loc[malos, "mm"] = np.nan
    reg = x.mm.resample(f"{paso}min").asfreq()              # huecos explícitos
    s = reg.resample("10min", label="right", closed="right").sum(min_count=10 // paso) if paso < 10 else reg
    series[cod] = s
    resumen.append({"codigo": cod, "nombre": nom, "registros": n0, "duplicados": n0 - len(x), "paso_min": paso,
                    "inicio": str(s.index.min()), "fin": str(s.index.max()), "frac_con_dato": float(s.notna().mean()),
                    "descartados_fuera_rango": int(malos.sum()), "max_10min_mm": float(s.max()),
                    "total_medio_anual_mm": float(s.groupby(s.index.year).sum(min_count=1).median())})
res = pd.DataFrame(resumen)
res.to_csv(HI / "lluvia_10min_resumen.csv", index=False, encoding="utf-8-sig")
print(res.to_string(index=False))

# ---------------------------------------------------------------- eventos: cocientes dentro de cada tormenta
# Los registros tienen muchos huecos (solo 3 estación-años con >= 80 % de datos), así que en lugar de máximos anuales
# se usan eventos: ventanas de 24 h completas, sin solaparse (separación >= 24 h), con P24 >= P24_MIN mm.
# En cada evento: R(d) = máx. lámina en d minutos dentro de la ventana / P24; F = P24 móvil / máx. día fijo 07-07
# que se solapa con la ventana (solo si esos días están completos).
filas = []
for cod, s in series.items():
    v = s.to_numpy(float); n = len(v)
    cs = np.concatenate([[0.0], np.nancumsum(v)]); cn = np.concatenate([[0], np.cumsum(np.isnan(v))])
    k24 = 1440 // DT
    fin = np.arange(k24, n + 1)
    p24r = cs[fin] - cs[fin - k24]; ok = (cn[fin] - cn[fin - k24]) == 0
    p24r = np.where(ok, p24r, -1.0)
    dia = (s.index - pd.Timedelta(hours=7, minutes=10)).normalize()   # día pluviométrico 07:00-07:00
    fijo = s.groupby(dia).agg(["sum", "count"])
    fijo = fijo[fijo["count"] == 144]["sum"]
    usado = np.zeros(len(p24r), bool)
    for j in np.argsort(-p24r):
        if p24r[j] < P24_MIN:
            break
        if usado[j]:
            continue
        usado[max(0, j - k24 + 1): j + k24] = True              # ventanas que se solapan con esta
        a, b = fin[j] - k24, fin[j]                              # índices [a, b) de la ventana
        w = v[a:b]; cw = np.concatenate([[0.0], np.cumsum(w)])
        fila = {"codigo": cod, "nombre": EST[cod], "fin_ventana": s.index[b - 1], "P1440": float(p24r[j])}
        for d in DUR:
            kk = d // DT
            fila[f"P{d}"] = float((cw[kk:] - cw[:-kk]).max())
        dias = pd.Index(dia[a:b]).unique()
        fila["P_dia_fijo"] = float(fijo.reindex(dias).max()) if fijo.reindex(dias).notna().all() else np.nan
        filas.append(fila)
am = pd.DataFrame(filas).sort_values("P1440", ascending=False)
R = am[[f"P{d}" for d in DUR]].div(am["P1440"], axis=0)
R.columns = DUR
am["F_fijo"] = am.P1440 / am.P_dia_fijo
med = R.median(); q25 = R.quantile(0.25); q75 = R.quantile(0.75)
F = float(am.F_fijo.median())
tab = am[["codigo", "nombre", "fin_ventana", "P_dia_fijo", "F_fijo"] + [f"P{d}" for d in DUR_TAB]].copy()
for d in DUR_TAB:
    tab[f"R{d}"] = R[d].values
tab.round(3).to_csv(HI / "cocientes_duracion.csv", index=False, encoding="utf-8-sig")
print(tab[["nombre", "fin_ventana", "P_dia_fijo", "P1440", "F_fijo", "R60", "R180", "R360"]].round(2).head(25).to_string(index=False))
print(am.groupby("nombre").size().to_string())

# ---------------------------------------------------------------- ajuste R(d) = (d/1440)((1440+c)/(d+c))^n
def modelo(p, d):
    c, n = p
    return (d / 1440.0) * ((1440.0 + c) / (d + c)) ** n
ajuste = least_squares(lambda p: np.log(modelo(p, DUR)) - np.log(med.values), x0=[20.0, 0.8],
                       bounds=([0.0, 0.1], [600.0, 1.0]))
c_, n_ = ajuste.x
Rfit = modelo(ajuste.x, DUR)
err = float(np.max(np.abs(Rfit / med.values - 1)))
print(f"F (24 h móvil / día fijo) mediana = {F:.3f}  (n = {am.F_fijo.notna().sum()} eventos)")
print(f"ajuste c = {c_:.1f} min, n = {n_:.3f}; error relativo máx. frente a la mediana = {err:.1%}")

# ---------------------------------------------------------------- IDF y hietogramas por subcuenca
p24 = pd.read_csv(HI / "p24_subcuencas_thiessen.csv", encoding="utf-8-sig", index_col=0)
TR = [int(c.split("Tr")[1]) for c in p24.columns]
idf, hie = [], {}
for sc, fila in p24.iterrows():
    for T in TR:
        P = fila[f"P24_Tr{T}"] * F * ARF
        prof = P * Rfit                                         # lámina acumulada por duración (mm)
        for d in DUR_TAB:
            k = d // DT - 1
            idf.append({"subcuenca": sc, "Tr": T, "dur_min": d, "lamina_mm": prof[k], "intensidad_mmh": prof[k] / d * 60})
        if T in (50, 100):
            inc = np.diff(np.concatenate([[0.0], prof]))        # bloques decrecientes
            orden = np.argsort(-inc); bloques = np.empty_like(inc); centro = len(inc) // 2
            for j, b in enumerate(orden):                       # bloque alterno: centro, izquierda, derecha, ...
                pos = centro + ((j + 1) // 2) * (-1 if j % 2 else 1)
                bloques[pos] = inc[b]
            hie[f"{sc}_Tr{T}"] = bloques
idf = pd.DataFrame(idf)
idf.round(2).to_csv(HI / "idf_subcuencas.csv", index=False, encoding="utf-8-sig")
H = pd.DataFrame(hie, index=pd.Index(DUR, name="fin_intervalo_min"))
H.round(3).to_csv(HI / "hietogramas_diseno.csv", encoding="utf-8-sig")
assert np.allclose(H.sum().values, [p24.loc[k.split("_")[0], f"P24_{k.split('_')[1]}"] * F * ARF for k in H.columns])
diag = {"n_eventos": int(len(am)), "n_eventos_con_F": int(am.F_fijo.notna().sum()), "F_intervalo_fijo_mediana": F,
        "F_intervalo_fijo_rango": [float(am.F_fijo.min()), float(am.F_fijo.max())],
        "ajuste_c_min": float(c_), "ajuste_n": float(n_), "error_ajuste_max": err, "ARF": ARF,
        "cocientes_mediana": {int(d): float(med[d]) for d in DUR_TAB},
        "cocientes_ajuste": {int(d): float(Rfit[d // DT - 1]) for d in DUR_TAB},
        "limite_10min_mm": LIM_10MIN, "P24_min_evento_mm": P24_MIN}
json.dump(diag, open(HI / "idf_diag.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False)
print(json.dumps(diag, indent=1, ensure_ascii=False))
print(idf[(idf.Tr == 100)].pivot(index="subcuenca", columns="dur_min", values="intensidad_mmh").round(1).to_string())

# ---------------------------------------------------------------- figura
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, axs = plt.subplots(1, 3, figsize=(17, 5.2), dpi=150)
ax = axs[0]
for _, r in am.iterrows():
    ax.plot(DUR / 60, R.loc[r.name].values, color="#257de0" if r.codigo == "2636700098" else "#f47230", lw=0.5, alpha=0.35)
ax.fill_between(DUR / 60, q25, q75, color="#d0d0d0", alpha=0.6, lw=0, label="rango intercuartil")
ax.plot(DUR / 60, med, color="#1f1f1f", lw=2, label="mediana")
ax.plot(DUR / 60, Rfit, color="#1f1f1f", lw=1.2, ls="--", label=f"ajuste (c = {c_:.0f} min, n = {n_:.2f})")
ax.plot([], [], color="#257de0", lw=1, label="La Graciosa (eventos)"); ax.plot([], [], color="#f47230", lw=1, label="La Sirena (eventos)")
ax.set_xscale("log"); ax.set_xlabel("Duración (h)"); ax.set_ylabel("P máx. (d) / P máx. (24 h)")
ax.set_title(f"Cocientes de duración ({len(am)} eventos, P24 ≥ {P24_MIN:.0f} mm)", loc="left", fontsize=10); ax.grid(alpha=0.3); ax.legend(fontsize=7, frameon=False)
ax = axs[1]
for sc in ("SC01", "SC07", "SC09"):
    for T, ls in ((50, "--"), (100, "-")):
        g = idf[(idf.subcuenca == sc) & (idf.Tr == T)]
        ax.loglog(g.dur_min / 60, g.intensidad_mmh, ls=ls, lw=1.5, label=f"{sc} Tr {T}")
ax.set_xlabel("Duración (h)"); ax.set_ylabel("Intensidad (mm/h)"); ax.grid(alpha=0.3, which="both")
ax.set_title("Curvas IDF (subcuencas extremas e intermedia)", loc="left", fontsize=10); ax.legend(fontsize=7, frameon=False)
ax = axs[2]
h = H["SC09_Tr100"]; ax.bar((DUR - DT / 2) / 60, h.values, width=DT / 60 * 0.9, color="#257de0")
ax.set_xlabel("Tiempo (h)"); ax.set_ylabel("Lámina en 10 min (mm)")
ax.set_title(f"Hietograma bloque alterno SC09, Tr 100 ({h.sum():.1f} mm en 24 h)", loc="left", fontsize=10); ax.grid(alpha=0.3)
fig.suptitle(f"Bugalagrande · lluvia de diseño. F intervalo fijo = {F:.2f}; ARF = {ARF:g}", x=0.01, ha="left", fontsize=12)
fig.tight_layout(); fig.savefig(HI / "fig_idf_hietograma.png", facecolor="white")
