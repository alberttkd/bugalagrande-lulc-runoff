# -*- coding: utf-8 -*-
"""23 - Precipitación diaria IDEAM (DHIME, PTPM_CON): control de calidad, máximos anuales en 24 h, análisis de
frecuencia (Gumbel; GEV como contraste) y pesos de Thiessen por subcuenca (OE3).

Entradas: C:/Proyecto de Grado/Datos_IDEAM/DHIME/<codigo>_<periodo>.xlsx (reportes DHIME descargados el 2026-12-05,
          periodos 1975-2000 y 2000-2026).
Criterio de año completo: >= 90 % de días con dato y ningún mes con menos de 20 días (meses lluviosos incluidos).
Máximo anual = mayor lluvia diaria del año calendario (día pluviométrico 7:00-7:00). No se aplica factor de intervalo
fijo (p. ej. 1,13 de Weiss 1964) hasta verificar su fuente; queda como parámetro FACTOR_24H.
Gumbel por momentos y por máxima verosimilitud; GEV por máxima verosimilitud. Bondad: Kolmogorov-Smirnov.
Salidas: Salidas_v3/hidrologia/{precip_diaria.csv, maximos_anuales.csv, completitud_anual.csv, frecuencia_p24.csv,
          thiessen_pesos.csv, thiessen.tif, fig_frecuencia_p24.png}
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
import warnings
warnings.filterwarnings("ignore")
from pathlib import Path
import glob
import numpy as np
import pandas as pd
import rasterio
from scipy import stats
from pyproj import Transformer

RAIZ = Path(__file__).resolve().parents[1]
DH = RAIZ.parent / "Datos_IDEAM" / "DHIME"
HI = RAIZ / "Salidas_v3" / "hidrologia"
FACTOR_24H = 1.0
TR = [2, 5, 10, 25, 50, 100]
MIN_FRAC, MIN_DIAS_MES = 0.90, 20

# ---------------------------------------------------------------- lectura
meta, series = {}, []
for f in sorted(glob.glob(str(DH / "*.xlsx"))):
    d = pd.read_excel(f, header=None)
    cod = Path(f).stem.split("_")[0]
    cab = d.iloc[:12]
    def campo(etq):                                   # valor a la derecha de la etiqueta del encabezado DHIME
        for r in range(cab.shape[0]):
            for c in range(cab.shape[1] - 1):
                if str(cab.iat[r, c]).strip().lower().startswith(etq.lower()):
                    return cab.iat[r, c + 1]
        return np.nan
    meta[cod] = {"codigo": cod, "nombre": str(campo("Nombre estaci")).split("[")[0].strip(),
                 "lat": float(campo("Latitud")), "lon": float(campo("Longitud")),
                 "parametro": str(campo("Parametro")), "frecuencia": str(campo("Frecuencia"))}
    fila0 = d.index[d.iloc[:, 0].astype(str).str.strip() == "Fecha"][0] + 1
    x = d.iloc[fila0:, [0, 2, 4]].copy(); x.columns = ["fecha", "mm", "aprobacion"]
    x["fecha"] = pd.to_datetime(x.fecha, errors="coerce").dt.normalize()
    x["mm"] = pd.to_numeric(x.mm, errors="coerce"); x["codigo"] = cod
    series.append(x.dropna(subset=["fecha"]))
p = pd.concat(series).drop_duplicates(["codigo", "fecha"]).sort_values(["codigo", "fecha"])
p.to_csv(HI / "precip_diaria.csv", index=False, encoding="utf-8-sig")
M = pd.DataFrame(meta.values())
# elevación: la celda puede estar en otra fila según la plantilla; respaldo con el catálogo
cat = pd.read_csv(HI / "estaciones_ideam.csv", encoding="utf-8-sig", dtype={"codigo": str})
cat["cod8"] = cat.codigo.str[-8:]
M = M.merge(cat[["cod8", "altitud", "subcuenca"]].rename(columns={"cod8": "codigo"}), on="codigo", how="left")
print(M[["codigo", "nombre", "lat", "lon", "altitud", "subcuenca", "parametro"]].to_string(index=False))

# ---------------------------------------------------------------- completitud y máximos anuales
p["anio"] = p.fecha.dt.year; p["mes"] = p.fecha.dt.month
comp = []
for (cod, a), g in p.groupby(["codigo", "anio"]):
    dias = pd.Timestamp(a, 12, 31).dayofyear
    ok = g.mm.notna()
    por_mes = g[ok].groupby("mes").size().reindex(range(1, 13), fill_value=0)
    gm = g.loc[ok]
    comp.append({"codigo": cod, "anio": a, "dias_con_dato": int(ok.sum()), "frac": ok.sum() / dias,
                 "min_dias_mes": int(por_mes.min()), "max_mm": float(gm.mm.max()) if len(gm) else np.nan,
                 "fecha_max": gm.loc[gm.mm.idxmax(), "fecha"].date() if len(gm) else None,
                 "total_anual_mm": float(gm.mm.sum())})
comp = pd.DataFrame(comp)
comp["valido"] = (comp.frac >= MIN_FRAC) & (comp.min_dias_mes >= MIN_DIAS_MES)
comp.round(3).to_csv(HI / "completitud_anual.csv", index=False, encoding="utf-8-sig")
mx = comp[comp.valido].copy(); mx["p24_mm"] = mx.max_mm * FACTOR_24H
mx[["codigo", "anio", "p24_mm", "fecha_max"]].to_csv(HI / "maximos_anuales.csv", index=False, encoding="utf-8-sig")
res_comp = comp.groupby("codigo").agg(anios=("anio", "size"), validos=("valido", "sum"), desde=("anio", "min"),
                                       hasta=("anio", "max"), total_anual_medio=("total_anual_mm", lambda s: s[comp.loc[s.index, "valido"]].mean()))
print(res_comp.round(0).to_string())

# ---------------------------------------------------------------- frecuencia
def gumbel_mom(x):
    s = x.std(ddof=1); al = np.sqrt(6) * s / np.pi; u = x.mean() - 0.5772 * al
    return u, al
filas = []; ajustes = {}
for cod, g in mx.groupby("codigo"):
    x = g.p24_mm.values.astype(float); n = len(x)
    u_m, a_m = gumbel_mom(x)
    u_l, a_l = stats.gumbel_r.fit(x)
    c, loc, sc = stats.genextreme.fit(x)
    ks_g = stats.kstest(x, "gumbel_r", args=(u_m, a_m)).pvalue
    ks_v = stats.kstest(x, "genextreme", args=(c, loc, sc)).pvalue
    fila = {"codigo": cod, "nombre": meta[cod]["nombre"], "n_anios": n, "media_mm": x.mean(), "cv": x.std(ddof=1) / x.mean(),
            "max_obs_mm": x.max(), "gumbel_u": u_m, "gumbel_alfa": a_m, "ks_p_gumbel": ks_g, "gev_k": c, "ks_p_gev": ks_v}
    for T in TR:
        q = 1 - 1 / T
        fila[f"P24_Tr{T}_gumbel_mom"] = u_m - a_m * np.log(-np.log(q))
        fila[f"P24_Tr{T}_gumbel_mv"] = u_l - a_l * np.log(-np.log(q))
        fila[f"P24_Tr{T}_gev"] = stats.genextreme.ppf(q, c, loc, sc)
    filas.append(fila); ajustes[cod] = (x, u_m, a_m, (c, loc, sc))
fr = pd.DataFrame(filas)
fr = fr.merge(M[["codigo", "lat", "lon", "altitud", "subcuenca"]], on="codigo")
fr.round(3).to_csv(HI / "frecuencia_p24.csv", index=False, encoding="utf-8-sig")
print(fr[["nombre", "n_anios", "media_mm", "cv", "max_obs_mm", "ks_p_gumbel", "P24_Tr50_gumbel_mom", "P24_Tr100_gumbel_mom",
          "P24_Tr100_gev", "altitud"]].round(1).to_string(index=False))

# ---------------------------------------------------------------- Thiessen
with rasterio.open(HI / "subcuencas.tif") as s:
    lab = s.read(1); perfil = s.profile; tr_ = s.transform
t = Transformer.from_crs(4326, 32618, always_xy=True)
xs, ys = t.transform(fr.lon.values, fr.lat.values)
fil, col = np.indices(lab.shape)
X = tr_[2] + (col + 0.5) * tr_[0]; Y = tr_[5] + (fil + 0.5) * tr_[4]
d2 = np.stack([(X - xs[i]) ** 2 + (Y - ys[i]) ** 2 for i in range(len(fr))])
cerca = d2.argmin(0).astype("uint8") + 1
with rasterio.open(HI / "thiessen.tif", "w", **dict(perfil, dtype="uint8", nodata=0, compress="lzw")) as o:
    o.write(np.where(lab > 0, cerca, 0), 1)
pes = []
for k in np.unique(lab[lab > 0]):
    m = lab == k
    for i in range(len(fr)):
        w = float((cerca[m] == i + 1).mean())
        if w > 0:
            pes.append({"subcuenca": f"SC{k:02d}", "codigo": fr.codigo.iloc[i], "nombre": fr.nombre.iloc[i], "peso": w})
pes = pd.DataFrame(pes); pes.round(4).to_csv(HI / "thiessen_pesos.csv", index=False, encoding="utf-8-sig")
P = pes.merge(fr[["codigo"] + [f"P24_Tr{T}_gumbel_mom" for T in TR]], on="codigo")
area = pes.groupby("subcuenca").peso.sum()
psub = P.groupby("subcuenca").apply(lambda g: pd.Series({f"P24_Tr{T}": (g.peso * g[f"P24_Tr{T}_gumbel_mom"]).sum() for T in TR}))
psub.round(1).to_csv(HI / "p24_subcuencas_thiessen.csv", encoding="utf-8-sig")
print(pes.pivot(index="subcuenca", columns="nombre", values="peso").round(2).fillna("").to_string())
print(psub.round(1).to_string())

# ---------------------------------------------------------------- figura
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
n = len(ajustes); fig, axs = plt.subplots(2, 4, figsize=(17, 8), dpi=150, sharey=False)
for ax, (cod, (x, u, a, gev)) in zip(axs.ravel(), ajustes.items()):
    xs_ = np.sort(x); pe = np.arange(1, len(xs_) + 1) / (len(xs_) + 1); Tobs = 1 / (1 - pe)
    Tg = np.logspace(np.log10(1.01), 2.3, 100)
    ax.semilogx(Tobs, xs_, "o", ms=4, color="#1f1f1f", label="observado (Weibull)")
    ax.semilogx(Tg, u - a * np.log(-np.log(1 - 1 / Tg)), color="#257de0", lw=2, label="Gumbel (momentos)")
    ax.semilogx(Tg, stats.genextreme.ppf(1 - 1 / Tg, *gev), color="#f47230", lw=1.5, ls="--", label="GEV (MV)")
    for T in (50, 100):
        ax.axvline(T, color="#d0d0d0", lw=0.8, zorder=0)
    ax.set_title(f"{meta[cod]['nombre']} · n = {len(x)}", loc="left", fontsize=10)
    ax.set_xlabel("Periodo de retorno (años)"); ax.set_ylabel("P máx. 24 h (mm)"); ax.grid(alpha=0.3)
axs.ravel()[0].legend(fontsize=7, frameon=False)
fig.suptitle("Bugalagrande · máximos anuales de lluvia diaria (IDEAM, DHIME) y ajuste de frecuencia", x=0.01, ha="left", fontsize=13)
fig.tight_layout(); fig.savefig(HI / "fig_frecuencia_p24.png", facecolor="white")
