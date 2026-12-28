# -*- coding: utf-8 -*-
"""22 - Grupos hidrológicos de suelo (HSG), mapas de Número de Curva y parámetros por subcuenca para HEC-HMS (OE3).

Suelos: SoilGrids 2.0 (ISRIC), arena/limo/arcilla 0-5, 5-15, 15-30 cm (g/kg), media ponderada por espesor 0-30 cm,
remuestreo bilineal a la grilla de 30 m → clase textural USDA → HSG según TR-55 (USDA-SCS 1986), apéndice A, p. A-1:
  A: arena, arena franca, franco arenoso · B: franco limoso, franco (y limo) · C: franco arcillo-arenoso ·
  D: franco arcilloso, franco arcillo-limoso, arcillo-arenoso, arcillo-limoso, arcilla.
  (La propuesta asigna franco arcilloso a C; aquí se sigue el TR-55. Se reporta la sensibilidad.)
CN (condición antecedente II, Ia = 0,2S), TR-55 tablas 2-2a/2-2b/2-2c (pp. 2-5 a 2-7):
  Bosque = Woods good · Pastos = Pasture fair · Páramo = Brush good · Cultivo = Row crops SR good ·
  Urbano = Residential 1/8 acre (65 % imp.) · Agua = 98 (convención).
Ajuste por pendiente: Williams (1995) en SWAT Theoretical Documentation 2009 (Neitsch et al. 2011), ec. 2:1.1.12 (p. 106)
  CN2s = (CN3 - CN2)/3 · (1 - 2·exp(-13.86·slp)) + CN2, con CN3 = CN2·exp(0.00673·(100 - CN2)) (ec. 2:1.1.5),
  slp = pendiente media de la subcuenca (m/m). Las tablas se suponen válidas para 5 % de pendiente.
Tiempo de retardo (lag) del hidrograma unitario SCS: 0,6·Tc con Tc de Kirpich (script 21) y, como contraste, la
  ecuación de retardo del NRCS (NEH 630 cap. 15; PENDIENTE DE VERIFICAR contra la fuente).
Mapas: 1986, 2001, 2025 (v3 y armonizado, con la restricción del Agua del script 19) y 2040 A-D. Píxeles sin dato
  (nubes) → clase válida más cercana del mismo mapa.
Salidas: Salidas_v3/hidrologia/{hsg.tif, cn_<mapa>.tif, cn_subcuencas.csv, hsg_resumen.csv}
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
from pathlib import Path
import json
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import reproject, Resampling
from scipy.ndimage import distance_transform_edt, uniform_filter

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; MK = V3 / "markov"; HI = V3 / "hidrologia"
SG = RAIZ.parent / "Datos_Suelos" / "SoilGrids"
CEL = 30.0
#           Bosque Agua Páramo Pastos Urbano Cultivo
CN_TAB = {"A": [30, 98, 30, 49, 77, 67], "B": [55, 98, 48, 69, 85, 78],
          "C": [70, 98, 65, 79, 90, 85], "D": [77, 98, 73, 84, 92, 89]}
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}

with rasterio.open(HI / "subcuencas.tif") as s:
    lab = s.read(1); perfil = s.profile
with rasterio.open(RAIZ.parent / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif") as d:
    dem = d.read(1).astype("float64")
dem[dem < -1000] = np.nan
cuenca = lab > 0

# ---------------------------------------------------------------- textura y HSG
def textura(var):
    tot = np.zeros(lab.shape, "float64")
    for z, w in (("0-5cm", 5), ("5-15cm", 10), ("15-30cm", 15)):
        with rasterio.open(SG / f"{var}_{z}_mean.tif") as s:
            a = s.read(1).astype("float64"); a[a <= 0] = np.nan
            dst = np.full(lab.shape, np.nan)
            reproject(a, dst, src_transform=s.transform, src_crs=s.crs, src_nodata=np.nan,
                      dst_transform=perfil["transform"], dst_crs=perfil["crs"], dst_nodata=np.nan,
                      resampling=Resampling.bilinear)
        tot += w * dst
    return tot / 30 / 10.0                      # g/kg → %

sa, si, cl = textura("sand"), textura("silt"), textura("clay")
s_ = sa + si + cl; sa, si, cl = 100 * sa / s_, 100 * si / s_, 100 * cl / s_

def clase_usda(sa, si, cl):
    c = np.full(sa.shape, "", dtype=object)
    reglas = [
        ("arena", (si + 1.5 * cl) < 15),
        ("arena franca", ((si + 1.5 * cl) >= 15) & ((si + 2 * cl) < 30)),
        ("franco arenoso", ((cl >= 7) & (cl < 20) & (sa > 52) & ((si + 2 * cl) >= 30)) | ((cl < 7) & (si < 50) & ((si + 2 * cl) >= 30))),
        ("franco", (cl >= 7) & (cl < 27) & (si >= 28) & (si < 50) & (sa <= 52)),
        ("franco limoso", ((si >= 50) & (cl >= 12) & (cl < 27)) | ((si >= 50) & (si < 80) & (cl < 12))),
        ("limo", (si >= 80) & (cl < 12)),
        ("franco arcillo-arenoso", (cl >= 20) & (cl < 35) & (si < 28) & (sa > 45)),
        ("franco arcilloso", (cl >= 27) & (cl < 40) & (sa > 20) & (sa <= 45)),
        ("franco arcillo-limoso", (cl >= 27) & (cl < 40) & (sa <= 20)),
        ("arcillo-arenoso", (cl >= 35) & (sa > 45)),
        ("arcillo-limoso", (cl >= 40) & (si >= 40)),
        ("arcilla", (cl >= 40) & (sa <= 45) & (si < 40)),
    ]
    for nombre, m in reglas:
        c[(c == "") & m] = nombre
    return c

tex = clase_usda(sa, si, cl)
HSG_DE = {"arena": "A", "arena franca": "A", "franco arenoso": "A", "franco": "B", "franco limoso": "B", "limo": "B",
          "franco arcillo-arenoso": "C", "franco arcilloso": "D", "franco arcillo-limoso": "D", "arcillo-arenoso": "D",
          "arcillo-limoso": "D", "arcilla": "D"}
hsg = np.vectorize(lambda t: HSG_DE.get(t, ""))(tex)
falt = cuenca & (hsg == "")
if falt.any():                                   # vacíos de SoilGrids → vecino más cercano con dato
    _, (fi, ci) = distance_transform_edt(hsg == "", return_indices=True); hsg[falt] = hsg[fi[falt], ci[falt]]
hsg_cod = np.select([hsg == g for g in "ABCD"], [1, 2, 3, 4], 0).astype("uint8")
# variante de la propuesta (franco arcilloso → C) para medir la sensibilidad a la regla de asignación
hsg_cod_prop = np.where((tex == "franco arcilloso") | ((tex == "") & (hsg_cod == 4)), 3, hsg_cod).astype("uint8")
with rasterio.open(HI / "hsg.tif", "w", **dict(perfil, dtype="uint8", nodata=0, compress="lzw")) as o:
    o.write(np.where(cuenca, hsg_cod, 0), 1)
res = pd.DataFrame({"textura": tex[cuenca], "hsg": hsg[cuenca]}).value_counts().rename("pixeles").reset_index()
res["pct"] = 100 * res.pixeles / cuenca.sum()
res.round(2).to_csv(HI / "hsg_resumen.csv", index=False, encoding="utf-8-sig")
print(res.round(1).to_string(index=False))
print("arena/limo/arcilla medios %:", np.nanmean(sa[cuenca]).round(1), np.nanmean(si[cuenca]).round(1), np.nanmean(cl[cuenca]).round(1))

# ---------------------------------------------------------------- mapas LULC
def leer(p):
    with rasterio.open(p) as s:
        return s.read(1)
with rasterio.open(MK / "agua_plausible.tif") as s:
    AGUA_OK = s.read(1) == 1
def limpiar_agua(m):                              # idéntica a la del script 19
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

mapas = {"1986": limpiar_agua(leer(V3 / "clasificacion" / "clas_P1986_svm_filtrado.tif")),
         "2001": limpiar_agua(leer(V3 / "clasificacion" / "clas_P2001_svm_filtrado.tif")),
         "2025": limpiar_agua(leer(V3 / "clasificacion" / "clas_P2025_svm_filtrado.tif")),
         "2025arm": limpiar_agua(leer(V3 / "calidad" / "armonizado_rf_P2025.tif"))}
for e in "ABCD":
    mapas[f"2040{e}"] = leer(MK / f"sim_2040_{e}.tif")
nubes = {k: float(100 * ((m == 0) & cuenca).sum() / cuenca.sum()) for k, m in mapas.items()}
mapas = {k: rellenar_nubes(m) for k, m in mapas.items()}

gy, gx = np.gradient(dem, CEL); slp = np.hypot(gx, gy)               # m/m
sub = pd.read_csv(HI / "subcuencas.csv", encoding="utf-8-sig")
def ajuste_pend(cn2, s):
    cn3 = cn2 * np.exp(0.00673 * (100 - cn2))
    return np.minimum((cn3 - cn2) / 3 * (1 - 2 * np.exp(-13.86 * s)) + cn2, 99.0)

filas = []
for nombre, m in mapas.items():
    cn = np.zeros(lab.shape, "float32"); cn_p = np.zeros(lab.shape, "float32")
    for g_i, g in enumerate("ABCD", 1):
        for k in range(1, 7):
            cn[(hsg_cod == g_i) & (m == k)] = CN_TAB[g][k - 1]
            cn_p[(hsg_cod_prop == g_i) & (m == k)] = CN_TAB[g][k - 1]
    with rasterio.open(HI / f"cn_{nombre}.tif", "w", **dict(perfil, dtype="float32", nodata=0, compress="lzw")) as o:
        o.write(np.where(cuenca, cn, 0), 1)
    for _, s in sub.iterrows():
        mk = lab == s.id
        cn2 = float(cn[mk].mean()); sl = float(np.nanmean(slp[mk]))
        cn_aj = float(ajuste_pend(cn2, sl))
        fila = {"mapa": nombre, "subcuenca": s.subcuenca, "area_km2": s.area_km2, "CN2": cn2, "slp_media": sl,
                "CN2_hsg_propuesta": float(cn_p[mk].mean()),
                "CN2_ajust_pend": cn_aj, "nubes_rellenadas_pct_cuenca": nubes[nombre]}
        for k in range(1, 7):
            fila[f"pct_{NOM[k]}"] = 100 * float((m[mk] == k).mean())
        # retardo: SCS lag = 0,6 Tc (Kirpich) y ecuación NRCS (pendiente de verificar)
        l_ft = s.cauce_largo_km * 1000 / 0.3048; S_in = 1000 / cn_aj - 10; Y = s.pend_media_pct
        fila["lag_kirpich_min"] = 0.6 * s.tc_kirpich_h * 60
        fila["lag_nrcs_min"] = 60 * l_ft ** 0.8 * (S_in + 1) ** 0.7 / (1900 * Y ** 0.5)
        filas.append(fila)
df = pd.DataFrame(filas)
df.round(3).to_csv(HI / "cn_subcuencas.csv", index=False, encoding="utf-8-sig")
tot = df.assign(w=df.area_km2 * df.CN2_ajust_pend, w2=df.area_km2 * df.CN2, w3=df.area_km2 * df.CN2_hsg_propuesta)         .groupby("mapa")[["w", "w2", "w3", "area_km2"]].sum()
tot["CN_cuenca"] = tot.w2 / tot.area_km2; tot["CN_cuenca_ajust_pend"] = tot.w / tot.area_km2
tot["CN_cuenca_hsg_propuesta"] = tot.w3 / tot.area_km2
tot[["CN_cuenca", "CN_cuenca_ajust_pend", "CN_cuenca_hsg_propuesta"]].round(2).to_csv(HI / "cn_cuenca.csv", encoding="utf-8-sig")
print(tot[["CN_cuenca", "CN_cuenca_ajust_pend", "CN_cuenca_hsg_propuesta"]].round(2).to_string())
print(df[df.mapa == "2025"][["subcuenca", "CN2", "CN2_ajust_pend", "slp_media", "lag_kirpich_min", "lag_nrcs_min"]].round(1).to_string(index=False))
json.dump({"nubes_rellenadas_pct": nubes}, open(HI / "cn_diag.json", "w", encoding="utf-8"), indent=2)
