# -*- coding: utf-8 -*-
"""19d - Máscara de agua físicamente plausible (corredor fluvial) a partir del DEM Copernicus GLO-30.

Motivo: en los mapas de entrada del modelo de cambio (v3 2001 y armonizados 2001/2025) hay "Agua" en laderas y en
parches dispersos (sombras topográficas y confusión espectral). Markov aprende esas transiciones y las proyecta a 2040.

Criterio (independiente de la clasificación salvo la última regla):
  1. Red de drenaje D8 sobre el DEM rellenado (priority-flood): cauces con área drenada >= UMBRAL_KM2.
  2. Corredor fluvial = píxeles a <= BUFFER_M del cauce, con pendiente <= PEND_MAX y altura sobre el cauce más
     cercano <= HAND_MAX (proxy de HAND).
  3. Se añade el agua persistente (clasificada como Agua en las 3 fechas v3) para no perder tramos del cauce
     principal que el DEM de 30 m desplaza.
Salida: Salidas_v3/markov/agua_plausible.tif (uint8 1/0) + agua_plausible_diag.json (cobertura del agua persistente).
Uso: python 19d_mascara_agua.py
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
from pathlib import Path
import heapq
import json
import numpy as np
import rasterio
from scipy.ndimage import distance_transform_edt

RAIZ = Path(__file__).resolve().parents[1]
V3 = RAIZ / "Salidas_v3"; OUT = V3 / "markov"; OUT.mkdir(exist_ok=True)
UMBRAL_KM2, BUFFER_M, PEND_MAX, HAND_MAX = 5.0, 90.0, 15.0, 15.0
UMBRAL_KM2_PRINCIPAL, BUFFER_PRINCIPAL_M, HAND_PRINCIPAL_M = 100.0, 240.0, 20.0
CEL = 30.0

with rasterio.open(RAIZ.parent / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif") as d:
    dem = d.read(1).astype("float64")
dem[dem < -1000] = np.nan
mapas = {}
for p in ("P1986", "P2001", "P2025"):
    with rasterio.open(V3 / "clasificacion" / f"clas_{p}_svm_filtrado.tif") as s:
        mapas[p] = s.read(1); perfil = s.profile
nf, nc = dem.shape
valido = ~np.isnan(dem)

# --- 1. relleno de depresiones (priority-flood, Barnes et al. 2014) con épsilon para garantizar drenaje
z = np.where(valido, dem, np.inf)
lleno = z.copy(); visto = ~valido
heap = []
borde = np.zeros_like(valido)
borde[[0, -1], :] = True; borde[:, [0, -1]] = True
from scipy.ndimage import binary_dilation
borde |= valido & binary_dilation(~valido)
for f, c in zip(*np.nonzero(borde & valido)):
    heapq.heappush(heap, (lleno[f, c], f, c)); visto[f, c] = True
VEC = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
while heap:
    h, f, c = heapq.heappop(heap)
    for df, dc in VEC:
        g, k = f + df, c + dc
        if 0 <= g < nf and 0 <= k < nc and not visto[g, k]:
            visto[g, k] = True
            lleno[g, k] = max(lleno[g, k], h + 1e-4)
            heapq.heappush(heap, (lleno[g, k], g, k))

# --- 2. direcciones D8 y acumulación (orden descendente de cota rellenada)
L = np.where(valido, lleno, np.nan)
pad = np.pad(L, 1, constant_values=np.nan)
mejor = np.full(L.shape, -1, int); pend_max = np.zeros(L.shape)
for n, (df, dc) in enumerate(VEC):
    vec = pad[1 + df:1 + df + nf, 1 + dc:1 + dc + nc]
    s = (L - vec) / (CEL * np.hypot(df, dc))
    s = np.where(np.isnan(s), -np.inf, s)
    m = s > pend_max
    mejor[m] = n; pend_max[m] = s[m]
acc = valido.astype("float64")
orden = np.argsort(-np.where(valido, lleno, -np.inf), axis=None)
destf = np.array([v[0] for v in VEC]); destc = np.array([v[1] for v in VEC])
mf = mejor.ravel(); accr = acc.ravel()
for p in orden:
    n = mf[p]
    if n < 0:
        continue
    f, c = divmod(p, nc)
    g, k = f + destf[n], c + destc[n]
    if 0 <= g < nf and 0 <= k < nc:
        accr[g * nc + k] += accr[p]
area_km2 = acc * CEL * CEL / 1e6
cauce = valido & (area_km2 >= UMBRAL_KM2)

# --- 3. corredor fluvial
gy, gx = np.gradient(dem, CEL)
pend = np.degrees(np.arctan(np.hypot(gx, gy)))
corredor = np.zeros_like(valido)
# el ancho admitido crece con el área drenada: cauces menores 90 m; río principal (>= 100 km²) 240 m (llanura aluvial)
for umbral, buf, hmax in ((UMBRAL_KM2, BUFFER_M, HAND_MAX), (UMBRAL_KM2_PRINCIPAL, BUFFER_PRINCIPAL_M, HAND_PRINCIPAL_M)):
    c_ = valido & (area_km2 >= umbral)
    dist, (fi, ci) = distance_transform_edt(~c_, sampling=CEL, return_indices=True)
    hand = dem - dem[fi, ci]
    corredor |= valido & (dist <= buf) & (pend <= PEND_MAX) & (hand <= hmax)
persistente = (mapas["P1986"] == 2) & (mapas["P2001"] == 2) & (mapas["P2025"] == 2)
plausible = corredor | persistente

diag = {"umbral_area_km2": UMBRAL_KM2, "buffer_m": BUFFER_M, "pend_max_grados": PEND_MAX, "hand_max_m": HAND_MAX,
        "umbral_area_principal_km2": UMBRAL_KM2_PRINCIPAL, "buffer_principal_m": BUFFER_PRINCIPAL_M,
        "hand_max_principal_m": HAND_PRINCIPAL_M,
        "pixeles_cauce": int(cauce.sum()), "pixeles_corredor": int(corredor.sum()),
        "agua_persistente_px": int(persistente.sum()),
        "agua_persistente_en_corredor_pct": round(100 * float((persistente & corredor).sum() / max(1, persistente.sum())), 1)}
for p, m in mapas.items():
    a = m == 2
    diag[f"agua_{p}_en_plausible_pct"] = round(100 * float((a & plausible).sum() / max(1, a.sum())), 1)
with rasterio.open(OUT / "agua_plausible.tif", "w", **dict(perfil, dtype="uint8", count=1, nodata=None, compress="lzw")) as o:
    o.write(plausible.astype("uint8"), 1)
np.save(OUT / "area_drenada_km2.npy", area_km2.astype("float32"))
json.dump(diag, open(OUT / "agua_plausible_diag.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False)
print(json.dumps(diag, indent=1, ensure_ascii=False))
