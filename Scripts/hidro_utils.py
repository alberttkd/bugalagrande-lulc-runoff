# -*- coding: utf-8 -*-
"""Utilidades hidrológicas sobre ráster (sin dependencias externas): relleno priority-flood, D8, acumulación,
etiquetado de cuencas y longitud de flujo. Convención D8: índice n en VEC; -1 = sin salida."""
import heapq
import numpy as np
from scipy.ndimage import binary_dilation

VEC = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
DF = np.array([v[0] for v in VEC]); DC = np.array([v[1] for v in VEC])


def rellenar(dem):
    """Priority-flood (Barnes et al. 2014) con épsilon: toda celda drena al borde del dominio válido."""
    valido = ~np.isnan(dem); nf, nc = dem.shape
    lleno = np.where(valido, dem, np.inf).astype("float64"); visto = ~valido; heap = []
    borde = np.zeros_like(valido); borde[[0, -1], :] = True; borde[:, [0, -1]] = True
    borde |= valido & binary_dilation(~valido)
    for f, c in zip(*np.nonzero(borde & valido)):
        heapq.heappush(heap, (lleno[f, c], f, c)); visto[f, c] = True
    while heap:
        h, f, c = heapq.heappop(heap)
        for df, dc in VEC:
            g, k = f + df, c + dc
            if 0 <= g < nf and 0 <= k < nc and not visto[g, k]:
                visto[g, k] = True
                lleno[g, k] = max(lleno[g, k], h + 1e-4)
                heapq.heappush(heap, (lleno[g, k], g, k))
    return np.where(valido, lleno, np.nan)


def d8(lleno, cel):
    nf, nc = lleno.shape
    pad = np.pad(lleno, 1, constant_values=np.nan)
    mejor = np.full(lleno.shape, -1, int); pmax = np.zeros(lleno.shape)
    for n, (df, dc) in enumerate(VEC):
        vec = pad[1 + df:1 + df + nf, 1 + dc:1 + dc + nc]
        s = (lleno - vec) / (cel * np.hypot(df, dc))
        s = np.where(np.isnan(s), -np.inf, s)
        m = s > pmax
        mejor[m] = n; pmax[m] = s[m]
    return mejor


def destino(mejor):
    """Índice lineal de la celda aguas abajo (-1 si no hay)."""
    nf, nc = mejor.shape
    f, c = np.indices(mejor.shape)
    n = np.where(mejor >= 0, mejor, 0)
    g, k = f + DF[n], c + DC[n]
    ok = (mejor >= 0) & (g >= 0) & (g < nf) & (k >= 0) & (k < nc)
    return np.where(ok, g * nc + k, -1).ravel()


def orden_descendente(lleno):
    return np.argsort(-np.where(np.isnan(lleno), -np.inf, lleno), axis=None)


def acumulacion(lleno, mejor, peso=None):
    dst = destino(mejor); acc = (~np.isnan(lleno)).astype("float64").ravel()
    if peso is not None:
        acc = acc * peso.ravel()
    for p in orden_descendente(lleno):
        q = dst[p]
        if q >= 0:
            acc[q] += acc[p]
    return acc.reshape(lleno.shape)


def etiquetar(lleno, mejor, salidas):
    """salidas: dict {índice lineal: etiqueta}. Cada celda hereda la etiqueta de la primera salida aguas abajo."""
    dst = destino(mejor); lab = np.zeros(lleno.size, int)
    for p, e in salidas.items():
        lab[p] = e
    for p in orden_descendente(lleno)[::-1]:          # de aguas abajo hacia aguas arriba
        if lab[p] == 0 and dst[p] >= 0:
            lab[p] = lab[dst[p]]
    return lab.reshape(lleno.shape)


def longitud_a_salida(lleno, mejor, lab, cel):
    """Distancia por el flujo hasta la salida de la propia subcuenca (0 en la salida)."""
    dst = destino(mejor); nc = lleno.shape[1]; L = np.zeros(lleno.size); labr = lab.ravel()
    for p in orden_descendente(lleno)[::-1]:
        q = dst[p]
        if q >= 0 and labr[q] == labr[p] and labr[p] > 0:
            df = abs(p // nc - q // nc); dc = abs(p % nc - q % nc)
            L[p] = L[q] + cel * np.hypot(df, dc)
    return L.reshape(lleno.shape)
