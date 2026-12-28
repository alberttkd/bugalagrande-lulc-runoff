# -*- coding: utf-8 -*-
"""
02 - VALIDACIÓN / CONTROL DE CALIDAD DE STACKS
Proyecto: Análisis multitemporal LULC - Sub_Cuenca

Genera para cada stack (original y corregido):
  - Estadísticas por banda (min, max, media, p2, p98) sobre píxeles válidos.
  - % de NoData total y % de huecos INTERNOS (dentro de la huella del AOI).
  - Verificación de NoData declarado, dtype y rango físico de reflectancias.
  - Quicklook RGB (PNG) con huecos internos resaltados en magenta.

Salidas en Correccion_Procesamiento/Reportes/ (CSV + PNG).

Uso:
    python 02_validar_stacks.py
"""

import csv
import glob
import os
import numpy as np
import rasterio
from scipy.ndimage import binary_fill_holes

RAIZ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CARPETAS = {
    "original": os.path.join(RAIZ, "2025"),
    "corregido": os.path.join(RAIZ, "Correccion_Procesamiento", "Stacks_Corregidos"),
    "gee_antihaze": os.path.join(RAIZ, "Correccion_Procesamiento", "Descargas"),
}
DIR_REPORTES = os.path.join(RAIZ, "Correccion_Procesamiento", "Reportes")
NODATA_IMPLICITO = -9999.0


def mascara_validez(datos, nodata):
    """Píxel válido = sin NaN ni NoData (declarado o -9999 implícito) en ninguna banda."""
    inval = np.isnan(datos).any(axis=0) | np.isclose(datos, NODATA_IMPLICITO).any(axis=0)
    if nodata is not None and not np.isclose(nodata, NODATA_IMPLICITO):
        inval |= np.isclose(datos, nodata).any(axis=0)
    return ~inval


def analizar(ruta, etiqueta, filas, png_dir):
    with rasterio.open(ruta) as src:
        datos = src.read().astype("float64")
        desc = [d or f"B{i+1}" for i, d in enumerate(src.descriptions)]
        nodata, dtype = src.nodata, src.dtypes[0]

    valido = mascara_validez(datos, nodata)
    huella = binary_fill_holes(valido)               # huella estimada del AOI
    huecos_internos = huella & ~valido
    pct_nodata = 100.0 * (1 - valido.mean())
    pct_huecos = (100.0 * huecos_internos.sum() / max(huella.sum(), 1))

    # Alertas de configuración
    alertas = []
    if nodata is None:
        alertas.append("NoData NO declarado")
    if dtype == "float64":
        alertas.append("float64 (usar float32)")

    nombre = os.path.basename(ruta)
    for i, d in enumerate(desc):
        v = datos[i][valido]
        es_sr = d.startswith(("SR_", "BLUE", "GREEN", "RED", "NIR", "SWIR"))
        fuera_rango = (np.nan_to_num((v < -0.05) | (v > 1.0)).mean() * 100
                       if es_sr and v.size else 0.0)
        if es_sr and fuera_rango > 0:
            alertas.append(f"{d}: {fuera_rango:.2f} % reflectancia fuera de [0,1]")
        filas.append({
            "version": etiqueta, "archivo": nombre, "banda": d,
            "min": float(v.min()) if v.size else None,
            "p2": float(np.percentile(v, 2)) if v.size else None,
            "media": float(v.mean()) if v.size else None,
            "p98": float(np.percentile(v, 98)) if v.size else None,
            "max": float(v.max()) if v.size else None,
            "pct_nodata_total": round(pct_nodata, 2),
            "pct_huecos_internos": round(pct_huecos, 2),
            "nodata_declarado": nodata, "dtype": dtype,
        })

    # Quicklook RGB (bandas RED/GREEN/BLUE según sensor)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        rgb_roles = (["SR_B3", "SR_B2", "SR_B1"] if "SR_B1" in desc
                     else ["SR_B4", "SR_B3", "SR_B2"] if "SR_B4" in desc
                     else ["RED", "GREEN", "BLUE"])
        rgb_idx = [desc.index(b) for b in rgb_roles]
        rgb = np.stack([datos[i] for i in rgb_idx], axis=-1)
        rgb = np.clip((rgb - 0.0) / 0.25, 0, 1)
        rgb[~valido] = [1, 1, 1]
        rgb[huecos_internos] = [1, 0, 1]             # magenta = hueco interno
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.imshow(rgb)
        ax.set_title(f"{etiqueta} | {nombre}\nhuecos internos: {pct_huecos:.1f} % (magenta)")
        ax.axis("off")
        fig.savefig(os.path.join(png_dir, f"quicklook_{etiqueta}_{nombre}.png"),
                    dpi=120, bbox_inches="tight")
        plt.close(fig)
    except Exception as e:  # el quicklook es accesorio, no detiene la validación
        print(f"  [aviso] quicklook no generado para {nombre}: {e}")

    estado = "; ".join(alertas) if alertas else "OK"
    print(f"[{etiqueta}] {nombre}: huecos internos {pct_huecos:.2f} % | {estado}")


if __name__ == "__main__":
    os.makedirs(DIR_REPORTES, exist_ok=True)
    filas = []
    for etiqueta, carpeta in CARPETAS.items():
        for ruta in sorted(glob.glob(os.path.join(carpeta, "*.tif"))):
            analizar(ruta, etiqueta, filas, DIR_REPORTES)

    salida = os.path.join(DIR_REPORTES, "reporte_QA_stacks.csv")
    if filas:
        with open(salida, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(filas[0].keys()))
            w.writeheader()
            w.writerows(filas)
        print(f"\nReporte: {salida}")
