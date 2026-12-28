# -*- coding: utf-8 -*-
"""
01 - REPARACIÓN DE STACKS LANDSAT EXISTENTES
Proyecto: Análisis multitemporal LULC - Sub_Cuenca

Problemas que corrige (diagnóstico 2026-06-10):
  1. NoData -9999 presente en los datos pero NO declarado en el GeoTIFF
     -> el clasificador lo interpreta como reflectancia válida.
  2. Mezcla inconsistente de NaN (fuera del AOI) y -9999 (huecos internos).
  3. Reflectancias físicamente inválidas (>1, p. ej. máximos saturados 1.60
     en 1990) por nubes/saturación sin enmascarar.
  4. Índices espectrales contaminados (NDVI hasta 3.11 en 1986) por haberse
     calculado sobre píxeles inválidos.
  5. float64 innecesario -> float32 (mitad de tamaño, compatible SCP/OTB).

Criterio de validez por píxel: TODAS las bandas SR dentro de [-0.05, 1.0]
(las leves reflectancias negativas sobre agua/sombra propias de C2 L2 se
conservan y se truncan a 0 solo para el cálculo de índices). Un píxel
inválido en cualquier banda SR se anula en TODO el stack: el clasificador
requiere el vector espectral completo.

LIMITACIÓN: este script NO rellena los huecos de nubes (~10 % en 1986/1990).
Eso solo se resuelve re-exportando con GEE/02_composite_medoid.js.

Uso:
    python 01_reparar_stacks.py
"""

import os
import numpy as np
import rasterio
from rasterio.enums import Compression

# ----------------------------- CONFIGURACIÓN ---------------------------------
RAIZ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DIR_ENTRADA = os.path.join(RAIZ, "2025")
DIR_SALIDA = os.path.join(RAIZ, "Correccion_Procesamiento", "Stacks_Corregidos")

NODATA = -9999.0
REFL_MIN, REFL_MAX = -0.05, 1.0   # rango físico admisible para SR (C2 L2)
EPS = 1e-10                        # evita división por cero en índices

STACKS = [
    "stack_LT05_1986.tif",
    "stack_LT05_1990.tif",
    "stack_LC08_2015.tif",
    "stack_LC08LC09_2025.tif",
]

# Mapeo de bandas SR -> roles espectrales según sensor
ROLES = {
    "TM":  {"BLUE": "SR_B1", "GREEN": "SR_B2", "RED": "SR_B3",
            "NIR": "SR_B4", "SWIR1": "SR_B5", "SWIR2": "SR_B7"},
    "OLI": {"BLUE": "SR_B2", "GREEN": "SR_B3", "RED": "SR_B4",
            "NIR": "SR_B5", "SWIR1": "SR_B6", "SWIR2": "SR_B7"},
}
INDICES = ("NDVI", "NDWI", "MNDWI", "NDBI", "SAVI")


def indice_norm(a, b):
    """Diferencia normalizada (a - b) / (a + b) con protección numérica."""
    return (a - b) / (a + b + EPS)


def reparar(ruta_in, ruta_out):
    with rasterio.open(ruta_in) as src:
        datos = src.read().astype("float64")
        desc = list(src.descriptions)
        perfil = src.profile

    sensor = "TM" if "SR_B1" in desc else "OLI"
    roles = ROLES[sensor]
    idx = {nombre: desc.index(b) for nombre, b in roles.items()}
    bandas_sr = list(idx.values())

    # ---- 1. Máscara de validez (sobre bandas SR únicamente) -----------------
    sr = datos[bandas_sr]
    invalido = (
        np.isnan(sr).any(axis=0)
        | np.isclose(sr, NODATA).any(axis=0)
        | (sr < REFL_MIN).any(axis=0)
        | (sr > REFL_MAX).any(axis=0)
    )
    valido = ~invalido

    # ---- 2. Recalcular índices solo sobre píxeles válidos --------------------
    def banda(rol):
        b = datos[idx[rol]].copy()
        return np.clip(b, 0.0, None)  # trunca negativos leves para índices

    blue, green, red = banda("BLUE"), banda("GREEN"), banda("RED")
    nir, swir1 = banda("NIR"), banda("SWIR1")

    nuevos = {
        "NDVI":  indice_norm(nir, red),
        "NDWI":  indice_norm(green, nir),
        "MNDWI": indice_norm(green, swir1),
        "NDBI":  indice_norm(swir1, nir),
        "SAVI":  1.5 * (nir - red) / (nir + red + 0.5),
    }
    for nombre in INDICES:
        if nombre in desc:
            datos[desc.index(nombre)] = nuevos[nombre]

    # ---- 3. Aplicar NoData homogéneo a todo el stack -------------------------
    datos[:, invalido] = NODATA

    # ---- 4. Escribir float32 con NoData declarado ----------------------------
    perfil.update(dtype="float32", nodata=NODATA, compress="lzw",
                  predictor=3, tiled=True)
    os.makedirs(os.path.dirname(ruta_out), exist_ok=True)
    with rasterio.open(ruta_out, "w", **perfil) as dst:
        dst.write(datos.astype("float32"))
        for i, d in enumerate(desc, start=1):
            dst.set_band_description(i, d)

    # ---- 5. Resumen -----------------------------------------------------------
    total = valido.size
    n_validos = int(valido.sum())
    return {
        "archivo": os.path.basename(ruta_in),
        "sensor": sensor,
        "px_totales": total,
        "px_validos": n_validos,
        "pct_invalido": 100.0 * (total - n_validos) / total,
    }


if __name__ == "__main__":
    resumen = []
    for nombre in STACKS:
        ruta_in = os.path.join(DIR_ENTRADA, nombre)
        ruta_out = os.path.join(DIR_SALIDA, nombre.replace(".tif", "_corregido.tif"))
        if not os.path.exists(ruta_in):
            print(f"[OMITIDO] No existe: {ruta_in}")
            continue
        r = reparar(ruta_in, ruta_out)
        resumen.append(r)
        print(f"[OK] {r['archivo']} ({r['sensor']}): "
              f"{r['pct_invalido']:.2f} % de píxeles anulados como NoData "
              f"(incluye exterior del AOI) -> {ruta_out}")

    print("\nNOTA: los huecos internos de nubes NO se rellenan aquí; "
          "re-exportar con GEE/02_composite_medoid.js para eliminarlos.")
