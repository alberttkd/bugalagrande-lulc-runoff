# -*- coding: utf-8 -*-
"""30b - Tabulación cruzada con el código del complemento MOLUSCE (QGIS), sin interfaz gráfica.

Lo llama el script 30 con el Python de QGIS (python-qgis.bat), porque MOLUSCE depende de qgis.PyQt y GDAL de QGIS.
Usa las mismas clases que el diálogo "Area Changes" de MOLUSCE:
  molusce.algorithms.dataprovider.Raster               (lectura; el valor nodata del GeoTIFF se enmascara)
  molusce.algorithms.models.crosstabs.manager.CrossTableManager
    .computeCrosstable()     tabla cruzada en píxeles
    .getTransitionMatrix()   matriz de transición (filas normalizadas)
    .getTransitionStat()     áreas inicial y final, Δ y % (tabla "Area Changes")
Argumentos: carpeta de entrada (lulc_<mapa>.tif), archivo JSON de salida y pares "a:b".
"""
import json
import os
import sys

PLUGINS = os.path.join(os.environ["APPDATA"], "QGIS", "QGIS3", "profiles", "default", "python", "plugins")
sys.path.insert(0, PLUGINS)
from molusce.algorithms.dataprovider import Raster  # noqa: E402
from molusce.algorithms.models.crosstabs.manager import CrossTableManager  # noqa: E402

entrada, salida, pares = sys.argv[1], sys.argv[2], sys.argv[3:]
version = "desconocida"
with open(os.path.join(PLUGINS, "molusce", "metadata.txt"), encoding="utf-8") as f:
    for linea in f:
        if linea.startswith("version"):
            version = linea.split("=")[1].strip()
res = {"molusce_version": version, "pares": {}}
for par in pares:
    a, b = par.split(":")
    r1 = Raster(os.path.join(entrada, f"lulc_{a}.tif"))
    r2 = Raster(os.path.join(entrada, f"lulc_{b}.tif"))
    m = CrossTableManager(r1, r2)
    m.computeCrosstable()
    ct = m.getCrosstable()
    st = m.getTransitionStat()
    res["pares"][par] = {
        "clases_inicial": [int(v) for v in ct.graduation_x],
        "clases_final": [int(v) for v in ct.graduation_y],
        "n_pixeles": int(ct.n),
        "area_pixel": float(m.pixelArea["area"]), "unidad": str(m.pixelArea["unit"]),
        "tabla_pixeles": ct.getCrosstable().astype(int).tolist(),
        "matriz_transicion": m.getTransitionMatrix().tolist(),
        "area_inicial": st["init"].tolist(), "area_final": st["final"].tolist(),
        "pct_inicial": st["initPerc"].tolist(), "pct_final": st["finalPerc"].tolist(),
        "delta": st["deltas"].tolist(), "delta_pct": st["deltasPerc"].tolist(),
    }
    print(par, "píxeles:", ct.n, "unidad:", m.pixelArea["unit"], flush=True)
with open(salida, "w", encoding="utf-8") as f:
    json.dump(res, f, ensure_ascii=False, indent=1)
