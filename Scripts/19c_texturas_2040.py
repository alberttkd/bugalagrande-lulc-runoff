# -*- coding: utf-8 -*-
"""19c - Texturas para Blender de los mapas simulados a 2040 (escenarios A–D del script 19).
Mismos colores, máscara de cuenca y convención que el script 12 → Salidas_v2/blender/insumos/tex_clas_P2040<E>.png
Uso: python 19c_texturas_2040.py   y luego   blender -b -P 16_render_avanzado.py -- P2040A clas diorama cenital ...
"""
import os
for _v in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(_v, None)
from pathlib import Path
import numpy as np
import rasterio
import matplotlib.pyplot as plt

RAIZ = Path(__file__).resolve().parents[1]
INS = RAIZ / "Salidas_v2" / "blender" / "insumos"
COL = {0: (189, 189, 189), 1: (27, 94, 32), 2: (21, 101, 192), 3: (176, 141, 87),
       4: (156, 204, 101), 5: (216, 27, 96), 6: (253, 216, 53)}
mask = np.load(INS / "mascara_ds.npy")
for e in "ABCD":
    with rasterio.open(RAIZ / "Salidas_v3" / "markov" / f"sim_2040_{e}.tif") as s:
        c = s.read(1)
    assert c.shape == mask.shape
    tex = np.zeros(c.shape + (3,), dtype="uint8")
    for k, v in COL.items():
        tex[c == k] = v
    tex[~mask] = (30, 30, 30)
    plt.imsave(INS / f"tex_clas_P2040{e}.png", tex)
    print("ok", e)
