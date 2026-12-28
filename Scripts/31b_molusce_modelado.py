# -*- coding: utf-8 -*-
"""31b - Modelado espacio-temporal con el código de MOLUSCE (QGIS), sin interfaz. Lo llama el script 31.

Reproduce el flujo de las pestañas de MOLUSCE con sus propias clases:
  Evaluating correlation / Area Changes   AreaAnalyst(inicial, final).getChangeMap()   (mapa de transiciones)
  Transition Potential Modeling           MlpManager (red neuronal, "ANN") o LR (regresión logística)
  Cellular Automata Simulation            Simulator(estado, factores, modelo, tabla de transición)
  Validation                              DependenceCoef(referencia, simulado).kappa("all") y correctness()
El simulador de MOLUSCE mueve, en cada iteración, el número de píxeles i→j que indica la tabla cruzada que recibe y
los coloca donde el modelo predice esa transición con más confianza. Aquí se le pasa la tabla de MOLUSCE (flujo
estándar) o una tabla de cuotas preparada por el script 31 (cantidades ajustadas al intervalo); el código de
asignación es el de MOLUSCE en ambos casos. La predicción del modelo para un mismo estado se calcula una vez y se
reutiliza entre variantes de cuotas (es determinista para un estado dado).
Argumento: archivo JSON de configuración escrito por el script 31.
"""
import json
import os
import sys
import time

import numpy as np

PLUGINS = os.path.join(os.environ["APPDATA"], "QGIS", "QGIS3", "profiles", "default", "python", "plugins")
sys.path.insert(0, PLUGINS)
from qgis.PyQt.QtCore import QCoreApplication  # noqa: E402
from molusce.algorithms.dataprovider import Raster  # noqa: E402
from molusce.algorithms.models.area_analysis.manager import AreaAnalyst  # noqa: E402
from molusce.algorithms.models.correlation.model import DependenceCoef  # noqa: E402
from molusce.algorithms.models.crosstabs.manager import CrossTableManager  # noqa: E402
from molusce.algorithms.models.lr.lr import LR  # noqa: E402
from molusce.algorithms.models.mlp.manager import MlpManager  # noqa: E402
from molusce.algorithms.models.simulator.sim import Simulator  # noqa: E402

app = QCoreApplication.instance() or QCoreApplication([])
cfg = json.load(open(sys.argv[1], encoding="utf-8"))
np.random.seed(cfg["semilla"])
OUT = cfg["salida"]
log = {"parametros": cfg, "modelos": {}, "simulaciones": {}}
t0 = time.time()
def msg(*a):
    print(f"[{time.time() - t0:7.0f} s]", *a, flush=True)

def factores():
    return [Raster(p) for p in cfg["factores"]]          # se normalizan dentro de MOLUSCE (media/desv.)

def entrenar(tipo, ini, fin):
    r_ini, r_fin = Raster(ini), Raster(fin)
    an = AreaAnalyst(r_ini, r_fin)
    cmap = an.getChangeMap()
    fac = factores()
    info = {"tipo": tipo, "inicial": os.path.basename(ini), "final": os.path.basename(fin)}
    if tipo == "ANN":
        m = MlpManager(ns=cfg["vecindad"])
        m.createMlp(r_ini, fac, cmap, list(cfg["ann_ocultas"]))
        m.setTrainingData(r_ini, fac, cmap, mode=cfg["muestreo"], samples=cfg["muestras"])
        m.train(cfg["ann_epocas"], valPercent=20, lrate=cfg["ann_lrate"], momentum=cfg["ann_momentum"], continue_train=False)
        info.update({"topologia": [int(v) for v in m.getMlpTopology()] if hasattr(m.getMlpTopology(), "__iter__") else str(m.getMlpTopology()),
                     "error_validacion_min": float(m.getMinValError()), "kappa_validacion": float(m.getKappa())})
    else:
        m = LR(ns=cfg["vecindad"])
        m.setMaxIter(cfg["lr_maxiter"])
        m.setState(r_ini); m.setFactors(fac); m.setOutput(cmap)
        m.setMode(cfg["muestreo"]); m.setSamples(cfg["muestras"])
        m.setTrainingData(); m.train()
        info.update({"kappa_entrenamiento": float(m.getKappa()), "pseudo_r2_conteo": float(m.getPseudoR())})
    msg("entrenado", tipo, info)
    return m, fac, an

class Cuotas:
    """Sustituto de la tabla cruzada: getCrosstable().getTransition(i, j) devuelve los píxeles a mover i→j."""
    def __init__(self, n):
        self.n = {tuple(int(x) for x in k.split("-")): int(v) for k, v in n.items()}
    def getCrosstable(self):
        return self
    def getTransition(self, i, j):
        return self.n.get((int(i), int(j)), 0)

class SimuladorCache(Simulator):
    """Simulator de MOLUSCE que reutiliza una predicción ya calculada para el mismo estado."""
    prediccion = None
    def updatePrediction(self, state):
        if SimuladorCache.prediccion is not None:
            self.predicted = SimuladorCache.prediccion
        else:
            super().updatePrediction(state)

def kappas(ref, sim):
    d = DependenceCoef(Raster(ref).getBand(1), Raster(sim).getBand(1), expand=True)
    d.calculateCrosstable()
    k = d.kappa(mode="all")
    return {"kappa": float(k["overal"]), "kappa_histo": float(k["histo"]), "kappa_loc": float(k["loc"]),
            "correctness_pct": float(d.correctness())}

def guardar(raster, nombre):
    p = os.path.join(OUT, nombre)
    raster.save(p, nodata=0)
    return p

for bloque in cfg["bloques"]:
    for tipo in bloque["modelos"]:
        clave = f'{bloque["nombre"]}_{tipo}'
        m, fac, an = entrenar(tipo, bloque["inicial"], bloque["final"])
        log["modelos"][clave] = {}
        estado = Raster(bloque["estado_sim"])
        # predicción única para este estado (con potenciales de transición para las figuras)
        pred = m.getPrediction(estado, fac, calcTransitions=True)
        SimuladorCache.prediccion = pred
        guardar(m.getConfidence(), f"confianza_{clave}.tif")
        pots = m.getTransitionPotentials() or {}
        for (i, j) in bloque.get("potenciales", []):
            code = an.encode(i, j)
            if code in pots:
                guardar(pots[code], f"potencial_{clave}_{i}{j}.tif")
        msg("predicción lista", clave)
        for var in bloque["variantes"]:
            tabla = CrossTableManager(Raster(bloque["inicial"]), Raster(bloque["final"])) if var["cuotas"] is None else Cuotas(var["cuotas"])
            sim = SimuladorCache(estado, fac, m, tabla)
            sim.setIterationCount(1)
            sim.simN()
            p = guardar(sim.getState(), f'sim_{clave}_{var["nombre"]}.tif')
            r = {"archivo": os.path.basename(p)}
            if bloque.get("referencia"):
                r.update(kappas(bloque["referencia"], p))
            log["simulaciones"][f'{clave}_{var["nombre"]}'] = r
            msg("simulación", clave, var["nombre"], r)
        SimuladorCache.prediccion = None
# línea base de persistencia (el mapa inicial como "predicción" de la referencia)
for b in cfg["bloques"]:
    if b.get("referencia"):
        log["persistencia_" + b["nombre"]] = kappas(b["referencia"], b["estado_sim"])
json.dump(log, open(os.path.join(OUT, "molusce_modelado.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=str)
msg("fin")
