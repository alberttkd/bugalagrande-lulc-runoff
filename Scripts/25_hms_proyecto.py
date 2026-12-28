# -*- coding: utf-8 -*-
"""25 - Proyecto HEC-HMS 4.14 de la cuenca del río Bugalagrande (OE3): generación, ejecución y lectura de resultados.

Modelo de evento (24 h de lluvia, 48 h de simulación, paso de cálculo 5 min):
  - Pérdidas: SCS número de curva, Ia = 0,2·S, 0 % impermeable (lo urbano ya está en el CN de su clase).
  - Transformación: hidrograma unitario SCS (STANDARD) con retardo = 0,6·Tc de Kirpich (script 22).
  - Tránsito: Muskingum-Cunge, sección trapecial. n de Manning, ancho de fondo y talud son SUPUESTOS (no hay
    secciones medidas): n = N_MANNING; b = B_COEF·A^0,5 (A = área drenada en km²); talud 1H:1V.
    Caudal índice en dos pasadas: 1) INDEX_INICIAL; 2) mitad del pico de entrada medio de la primera pasada.
  - Sin flujo base (se comparan caudales directos).
  - Lluvia: hietogramas de bloque alterno por subcuenca (script 24) como pluviómetros DSS ("Specified Average").
Modelos de cuenca: uno por mapa de cobertura (CN2) y, como sensibilidad para 1986 y 2025, CN ajustado por
pendiente (Williams 1995), CN con la regla de grupos hidrológicos de la propuesta y retardo NRCS en vez de Kirpich.
Salidas: Salidas_v3/hidrologia/hms/Bugalagrande_OE3/ (proyecto) y Salidas_v3/hidrologia/{hms_resultados.csv,
          hms_hidrogramas_salida.csv, hms_control_volumen.csv, hms_diag.json}
"""
import os
import json
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd

RAIZ = Path(__file__).resolve().parents[1]
HI = RAIZ / "Salidas_v3" / "hidrologia"
HMS_DIR = Path(r"C:\Program Files\HEC\HEC-HMS\4.14")
NOMBRE = "Bugalagrande_OE3"
PRJ = HI / "hms" / NOMBRE
N_MANNING, B_COEF, TALUD, INDEX_INICIAL = 0.045, 1.5, 1.0, 100.0
MAPAS = ["1986", "2001", "2025", "2025arm", "2040A", "2040B", "2040C", "2040D"]
SENS = {"CNpend": ("CN2_ajust_pend", ["1986", "2025"]), "CNprop": ("CN2_hsg_propuesta", ["1986", "2025"]),
        "LagNRCS": ("CN2", ["1986", "2025"])}   # LagNRCS: retardo NRCS (ecuación aún sin verificar en la fuente)
TRS = [50, 100]
FECHA = "5 December 2026"
MOD = f"     Last Modified Date: {FECHA}\n     Last Modified Time: 12:00:00\n"

sub = pd.read_csv(HI / "subcuencas.csv", encoding="utf-8-sig")
tra = pd.read_csv(HI / "tramos.csv", encoding="utf-8-sig")
cn = pd.read_csv(HI / "cn_subcuencas.csv", encoding="utf-8-sig", dtype={"mapa": str})
hie = pd.read_csv(HI / "hietogramas_diseno.csv", encoding="utf-8-sig", index_col=0)

# ---------------------------------------------------------------- topología
receptoras = {int(t.tramo[1:]): t for t in tra.itertuples()}
def destino(sc_id):
    """Elemento aguas abajo del hidrograma total en la salida de la subcuenca sc_id."""
    s = sub.set_index("id").loc[sc_id]
    if s.drena_a == "SALIDA":
        return "Salida"
    return f"J{int(s.drena_a[2:]):02d}_conf"
def salida_local(sc_id):
    """La escorrentía propia de una receptora entra en su unión de salida; la de una cabecera va aguas abajo."""
    return f"J{sc_id:02d}_sal" if sc_id in receptoras else destino(sc_id)

def bloque_sub(s, cn_val, lag_min):
    S = 25400.0 / cn_val - 254.0
    return f"""Subbasin: {s.subcuenca}
     Canvas X: {s.x_salida - 400:.1f}
     Canvas Y: {s.y_salida + 400:.1f}
     Area: {s.area_km2:.4f}
     Downstream: {salida_local(int(s.id))}

     Canopy: None
     Surface: None

     LossRate: SCS
     Percent Impervious Area: 0.0
     Curve Number: {cn_val:.3f}
     Initial Abstraction: {0.2 * S:.3f}

     Transform: SCS
     Lag: {lag_min:.2f}
     Unitgraph Type: STANDARD

     Baseflow: None
End:

"""

def texto_cuenca(nombre, cn_col, mapa, index_flow):
    c = cn[cn.mapa == mapa].set_index("subcuenca")
    t = f"""Basin: {nombre}
     Description: CN de {cn_col} con el mapa {mapa}
     Last Modified Date: {FECHA}
     Last Modified Time: 12:00:00
     Version: 4.14
     Filepath Separator: \\
     Unit System: Metric
     Missing Flow To Zero: No
     Enable Flow Ratio: No
     Compute Local Flow At Junctions: No
     Unregulated Output Required: No

     Enable Sediment Routing: No
End:

"""
    for s in sub.itertuples():
        lag_col = "lag_nrcs_min" if nombre.startswith("LagNRCS") else "lag_kirpich_min"
        t += bloque_sub(s, float(c.loc[s.subcuenca, cn_col]), float(c.loc[s.subcuenca, lag_col]))
    xy = sub.set_index("id")
    for k, r in receptoras.items():
        x, y = xy.loc[k, "x_salida"], xy.loc[k, "y_salida"]
        a = xy.loc[k, "area_drenada_km2"]
        t += f"""Junction: J{k:02d}_conf
     Canvas X: {x + 2000:.1f}
     Canvas Y: {y - 2000:.1f}
     Downstream: {r.tramo}
End:

Reach: {r.tramo}
     Canvas X: {x:.1f}
     Canvas Y: {y:.1f}
     From Canvas X: {x + 2000:.1f}
     From Canvas Y: {y - 2000:.1f}
     Downstream: J{k:02d}_sal

     Route: Muskingum Cunge
     Initial Variable: Combined Inflow
     Channel: Trapezoid
     Length: {r.longitud_km * 1000:.1f}
     Energy Slope: {r.pendiente_mm:.5f}
     Mannings n: {N_MANNING}
     Bottom Width: {B_COEF * a ** 0.5:.1f}
     Side Slope: {TALUD}
     Space-Time Method: Automatic DX and DT
     Index Parameter Type: Index Flow
     Index Flow: {index_flow.get(r.tramo, INDEX_INICIAL):.1f}
     Maximum Depth Iterations: 20
     Maximum Route Step Iterations: 30
     Channel Loss: None
End:

Junction: J{k:02d}_sal
     Canvas X: {x:.1f}
     Canvas Y: {y:.1f}
     Downstream: {destino(k)}
End:

"""
    s9 = xy[xy.drena_a == "SALIDA"].iloc[0]
    t += f"""Sink: Salida
     Canvas X: {s9.x_salida - 1500:.1f}
     Canvas Y: {s9.y_salida + 1500:.1f}
End:

"""
    return t

def cuencas():
    out = [(f"CN_{m}", "CN2", m) for m in MAPAS]
    for pre, (col, ms) in SENS.items():
        out += [(f"{pre}_{m}", col, m) for m in ms]
    return out

# ---------------------------------------------------------------- escritura del proyecto
def escribir(index_flow):
    PRJ.mkdir(parents=True, exist_ok=True)
    for f in PRJ.iterdir():                                    # vaciar sin borrar la carpeta (puede estar abierta)
        shutil.rmtree(f) if f.is_dir() else f.unlink()
    hms = f"""Project: {NOMBRE}
     Description: OE3 - Escorrentia de diseno Tr 50 y 100, cobertura 1986 vs 2025 (SCS-CN)
     Last Modified Date: {FECHA}
     Last Modified Time: 12:00:00
     Version: 4.14
     Filepath Separator: \\
     DSS File Name: {NOMBRE}.dss
     Time Zone ID: America/Bogota
End:

"""
    for T in TRS:
        hms += f"Precipitation: Tr{T}\n     Filename: Tr{T}.met\n     Description: Bloque alterno 24 h, Tr {T}\n{MOD}End:\n\n"
        met = f"""Meteorology: Tr{T}
     Description: Bloque alterno 24 h, Tr {T}
     Last Modified Date: {FECHA}
     Last Modified Time: 12:00:00
     Version: 4.14
     Unit System: Metric
     Set Missing Data to Default: Yes
     Precipitation Method: Specified Average
     Air Temperature Method: None
     Atmospheric Pressure Method: None
     Dew Point Method: None
     Wind Speed Method: None
     Shortwave Radiation Method: None
     Longwave Radiation Method: None
     Snowmelt Method: None
     Evapotranspiration Method: No Evapotranspiration
""" + "".join(f"     Use Basin Model: {b}\n" for b, _, _ in cuencas()) + """End:

Precip Method Parameters: Specified Average
     Allow Depth Override: No
End:

""" + "".join(f"Subbasin: {s}\n     Gage: {s}_Tr{T}\nEnd:\n\n" for s in sub.subcuenca)
        (PRJ / f"Tr{T}.met").write_text(met, encoding="utf-8")
    for b, col, m in cuencas():
        (PRJ / f"{b}.basin").write_text(texto_cuenca(b, col, m, index_flow), encoding="utf-8")
        hms += f"Basin: {b}\n     Filename: {b}.basin\n     Description: {col} mapa {m}\n{MOD}End:\n\n"
    hms += f"Control: Diseno48h\n     FileName: Diseno48h.control\n     Description: 48 h, paso 5 min\n{MOD}End:\n\n"
    (PRJ / f"{NOMBRE}.hms").write_text(hms, encoding="utf-8")
    (PRJ / "Diseno48h.control").write_text(f"""Control: Diseno48h
     Description: 48 h, paso 5 min
     Last Modified Date: {FECHA}
     Last Modified Time: 12:00:00
     Version: 4.14
     Start Date: 1 January 2000
     Start Time: 00:00
     End Date: 3 January 2000
     End Time: 00:00
     Time Interval: 5
End:
""", encoding="utf-8")
    gage = f"Gage Manager: {NOMBRE}\n     Gage Manager: {NOMBRE}\n     Version: 4.14\n     Filepath Separator: \\\nEnd: \n\n"
    for T in TRS:
        for s in sub.subcuenca:
            gage += f"""Gage: {s}_Tr{T}
     Gage: {s}_Tr{T}
     Gage Type: Precipitation
     Last Modified Date: {FECHA}
     Last Modified Time: 12:00:00
     Reference Height Units: Feet
     Reference Height: 32808
     Data Source Type: External DSS
     Filename: lluvia_diseno.dss
     Pathname: //{s}/PRECIP-INC//10MIN/TR{T}/
     Variant: Variant-1
       Start Time: 1 January 2000, 00:00
       End Time: 3 January 2000, 00:00
     End Variant: Variant-1
End:

"""
    (PRJ / f"{NOMBRE}.gage").write_text(gage, encoding="utf-8")
    run = ""
    corridas = []
    for b, _, _ in cuencas():
        for T in TRS:
            r = f"Tr{T}_{b}"
            corridas.append(r)
            run += f"""Run: {r}
     Log File: {r}.log
     DSS File: {r}.dss
     Is Save Spatial Results: No
     Last Modified Date: {FECHA}
     Last Modified Time: 12:00:00
     Basin: {b}
     Precip: Tr{T}
     Control: Diseno48h
     Save State Type: None
     Time-Series Output: Save All
End:

"""
    (PRJ / f"{NOMBRE}.run").write_text(run, encoding="utf-8")
    # script Jython: lluvia a DSS, cálculo de corridas y exportación de hidrogramas en la salida
    lluvias = {c: [round(float(v), 4) for v in hie[c].values] for c in hie.columns}
    py = f"""# -*- coding: utf-8 -*-
from hms.model import Project
from hms import Hms
from hec.heclib.dss import HecDss
from hec.io import TimeSeriesContainer
from hec.heclib.util import HecTime
PRJ = r"{PRJ}"
LL = {json.dumps(lluvias)}
d = HecDss.open(PRJ + r"\\lluvia_diseno.dss")
t0 = HecTime("01Jan2000", "0000")
for k, v in LL.items():
    sc, tr = k.split("_")
    t = TimeSeriesContainer()
    t.fullName = "//%s/PRECIP-INC/01JAN2000/10MIN/%s/" % (sc, tr.upper())
    v = v + [0.0] * len(v)                   # 24 h de ceros tras la tormenta (la simulación dura 48 h)
    t.values = v
    t.times = [t0.value() + 10 * (i + 1) for i in range(len(v))]
    t.numberValues = len(v)
    t.units = "MM"
    t.type = "PER-CUM"
    d.put(t)
d.done()
p = Project.open(PRJ + r"\\{NOMBRE}.hms")
for r in {json.dumps(corridas)}:
    p.computeRun(r)
p.close()
f = open(PRJ + r"\\hidrogramas.csv", "w")
f.write("corrida,elemento,minuto,caudal_m3s\\n")
for r in {json.dumps(corridas)}:
    d = HecDss.open(PRJ + "\\\\" + r + ".dss")
    for path in d.getCatalogedPathnames():
        parts = path.split("/")
        if parts[3] == "FLOW" and parts[2] in ("Salida", "J09_SAL", "J09_sal", "SALIDA", "J03_SAL", "J03_sal", "J05_SAL", "J05_sal", "J08_SAL", "J08_sal"):
            ts = d.get(path, True)
            for i in range(ts.numberValues):
                f.write("%s,%s,%d,%.4f\\n" % (r, parts[2], ts.times[i] - t0.value(), ts.values[i]))
    d.done()
f.close()
Hms.shutdownEngine()
"""
    (PRJ / "correr_hms.py").write_text(py, encoding="utf-8")
    return corridas

def ejecutar():
    log = PRJ / "consola_hms.txt"
    with open(log, "w", encoding="utf-8", errors="replace") as fh:
        r = subprocess.run(f'cmd /c ""{HMS_DIR / "HEC-HMS.cmd"}" -script "{PRJ / "correr_hms.py"}""', cwd=HMS_DIR,
                           stdout=fh, stderr=subprocess.STDOUT, timeout=1800)
    txt = log.read_text(encoding="utf-8", errors="replace")
    if r.returncode != 0 or "Error executing script" in txt:
        raise RuntimeError(f"HEC-HMS terminó con código {r.returncode}; ver {log}")
    return txt

def leer(corridas):
    filas = []
    for c in corridas:
        raiz = ET.parse(PRJ / "results" / f"RUN_{c}.results").getroot()
        for el in raiz.iter("BasinElement"):
            st = {m.get("type"): m.get("value") for m in el.iter("StatisticMeasure")}
            un = {m.get("type"): m.get("units") for m in el.iter("StatisticMeasure")}
            filas.append({"corrida": c, "elemento": el.get("name"), "tipo": el.get("type"),
                          "area_drenada_km2": float(el.find("DrainageArea").get("area")),
                          "Qpico_m3s": float(st.get("Outflow Maximum", "nan")),
                          "t_pico": st.get("Outflow Maximum Time"),
                          "lamina_salida_mm": float(st.get("Outflow Depth", "nan")),
                          "precip_mm": float(st.get("Precipitation Total", "nan")),
                          "exceso_mm": float(st.get("Excess Total", "nan")),
                          "perdida_mm": float(st.get("Loss Total", "nan")),
                          "unid_Q": un.get("Outflow Maximum"), "unid_lamina": un.get("Outflow Depth")})
    return pd.DataFrame(filas)

# ---------------------------------------------------------------- pasada 1 y 2
corridas = escribir({})
ejecutar()
r1 = leer(corridas)
idx = {}
for t in tra.itertuples():
    q = r1[r1.elemento == t.union_aguas_arriba].Qpico_m3s
    idx[t.tramo] = float(0.5 * q.mean())
print("caudal índice (pasada 2):", {k: round(v, 1) for k, v in idx.items()})
corridas = escribir(idx)
consola = ejecutar()
res = leer(corridas)
res["Tr"] = res.corrida.str.extract(r"Tr(\d+)_").astype(int)
res["modelo"] = res.corrida.str.split("_", n=1).str[1]
res.round(4).to_csv(HI / "hms_resultados.csv", index=False, encoding="utf-8-sig")

# ---------------------------------------------------------------- controles
logs = "".join((PRJ / f"{c}.log").read_text(encoding="utf-8", errors="replace") for c in corridas if (PRJ / f"{c}.log").exists())
avisos = sorted({l.strip() for l in logs.splitlines() if l.startswith(("ERROR", "WARNING")) or "Unknown parameter" in l})
# volumen: exceso SCS analítico por subcuenca frente a HEC-HMS
ctl = []
for c in corridas:
    b = c.split("_", 1)[1]; T = int(c.split("_")[0][2:])
    pre, mapa = b.split("_", 1)
    col = "CN2" if pre == "CN" else SENS[pre][0]
    cc = cn[cn.mapa == mapa].set_index("subcuenca")
    for s in sub.subcuenca:
        P = float(hie[f"{s}_Tr{T}"].sum()); CN = float(cc.loc[s, col]); S = 25400 / CN - 254
        Q = (P - 0.2 * S) ** 2 / (P + 0.8 * S) if P > 0.2 * S else 0.0
        h = res[(res.corrida == c) & (res.elemento == s)].iloc[0]
        ctl.append({"corrida": c, "subcuenca": s, "P_mm": P, "CN": CN, "Q_scs_analitico_mm": Q,
                    "exceso_hms_mm": h.exceso_mm, "lamina_salida_hms_mm": h.lamina_salida_mm})
ctl = pd.DataFrame(ctl)
ctl["dif_rel"] = ctl.exceso_hms_mm / ctl.Q_scs_analitico_mm - 1
ctl.round(4).to_csv(HI / "hms_control_volumen.csv", index=False, encoding="utf-8-sig")
hid = PRJ / "hidrogramas.csv"
if hid.exists():
    shutil.copy(hid, HI / "hms_hidrogramas_salida.csv")
diag = {"hec_hms": "4.14", "n_corridas": len(corridas), "N_MANNING": N_MANNING, "B_COEF": B_COEF, "TALUD": TALUD,
        "caudal_indice_m3s": idx, "max_dif_rel_volumen_scs": float(ctl.dif_rel.abs().max()),
        "avisos_log": avisos[:60], "n_avisos": len(avisos)}
json.dump(diag, open(HI / "hms_diag.json", "w", encoding="utf-8"), indent=2, ensure_ascii=False)
print(json.dumps({k: v for k, v in diag.items() if k != "avisos_log"}, indent=1, ensure_ascii=False))
print("\n".join(avisos[:40]))
sal = res[res.elemento == "Salida"].pivot(index="modelo", columns="Tr", values=["Qpico_m3s", "lamina_salida_mm"])
print(sal.round(1).to_string())
