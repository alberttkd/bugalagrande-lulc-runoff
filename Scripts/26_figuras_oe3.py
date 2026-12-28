# -*- coding: utf-8 -*-
"""26 - Figuras y tablas resumen del OE3 a partir de los resultados de HEC-HMS (script 25).
Salidas: Salidas_v3/hidrologia/{oe3_resumen_salida.csv, oe3_sensibilidad.csv, fig_oe3_hidrogramas.png}
"""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HI = Path(__file__).resolve().parents[1] / "Salidas_v3" / "hidrologia"
r = pd.read_csv(HI / "hms_resultados.csv", encoding="utf-8-sig")
h = pd.read_csv(HI / "hms_hidrogramas_salida.csv").drop_duplicates(["corrida", "elemento", "minuto"])

sal = r[r.elemento == "Salida"].copy()
tab = sal.pivot(index="modelo", columns="Tr", values=["Qpico_m3s", "lamina_salida_mm"])
tab.columns = [f"{a.split('_')[0]}_Tr{b}" for a, b in tab.columns]
tab["vol_Tr100_hm3"] = tab["lamina_Tr100"] * 715.155 / 1000
tab.round(1).to_csv(HI / "oe3_resumen_salida.csv", encoding="utf-8-sig")

# sensibilidad: cambio del pico Tr 100 frente al caso base de cada año
sens = []
for anio in ("1986", "2025"):
    base = tab.loc[f"CN_{anio}"]
    for m, etq in ((f"CN_{'2025' if anio == '1986' else '1986'}", "cobertura (otro año)"),
                   (f"CNpend_{anio}", "CN ajustado por pendiente"), (f"CNprop_{anio}", "grupo hidrológico de la propuesta"),
                   (f"LagNRCS_{anio}", "retardo NRCS en vez de Kirpich")):
        for T in (50, 100):
            sens.append({"base": f"CN_{anio}", "factor": etq, "Tr": T,
                         "dQpico_pct": 100 * (tab.loc[m, f"Qpico_Tr{T}"] / base[f"Qpico_Tr{T}"] - 1),
                         "dlamina_pct": 100 * (tab.loc[m, f"lamina_Tr{T}"] / base[f"lamina_Tr{T}"] - 1)})
sens = pd.DataFrame(sens)
sens.round(2).to_csv(HI / "oe3_sensibilidad.csv", index=False, encoding="utf-8-sig")
print(tab.round(1).to_string()); print(sens[sens.base == "CN_2025"].round(1).to_string(index=False))

AZUL, NARANJA, GRIS, TINTA = "#257de0", "#f47230", "#8a8a8a", "#1f1f1f"
fig, axs = plt.subplots(1, 2, figsize=(15, 5.6), dpi=150, gridspec_kw={"width_ratios": [1.35, 1]})
ax = axs[0]
for mod, col in (("CN_1986", AZUL), ("CN_2025", NARANJA)):
    for T, ls in ((50, "--"), (100, "-")):
        g = h[(h.corrida == f"Tr{T}_{mod}") & (h.elemento == "Salida")]
        ax.plot(g.minuto / 60, g.caudal_m3s, color=col, ls=ls, lw=1.8, label=f"{mod[3:]} · Tr {T}")
ax.set_xlim(8, 30); ax.set_ylim(top=tab.Qpico_Tr100.loc[["CN_1986", "CN_2025"]].max() * 1.12); ax.set_xlabel("Tiempo desde el inicio de la tormenta (h)"); ax.set_ylabel("Caudal directo (m³/s)")
ax.set_title("Hidrograma en la salida (715 km²), cobertura 1986 vs 2025", loc="left", fontsize=10)
ax.grid(alpha=0.3); ax.legend(frameon=False, fontsize=8)
for mod, col, dy in (("CN_1986", AZUL, 0), ("CN_2025", NARANJA, -1)):
    q = tab.loc[mod, "Qpico_Tr100"]
    ax.annotate(f"{q:,.0f}".replace(",", " "), (14.6, q), xytext=(16.2, q + 120 + dy * 330), fontsize=8, color=TINTA,
                arrowprops=dict(arrowstyle="-", color=GRIS, lw=0.6))
ax = axs[1]
s = sens[(sens.base == "CN_2025") & (sens.Tr == 100)].iloc[::-1]
etq = s.factor.str.replace("cobertura (otro año)", "cobertura 1986 en vez de 2025")
ax.barh(range(len(s)), s.dQpico_pct, color=[AZUL if v > 0 else NARANJA for v in s.dQpico_pct], height=0.6)
for i, v in enumerate(s.dQpico_pct):
    ax.text(v + (0.8 if v > 0 else -0.8), i, f"{v:+.1f} %", va="center", ha="left" if v > 0 else "right", fontsize=8, color=TINTA)
ax.axvline(0, color=TINTA, lw=0.8); ax.set_yticks(range(len(s))); ax.set_yticklabels(etq, fontsize=8)
ax.set_xlim(-30, 30); ax.set_xlabel("Cambio del caudal pico Tr 100 frente al caso base 2025 (%)")
ax.set_title("¿Qué pesa más en el caudal pico?", loc="left", fontsize=10); ax.grid(alpha=0.3, axis="x")
fig.suptitle("Bugalagrande · OE3, HEC-HMS 4.14 (SCS-CN, HU SCS, Muskingum-Cunge). Caudal directo sin calibrar",
             x=0.01, ha="left", fontsize=12)
fig.tight_layout(); fig.savefig(HI / "fig_oe3_hidrogramas.png", facecolor="white")
