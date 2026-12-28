"""Recrea F01–F14 con los insumos locales y exporta solo a Manuscritos/figuras."""

import gc
import io
import os
import re
from pathlib import Path
from tempfile import TemporaryDirectory

for variable in ("PROJ_LIB", "PROJ_DATA"):
    os.environ.pop(variable, None)

RAIZ = Path(__file__).resolve().parents[1]
SALIDA = RAIZ / "Manuscritos" / "figuras"
V3 = RAIZ / "Salidas_v3"
OE2 = V3 / "oe2"
HI = V3 / "hidrologia"
OE4 = HI / "oe4"
MODELO = OE2 / "modelado"
VIAS = OE2 / "modelado_vias"
REF = V3 / "validacion" / "independientes"
DEM = RAIZ.parent / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif"
SUBCUENCAS = HI / "subcuencas.tif"
TAB_SUBCUENCAS = HI / "subcuencas.csv"
HIE = HI / "hietogramas_diseno.csv"
ENTORNO_TEMPORAL = TemporaryDirectory(prefix="figuras-bugalagrande-")
os.environ["MPLCONFIGDIR"] = ENTORNO_TEMPORAL.name

import geopandas as gpd
import matplotlib as mpl
import numpy as np
import pandas as pd
import rasterio
from fontTools.ttLib import TTFont
from fontTools.varLib.instancer import instantiateVariableFont
from matplotlib import font_manager, patheffects, ticker
from matplotlib.collections import LineCollection, PatchCollection
from matplotlib.colors import LinearSegmentedColormap, LightSource, Normalize, TwoSlopeNorm, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, PathPatch, Rectangle
from matplotlib.path import Path as MplPath
from rasterio.features import shapes
from scipy.ndimage import distance_transform_edt
from shapely import union_all
from shapely.geometry import shape

mpl.use("Agg")
import matplotlib.pyplot as plt

DPI = 300
ANCHO = 2055
MEDIA = 992
CLASES = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
LULC = {1: "#1b5e20", 2: "#1565c0", 3: "#b08d57", 4: "#9ccc65", 5: "#d81b60", 6: "#fdd835"}
SIN_DATO = "#e9ece9"
TINTA, EJE, REJILLA = "#1b1f1d", "#6b7470", "#e6e9e6"
GANANCIA, PERDIDA, NEUTRO = "#1f6f8b", "#d0673a", "#9aa39e"
VERDE, AZAR, PERSISTE = "#1f5b45", "#b8bfba", "#f3f5f3"
VIOLETA, OCRE, URBANO = "#785b89", "#957044", "#a83460"
CATEGORIAS = {
    1: ("Pérdida de bosque", PERDIDA), 2: ("Recuperación de bosque", GANANCIA),
    3: ("De pastos a cultivo", VIOLETA), 4: ("Expansión urbana", URBANO),
    5: ("Borde de páramo", OCRE), 6: ("Otros cambios", NEUTRO), 9: ("Persistencia", PERSISTE),
}
TRAYECTORIAS = {
    1: ("Estable", PERSISTE), 2: ("Solo 1986–2001", GANANCIA),
    3: ("Solo 2001–2025", PERDIDA), 4: ("Reversión", VIOLETA), 5: ("Dos cambios", VERDE),
}
BANDAS = ["0–1 200", "1 200–1 800", "1 800–2 400", "2 400 o más"]
COTAS = [0, 1200, 1800, 2400]
TONOS_SERIE = (NEUTRO, GANANCIA, VERDE)
LULC_LEYENDA = [Patch(fc=LULC[k], label=n) for k, n in CLASES.items()]
SIN_DATO_LEYENDA = Patch(fc=SIN_DATO, ec=AZAR, lw=0.4, label="Sin dato")


def iniciar_estilo(carpeta):
    fuente = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts" / "bahnschrift.ttf"
    # Matplotlib no selecciona los ejes de una fuente variable según el peso.
    gestor = font_manager.fontManager
    gestor.ttflist[:] = [f for f in gestor.ttflist if f.name != "Bahnschrift"]
    for peso, nombre in [(400, "Regular"), (700, "Bold")]:
        ruta = carpeta / f"Bahnschrift-{nombre}.ttf"
        with TTFont(fuente) as variable:
            estatica = instantiateVariableFont(variable, {"wght": peso, "wdth": 100}, updateFontNames=True)
            # Usa el guion largo de la misma fuente para el signo menos ausente.
            for tabla in estatica["cmap"].tables:
                if tabla.isUnicode() and ord("–") in tabla.cmap:
                    tabla.cmap.setdefault(ord("−"), tabla.cmap[ord("–")])
            estatica.save(ruta)
        gestor.addfont(ruta)
    mpl.rcParams.update({
        "font.family": "Bahnschrift", "font.size": 8.5, "text.color": TINTA,
        "axes.labelcolor": TINTA, "axes.edgecolor": EJE, "axes.linewidth": 0.55,
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.color": EJE, "ytick.color": EJE, "xtick.major.size": 2.4, "ytick.major.size": 2.4,
        "xtick.major.width": 0.55, "ytick.major.width": 0.55, "axes.unicode_minus": True,
        "grid.color": REJILLA, "grid.linewidth": 0.55, "axes.axisbelow": True,
        "legend.fontsize": 8, "legend.frameon": False, "legend.handlelength": 1.25,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "svg.fonttype": "path", "svg.hashsalt": "figuras-editoriales-bugalagrande",
    })


def num(valor, decimales=0):
    if round(float(valor), decimales) == 0:
        valor = 0
    return f"{valor:,.{decimales}f}".translate(str.maketrans({",": " ", ".": ",", "-": "−"}))


def pct(valor, decimales=1, signo=False):
    prefijo = "+" if signo and valor > 0 else ""
    return f"{prefijo}{num(valor, decimales)} %"


def csv(ruta, **opciones):
    return pd.read_csv(ruta, encoding="utf-8-sig", **opciones)


def ruta_lulc(anio):
    return OE2 / "entradas_molusce" / f"lulc_{anio}.tif"


def figura(alto, ancho=ANCHO):
    return plt.figure(figsize=(ancho / DPI, alto / DPI), dpi=DPI)


def panel(ax, letra, texto="", y=1.02):
    ax.text(0, y, letra, transform=ax.transAxes, ha="left", va="bottom", weight="bold")
    if texto:
        ax.annotate(texto, (0, y), xycoords="axes fraction", xytext=(12, 0),
                    textcoords="offset points", ha="left", va="bottom", annotation_clip=False)


def ejes(ax, dx=0, dy=0):
    ax.yaxis.grid(True)
    for axis, decimales in [(ax.xaxis, dx), (ax.yaxis, dy)]:
        axis.set_major_formatter(ticker.FuncFormatter(lambda x, _, d=decimales: num(x, d)))


def leyenda(fig, elementos, ncol, y=0.016, x=0.5, **opciones):
    return fig.legend(handles=elementos, loc="lower center", bbox_to_anchor=(x, y), ncols=ncol,
                      columnspacing=1.2, handletextpad=0.5, borderaxespad=0, **opciones)


def parches(paleta):
    return [Patch(fc=color, ec=AZAR if color == PERSISTE else "none", lw=0.45, label=nombre)
            for nombre, color in paleta.values()]


class Cartografia:
    def __init__(self):
        with rasterio.open(SUBCUENCAS) as src:
            self.crs, self.transforma, self.forma = src.crs, src.transform, src.shape
            self.sub = src.read(1)
        if self.crs.to_epsg() != 32618 or (self.transforma.a, self.transforma.b,
                                            self.transforma.d, self.transforma.e) != (30, 0, 0, -30):
            raise ValueError("La grilla de referencia debe ser EPSG:32618, norte arriba, de 30 m.")
        self.cuenca = self.sub > 0
        self.dem = self.leer(DEM, mascara=True)
        filas, cols = np.where(self.cuenca)
        r0, r1, c0, c1 = filas.min(), filas.max() + 1, cols.min(), cols.max() + 1
        self.recorte = np.s_[r0:r1, c0:c1]
        x0, y1 = self.transforma * (c0, r0)
        x1, y0 = self.transforma * (c1, r1)
        self.extension = (x0, x1, y0, y1)
        self.borde = union_all([shape(g) for g, _ in shapes(self.cuenca.astype("uint8"), self.cuenca,
                                                             transform=self.transforma)])
        self.alturas = self.dem[self.cuenca & np.isfinite(self.dem)]
        # Azimut 315° y altura solar 45°, con un contraste de relieve moderado.
        self.sombra = LightSource(azdeg=315, altdeg=45).hillshade(self.dem, dx=30, dy=30)[self.recorte]

    def leer(self, ruta, mascara=False):
        with rasterio.open(ruta) as src:
            if (src.crs, src.transform, src.shape) != (self.crs, self.transforma, self.forma):
                raise ValueError(f"El ráster no coincide con la grilla de 30 m: {ruta}")
            return src.read(1, masked=True).astype(float).filled(np.nan) if mascara else src.read(1)

    def geometria(self, ax, geometrias, color, grosor, orden, **estilo):
        lineas = []
        for geo in geometrias:
            if geo.geom_type in {"LineString", "LinearRing"}:
                lineas.append(np.asarray(geo.coords))
            elif hasattr(geo, "geoms"):
                self.geometria(ax, geo.geoms, color, grosor, orden, **estilo)
        if lineas:
            ax.add_collection(LineCollection(lineas, colors=color, linewidths=grosor, zorder=orden, **estilo))

    def imagen(self, ax, datos, colores, norma=None, escala=False):
        datos = datos[self.recorte]
        dentro = self.cuenca[self.recorte]
        if norma is None:
            rgba = np.ones((*datos.shape, 4), dtype=np.float32)
            rgba[dentro, :3] = to_rgb(SIN_DATO)
            for codigo, color in colores.items():
                rgba[dentro & (datos == codigo), :3] = to_rgb(color)
            tematico = dentro & np.isin(datos, list(colores))
        else:
            rgba = colores(norma(datos)).astype(np.float32)
            tematico = dentro & np.isfinite(datos)
            rgba[dentro & ~tematico] = (*to_rgb(SIN_DATO), 1)
        # Modula el color temático al 28 % con las luces y sombras del DEM.
        brillo = np.clip(2 * self.sombra - 1, -0.75, 0.75)[tematico, None]
        rgb = rgba[tematico, :3]
        rgba[tematico, :3] = rgb + 0.28 * brillo * np.where(brillo >= 0, 1 - rgb, rgb)
        rgba[~dentro, 3] = 0
        ax.imshow(rgba, extent=self.extension, interpolation="nearest", zorder=1)
        self.geometria(ax, [self.borde.simplify(12).boundary], TINTA, 0.6, 8)
        x0, x1, y0, y1 = self.extension
        ax.set(xlim=(x0 - 480, x1 + 480), ylim=(y0 - 540, y1 + 540))
        ax.set_axis_off()
        if escala:
            ax.annotate("", (0.945, 0.94), (0.945, 0.79), xycoords="axes fraction",
                        arrowprops={"arrowstyle": "-|>", "color": TINTA, "lw": 0.75, "mutation_scale": 8}, zorder=10)
            ax.text(0.945, 0.955, "N", transform=ax.transAxes, ha="center", va="bottom", fontsize=7.5)
            x, y = x0 + 500, y0 + 1900
            ax.plot([x, x + 5000], [y, y], color=TINTA, lw=1.15, zorder=10, solid_capstyle="butt")
            ax.vlines([x, x + 5000], y - 140, y + 140, color=TINTA, lw=0.65, zorder=10)
            ax.annotate("5 km", (x + 2500, y), xytext=(0, 3), textcoords="offset points",
                        ha="center", va="bottom", fontsize=7.5, zorder=10)

    def divisiones(self, ax):
        limites = [shape(g).simplify(17).boundary for g, _ in shapes(self.sub, self.cuenca, transform=self.transforma)]
        self.geometria(ax, [union_all(limites)], "#4e625a", 0.45, 5, alpha=0.75)

    def drenaje(self, ax):
        datos = self.leer(HI / "red_drenaje.tif")[self.recorte]
        rgba = np.zeros((*datos.shape, 4), dtype=np.float32)
        rgba[datos > 0] = (*to_rgb("#176689"), 0.9)
        ax.imshow(rgba, extent=self.extension, interpolation="nearest", zorder=4)


def barra_color(fig, cax, paleta, norma, ticks, etiqueta, decimales=0, extender="neither"):
    barra = fig.colorbar(mpl.cm.ScalarMappable(norm=norma, cmap=paleta), cax=cax,
                         orientation="horizontal", ticks=ticks, extend=extender,
                         format=ticker.FuncFormatter(lambda x, _: num(x, decimales)))
    barra.outline.set_visible(False)
    barra.set_label(etiqueta, labelpad=2)


def figuras_barras_clase(ax, tabla):
    ejes(ax)
    clases = list(CLASES.values())
    x = np.arange(len(clases))
    for offset, (nombre, color) in enumerate(zip(tabla.columns, TONOS_SERIE, strict=True)):
        ax.bar(x + (offset - 1) * 0.24, tabla.loc[clases, nombre], 0.23, color=color, label=nombre)
    ax.set_xticks(x, clases)
    ax.set(ylabel="Área del soporte común (%)", ylim=(0, 82), yticks=[0, 20, 40, 60, 80])
    ax.legend(loc="upper right", ncols=3, borderaxespad=0.1, columnspacing=1.1)


def f01(cart):
    fig = figura(965)
    mapa, hist = fig.subplots(1, 2, gridspec_kw={"left": 0.029, "right": 0.98, "bottom": 0.31, "top": 0.895,
                                                "width_ratios": [1.31, 1], "wspace": 0.26})
    colores_alt = ["#88a4aa", "#d4dfca", "#eee2b8", "#a98c65"]
    paleta = LinearSegmentedColormap.from_list("altitud", [(0, "#749da3"), (0.3, "#ccddbe"),
                                                         (0.58, "#f0e2b7"), (1, "#956842")])
    norma = Normalize(900, 4100)
    cart.imagen(mapa, cart.dem, paleta, norma, escala=True)
    cart.divisiones(mapa)
    cart.drenaje(mapa)
    rutas = VIAS / "vias_osm_principales.gpkg"
    red_vial = gpd.read_file(rutas).to_crs(cart.crs)
    cart.geometria(mapa, red_vial.geometry.intersection(cart.borde), "#874d36", 0.46, 6, alpha=0.88)
    sub = csv(TAB_SUBCUENCAS)
    punto = sub.loc[sub.drena_a.eq("SALIDA")].iloc[0]
    mapa.scatter(punto.x_salida, punto.y_salida, s=22, color=TINTA, edgecolor="white", linewidth=0.7, zorder=10)
    panel(mapa, "a", "Relieve y red hidrográfica")
    barra_color(fig, fig.add_axes([0.11, 0.249, 0.33, 0.023]), paleta, norma,
                [1000, 2000, 3000, 4000], "Altitud (m s. n. m.)")

    for lo, hi, color in zip([900, *COTAS[1:]], [*COTAS[1:], 4100], colores_alt, strict=True):
        hist.axvspan(lo, hi, color=color, alpha=0.2, lw=0)
    bordes = np.arange(900, 4101, 100)
    cuenta, _ = np.histogram(cart.alturas, bins=bordes)
    grupos = np.searchsorted(COTAS[1:], bordes[:-1], side="right")
    dist = np.bincount(np.searchsorted(COTAS[1:], cart.alturas, side="right"), minlength=4)
    hist.bar(bordes[:-1] + 8, 100 * cuenta / cuenta.sum(), width=84, align="edge",
             color=np.array(colores_alt)[grupos], edgecolor="white", linewidth=0.2)
    ejes(hist)
    hist.set(xlabel="Altitud (m s. n. m.)", ylabel="Área por intervalo de 100 m (%)",
             xlim=(900, 4100), xticks=[1000, 1800, 2400, 3200, 4000], ylim=(0, None))
    panel(hist, "b", "Distribución de la altitud")
    leyenda(fig, [Line2D([], [], color="#176689", label="Drenaje"),
                  Line2D([], [], color="#4e625a", lw=0.6, label="Límite de subcuenca"),
                  Line2D([], [], color="#874d36", label="Vías principales OSM"),
                  Line2D([], [], marker="o", ms=4, color=TINTA, ls="", label="Salida")], 4, y=0.082)
    bandas = [f"{b} m" for b in BANDAS[:3]] + ["Desde 2 400 m"]
    leyenda(fig, [Patch(fc=c, label=b) for c, b in zip(colores_alt, bandas, strict=True)], 4)
    return fig, [DEM, SUBCUENCAS, HI / "red_drenaje.tif", TAB_SUBCUENCAS, rutas], [
        f"área delimitada {num(cart.cuenca.sum() * 0.0009, 2)} km²",
        f"altitud {num(cart.alturas.min())}–{num(cart.alturas.max())} m",
        f"{pct(100 * dist[-1] / dist.sum())} del área a partir de 2 400 m"]


def mapas_y_barras(cart, mapas, titulos, tabla):
    fig = figura(1140)
    gs = fig.add_gridspec(2, 3, left=0.075, right=0.977, top=0.925, bottom=0.115,
                          height_ratios=[1.11, 1], hspace=0.32, wspace=0.08)
    for j, (datos, titulo) in enumerate(zip(mapas, titulos, strict=True)):
        ax = fig.add_subplot(gs[0, j])
        cart.imagen(ax, datos, LULC, escala=j == 0)
        panel(ax, "abc"[j], titulo)
    ax = fig.add_subplot(gs[1, :])
    figuras_barras_clase(ax, tabla)
    panel(ax, "d", "Composición por clase")
    leyenda(fig, [*LULC_LEYENDA, SIN_DATO_LEYENDA], 7)
    return fig


def f02(cart):
    anios = ["1986", "2001", "2025"]
    rutas = [ruta_lulc(anio) for anio in anios]
    mapas = [cart.leer(r) for r in rutas]
    archivo = OE2 / "areas_clase.csv"
    tabla = csv(archivo, index_col=0, header=[0, 1])["pct"][anios]
    soporte = mapas[0] > 0
    if not all(np.array_equal(soporte, m > 0) for m in mapas[1:]):
        raise ValueError("Los tres mapas LULC deben tener el mismo soporte.")
    verificar_areas(tabla, mapas, soporte)
    fig = mapas_y_barras(cart, mapas, anios, tabla)
    return fig, [*rutas, archivo], [f"soporte común {num(soporte.sum() * 0.09)} ha",
                                   f"Bosque 1986 {pct(tabla.loc['Bosque', '1986'], 2)}",
                                   f"Bosque 2025 {pct(tabla.loc['Bosque', '2025'], 2)}"]


def verificar_areas(tabla, mapas, soporte):
    calculado = [[100 * (m[soporte] == k).mean() for m in mapas] for k in CLASES]
    if not np.allclose(tabla.loc[list(CLASES.values())], calculado, rtol=0, atol=0.00501):
        raise ValueError("Los porcentajes del CSV difieren de los mapas sobre el soporte común.")


def f03(_cart):
    tendencia = REF / "tendencia_bosque.csv"
    concordancia = REF / "concordancia_bosque.csv"
    bosque = csv(tendencia, dtype={"serie": str}).set_index("serie").pct_bosque
    acuer = csv(concordancia, dtype={"mapa": str})
    fig = figura(1260)
    gs = fig.add_gridspec(2, 1, left=0.305, right=0.965, top=0.93, bottom=0.166,
                          height_ratios=[1, 1.22], hspace=0.55)
    ax = fig.add_subplot(gs[0])
    ax.set_position([0.097, ax.get_position().y0, 0.868, ax.get_position().height])
    series = [
        ("V3", [1986, 2001, 2025], ["1986", "2001", "2025"], VERDE, "o"),
        ("Armonizado", [2025], ["2025arm"], PERDIDA, "s"),
        ("Hansen (umbral 30 %)", [2000, 2024], ["Hansen 2000 (tc≥30 %)", "Hansen 2024 (2000 − pérdida)"], GANANCIA, "^"),
        ("WorldCover", [2021], ["WorldCover 2021"], VIOLETA, "D"),
        ("MapBiomas", [1986, 2001, 2023], [f"MapBiomas {a}" for a in (1986, 2001, 2023)], OCRE, "v"),
    ]
    for nombre, fecha, claves, color, marcador in series:
        ax.plot(fecha, bosque.loc[claves], "-", color=color, marker=marcador, markersize=4, lw=1.1, label=nombre)
    ejes(ax)
    ax.xaxis.set_major_formatter(ticker.StrMethodFormatter("{x:.0f}"))
    ax.set(xlim=(1984, 2027), ylim=(30, 80), xticks=[1986, 1990, 2000, 2010, 2020, 2025],
           yticks=[30, 40, 50, 60, 70, 80], ylabel="Bosque (%)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.405), ncols=5, columnspacing=1.05)
    panel(ax, "a", "Bosque según la fuente y el año")

    ax = fig.add_subplot(gs[1])
    ejes(ax)
    comparaciones = [
        ("MapBiomas 1986", "1986", "1986 · MapBiomas 1986"),
        ("Hansen 2000 (tc≥30 %)", "2001", "2001 · Hansen 2000"),
        ("MapBiomas 2001", "2001", "2001 · MapBiomas 2001"),
        ("WorldCover 2021", "2025", "2025 · WorldCover 2021"),
        ("MapBiomas 2023", "2025", "2025 · MapBiomas 2023"),
        ("Hansen 2024 (2000 − pérdida)", "2025", "2025 · Hansen 2024"),
    ]
    for posicion, (referencia, mapa, _) in enumerate(comparaciones):
        filas = acuer[acuer.referencia.eq(referencia)].set_index("mapa")
        mapas = [mapa, "2025arm"] if "2025arm" in filas.index else [mapa]
        for i, clave in enumerate(mapas):
            y = posicion + (i - 0.5) * 0.40 if len(mapas) == 2 else posicion
            valor = 100 * filas.loc[clave, "concordancia_global"]
            ax.barh(y, valor, height=0.28, color=VERDE if i == 0 else PERDIDA)
            ax.text(valor + 1.2, y, num(valor, 1), fontsize=7.6, va="center")
    ax.set_yticks(range(len(comparaciones)), [v[2] for v in comparaciones])
    ax.set(xlim=(0, 100), xlabel="Concordancia global bosque / no bosque (%)")
    ax.invert_yaxis()
    panel(ax, "b", "Concordancia por par de mapas", y=1.045)
    leyenda(fig, [Patch(fc=VERDE, label="V3"), Patch(fc=PERDIDA, label="2025 armonizado")], 2)
    return fig, [tendencia, concordancia], [
        f"Bosque 2025 v3 {pct(bosque.loc['2025'], 2)} y armonizado {pct(bosque.loc['2025arm'], 2)}",
        f"MapBiomas {pct(bosque.loc['MapBiomas 1986'], 2)} en 1986 y {pct(bosque.loc['MapBiomas 2023'], 2)} en 2023",
        f"concordancia v3 2025–WorldCover 2021 {pct(100 * acuer.loc[acuer.mapa.eq('2025') & acuer.referencia.eq('WorldCover 2021'), 'concordancia_global'].item(), 2)}"]


def f04(cart):
    rutas = [OE2 / archivo for archivo in ["categorias_cambio_1986_2001.tif", "categorias_cambio_2001_2025.tif",
                                          "trayectorias_1986_2001_2025.tif"]]
    titulos = ["1986–2001", "2001–2025", "Trayectorias 1986–2025"]
    fig = figura(850)
    axs = fig.subplots(1, 3, gridspec_kw={"left": 0.032, "right": 0.978, "top": 0.91, "bottom": 0.34,
                                         "wspace": 0.1})
    mapas = [cart.leer(p) for p in rutas]
    for i, (ax, mapa, titulo, paleta) in enumerate(zip(axs, mapas, titulos,
                                                      [CATEGORIAS, CATEGORIAS, TRAYECTORIAS], strict=True)):
        cart.imagen(ax, mapa, {k: v[1] for k, v in paleta.items()}, escala=i == 0)
        panel(ax, "abc"[i], titulo)
    fig.text(0.063, 0.261, "a–b  Categorías de cambio", weight="bold", fontsize=8)
    leyenda(fig, [*parches(CATEGORIAS), SIN_DATO_LEYENDA], 4, y=0.106)
    fig.text(0.063, 0.036, "c  Trayectorias", weight="bold", fontsize=8)
    leyenda(fig, parches(TRAYECTORIAS), 5, y=0.015, x=0.579)
    return fig, rutas, [
        f"recuperación de bosque 1986–2001 {num((mapas[0] == 2).sum() * 0.09, 2)} ha",
        f"recuperación de bosque 2001–2025 {num((mapas[1] == 2).sum() * 0.09, 2)} ha",
        f"estable en las tres fechas {pct(100 * (mapas[2] == 1).sum() / (mapas[2] > 0).sum(), 2)}"]


def cinta(ax, x0, x1, y0, y1, altura, color, alpha):
    d = (x1 - x0) * 0.51
    puntos = [(x0, y0), (x0 + d, y0), (x1 - d, y1), (x1, y1), (x1, y1 + altura),
              (x1 - d, y1 + altura), (x0 + d, y0 + altura), (x0, y0 + altura), (x0, y0)]
    codigos = [MplPath.MOVETO, *([MplPath.CURVE4] * 3), MplPath.LINETO,
               *([MplPath.CURVE4] * 3), MplPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MplPath(puntos, codigos), fc=color, alpha=alpha, lw=0))


def f05(_cart):
    archivos = [OE2 / "matriz_1986_2001_ha.csv", OE2 / "matriz_2001_2025_ha.csv"]
    clases = list(CLASES.values())
    tablas = [csv(r, index_col=0).loc[clases, clases] for r in archivos]
    matrices = [t.to_numpy() for t in tablas]
    if not np.allclose(matrices[0].sum(axis=0), matrices[1].sum(axis=1), rtol=0, atol=0.02):
        raise ValueError("Los marginales de 2001 deben coincidir entre las dos matrices.")
    total = matrices[0].sum()
    fig = figura(1110)
    ax = fig.add_axes([0.02, 0.135, 0.96, 0.73], xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    orden = [0, 2, 1, 4, 5, 3]
    escalado = 0.86 / total
    x = [0.19, 0.57, 0.95]
    ancho = 0.014
    margenes = [matrices[0].sum(axis=1), matrices[0].sum(axis=0), matrices[1].sum(axis=0)]
    bases = np.zeros((3, len(clases)))
    for j, (xx, areas) in enumerate(zip(x, margenes, strict=True)):
        tope = 0.98
        for i in orden:
            altura = areas[i] * escalado
            bases[j, i] = tope - altura
            ax.add_patch(Rectangle((xx - ancho / 2, tope - altura), ancho, altura,
                                   fc=LULC[i + 1], ec="none", zorder=5))
            tope -= altura + 0.023
        ax.text(xx, 1.035, ["1986", "2001", "2025"][j], ha="center", va="bottom", weight="bold")
    for j, matriz in enumerate(matrices):
        inicio, final = bases[j].copy(), bases[j + 1].copy()
        segmentos = []
        for i in reversed(orden):
            for k in reversed(orden):
                altura = matriz[i, k] * escalado
                if altura > 0:
                    segmentos.append((i, k, inicio[i], final[k], altura))
                    inicio[i] += altura
                    final[k] += altura
        for i, k, y0, y1, altura in sorted(segmentos, key=lambda s: (s[0] != s[1], -s[4])):
            cinta(ax, x[j] + ancho / 2, x[j + 1] - ancho / 2, y0, y1, altura,
                  LULC[i + 1], 0.24 if i == k else 0.56)
    etiquetas = bases[0] + margenes[0] * escalado / 2
    etiqueta_previa = 1.06
    for i in orden:
        y = min(etiquetas[i], etiqueta_previa - 0.075)
        ax.plot([0.128, 0.149, x[0] - ancho / 2], [y, y, etiquetas[i]], color=EJE, lw=0.42)
        ax.text(0.118, y, clases[i], ha="right", va="center")
        etiqueta_previa = y
    panel(ax, "a", y=1.035)
    fig.text(0.53, 0.088, "Ancho de las cintas proporcional al área (ha)", ha="center")
    leyenda(fig, LULC_LEYENDA, 6)
    return fig, archivos, [f"área por fecha {num(total)} ha",
                           f"Pastos → Bosque 2001–2025 {num(tablas[1].loc['Pastos', 'Bosque'], 2)} ha",
                           f"Bosque → Pastos 1986–2001 {num(tablas[0].loc['Bosque', 'Pastos'], 2)} ha"]


def f06(_cart):
    archivos = [OE2 / f"{n}.csv" for n in ("componentes_clase", "intensidad_intervalo", "intensidad_categoria")]
    comp, inter, cat = [csv(p) for p in archivos]
    inter = inter[inter.serie.eq("v3")]
    cat = cat[cat.serie.eq("v3")]
    clases = list(CLASES.values())
    yy = np.arange(len(clases))
    fig = figura(1680)
    top = fig.add_gridspec(1, 2, left=0.137, right=0.973, bottom=0.655, top=0.885, wspace=0.18)
    for i, intervalo in enumerate(inter.itertuples(index=False)):
        ax = fig.add_subplot(top[i])
        datos = comp[comp.par.eq(intervalo.intervalo.replace("–", "→"))].set_index("clase").loc[clases]
        ejes(ax)
        ax.barh(yy, -datos.perdida_ha / 1000, color=PERDIDA, height=0.66)
        ax.barh(yy, datos.ganancia_ha / 1000, color=GANANCIA, height=0.66)
        ax.axvline(0, color=EJE, lw=0.55)
        ax.set_yticks(yy, clases if i == 0 else [""] * len(clases))
        ax.set(xlim=(-13, 13), xticks=[-12, -6, 0, 6, 12], xlabel="Área (miles de ha)")
        ax.invert_yaxis()
        ax.text(0.5, 1.015, f"{intervalo.intervalo} · {intervalo[2]} años", transform=ax.transAxes,
                va="bottom", ha="center")
        if i == 0:
            panel(ax, "a", "Ganancia y pérdida acumuladas", y=1.15)

    ax = fig.add_axes([0.115, 0.126, 0.295, 0.386])
    ejes(ax, dy=1)
    ax.bar([0, 1], inter.S_intensidad_anual_pct, width=0.51, color=VERDE)
    uniforme = inter.U_uniforme_pct.iloc[0]
    ax.axhline(uniforme, color=TINTA, ls="--", lw=0.9)
    ax.text(0.97, uniforme + 0.055, f"Uniforme {pct(uniforme, 3)}", ha="right", va="bottom",
            transform=ax.get_yaxis_transform(), fontsize=7.6)
    for i, v in enumerate(inter.S_intensidad_anual_pct):
        ax.text(i, v + 0.035, num(v, 3), ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks([0, 1], [f"{v.intervalo}\n{v[2]} años" for v in inter.itertuples(index=False)])
    ax.set(ylabel="Área de cambio anual (%)", ylim=(0, 1.45), xlim=(-0.46, 1.46), yticks=[0, 0.4, 0.8, 1.2])
    panel(ax, "b", "Intensidad por intervalo", y=1.06)

    derecha = fig.add_gridspec(2, 1, left=0.575, right=0.963, bottom=0.126, top=0.512, hspace=0.27)
    maximo = float(cat[["G_intensidad_ganancia_pct", "L_intensidad_perdida_pct"]].max().max())
    limite = float(np.ceil(maximo))
    for i, intervalo in enumerate(inter.intervalo):
        ax = fig.add_subplot(derecha[i])
        datos = cat[cat.intervalo.eq(intervalo)].set_index("clase").loc[clases]
        ejes(ax)
        ax.barh(yy - 0.18, datos.G_intensidad_ganancia_pct, color=GANANCIA, height=0.34)
        ax.barh(yy + 0.18, datos.L_intensidad_perdida_pct, color=PERDIDA, height=0.34)
        ax.axvline(datos.S_pct.iloc[0], color=TINTA, ls="--", lw=0.8)
        ax.set_yticks(yy, clases, fontsize=7.8)
        ax.set(xlim=(0, limite), xticks=np.arange(0, limite + 1))
        ax.invert_yaxis()
        ax.text(0.99, 1.015, intervalo, transform=ax.transAxes, ha="right", va="bottom", fontsize=8)
        if i == 0:
            panel(ax, "c", "Intensidad por categoría", y=1.13)
            ax.tick_params(axis="x", labelbottom=False)
        else:
            ax.set_xlabel("Área de la clase por año (%)")
    leyenda(fig, [Patch(fc=GANANCIA, label="Ganancia"), Patch(fc=PERDIDA, label="Pérdida"),
                  Line2D([], [], color=TINTA, ls="--", lw=0.85, label="Referencia de intensidad en b y c")], 3)
    return fig, archivos, [
        f"intensidad 1986–2001 ({inter.iloc[0]['años']} años) {pct(inter.S_intensidad_anual_pct.iloc[0], 3)} anual",
        f"2001–2025 ({inter.iloc[1]['años']} años) {pct(inter.S_intensidad_anual_pct.iloc[1], 3)} anual",
        f"referencia uniforme {pct(uniforme, 3)} anual"]


def f07(_cart):
    archivo = OE2 / "cambio_por_altitud.csv"
    datos = csv(archivo)
    columnas = datos.columns[4:10]
    periodos = ["1986→2001", "2001→2025", "1986→2025"]
    fig = figura(790)
    axs = fig.subplots(1, 3, sharex=True, gridspec_kw={"left": 0.155, "right": 0.975, "bottom": 0.33,
                                                      "top": 0.86, "wspace": 0.15})
    for i, (ax, periodo) in enumerate(zip(axs, periodos, strict=True)):
        d = datos[datos.par.eq(periodo)]
        acumulado = np.zeros(len(d))
        y = np.arange(len(d))
        for k, col in enumerate(columnas, start=1):
            ax.barh(y, d[col], left=acumulado, color=CATEGORIAS[k][1], height=0.6)
            acumulado += d[col].to_numpy()
        for yy, total in zip(y, d["Cambia (total)"], strict=True):
            ax.text(total + 1.8, yy, num(total, 1), ha="left", va="center", fontsize=7.7)
        ejes(ax)
        ax.set_yticks(y, BANDAS if i == 0 else [""] * len(d))
        ax.set(xlim=(0, 92), xticks=[0, 20, 40, 60, 80])
        ax.invert_yaxis()
        panel(ax, "abc"[i], periodo.replace("→", "–"))
    axs[0].set_ylabel("Banda de altitud (m)")
    fig.text(0.55, 0.178, "Área de la banda que cambió (%)", ha="center")
    leyenda(fig, parches({k: CATEGORIAS[k] for k in range(1, 7)}), 3)
    baja = datos[datos.franja_m.eq("0–1200")].set_index("par")
    return fig, [archivo], [f"0–1 200 m, cambió {pct(baja.loc[p, 'Cambia (total)'], 2)} en {p.replace('→', '–')}"
                            for p in periodos]


def f08(cart):
    tabla, tabla_vias = MODELO / "validacion_vs_azar.csv", VIAS / "validacion_vs_azar.csv"
    metricas = csv(tabla).set_index("simulacion")
    mejores_lr = metricas.loc[metricas.index.str.startswith("LR_")]
    mejor = mejores_lr.FoM_modelo_pct.idxmax()
    mapa_base, mapa_obs = ruta_lulc("2001"), ruta_lulc("2025")
    archivo_sim, archivo_pot = MODELO / f"sim_val_{mejor}.tif", MODELO / "potencial_val_LR_41.tif"
    inicio, observado, simulado = [cart.leer(p) for p in (mapa_base, mapa_obs, archivo_sim)]
    soporte = inicio > 0
    simulado = np.where(soporte & (simulado == 0), inicio, simulado)
    cambio_obs, cambio_sim = (inicio != observado) & soporte, (inicio != simulado) & soporte
    acierto = cambio_obs & cambio_sim & (observado == simulado)
    validacion = np.select([acierto, cambio_obs & cambio_sim, cambio_obs, cambio_sim, soporte], [1, 2, 3, 4, 5])
    fom = 100 * acierto.sum() / (cambio_obs | cambio_sim).sum()
    if not np.isclose(fom, metricas.loc[mejor, "FoM_modelo_pct"], rtol=0, atol=0.00051):
        raise ValueError("La figura de mérito del mapa no coincide con la tabla de validación.")
    mapa_leyenda = {1: ("Acierto", GANANCIA), 2: ("Error de clase", VIOLETA),
                    3: ("Omisión", PERDIDA), 4: ("Falsa alarma", OCRE), 5: ("Persistencia correcta", PERSISTE)}
    pot = cart.leer(archivo_pot, mascara=True)
    elegible = soporte & (inicio == 4)
    pot[~elegible] = np.nan
    persistencia = metricas.correcto_persistencia_pct.iloc[0]
    fig = figura(1530)
    gs = fig.add_gridspec(2, 2, left=0.07, right=0.975, top=0.945, bottom=0.13,
                          height_ratios=[1.21, 1], hspace=0.50, wspace=0.15)
    a = fig.add_subplot(gs[0, 0])
    cart.imagen(a, validacion, {k: v[1] for k, v in mapa_leyenda.items()}, escala=True)
    cuota = {"estandar": "estándar", "ajustada": "ajustada", "oraculo": "oráculo"}
    panel(a, "a", f"Validación · LR {cuota[mejor.split('_')[1]]}")
    a.legend(handles=[*parches(mapa_leyenda), SIN_DATO_LEYENDA], loc="upper left", bbox_to_anchor=(-0.03, -0.02),
             ncols=2, columnspacing=0.85, borderaxespad=0)

    b = fig.add_subplot(gs[0, 1])
    paleta = LinearSegmentedColormap.from_list("potencial", ["#f0f8e6", "#83b9a2", "#164e55"])
    norma = Normalize(0, 100)
    cart.imagen(b, pot, paleta, norma)
    panel(b, "b", "Potencial LR · De pastos a bosque")
    pos = b.get_position()
    barra_color(fig, fig.add_axes([pos.x0 + pos.width * 0.1, pos.y0 - 0.056, pos.width * 0.79, 0.013]),
                paleta, norma, [0, 25, 50, 75, 100], "Potencial en pastos de 2001 (0–100)")

    ax = fig.add_subplot(gs[1, :])
    orden = [f"{m}_{c}" for m in ("ANN", "LR") for c in cuota]
    metricas = metricas.loc[orden]
    x = np.arange(len(orden)) + np.array([0, 0, 0, 0.45, 0.45, 0.45])
    fuentes = [tabla, mapa_base, mapa_obs, archivo_sim, archivo_pot]
    tablas = [(metricas, "")]
    if tabla_vias.is_file():
        tablas.append((csv(tabla_vias).set_index("simulacion").reindex(orden), "////"))
        fuentes.append(tabla_vias)
    ancho = 0.74 / (2 * len(tablas))
    for i, (datos, trama) in enumerate(tablas):
        xp = x + ancho * (2 * i - len(tablas) + 0.5)
        fm, fa = datos.FoM_modelo_pct, datos.FoM_azar_media_pct
        ax.bar(xp, fm, ancho, fc=VERDE, hatch=trama, ec=TINTA if trama else "none", lw=0.35)
        ax.bar(xp + ancho, fa, ancho, fc=AZAR, hatch=trama, ec=EJE if trama else "none", lw=0.35)
        ok = fa.notna()
        ax.errorbar(xp[ok] + ancho, fa[ok], yerr=[fa[ok] - datos.FoM_azar_min_pct[ok],
                    datos.FoM_azar_max_pct[ok] - fa[ok]], fmt="none", ecolor=EJE, lw=0.75, capsize=1.6)
    ejes(ax)
    ax.set_xticks(x, [f"{m}\n{cuota[c]}" for m, c in [s.split("_") for s in orden]])
    ax.set(ylabel="Figura de mérito (%)", ylim=(0, 1.26 * max(t.FoM_modelo_pct.max() for t, _ in tablas)))
    ax.text(0.99, 0.93, f"Persistencia · FoM 0 % · {pct(persistencia)} correcto", transform=ax.transAxes,
            ha="right", va="top")
    panel(ax, "c", "Figura de mérito por modelo y cuota")
    handles = [Patch(fc=VERDE, label="MOLUSCE"), Patch(fc=AZAR, label="Azar (media y rango de 30 réplicas)")]
    if len(tablas) > 1:
        handles.append(Patch(fc="white", ec=EJE, hatch="////", label="Con vías"))
    leyenda(fig, handles, len(handles))
    return fig, fuentes, [f"LR {cuota[mejor.split('_')[1]]} FoM {pct(fom, 2)}",
                           f"azar para esa cuota {pct(metricas.loc[mejor, 'FoM_azar_media_pct'], 2)}",
                           f"persistencia {pct(persistencia)} correcto, FoM 0 %"]


def f09(cart):
    rutas = [ruta_lulc("2025"), MODELO / "sim_proy_LR_2040.tif", V3 / "markov" / "sim_2040_A.tif"]
    archivo = MODELO / "areas_2040_comparacion.csv"
    obs, lr, markov = [cart.leer(p) for p in rutas]
    soporte = obs > 0
    lr = np.where(soporte & (lr == 0), obs, lr)
    mapas = [obs, np.where(soporte, lr, 0), np.where(soporte, markov, 0)]
    titulos = ["2025 observado", "2040 MOLUSCE LR", "2040 CA-Markov A"]
    tabla = csv(archivo, index_col=0)
    tabla.columns = titulos
    verificar_areas(tabla, mapas, soporte)
    fig = mapas_y_barras(cart, mapas, titulos, tabla)
    return fig, [*rutas, archivo], [f"Bosque {t}: {pct(tabla.loc['Bosque', t], 2)}" for t in titulos]


def lluvia_cuenca(sub, hietogramas):
    area = sub.set_index("subcuenca").area_km2
    lamina = hietogramas[[f"{nombre}_Tr100" for nombre in area.index]].to_numpy()
    return np.average(lamina, weights=area, axis=1)


def f10(cart):
    hidro = HI / "hms_hidrogramas_salida.csv"
    sub, hecto, caudal = csv(TAB_SUBCUENCAS), csv(HIE), csv(hidro)
    lluvia = lluvia_cuenca(sub, hecto)
    tiempo = np.r_[0, hecto.fin_intervalo_min.to_numpy()] / 60
    fig = figura(1380)
    gs = fig.add_gridspec(2, 2, left=0.119, right=0.975, top=0.925, bottom=0.13,
                          height_ratios=[1, 1.06], hspace=0.57, wspace=0.3)
    ax = fig.add_subplot(gs[0, 0])
    ax.set_position([0.033, ax.get_position().y0, 0.455, ax.get_position().height])
    sub_col = ["#bdcfbd", "#d8e2c9", "#b3c9ce", "#d6caab", "#dcccbe", "#cadbd6",
               "#a9c7ba", "#cad3df", "#e2d9be"]
    cart.imagen(ax, cart.sub, dict(zip(sub.id, sub_col, strict=True)), escala=True)
    cart.divisiones(ax)
    for s in sub.itertuples(index=False):
        distancia = distance_transform_edt(np.pad(cart.sub == s.id, 1))[1:-1, 1:-1]
        fila, col = np.unravel_index(distancia.argmax(), cart.forma)
        xx, yy = cart.transforma * (col + 0.5, fila + 0.5)
        dx, dy = {1: (0, 500), 2: (0, -1550), 6: (-500, 1000)}.get(s.id, (0, 0))
        ax.text(xx + dx, yy + dy, s.subcuenca, ha="center", va="center", fontsize=7.6, zorder=9,
                path_effects=[patheffects.withStroke(linewidth=1.6, foreground="white")])
    panel(ax, "a", "Subcuencas HEC-HMS")

    ax = fig.add_subplot(gs[0, 1])
    ejes(ax)
    ax.stairs(lluvia, tiempo, color=GANANCIA, fill=True, lw=0.7)
    ax.text(0.97, 0.92, f"Total en 24 h\n{num(lluvia.sum(), 1)} mm", transform=ax.transAxes, ha="right", va="top")
    ax.set(xlabel="Tiempo (h)", ylabel="Lluvia (mm / 10 min)", xlim=(0, 24), xticks=[0, 6, 12, 18, 24], ylim=(0, None))
    panel(ax, "b", "Hietograma de diseño · Tr 100")

    ax = fig.add_subplot(gs[1, :])
    caudal = caudal[caudal.elemento.eq("Salida")].drop_duplicates(["corrida", "minuto"])
    picos = {}
    xmax = 0
    ejes(ax)
    for tr, estilo in [(50, "--"), (100, "-")]:
        for anio, color in [(1986, PERDIDA), (2025, GANANCIA)]:
            serie = caudal[caudal.corrida.eq(f"Tr{tr}_CN_{anio}")].sort_values("minuto")
            picos[tr, anio] = serie.caudal_m3s.max()
            if serie.empty:
                raise ValueError(f"Falta la serie de salida Tr {tr}, {anio}.")
            xmax = max(xmax, serie.minuto.max() / 60)
            ax.plot(serie.minuto / 60, serie.caudal_m3s, color=color, ls=estilo, lw=1.25)
    ax.set(xlabel="Tiempo (h)", ylabel="Caudal directo (m³/s)", xlim=(0, xmax), ylim=(0, 1.07 * max(picos.values())))
    panel(ax, "c", "Hidrogramas en la salida")
    leyenda(fig, [Line2D([], [], color=PERDIDA, lw=1.2, label="1986"), Line2D([], [], color=GANANCIA, lw=1.2, label="2025"),
                  Line2D([], [], color=TINTA, lw=1.2, ls="--", label="Tr 50"),
                  Line2D([], [], color=TINTA, lw=1.2, label="Tr 100")], 4)
    return fig, [SUBCUENCAS, TAB_SUBCUENCAS, HIE, hidro], [
        f"{len(sub)} subcuencas",
        f"lluvia Tr 100 media ponderada por área {num(lluvia.sum(), 1)} mm en 24 h",
        f"pico Tr 100 {num(picos[100, 1986])} m³/s en 1986 y {num(picos[100, 2025])} m³/s en 2025"]


def f11(cart):
    cn0, cn1, areas = HI / "cn_1986.tif", HI / "cn_2025.tif", OE4 / "criticas_2025.tif"
    sens, informe = HI / "oe3_sensibilidad.csv", OE4 / "informe_oe4.md"
    delta = cart.leer(cn1, mascara=True) - cart.leer(cn0, mascara=True)
    criticas = cart.leer(areas)
    tabla = csv(sens).query("Tr == 100").pivot(index="factor", columns="base", values="dQpico_pct")
    fig = figura(1485)
    gs = fig.add_gridspec(2, 2, left=0.042, right=0.972, top=0.945, bottom=0.13,
                          height_ratios=[1, 0.89], hspace=0.52, wspace=0.16)
    ax = fig.add_subplot(gs[0, 0])
    cmap = LinearSegmentedColormap.from_list("delta-cn", [GANANCIA, "#f4f4f1", PERDIDA])
    norma = TwoSlopeNorm(vmin=-20, vcenter=0, vmax=20)
    cart.imagen(ax, delta, cmap, norma, escala=True)
    panel(ax, "a", "Cambio del número de curva")
    pos = ax.get_position()
    barra_color(fig, fig.add_axes([pos.x0 + pos.width * 0.11, pos.y0 - 0.05, pos.width * 0.78, 0.013]),
                cmap, norma, [-20, -10, 0, 10, 20], "CN 2025 − CN 1986", extender="both")

    ax = fig.add_subplot(gs[0, 1])
    paleta = {0: ("Fuera de las categorías", PERSISTE), 1: ("Alta en 2025", OCRE),
              2: ("Aumento > 5 mm", PERDIDA), 3: ("Alta y en aumento", URBANO),
              4: ("Disminución > 5 mm", GANANCIA)}
    cart.imagen(ax, criticas, {k: v[1] for k, v in paleta.items()})
    panel(ax, "b", "Áreas críticas de escorrentía · 2025")
    ax.legend(handles=parches(paleta), loc="upper center", bbox_to_anchor=(0.5, -0.022), ncols=2,
              columnspacing=0.9, borderaxespad=0)

    ax = fig.add_subplot(gs[1, :])
    pos = ax.get_position()
    ax.set_position([0.331, pos.y0, pos.x1 - 0.331, pos.height])
    factores = [
        ("CN ajustado por pendiente", "Ajuste por pendiente"),
        ("grupo hidrológico de la propuesta", "Grupos hidrológicos\n(regla de la propuesta)"),
        ("retardo NRCS en vez de Kirpich", "Tiempos de respuesta\n(NRCS frente a Kirpich)"),
        ("cobertura (otro año)", "Cobertura 1986–2025"),
    ]
    ejes(ax)
    for i, (factor, _) in enumerate(factores):
        v86, v25 = tabla.loc[factor, ["CN_1986", "CN_2025"]]
        if i < 3:
            ax.barh(i - 0.15, v86, height=0.26, fc=NEUTRO)
            ax.barh(i + 0.15, v25, height=0.26, fc="white", ec=EJE, lw=0.55, hatch="////")
        else:
            ax.barh(i, v86, height=0.36, fc=VERDE)
            ax.annotate(pct(v86, 2), (v86, i), xytext=(-4, 0), textcoords="offset points", ha="right", va="center")
    ax.axvline(0, color=TINTA, lw=0.8)
    ax.set_yticks(range(len(factores)), [x[1] for x in factores])
    ax.set(xlabel="Cambio del caudal pico Tr 100 frente a su base (%)", xlim=(-25, 25), xticks=[-20, -10, 0, 10, 20])
    ax.invert_yaxis()
    panel(ax, "c", "Sensibilidad del caudal pico", y=1.025)
    leyenda(fig, [Patch(fc=NEUTRO, label="Base 1986"), Patch(fc="white", ec=EJE, lw=0.55, hatch="////", label="Base 2025"),
                  Patch(fc=VERDE, label="Cambio de cobertura")], 3)
    return fig, [cn0, cn1, areas, sens, informe], [
        f"ΔCN medio {num(np.nanmean(delta[cart.cuenca]), 2)}",
        f"área con escorrentía alta y en aumento {pct(100 * (criticas == 3).sum() / cart.cuenca.sum())}",
        f"Δ del pico por cobertura {pct(tabla.loc['cobertura (otro año)', 'CN_1986'], 2)}"]


def f12(_cart):
    archivo = OE4 / "escorrentia_mapbiomas.csv"
    informe = OE4 / "informe_oe4.md"
    datos = csv(archivo, dtype={"anio": str}).set_index(["fuente", "anio"]).dV_vs_1986_pct
    seccion = informe.read_text(encoding="utf-8-sig").split("## 8.", 1)[1]
    filas = [linea.split("|")[1:-1] for linea in seccion.splitlines() if linea.startswith("|")]
    columnas = [fila[-1].strip() for fila in filas if len(fila) == 3 and "%" in fila[-1]]
    valores_informe = [float(re.search(r"[+−-]?\d+,\d+", v).group().replace("−", "-").replace(",", "."))
                       for v in columnas]
    v3, arm, mb = (datos.loc[clave] for clave in [("mapa propio", "2025"), ("mapa propio", "2025arm"),
                                                  ("MapBiomas", "2023")])
    valores = [v3, arm, mb, valores_informe[3]]
    if [round(v, 1) for v in valores] != valores_informe:
        raise ValueError("El contraste de volúmenes del CSV discrepa del informe OE4, §8.")
    fuentes = ["V3\n1986–2025", "Armonizado\n1986–2025", "MapBiomas\n1986–2023", "Hansen (pérdida)\n2001–2024"]
    fig = figura(730, MEDIA)
    ax = fig.add_axes([0.398, 0.21, 0.574, 0.69])
    ejes(ax)
    ax.axvline(0, color=EJE, lw=0.75)
    y = np.arange(len(valores))
    for i, v in enumerate(valores):
        color = PERDIDA if v > 0 else GANANCIA
        ax.scatter(v, i, s=24, c=color, zorder=4)
        ax.annotate(pct(v, signo=True) + (" aprox." if i == 3 else ""), (v, i),
                    xytext=((-5 if i in (1, 3) else 0), 7), textcoords="offset points",
                    ha="center", va="bottom", fontsize=8)
    ax.set_yticks(y, fuentes)
    ax.set(xlabel="Δ de volumen Tr 100 (%)", xlim=(-2.95, 2.0), xticks=[-2, -1, 0, 1, 2], ylim=(3.43, -0.5))
    panel(ax, "a", y=1.025)
    return fig, [archivo, informe], [f"v3 {pct(v3)} y armonizado {pct(arm)}", f"MapBiomas {pct(mb)}",
                                     f"Hansen ≈ {pct(valores[3], signo=True)}"]


def escorrentia(lluvia, cn):
    s = 25400 / cn - 254
    return np.maximum(lluvia - 0.2 * s, 0) ** 2 / (lluvia + 0.8 * s)


def f13(_cart):
    cn = HI / "cn_cuenca.csv"
    medias = csv(cn, dtype={"mapa": str}).set_index("mapa").CN_cuenca
    p100 = lluvia_cuenca(csv(TAB_SUBCUENCAS), csv(HIE)).sum()
    fig = figura(1180)
    ax = fig.add_axes([0.109, 0.225, 0.86, 0.69])
    ejes(ax)
    lluvia = np.linspace(0, 300, 601)
    valores = [(55, "CN 55", OCRE, "-"), (70, "CN 70", NEUTRO, "-"), (85, "CN 85", VIOLETA, "-"),
               (medias.loc["1986"], f"1986 · CN {num(medias.loc['1986'], 2)}", PERDIDA, "--"),
               (medias.loc["2025"], f"2025 · CN {num(medias.loc['2025'], 2)}", GANANCIA, "-.")]
    for v, nombre, color, estilo in valores:
        ax.plot(lluvia, escorrentia(lluvia, v), label=nombre, color=color, ls=estilo, lw=1.25)
    ax.axvline(p100, ls=(0, (1.5, 2)), color=TINTA, lw=1)
    ax.text(p100 + 4, 223, f"Tr 100\n{num(p100, 1)} mm", ha="left", va="top")
    ax.set(xlim=(0, 300), xticks=np.arange(0, 301, 50), ylim=(0, 260), yticks=np.arange(0, 241, 40),
           xlabel="Lluvia P (mm)", ylabel="Escorrentía directa Q (mm)")
    panel(ax, "a", "Respuesta del método SCS-CN")
    ax.legend(loc="upper left", bbox_to_anchor=(0, 0.95), title="Número de curva", borderaxespad=0.45)
    fig.text(0.535, 0.09, "Q = (P − 0,2 S)² / (P + 0,8 S) si P > 0,2 S  ·  Q = 0 en los demás casos",
             ha="center")
    fig.text(0.535, 0.052, "S = 25 400 / CN − 254     ·     Abstracción inicial Ia = 0,2 S", ha="center")
    return fig, [cn, TAB_SUBCUENCAS, HIE], [f"CN medio 1986 {num(medias.loc['1986'], 2)}",
                                            f"CN medio 2025 {num(medias.loc['2025'], 2)}",
                                            f"lluvia Tr 100 ponderada por área {num(p100, 1)} mm"]


def f14(_cart):
    inicial = np.array([[1, 1, 1, 4, 4, 4], [1, 1, 1, 4, 4, 4], [1, 1, 1, 4, 4, 6],
                        [1, 1, 4, 4, 6, 6], [1, 1, 4, 6, 6, 6], [1, 4, 4, 6, 6, 6]])
    final = inicial.copy()
    final[[0, 2, 4], [2, 1, 0]] = [4, 6, 4]
    final[[0, 1, 3, 4, 5], [3, 3, 2, 2, 1]] = 1
    bosque0, bosque1 = inicial == 1, final == 1
    marcadores = {"P": (bosque0 & bosque1, "Persistencia", "white"),
                  "+": (~bosque0 & bosque1, "Ganancia", "white"),
                  "−": (bosque0 & ~bosque1, "Pérdida", TINTA)}
    p, g, l = [int(m.sum()) for m, _, _ in marcadores.values()]
    neto, intercambio = g - l, 2 * min(g, l)
    fig = figura(1270)
    fig.text(0.057, 0.949, "a", weight="bold")
    fig.text(0.083, 0.949, "Cambios de Bosque entre dos fechas", ha="left")
    for i, (mapa, titulo) in enumerate([(inicial, "Fecha inicial"), (final, "Fecha final")]):
        ax = fig.add_axes(([0.137, 0.575][i], 0.465, 0.28, 0.42), xlim=(0, 6), ylim=(6, 0), aspect="equal")
        ax.set_axis_off()
        ax.text(0.5, 1.035, titulo, transform=ax.transAxes, ha="center", va="bottom")
        celdas, colores = [], []
        for (f, c), k in np.ndenumerate(mapa):
            celdas.append(Rectangle((c, f), 1, 1))
            colores.append(LULC[k])
        ax.add_collection(PatchCollection(celdas, fc=colores, ec="white", lw=0.78))
        if i == 1:
            for signo, (mascara, _, color) in marcadores.items():
                for f, c in zip(*np.where(mascara)):
                    ax.text(c + 0.5, f + 0.5, signo, color=color, ha="center", va="center", weight="bold")
    fig.add_artist(mpl.patches.FancyArrowPatch((0.447, 0.671), (0.547, 0.671), transform=fig.transFigure,
                                               arrowstyle="-|>", color=EJE, lw=1, mutation_scale=10))
    leyenda(fig, [Patch(fc=LULC[k], label=CLASES[k]) for k in (1, 4, 6)], 3, y=0.417)

    ax = fig.add_axes([0.057, 0.065, 0.899, 0.24])
    ax.set_axis_off()
    panel(ax, "b", "Balance de Bosque (celdas)", y=1.11)
    ax.plot([0, 1], [1.01, 1.01], color=REJILLA, lw=0.7, transform=ax.transAxes, clip_on=False)
    for offset, (nombre, explicacion, total, color) in enumerate([
        ("Persistencia", "P   Siguen siendo Bosque", p, VERDE),
        ("Ganancia", "+   Pasan a Bosque", g, GANANCIA),
        ("Pérdida", "−   Dejan de ser Bosque", l, PERDIDA),
        ("Cambio neto", f"Ganancia − pérdida = {g} − {l}", neto, VERDE),
        ("Intercambio (swap)", f"2 × mínimo de ganancia y pérdida = 2 × {min(g, l)}", intercambio, VERDE),
    ]):
        y = 0.88 - offset * 0.206
        ax.text(0, y, nombre, weight="bold", va="center", transform=ax.transAxes)
        ax.text(0.25, y, explicacion, va="center", transform=ax.transAxes)
        ax.text(0.99, y, f"{total:+d}" if nombre == "Cambio neto" else str(total),
                ha="right", va="center", color=color, weight="bold", transform=ax.transAxes)
    return fig, [], [f"{p} celdas persisten", f"ganancia {g} y pérdida {l} celdas", f"neto +{neto}, intercambio {intercambio} celdas"]


def exportar(fig, nombre):
    png = SALIDA / f"{nombre}.png"
    fig.savefig(png, dpi=DPI)
    memoria = io.BytesIO()
    fig.savefig(memoria, format="svg", dpi=DPI, metadata={"Date": None})
    svg = png.with_suffix(".svg")
    if memoria.tell() <= 3_000_000:
        svg.write_bytes(memoria.getbuffer())
    elif svg.exists():
        svg.unlink()
    plt.close(fig)
    print(f"{png.name} · SVG {num(memoria.tell())} bytes", flush=True)


def main():
    SALIDA.mkdir(parents=True, exist_ok=True)
    iniciar_estilo(Path(ENTORNO_TEMPORAL.name))
    cart = Cartografia()
    tareas = [
        ("F01_area_estudio", f01), ("F02_mapas_lulc", f02), ("F03_concordancia", f03),
        ("F04_mapas_cambio", f04), ("F05_flujos", f05), ("F06_componentes_intensidad", f06),
        ("F07_cambio_altitud", f07), ("F08_molusce_validacion", f08), ("F09_escenarios_2040", f09),
        ("F10_hidrologia", f10), ("F11_oe4_sensibilidad", f11), ("F12_dv_fuentes", f12),
        ("F13_scs_cn_concepto", f13), ("F14_componentes_concepto", f14),
    ]
    notas = [
        "# Figuras editoriales",
        "",
        "Rutas relativas a la raíz del proyecto. Los mapas usan WGS 84 / UTM zona 18N (EPSG:32618), píxeles de 30 m, "
        "el contorno de `Salidas_v3/hidrologia/subcuencas.tif` y relieve sombreado de "
        "`../DEM_Copernicus_GLO30/DEM_GLO30_32618_grilla_stack.tif` (azimut 315°, elevación solar 45°, mezcla 28 %). "
        "La cuenca hidrológica completa y el soporte común de cobertura tienen extensiones distintas.",
        "",
    ]
    for nombre, crear in tareas:
        fig, archivos, cifras = crear(cart)
        exportar(fig, nombre)
        insumos = ", ".join(f"`{Path(os.path.relpath(p, RAIZ)).as_posix()}`" for p in archivos)
        if not insumos:
            insumos = "ejemplo didáctico de 36 celdas definido en `Scripts/34_figuras_editoriales.py`"
        notas.append(f"- **{nombre}.png** — {insumos}. Cifras — {' · '.join(cifras)}.")

    notas.extend([
        "", "## Precisiones para los pies", "",
        "- F03. Hansen usa el umbral del 30 % de cobertura arbórea. Los años de referencia y los soportes por par "
        "varían. La concordancia global mide acuerdo entre mapas.",
        "- F05. Cada conjunto de cintas representa una transición entre dos fechas. Las matrices no identifican "
        "las trayectorias individuales en las tres fechas.",
        "- F06. Las áreas acumuladas y las intensidades anuales se muestran con sus respectivas unidades. En c, "
        "la línea discontinua indica la intensidad del intervalo S. Ganancia y pérdida se refieren al área final "
        "e inicial de cada clase, respectivamente.",
        "- F08. El mapa toma la cuota LR con mayor FoM, la oráculo. Las celdas del potencial corresponden a pastos "
        "de 2001. El azar conserva las cantidades de transición de cada simulación.",
        "- F09. Los dos escenarios 2040 se restringen al soporte de 2025 para reproducir los porcentajes del CSV.",
        "- F10 y F13. La lluvia de cuenca se calcula ponderando los bloques de 10 min de cada subcuenca por su área. "
        "En F10 los hidrogramas conservan los caudales simulados con cada hietograma local de HEC-HMS.",
        "- F11. La categoría de escorrentía alta se define con Q/P ≥ 0,58 (cuartil superior original). El "
        "contraste con la regla de grupos hidrológicos de la propuesta reduce el pico 18,56 % con base 1986 "
        "y 19,89 % con base 2025. El efecto de la cobertura se calcula de 1986 a 2025.",
        "- F12. El volumen se estima con SCS-CN distribuido. El punto de Hansen es aproximado y supone que "
        "los píxeles con pérdida pasan a pastos.",
        "", "## Datos no disponibles", "",
        "- F11. Las salidas de HEC-HMS consultadas contienen una sola variante de grupos hidrológicos, la de la "
        "propuesta. La figura incluye sus dos corridas de referencia y omite la rama positiva.",
    ])
    if not (VIAS / "validacion_vs_azar.csv").is_file():
        notas.append("- F08. Falta `Salidas_v3/oe2/modelado_vias/validacion_vs_azar.csv`. El panel c muestra ANN y LR de la serie base.")
    (SALIDA / "LEEME_figuras.md").write_text("\n".join(notas) + "\n", encoding="utf-8")


if __name__ == "__main__":
    try:
        main()
    finally:
        plt.close("all")
        gc.collect()
        # Libera los archivos de fuente que FreeType mantiene abiertos en Windows.
        font_manager._get_font.cache_clear()
        ENTORNO_TEMPORAL.cleanup()
