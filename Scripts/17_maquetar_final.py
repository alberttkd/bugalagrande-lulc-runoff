# -*- coding: utf-8 -*-
"""17 - Maquetación de diseño de los renders 8K (PIL, resolución nativa del render).

Entrada:  Salidas_v2/blender/avanzado/8K/<P>_<tipo>_<estilo>_<vista>.png (+ .json de anclas/escala)
Salida:   Salidas_v2/blender/avanzado/final/  (PNG 8K maquetados + lámina multitemporal)
Uso: python 17_maquetar_final.py [carpeta_renders] [carpeta_salida]
"""
from pathlib import Path
import json, csv, sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageFilter

RAIZ = Path(__file__).resolve().parents[1]
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else RAIZ / "Salidas_v2" / "blender" / "avanzado" / "8K"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else RAIZ / "Salidas_v2" / "blender" / "avanzado" / "final"
OUT.mkdir(parents=True, exist_ok=True)
FILTRO = sys.argv[3] if len(sys.argv) > 3 else ""          # p. ej. "P2040": maqueta solo esos renders y su lámina
FONTS = Path("C:/Windows/Fonts")
def fuente(nombres, t):
    for n in nombres:
        if (FONTS / n).exists():
            return ImageFont.truetype(str(FONTS / n), t)
    return ImageFont.load_default()
SERIF_B = ["cambriab.ttf", "constanb.ttf"]; SERIF_I = ["cambriai.ttf", "constani.ttf"]
SANS = ["bahnschrift.ttf", "segoeui.ttf", "calibri.ttf"]; SANS_L = ["segoeuil.ttf", "calibril.ttf", "bahnschrift.ttf"]

CREMA, ORO, TINTA = (244, 239, 230), (217, 164, 65), (24, 28, 34)
SUB = {"P1986": "1984–1988 · Landsat 5 TM", "P2001": "1999–2003 · Landsat 5 TM + 7 ETM+",
       "P2025": "2024–2026 · Landsat 8/9 OLI"}
NOM = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
COL = {1: "#1b5e20", 2: "#1565c0", 3: "#b08d57", 4: "#9ccc65", 5: "#d81b60", 6: "#fdd835"}
VISTA_TXT = {"hero": "Vista oblicua desde el noroeste", "cenital": "Vista cenital · norte arriba",
             "valle": "Desde el páramo hacia el valle del río Cauca", "sur": "Vista oblicua desde el sur"}
CRED = ("Relieve: Copernicus DEM GLO-30 (© DLR e.V. 2010-2014 y © Airbus Defence and Space GmbH 2014-2018, "
        "provisto bajo COPERNICUS por la Unión Europea y ESA) · Imágenes: USGS Landsat Collection 2 Nivel 2, "
        "composite medoid · EPSG:32618 · Exageración vertical ×1,6 · Render: Blender Cycles")
ESC2040 = {"A": "Tendencia 2001–2025", "B": "Tendencia 1986–2001", "C": "Tendencia 1986–2025",
           "D": "2001–2025 con radiometría armonizada"}
ETQ = {"cota_max": "Cota máxima de la cuenca", "salida": "Salida de la cuenca", "valle_cauca": "Valle del río Cauca"}


def hexrgb(h):
    h = h.lstrip("#"); return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def degradado(w, h, arriba, abajo, alto_frac, invertido=False):
    """Capa RGBA con degradado vertical de color 'arriba' (alpha) a transparente."""
    a = np.zeros((h, w, 4), dtype=np.uint8)
    n = int(h * alto_frac)
    t = np.linspace(1, 0, n) ** 1.6
    a[..., :3] = arriba
    if invertido:
        a[h - n:, :, 3] = (t[::-1] * abajo)[:, None]
    else:
        a[:n, :, 3] = (t * abajo)[:, None]
    return Image.fromarray(a, "RGBA")


def texto_sombra(d, xy, s, f, fill, sombra=(0, 0, 0, 140), off=None, **kw):
    off = off or max(2, f.size // 22)
    d.text((xy[0] + off, xy[1] + off), s, font=f, fill=sombra, **kw)
    d.text(xy, s, font=f, fill=fill, **kw)


def norte(d, cx, cy, r, col=CREMA):
    d.polygon([(cx, cy - r), (cx - r * 0.42, cy + r * 0.55), (cx, cy + r * 0.25)], fill=col)
    d.polygon([(cx, cy - r), (cx + r * 0.42, cy + r * 0.55), (cx, cy + r * 0.25)], fill=ORO)
    f = fuente(SANS, int(r * 0.7)); d.text((cx, cy - r * 1.15), "N", font=f, fill=col, anchor="mb")


def escala(d, x, y, m_por_px, U, col=CREMA):
    km = 10; L = km * 1000 / m_por_px; h = U * 0.28
    for i in range(4):
        d.rectangle([x + i * L / 4, y, x + (i + 1) * L / 4, y + h], fill=col if i % 2 == 0 else (0, 0, 0, 0),
                    outline=col, width=max(2, int(U * 0.03)))
    f = fuente(SANS, int(U * 0.42))
    for v, xx in [(0, x), (5, x + L / 2), (10, x + L)]:
        d.text((xx, y - U * 0.15), f"{v}", font=f, fill=col, anchor="mb")
    d.text((x + L + U * 0.35, y + h / 2), "km", font=f, fill=col, anchor="lm")


def etiquetas(d, anclas, U, W, H, zona_titulo=None, lateral=False):
    """Etiquetas con línea guía. Evita: el bloque del título, los bordes y el solape entre etiquetas."""
    f1 = fuente(SANS, int(U * 0.95)); f2 = fuente(SANS_L, int(U * 0.75))
    MX = U * 3.2
    zona_titulo = zona_titulo or (0, 0, U * 38, U * 9.8)
    puestos = []
    def solapa(a, b):
        return not (a[2] < b[0] or b[2] < a[0] or a[3] < b[1] or b[3] < a[1])
    items = [(k, v) for k, v in anclas.items() if v.get("visible")
             and 0.02 * W < v["x"] < 0.98 * W and 0.08 * H < v["y"] < 0.92 * H]
    for k, v in sorted(items, key=lambda kv: kv[1]["y"]):
        x, y = v["x"], v["y"]
        t1 = ETQ.get(k, k); t2 = f"{v['z_m']:,} m s. n. m.".replace(",", " ")
        con_cota = k != "valle_cauca"
        w = max(d.textlength(t1, font=f1), d.textlength(t2, font=f2) if con_cota else 0)
        h1, h2 = U * 1.15, (U * 1.0 if con_cota else 0)
        if lateral and x + U * 5 + w < W - MX:                   # etiqueta a la derecha, guía horizontal
            lx = x + U * 4.5
            d.line([(x, y), (lx, y)], fill=CREMA + (230,), width=max(3, int(U * 0.06)))
            r = U * 0.22
            d.ellipse([x - r, y - r, x + r, y + r], fill=ORO + (255,), outline=CREMA + (255,), width=max(2, int(U * 0.05)))
            texto_sombra(d, (lx + U * 0.4, y - U * 0.05), t1, f1, CREMA + (255,), anchor="ls")
            if con_cota:
                texto_sombra(d, (lx + U * 0.4, y + U * 0.2), t2, f2, CREMA + (235,), anchor="lt")
            puestos.append((x, y - h1, lx + w + U, y + h2 + U * 0.3))
            continue
        tx = min(max(x, MX + w / 2), W - MX - w / 2)            # centro del texto dentro de márgenes
        for sentido in (-1, 1):                                  # primero arriba, luego abajo
            for paso in range(6):
                largo = U * (3.6 + 2.6 * paso)
                ly = y + sentido * largo
                if sentido < 0:
                    caja = (tx - w / 2 - U * 0.3, ly - U * 0.25 - h1 - h2, tx + w / 2 + U * 0.3, ly)
                else:
                    caja = (tx - w / 2 - U * 0.3, ly + U * 0.15, tx + w / 2 + U * 0.3, ly + U * 0.4 + h1 + h2)
                dentro = caja[1] > U * 1.0 and caja[3] < H - U * 2.6
                if dentro and not solapa(caja, zona_titulo) and not any(solapa(caja, p) for p in puestos):
                    break
            else:
                continue
            break
        puestos.append(caja)
        d.line([(x, y), (x, ly)], fill=CREMA + (230,), width=max(3, int(U * 0.06)))
        if abs(tx - x) > 1:                                      # quiebre horizontal si el texto se desplazó
            d.line([(x, ly), (tx, ly)], fill=CREMA + (230,), width=max(3, int(U * 0.06)))
        r = U * 0.22
        d.ellipse([x - r, y - r, x + r, y + r], fill=ORO + (255,), outline=CREMA + (255,), width=max(2, int(U * 0.05)))
        if sentido < 0:
            texto_sombra(d, (tx, ly - U * 0.15 - h2), t1, f1, CREMA + (255,), anchor="mb")
            if con_cota:
                texto_sombra(d, (tx, ly - U * 0.15), t2, f2, CREMA + (235,), anchor="mb")
        else:
            texto_sombra(d, (tx, ly + U * 0.15), t1, f1, CREMA + (255,), anchor="mt")
            if con_cota:
                texto_sombra(d, (tx, ly + U * 0.4 + h1), t2, f2, CREMA + (235,), anchor="mt")


def leyenda_clases(d, x, y, U, oscuro=True, caja=False, titulo="COBERTURA Y USO DEL SUELO · SVM v3 (preliminar)"):
    col_t = CREMA if oscuro else TINTA
    if caja:                                                     # placa translúcida para leer sobre el yeso
        d.rounded_rectangle([x - U * 0.9, y - U * 0.8, x + U * 15.2, y + U * 8.0], radius=U * 0.4,
                            fill=TINTA + (175,), outline=ORO + (120,), width=max(2, int(U * 0.03)))
    f = fuente(SANS, int(U * 0.55)); ft = fuente(SANS, int(U * 0.45))
    d.text((x, y), titulo, font=ft, fill=ORO)
    yy = y + U * 0.9
    for i in range(1, 7):
        d.rounded_rectangle([x, yy, x + U * 0.9, yy + U * 0.6], radius=U * 0.12, fill=hexrgb(COL[i]))
        d.text((x + U * 1.3, yy + U * 0.3), NOM[i], font=f, fill=col_t, anchor="lm"); yy += U * 0.9
    d.rounded_rectangle([x, yy, x + U * 0.9, yy + U * 0.6], radius=U * 0.12, fill=(189, 189, 189))
    d.text((x + U * 1.3, yy + U * 0.3), "Sin dato (nubes)", font=f, fill=col_t, anchor="lm")


def maquetar_paisaje(png):
    info = json.load(open(png.with_suffix(".json")))
    im = Image.open(png).convert("RGBA"); W, H = im.size; U = H / 54.0
    im = Image.alpha_composite(im, degradado(W, H, TINTA, 215, 0.30))
    im = Image.alpha_composite(im, degradado(W, H, TINTA, 200, 0.22, invertido=True))
    d = ImageDraw.Draw(im, "RGBA")
    x0, y0 = U * 3.2, U * 2.6
    d.rectangle([x0, y0, x0 + U * 4.5, y0 + U * 0.16], fill=ORO)
    texto_sombra(d, (x0, y0 + U * 0.8), "Subcuenca del río Bugalagrande", fuente(SERIF_B, int(U * 2.6)), CREMA)
    sub = f"Valle del Cauca, Colombia  ·  {info['periodo']} · {SUB[info['periodo']]}"
    texto_sombra(d, (x0, y0 + U * 4.1), sub, fuente(SANS_L, int(U * 1.0)), CREMA + (235,))
    tema = "Color natural Landsat" if info["tipo"] == "real" else "Cobertura y uso del suelo"
    texto_sombra(d, (x0, y0 + U * 5.6), f"{tema}  ·  {VISTA_TXT[info['vista']]}", fuente(SERIF_I, int(U * 0.95)), ORO)
    etiquetas(d, info["anclas_px"], U, W, H)
    if info["vista"] == "cenital":
        norte(d, W - U * 4, U * 4.6, U * 1.6)
        escala(d, U * 3.2, H - U * 4.6, info["m_por_px"], U)
    if info["tipo"] == "clas":
        leyenda_clases(d, U * 4.1, H - U * 14.2, U, caja=True)
    d.line([(U * 3.2, H - U * 2.0), (W - U * 3.2, H - U * 2.0)], fill=CREMA + (90,), width=max(2, int(U * 0.03)))
    d.text((W - U * 3.2, H - U * 1.5), CRED, font=fuente(SANS_L, int(U * 0.42)), fill=CREMA + (200,), anchor="ra")
    d.text((U * 3.2, H - U * 1.5), "Límite de la subcuenca en dorado · relieve circundante modelado en yeso",
           font=fuente(SANS_L, int(U * 0.42)), fill=CREMA + (200,), anchor="la")
    out = OUT / (png.stem + "_final.png"); im.convert("RGB").save(out, optimize=True); print("ok", out.name)


def fondo_oscuro(W, H, cx=0.55, cy=0.5):
    yy, xx = np.mgrid[0:H, 0:W]
    r = np.sqrt(((xx - W * cx) / W) ** 2 + ((yy - H * cy) / H) ** 2)
    c0, c1 = np.array([52, 60, 70]), np.array([14, 17, 21])
    t = np.clip(r / 0.75, 0, 1)[..., None] ** 1.3
    bg = (c0 * (1 - t) + c1 * t)
    bg += np.random.default_rng(42).normal(0, 1.6, bg.shape)          # grano fino tipo papel
    return Image.fromarray(np.clip(bg, 0, 255).astype(np.uint8), "RGB").convert("RGBA")


def posar(bg, fg, U):
    """Compone el modelo (RGBA con sombra) sobre el fondo, con sombra de contacto suave extra."""
    W, H = fg.size
    a = fg.split()[3].filter(ImageFilter.GaussianBlur(U * 0.8))
    sh = Image.new("RGBA", (W, H), (0, 0, 0, 0)); sh.putalpha(a.point(lambda v: int(v * 0.35)))
    bg = Image.alpha_composite(bg, sh.transform((W, H), Image.AFFINE, (1, 0, -U * 0.4, 0, 1, -U * 0.6)))
    return Image.alpha_composite(bg, fg)


def maquetar_diorama(png):
    info = json.load(open(png.with_suffix(".json")))
    fg = Image.open(png).convert("RGBA"); W, H = fg.size; U = H / 54.0
    im = posar(fondo_oscuro(W, H), fg, U)
    d = ImageDraw.Draw(im, "RGBA")
    x0, y0 = U * 3.2, (H - U * (17.6 if info["tipo"] == "clas" else 16.5) if info["vista"] == "cenital" else U * 3.0)   # en cenital el título va abajo
    d.rectangle([x0, y0, x0 + U * 4.5, y0 + U * 0.16], fill=ORO)
    d.text((x0, y0 + U * 0.8), "Bugalagrande", font=fuente(SERIF_B, int(U * 3.4)), fill=CREMA)
    d.text((x0, y0 + U * 5.0), "Subcuenca del río Bugalagrande · Valle del Cauca, Colombia",
           font=fuente(SANS_L, int(U * 1.0)), fill=CREMA + (230,))
    sim = info["periodo"].startswith("P2040")
    if sim:
        e = info["periodo"][-1]
        d.text((x0, y0 + U * 6.6), f"Simulación Markov 2040 · escenario {e} (exploratorio)",
               font=fuente(SERIF_I, int(U * 0.95)), fill=ORO)
        d.text((x0, y0 + U * 8.1), f"{ESC2040[e]} · {VISTA_TXT[info['vista']]}",
               font=fuente(SANS_L, int(U * 0.8)), fill=CREMA + (200,))
    elif info["tipo"] == "clas":
        d.text((x0, y0 + U * 6.6), f"Cobertura y uso del suelo {info['periodo'][1:]} · SVM v3 (preliminar)",
               font=fuente(SERIF_I, int(U * 0.95)), fill=ORO)
        d.text((x0, y0 + U * 8.1), f"{SUB[info['periodo']]} · {VISTA_TXT[info['vista']]}",
               font=fuente(SANS_L, int(U * 0.8)), fill=CREMA + (200,))
    else:
        d.text((x0, y0 + U * 6.6), f"{info['periodo']} · {SUB[info['periodo']]} · {VISTA_TXT[info['vista']]}",
               font=fuente(SERIF_I, int(U * 0.95)), fill=ORO)
    if info["vista"] == "cenital":
        norte(d, W - U * 4, U * 4.6, U * 1.6); escala(d, U * 3.2, H - U * 4.6, info["m_por_px"], U)
    else:
        etiquetas(d, info["anclas_px"], U, W, H, zona_titulo=(0, 0, U * 44, U * 11.2), lateral=True)
    if info["tipo"] == "clas":                                   # zonas vacías del encuadre de cada vista
        tit = "SIMULACIÓN 2040 · ESCENARIO EXPLORATORIO" if sim else "COBERTURA Y USO DEL SUELO · SVM v3 (preliminar)"
        if info["vista"] == "cenital":
            leyenda_clases(d, U * 3.2, U * 3.6, U * 1.4, titulo=tit)
        else:
            leyenda_clases(d, W - U * 24.0, H * 0.38, U * 1.4, titulo=tit)
    d.line([(U * 3.2, H - U * 2.0), (W - U * 3.2, H - U * 2.0)], fill=CREMA + (70,), width=max(2, int(U * 0.03)))
    d.text((W - U * 3.2, H - U * 1.5), CRED, font=fuente(SANS_L, int(U * 0.42)), fill=CREMA + (180,), anchor="ra")
    out = OUT / (png.stem + "_final.png"); im.convert("RGB").save(out, optimize=True); print("ok", out.name)


def lamina_multitemporal(estilo="contexto"):
    pngs = [SRC / f"{p}_clas_{estilo}_cenital.png" for p in SUB]
    if not all(p.exists() for p in pngs):
        return
    areas = {}
    with open(RAIZ / "Salidas_v3" / "calidad" / "areas_por_periodo.csv", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            if row.get("variante", "topo") != "topo":      # mapa final v3 = variante espectral+topo
                continue
            areas.setdefault(row["periodo"], {})[row["clase"]] = float(row["porcentaje"])
    if estilo == "diorama":                                     # recorte a la caja común del modelo + sombra
        ims = [Image.open(p).convert("RGBA") for p in pngs]
        w0, h0 = ims[0].size
        cajas = [im.split()[3].point(lambda v: 255 if v > 10 else 0).getbbox() for im in ims]
        m = int(h0 * 0.02)
        bx0 = max(0, min(c[0] for c in cajas) - m); by0 = max(0, min(c[1] for c in cajas) - m)
        bx1 = min(w0, max(c[2] for c in cajas) + m); by1 = min(h0, max(c[3] for c in cajas) + m)
        crops = [im.crop((bx0, by0, bx1, by1)) for im in ims]; cw, ch = bx1 - bx0, by1 - by0
        pw = 2400
    else:
        ims = [Image.open(p).convert("RGB") for p in pngs]
        w0, h0 = ims[0].size
        cw, ch = int(w0 * 0.70), int(h0 * 0.86)                 # recorte central
        crops = [im.crop(((w0 - cw) // 2, (h0 - ch) // 2, (w0 + cw) // 2, (h0 + ch) // 2)) for im in ims]
        pw = 2480
    ph = int(ch * pw / cw)
    crops = [c.resize((pw, ph), Image.LANCZOS) for c in crops]
    W = 7680; gap = (W - 3 * pw) // 4; U = 4320 / 54.0
    H = int(U * 8.5 + ph + U * 9.6)
    if estilo == "diorama":
        im = fondo_oscuro(W, H, cx=0.5, cy=0.45)
        for i, c in enumerate(crops):
            capa = Image.new("RGBA", (W, H), (0, 0, 0, 0)); capa.paste(c, (gap + i * (pw + gap), int(U * 8.5)))
            im = posar(im, capa, U * 0.45)
        crops = [None] * 3
    else:
        im = Image.new("RGB", (W, H), TINTA)
    d = ImageDraw.Draw(im, "RGBA")
    d.rectangle([gap, U * 2.4, gap + U * 4.5, U * 2.56], fill=ORO)
    d.text((gap, U * 3.0), "Bugalagrande · cobertura y uso del suelo 1986 – 2001 – 2025", font=fuente(SERIF_B, int(U * 2.2)), fill=CREMA)
    d.text((gap, U * 6.0), "Clasificación SVM v3 (espectral + topografía) sobre relieve Copernicus GLO-30 · resultados preliminares, "
           "exactitud pendiente de muestra de validación independiente", font=fuente(SANS_L, int(U * 0.85)), fill=CREMA + (220,))
    y = int(U * 8.5)
    nomcsv = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
    for i, (p, c) in enumerate(zip(SUB, crops)):
        x = gap + i * (pw + gap)
        if c is not None:
            im.paste(c, (x, y))
        d.text((x, y + ph + U * 0.8), p.replace("P", ""), font=fuente(SERIF_B, int(U * 1.8)), fill=CREMA)
        d.text((x + U * 5.2, y + ph + U * 1.45), SUB[p], font=fuente(SANS_L, int(U * 0.75)), fill=ORO)
        bx, by, bw, bh = x, y + ph + U * 3.6, pw, U * 1.0
        acc = 0.0; a = areas.get(p, {})
        for k in range(1, 7):
            v = a.get(nomcsv[k], a.get(nomcsv[k].replace("á", "a"), 0.0))
            d.rectangle([bx + acc / 100 * bw, by, bx + (acc + v) / 100 * bw, by + bh], fill=hexrgb(COL[k]))
            if v >= 4:
                d.text((bx + (acc + v / 2) / 100 * bw, by + bh / 2), f"{v:.0f} %", font=fuente(SANS, int(U * 0.5)),
                       fill=(255, 255, 255) if k in (1, 2, 5) else TINTA, anchor="mm")
            acc += v
    lx = gap; ly = y + ph + U * 6.2
    f = fuente(SANS, int(U * 0.6))
    for k in range(1, 7):
        d.rounded_rectangle([lx, ly, lx + U * 0.9, ly + U * 0.6], radius=U * 0.12, fill=hexrgb(COL[k]))
        d.text((lx + U * 1.3, ly + U * 0.3), NOM[k], font=f, fill=CREMA, anchor="lm"); lx += U * 6
    d.text((W - gap, ly + U * 0.3), "% del área válida de la cuenca por periodo (Salidas_v3/calidad/areas_por_periodo.csv)",
           font=fuente(SANS_L, int(U * 0.5)), fill=CREMA + (200,), anchor="rm")
    d.text((W - gap, H - U * 1.2), CRED, font=fuente(SANS_L, int(U * 0.42)), fill=CREMA + (170,), anchor="rm")
    nombre = "lamina_multitemporal_clasificacion" + ("_diorama" if estilo == "diorama" else "") + "_final.png"
    im.convert("RGB").save(OUT / nombre, optimize=True); print("ok", nombre)


def lamina_2040():
    """Cuatro escenarios 2040 (diorama cenital) en fila, con barras de % por clase del mapa simulado."""
    pngs = [SRC / f"P2040{e}_clas_diorama_cenital.png" for e in "ABCD"]
    if not all(p.exists() for p in pngs):
        return
    areas = {}
    with open(RAIZ / "Salidas_v3" / "markov" / "areas_mapas_2040.csv", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            areas.setdefault(row["escenario"], {})[row["clase"]] = float(row["porcentaje_mapa"])
    ims = [Image.open(p).convert("RGBA") for p in pngs]
    w0, h0 = ims[0].size
    cajas = [im.split()[3].point(lambda v: 255 if v > 10 else 0).getbbox() for im in ims]
    m = int(h0 * 0.02)
    bx0 = max(0, min(c[0] for c in cajas) - m); by0 = max(0, min(c[1] for c in cajas) - m)
    bx1 = min(w0, max(c[2] for c in cajas) + m); by1 = min(h0, max(c[3] for c in cajas) + m)
    cw, ch = bx1 - bx0, by1 - by0
    W = 7680; U = 4320 / 54.0; pw = 1800; gap = (W - 4 * pw) // 5; ph = int(ch * pw / cw)
    crops = [im.crop((bx0, by0, bx1, by1)).resize((pw, ph), Image.LANCZOS) for im in ims]
    y = int(U * 8.5); H = int(y + ph + U * 10.6)
    im = fondo_oscuro(W, H, cx=0.5, cy=0.45)
    for i, c in enumerate(crops):
        capa = Image.new("RGBA", (W, H), (0, 0, 0, 0)); capa.paste(c, (gap + i * (pw + gap), y))
        im = posar(im, capa, U * 0.4)
    d = ImageDraw.Draw(im, "RGBA")
    d.rectangle([gap, U * 2.4, gap + U * 4.5, U * 2.56], fill=ORO)
    d.text((gap, U * 3.0), "Bugalagrande · escenarios de cobertura y uso del suelo a 2040",
           font=fuente(SERIF_B, int(U * 2.2)), fill=CREMA)
    d.text((gap, U * 6.0), "Cadenas de Markov + asignación espacial (Random Forest) desde el mapa 2025 · escenarios "
           "exploratorios: la validación retrospectiva no supera a la persistencia", font=fuente(SANS_L, int(U * 0.85)),
           fill=CREMA + (220,))
    for i, e in enumerate("ABCD"):
        x = gap + i * (pw + gap)
        d.text((x, y + ph + U * 0.8), e, font=fuente(SERIF_B, int(U * 1.8)), fill=CREMA)
        d.text((x + U * 2.0, y + ph + U * 1.45), ESC2040[e], font=fuente(SANS_L, int(U * 0.75)), fill=ORO)
        bx, by, bw, bh = x, y + ph + U * 3.6, pw, U * 1.0
        acc = 0.0; a = areas.get(e, {})
        for k in range(1, 7):
            v = a.get(NOM[k], 0.0)
            d.rectangle([bx + acc / 100 * bw, by, bx + (acc + v) / 100 * bw, by + bh], fill=hexrgb(COL[k]))
            if v >= 5:
                d.text((bx + (acc + v / 2) / 100 * bw, by + bh / 2), f"{v:.0f} %", font=fuente(SANS, int(U * 0.5)),
                       fill=(255, 255, 255) if k in (1, 2, 5) else TINTA, anchor="mm")
            acc += v
    lx = gap; ly = y + ph + U * 6.2
    f = fuente(SANS, int(U * 0.6))
    for k in range(1, 7):
        d.rounded_rectangle([lx, ly, lx + U * 0.9, ly + U * 0.6], radius=U * 0.12, fill=hexrgb(COL[k]))
        d.text((lx + U * 1.3, ly + U * 0.3), NOM[k], font=f, fill=CREMA, anchor="lm"); lx += U * 6
    import pandas as pd                    # estados 2025 tras la restricción del Agua (script 19)
    ob = pd.read_csv(RAIZ / "Salidas_v3" / "markov" / "estados_observados.csv", encoding="utf-8-sig")
    o25 = lambda serie, c: float(ob[(ob.serie == serie) & (ob.anio == 2025) & (ob.clase == c)].porcentaje.iloc[0])
    d.text((W - gap, ly + U * 0.3), "% del área válida de cada mapa simulado (Salidas_v3/markov/areas_mapas_2040.csv) · "
           f"2025 observado: Bosque {o25('v3', 'Bosque'):.0f} %, Pastos {o25('v3', 'Pastos'):.0f} % "
           f"(D parte del 2025 armonizado: {o25('armonizado', 'Bosque'):.0f} % y {o25('armonizado', 'Pastos'):.0f} %) · "
           "Agua restringida al corredor fluvial (DEM)",
           font=fuente(SANS_L, int(U * 0.5)), fill=CREMA + (200,), anchor="rm")
    d.text((W - gap, H - U * 1.2), CRED, font=fuente(SANS_L, int(U * 0.42)), fill=CREMA + (170,), anchor="rm")
    im.convert("RGB").save(OUT / "lamina_escenarios_2040_diorama_final.png", optimize=True)
    print("ok lamina 2040")


for png in sorted(SRC.glob("*.png")):
    if FILTRO and FILTRO not in png.stem:
        continue
    if "_diorama_" in png.stem:
        maquetar_diorama(png)
    else:
        maquetar_paisaje(png)
if not FILTRO:
    lamina_multitemporal("contexto")
    lamina_multitemporal("diorama")
if not FILTRO or "2040" in FILTRO:
    lamina_2040()
