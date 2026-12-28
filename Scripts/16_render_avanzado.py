# -*- coding: utf-8 -*-
"""16 - Render avanzado de la cuenca en Blender Cycles (varias vistas y estilos), sin interfaz.

Uso (desde Correccion_Procesamiento):
  blender -b -P Scripts/16_render_avanzado.py -- <P1986|P2001|P2025> <real|clas> <diorama|contexto>
          <hero|cenital|valle|sur> <salida.png> [--ancho 7680 --alto 4320 --muestras 256 --ve 1.6]

Estilos
  diorama   bloque recortado de la cuenca con paredes de suelo, sobre receptor de sombras transparente
            (PNG RGBA para componer sobre un fondo diseñado).
  contexto  la cuenca (textura Landsat o clasificación) incrustada en el relieve circundante modelado
            como maqueta de yeso mate (Copernicus GLO-30 a 90 m, búfer 30 km), límite en trazo dorado,
            cielo físico y bruma atmosférica.
Vistas: hero (oblicua desde el NO), cenital (ortográfica, norte arriba), valle (desde el páramo hacia
el valle del Cauca, sol bajo), sur (oblicua alta desde el sur).
Junto al PNG escribe <salida>.json con la posición en píxeles de las anclas de anotación
y, en la vista cenital, los metros por píxel (escala exacta).
"""
import sys, json, math, argparse
from pathlib import Path
import numpy as np
import bpy, bmesh
from mathutils import Vector
from bpy_extras.object_utils import world_to_camera_view

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
ap = argparse.ArgumentParser()
ap.add_argument("periodo"); ap.add_argument("tipo", choices=["real", "clas"])
ap.add_argument("estilo", choices=["diorama", "contexto"])
ap.add_argument("vista", choices=["hero", "cenital", "valle", "sur"])
ap.add_argument("salida")
ap.add_argument("--ancho", type=int, default=7680); ap.add_argument("--alto", type=int, default=4320)
ap.add_argument("--muestras", type=int, default=256); ap.add_argument("--ve", type=float, default=1.6)
ap.add_argument("--ajuste_ancho", action="store_true", help="encaja el ancho del sensor (formatos verticales)")
ap.add_argument("--lente", type=float, default=None)
ap.add_argument("--desplaza", type=float, nargs=2, default=(0.0, 0.0), help="shift_x shift_y de la cámara")
a = ap.parse_args(argv)

INS = Path.cwd() / "Salidas_v2" / "blender" / "insumos"
meta = json.load(open(INS / "meta.json"))
H, W, DS, RES = meta["H"], meta["W"], meta["DS"], meta["res_m"]
WKM, HKM = W * RES / 1000.0, H * RES / 1000.0
Z0 = meta["z_min"] / 1000.0
VE = a.ve
CTX = a.estilo == "contexto"
INLAY = 0.02 if CTX else 0.0          # la cuenca sobresale 20 m (exagerados) sobre el yeso
BASE = -0.35

def zk(z_m):
    return (np.asarray(z_m) / 1000.0 - Z0) * VE

bpy.ops.wm.read_factory_settings(use_empty=True)
sc = bpy.context.scene

def malla_grilla(nombre, dem, x0, y0, paso):
    """Malla de cuadrículas desde un DEM (NaN = sin celda). x0,y0 = centro del píxel [0,0] en km."""
    h, w = dem.shape
    ok = np.isfinite(dem)
    ii, jj = np.nonzero(ok)
    vid = -np.ones((h, w), dtype=np.int64); vid[ii, jj] = np.arange(ii.size)
    verts = np.column_stack([x0 + jj * paso, y0 - ii * paso, zk(dem[ii, jj])])
    c00, c01, c10, c11 = vid[:-1, :-1], vid[:-1, 1:], vid[1:, :-1], vid[1:, 1:]
    cel = (c00 >= 0) & (c01 >= 0) & (c10 >= 0) & (c11 >= 0)
    caras = np.column_stack([c00[cel], c10[cel], c11[cel], c01[cel]])
    me = bpy.data.meshes.new(nombre)
    me.vertices.add(len(verts)); me.vertices.foreach_set("co", verts.astype(np.float32).ravel())
    me.loops.add(caras.size); me.loops.foreach_set("vertex_index", caras.astype(np.int32).ravel())
    me.polygons.add(len(caras))
    me.polygons.foreach_set("loop_start", (np.arange(len(caras)) * 4).astype(np.int32))
    me.polygons.foreach_set("loop_total", np.full(len(caras), 4, dtype=np.int32))
    me.update(calc_edges=True); me.validate()
    me.polygons.foreach_set("use_smooth", np.ones(len(caras), dtype=bool))
    ob = bpy.data.objects.new(nombre, me); sc.collection.objects.link(ob)
    return ob

# ---------------- cuenca
dem = np.load(INS / "dem_ds.npy")
paso = DS * RES / 1000.0
cuenca = malla_grilla("Cuenca", dem, paso / 2 - WKM / 2, HKM / 2 - paso / 2, paso)
cuenca.location.z = INLAY
me = cuenca.data
if not CTX:   # paredes del diorama
    bm = bmesh.new(); bm.from_mesh(me)
    ext = bmesh.ops.extrude_edge_only(bm, edges=[e for e in bm.edges if e.is_boundary])
    for g in ext["geom"]:
        if isinstance(g, bmesh.types.BMVert):
            g.co.z = BASE
        elif isinstance(g, bmesh.types.BMFace):
            g.material_index = 1; g.smooth = False
    bm.to_mesh(me); bm.free()

def nodos(nombre):
    m = bpy.data.materials.new(nombre); m.use_nodes = True
    return m, m.node_tree.nodes, m.node_tree.links, m.node_tree.nodes["Principled BSDF"]

def set_in(bsdf, nombre, v):
    if nombre in bsdf.inputs:
        bsdf.inputs[nombre].default_value = v

# material de la superficie (textura georreferenciada por coordenadas de objeto)
m, N, L, b = nodos("Superficie")
set_in(b, "Roughness", 0.9); set_in(b, "Specular IOR Level", 0.12)
tc = N.new("ShaderNodeTexCoord"); mp = N.new("ShaderNodeMapping")
mp.inputs["Scale"].default_value = (1 / WKM, 1 / HKM, 1); mp.inputs["Location"].default_value = (0.5, 0.5, 0)
img = N.new("ShaderNodeTexImage")
img.image = bpy.data.images.load(str(INS / f"tex_{a.tipo}_{a.periodo}.png"))
img.interpolation = "Closest" if a.tipo == "clas" else "Cubic"; img.extension = "EXTEND"
L.new(tc.outputs["Object"], mp.inputs["Vector"]); L.new(mp.outputs["Vector"], img.inputs["Vector"])
hsv = N.new("ShaderNodeHueSaturation")
hsv.inputs["Saturation"].default_value = 0.88 if a.tipo == "real" else 0.95
hsv.inputs["Value"].default_value = 0.92 if a.tipo == "real" else 0.9
L.new(img.outputs["Color"], hsv.inputs["Color"]); L.new(hsv.outputs["Color"], b.inputs["Base Color"])
me.materials.append(m)

# paredes con gradiente de suelo (más oscuro abajo)
m, N, L, b = nodos("Paredes")
set_in(b, "Roughness", 0.95)
tc = N.new("ShaderNodeTexCoord"); sep = N.new("ShaderNodeSeparateXYZ"); mr = N.new("ShaderNodeMapRange")
mr.inputs["From Min"].default_value = BASE; mr.inputs["From Max"].default_value = 2.0
cr = N.new("ShaderNodeValToRGB")
cr.color_ramp.elements[0].color = (0.018, 0.014, 0.011, 1); cr.color_ramp.elements[1].color = (0.11, 0.08, 0.055, 1)
L.new(tc.outputs["Object"], sep.inputs["Vector"]); L.new(sep.outputs["Z"], mr.inputs["Value"])
L.new(mr.outputs["Result"], cr.inputs["Fac"]); L.new(cr.outputs["Color"], b.inputs["Base Color"])
me.materials.append(m)

# ---------------- contexto (yeso) + contorno dorado
if CTX:
    cj = json.load(open(INS / "contexto.json"))
    dctx = np.load(INS / "dem_contexto.npy")
    ox, oy = cj["origen_blender_m"]
    pc = cj["res_m"] / 1000.0
    x0 = (cj["x0"] + cj["res_m"] / 2 - ox) / 1000.0; y0 = (cj["y0"] - cj["res_m"] / 2 - oy) / 1000.0
    ctxo = malla_grilla("Contexto", dctx, x0, y0, pc)
    m, N, L, b = nodos("Yeso")
    b.inputs["Base Color"].default_value = (0.84, 0.80, 0.74, 1)
    set_in(b, "Roughness", 0.8); set_in(b, "Specular IOR Level", 0.2)
    ctxo.data.materials.append(m)

    pts = json.load(open(INS / "contorno_3d.json"))
    cu = bpy.data.curves.new("Contorno", "CURVE"); cu.dimensions = "3D"
    cu.bevel_depth = 0.045 if a.vista != "cenital" else 0.09; cu.bevel_resolution = 3
    sp = cu.splines.new("POLY"); sp.points.add(len(pts) - 1)
    for p, (x, y, z) in zip(sp.points, pts):
        p.co = (x, y, float(zk(z)) + INLAY + 0.03, 1)
    sp.use_cyclic_u = True
    co = bpy.data.objects.new("Contorno", cu); sc.collection.objects.link(co)
    m, N, L, b = nodos("Oro")
    b.inputs["Base Color"].default_value = (0.86, 0.63, 0.25, 1)
    set_in(b, "Metallic", 0.85); set_in(b, "Roughness", 0.32)
    set_in(b, "Emission Color", (0.95, 0.68, 0.28, 1)); set_in(b, "Emission Strength", 0.6)
    cu.materials.append(m)
else:
    bpy.ops.mesh.primitive_plane_add(size=500, location=(0, 0, BASE - 0.001))
    pl = bpy.context.object; pl.is_shadow_catcher = True
    m, N, L, b = nodos("Receptor"); pl.data.materials.append(m)

# ---------------- vistas: cámara y sol (azimut de procedencia en grados desde el norte)
VISTAS = {
    "hero":     dict(cam=(-46, 40, 40) if not CTX else (-40, 33, 30), obj=(-8, 7, 0) if not CTX else (-1, -1, 0),
                     lente=33 if not CTX else 30, sol=(235, 32), bruma=0.004),
    "cenital":  dict(cam=(-7, 0, 150), obj=None, lente=None, sol=(315, 42), bruma=0.0),
    "valle":    dict(cam=(29, -4, 8.5), obj=(-18, 12, 0.2), lente=24, sol=(262, 17), bruma=0.004),
    "sur":      dict(cam=(12, -50, 24), obj=(0, 3, 0.4), lente=36, sol=(245, 30), bruma=0.004),
}
V = VISTAS[a.vista]
cam = bpy.data.cameras.new("Cam"); cam.clip_end = 2000
camo = bpy.data.objects.new("Cam", cam); sc.collection.objects.link(camo); sc.camera = camo
camo.location = V["cam"]
if a.vista == "cenital":
    cam.type = "ORTHO"
    cam.ortho_scale = max(WKM * 1.18, HKM * 1.16 * a.ancho / a.alto)
    camo.rotation_euler = (0, 0, 0)
else:
    cam.lens = a.lente or V["lente"]
    if a.ajuste_ancho:
        cam.sensor_fit = "HORIZONTAL"
    cam.shift_x, cam.shift_y = a.desplaza
    ob = bpy.data.objects.new("Objetivo", None); sc.collection.objects.link(ob); ob.location = V["obj"]
    t = camo.constraints.new("TRACK_TO"); t.target = ob; t.track_axis = "TRACK_NEGATIVE_Z"; t.up_axis = "UP_Y"

AZ, EL = (math.radians(v) for v in V["sol"])
world = bpy.data.worlds.new("Cielo"); sc.world = world; world.use_nodes = True
WN, WL = world.node_tree.nodes, world.node_tree.links
sky = WN.new("ShaderNodeTexSky")
for k, v in {"sky_type": "MULTIPLE_SCATTERING", "sun_disc": False, "sun_elevation": EL,
             "sun_rotation": math.pi - AZ, "altitude": 1500.0, "air_density": 1.0,
             "aerosol_density": 1.3, "dust_density": 1.3, "ozone_density": 1.0}.items():
    try:
        setattr(sky, k, v)
    except Exception:
        pass
WN["Background"].inputs["Strength"].default_value = 0.12
WL.new(sky.outputs["Color"], WN["Background"].inputs["Color"])
sol = bpy.data.lights.new("Sol", "SUN"); sol.energy = 4.2 if a.vista != "valle" else 4.8
sol.angle = math.radians(0.6)
sol.color = (1.0, 0.94, 0.86) if a.vista != "valle" else (1.0, 0.86, 0.70)
so = bpy.data.objects.new("Sol", sol); sc.collection.objects.link(so)
so.rotation_euler = (math.pi / 2 - EL, 0, math.pi - AZ)

if CTX and V["bruma"] > 0:
    bpy.ops.mesh.primitive_cube_add(size=1, location=(0, 0, 20)); caja = bpy.context.object
    caja.scale = (400, 400, 50)   # la cámara siempre queda dentro de la bruma (sin bandas)
    mv = bpy.data.materials.new("Bruma"); mv.use_nodes = True
    nv = mv.node_tree.nodes; nv.remove(nv["Principled BSDF"])
    vol = nv.new("ShaderNodeVolumePrincipled")
    vol.inputs["Density"].default_value = V["bruma"]
    vol.inputs["Color"].default_value = (0.93, 0.93, 0.95, 1); vol.inputs["Anisotropy"].default_value = 0.4
    mv.node_tree.links.new(vol.outputs["Volume"], nv["Material Output"].inputs["Volume"])
    caja.data.materials.append(mv)

# ---------------- render
sc.render.engine = "CYCLES"
pref = bpy.context.preferences.addons["cycles"].preferences
for tipo in ("OPTIX", "CUDA"):
    try:
        pref.compute_device_type = tipo; pref.get_devices()
        if any(d.type == tipo for d in pref.devices):
            for d in pref.devices:
                d.use = d.type == tipo
            sc.cycles.device = "GPU"; print("Dispositivo:", tipo); break
    except Exception as e:
        print("sin", tipo, e)
sc.cycles.samples = a.muestras; sc.cycles.use_denoising = True
sc.cycles.use_adaptive_sampling = True
sc.render.resolution_x, sc.render.resolution_y = a.ancho, a.alto
sc.render.resolution_percentage = 100
sc.render.film_transparent = not CTX
sc.view_settings.view_transform = "AgX"
for look in ("AgX - Medium High Contrast", "AgX - Base Contrast"):
    try:
        sc.view_settings.look = look; break
    except Exception:
        pass
sc.render.image_settings.file_format = "PNG"
sc.render.image_settings.color_mode = "RGBA" if not CTX else "RGB"
sc.render.image_settings.color_depth = "16"
salida = Path(a.salida).resolve()
sc.render.filepath = str(salida)

# anclas en píxeles
bpy.context.view_layer.update()
anc = json.load(open(INS / "anclas.json"))
px = {}
for k, (x, y, z) in anc.items():
    u = world_to_camera_view(sc, camo, Vector((x, y, float(zk(z)) + INLAY)))
    px[k] = {"x": u.x * a.ancho, "y": (1 - u.y) * a.alto, "visible": bool(0 <= u.x <= 1 and 0 <= u.y <= 1 and u.z > 0),
             "z_m": round(z)}
info = {"periodo": a.periodo, "tipo": a.tipo, "estilo": a.estilo, "vista": a.vista, "ve": VE,
        "ancho": a.ancho, "alto": a.alto, "anclas_px": px}
if a.vista == "cenital":
    info["m_por_px"] = cam.ortho_scale * 1000.0 / a.ancho
    o = world_to_camera_view(sc, camo, Vector((0, 0, 0)))
    info["centro_px"] = [o.x * a.ancho, (1 - o.y) * a.alto]
json.dump(info, open(str(salida.with_suffix(".json")), "w"), indent=2)
bpy.ops.render.render(write_still=True)
print("RENDER_OK", salida)
