# -*- coding: utf-8 -*-
"""13 - Render 3D de la cuenca en Blender (Cycles), sin interfaz.

Uso (desde Correccion_Procesamiento):
  blender -b -P Scripts/13_render_blender.py -- <P1986|P2001|P2025> <real|clas> <salida.png>
          [--muestras 256] [--ancho 2400] [--alto 1350] [--ve 1.6] [--blend archivo.blend]

Escena: bloque tipo diorama de la cuenca (DEM Copernicus GLO-30 cada 60 m, 1 unidad = 1 km,
exageración vertical --ve), textura de color real Landsat o clasificación SVM, cielo físico de
dispersión múltiple + sol, cámara oblicua desde el noroeste (desembocadura hacia el páramo).
"""
import sys, json, math, argparse
from pathlib import Path
import numpy as np
import bpy, bmesh

argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
ap = argparse.ArgumentParser()
ap.add_argument("periodo"); ap.add_argument("tipo", choices=["real", "clas"]); ap.add_argument("salida")
ap.add_argument("--muestras", type=int, default=256)
ap.add_argument("--ancho", type=int, default=2400); ap.add_argument("--alto", type=int, default=1350)
ap.add_argument("--ve", type=float, default=1.6)
ap.add_argument("--blend", default="")
ap.add_argument("--cam", default="-36,34,30", help="posición de cámara x,y,z en km")
ap.add_argument("--lente", type=float, default=42)
ap.add_argument("--objetivo", default="1.5,-1.0,1.2", help="punto de mira x,y,z en km")
ap.add_argument("--bruma", type=float, default=0.006, help="densidad de bruma por km (0 = sin bruma)")
a = ap.parse_args(argv)

RAIZ = Path(bpy.path.abspath("//")) if bpy.data.filepath else Path.cwd()
INS = Path.cwd() / "Salidas_v2" / "blender" / "insumos"
meta = json.load(open(INS / "meta.json"))
dem = np.load(INS / "dem_ds.npy")
H, W, DS, RES = meta["H"], meta["W"], meta["DS"], meta["res_m"]
WKM, HKM = W * RES / 1000.0, H * RES / 1000.0
Z0 = meta["z_min"] / 1000.0
BASE = -0.35  # km bajo la cota mínima (espesor del bloque)

# ---------- escena limpia
bpy.ops.wm.read_factory_settings(use_empty=True)
sc = bpy.context.scene

# ---------- malla del terreno
h, w = dem.shape
ok = np.isfinite(dem)
ii, jj = np.nonzero(ok)
vid = -np.ones((h, w), dtype=np.int64)
vid[ii, jj] = np.arange(ii.size)
paso = DS * RES / 1000.0
xs = jj * paso + paso / 2 - WKM / 2
ys = HKM / 2 - (ii * paso + paso / 2)
zs = (dem[ii, jj] / 1000.0 - Z0) * a.ve
verts = np.column_stack([xs, ys, zs])
c00, c01, c10, c11 = vid[:-1, :-1], vid[:-1, 1:], vid[1:, :-1], vid[1:, 1:]
celda = (c00 >= 0) & (c01 >= 0) & (c10 >= 0) & (c11 >= 0)
caras = np.column_stack([c00[celda], c10[celda], c11[celda], c01[celda]])
me = bpy.data.meshes.new("terreno")
me.from_pydata(verts.tolist(), [], caras.tolist())
me.update()
ob = bpy.data.objects.new("Cuenca", me)
sc.collection.objects.link(ob)

# paredes: extruir bordes hasta la base
bm = bmesh.new(); bm.from_mesh(me)
bmesh.ops.delete(bm, geom=[v for v in bm.verts if not v.link_faces], context="VERTS")
borde = [e for e in bm.edges if e.is_boundary]
ext = bmesh.ops.extrude_edge_only(bm, edges=borde)
for v in ext["geom"]:
    if isinstance(v, bmesh.types.BMVert):
        v.co.z = BASE
for f in ext["geom"]:
    if isinstance(f, bmesh.types.BMFace):
        f.material_index = 1
for f in bm.faces:
    f.smooth = f.material_index == 0
bm.to_mesh(me); bm.free()

# ---------- materiales
def mat_terreno():
    m = bpy.data.materials.new("Terreno"); m.use_nodes = True
    nt = m.node_tree; N = nt.nodes; L = nt.links
    bsdf = N["Principled BSDF"]
    bsdf.inputs["Roughness"].default_value = 0.92
    for nombre in ("Specular IOR Level", "Specular"):
        if nombre in bsdf.inputs:
            bsdf.inputs[nombre].default_value = 0.15
    tc = N.new("ShaderNodeTexCoord"); mp = N.new("ShaderNodeMapping")
    mp.inputs["Scale"].default_value = (1 / WKM, 1 / HKM, 1)
    mp.inputs["Location"].default_value = (0.5, 0.5, 0)
    img = N.new("ShaderNodeTexImage")
    img.image = bpy.data.images.load(str(INS / f"tex_{a.tipo}_{a.periodo}.png"))
    img.interpolation = "Closest" if a.tipo == "clas" else "Cubic"
    img.extension = "EXTEND"
    L.new(tc.outputs["Object"], mp.inputs["Vector"]); L.new(mp.outputs["Vector"], img.inputs["Vector"])
    if a.tipo == "real":
        hsv = N.new("ShaderNodeHueSaturation"); hsv.inputs["Saturation"].default_value = 0.85
        hsv.inputs["Value"].default_value = 0.92
        L.new(img.outputs["Color"], hsv.inputs["Color"]); L.new(hsv.outputs["Color"], bsdf.inputs["Base Color"])
    else:
        L.new(img.outputs["Color"], bsdf.inputs["Base Color"])
    return m

def mat_plano(nombre, rgb, rough=1.0):
    m = bpy.data.materials.new(nombre); m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = (*rgb, 1); b.inputs["Roughness"].default_value = rough
    return m

me.materials.append(mat_terreno())
me.materials.append(mat_plano("Suelo_corte", (0.055, 0.04, 0.03)))

# mesa
bpy.ops.mesh.primitive_plane_add(size=400, location=(0, 0, BASE - 0.001))
bpy.context.object.data.materials.append(mat_plano("Mesa", (0.62, 0.60, 0.57), 0.6))

# bruma atmosférica (perspectiva aérea)
if a.bruma > 0:
    bpy.ops.mesh.primitive_cube_add(size=1, location=(0, 0, 8))
    caja = bpy.context.object; caja.name = "Bruma"; caja.scale = (300, 300, 17)
    mv = bpy.data.materials.new("Bruma"); mv.use_nodes = True
    nv = mv.node_tree.nodes; nv.remove(nv["Principled BSDF"])
    vol = nv.new("ShaderNodeVolumePrincipled")
    vol.inputs["Density"].default_value = a.bruma
    vol.inputs["Color"].default_value = (0.92, 0.93, 0.95, 1)
    vol.inputs["Anisotropy"].default_value = 0.35
    mv.node_tree.links.new(vol.outputs["Volume"], nv["Material Output"].inputs["Volume"])
    caja.data.materials.append(mv)
    caja.visible_shadow = True

# ---------- iluminación: cielo físico + sol
world = bpy.data.worlds.new("Cielo"); sc.world = world; world.use_nodes = True
WN = world.node_tree.nodes; WL = world.node_tree.links
sky = WN.new("ShaderNodeTexSky")
ELEV, AZ = math.radians(32), math.radians(215)   # sol desde el SO (sombras hacia el NE)
for k, v in {"sky_type": "MULTIPLE_SCATTERING", "sun_disc": False, "sun_elevation": ELEV,
             "sun_rotation": AZ, "altitude": 1500.0, "air_density": 1.0, "aerosol_density": 1.6,
             "dust_density": 1.6, "ozone_density": 1.0}.items():
    try:
        setattr(sky, k, v)
    except Exception:
        pass
bg = WN["Background"]; bg.inputs["Strength"].default_value = 0.15
WL.new(sky.outputs["Color"], bg.inputs["Color"])
sol = bpy.data.lights.new("Sol", type="SUN"); sol.energy = 4.0; sol.angle = math.radians(0.6)
sol.color = (1.0, 0.95, 0.88)
so = bpy.data.objects.new("Sol", sol); sc.collection.objects.link(so)
so.rotation_euler = (math.pi / 2 - ELEV, 0, AZ + math.pi / 2)

# ---------- cámara
objetivo = bpy.data.objects.new("Objetivo", None); sc.collection.objects.link(objetivo)
objetivo.location = tuple(float(v) for v in a.objetivo.split(","))
cam = bpy.data.cameras.new("Cam"); cam.lens = a.lente; cam.clip_end = 1000
cam.dof.use_dof = False
co = bpy.data.objects.new("Cam", cam); sc.collection.objects.link(co)
co.location = tuple(float(v) for v in a.cam.split(","))
t = co.constraints.new("TRACK_TO"); t.target = objetivo
t.track_axis = "TRACK_NEGATIVE_Z"; t.up_axis = "UP_Y"
if abs(co.location.x) < 0.5 and abs(co.location.y) < 0.5:  # vista cenital: norte arriba
    co.constraints.remove(t); co.rotation_euler = (0, 0, 0)
sc.camera = co

# ---------- render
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
sc.cycles.samples = a.muestras
sc.cycles.use_denoising = True
sc.render.resolution_x, sc.render.resolution_y = a.ancho, a.alto
sc.render.film_transparent = False
try:
    sc.view_settings.view_transform = "AgX"
    sc.view_settings.look = "AgX - Medium High Contrast"
except Exception:
    pass
sc.render.image_settings.file_format = "PNG"
sc.render.filepath = str(Path(a.salida).resolve())
if a.blend:
    bpy.ops.wm.save_as_mainfile(filepath=str(Path(a.blend).resolve()))
bpy.ops.render.render(write_still=True)
print("RENDER_OK", sc.render.filepath)
