"""Prepara ROIs, sitios y candidatos para el entrenamiento espacial de v3."""

import json
import logging
import sys
from importlib import import_module
from pathlib import Path

core = import_module("07_entrenamiento_multitemporal")

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from rasterio.features import geometry_mask
from rasterio.transform import xy
from rasterio.windows import Window, from_bounds, transform as window_transform

OUTPUT = core.ROOT / "Salidas_v3"
LOG, PERIODS, CLASSES, SEED = core.LOG, core.PERIODS, core.CLASSES, core.SEED
DISTANCE = 300
PAIRS = (("P1986", "P2001"), ("P1986", "P2025"), ("P2001", "P2025"))
MAGNITUDES = ("m_86_01", "m_86_25", "m_01_25")
ORIGIN_COLUMNS = {"P2001": [0], "P2025": [0, 1, 2]}


def run(filename, main):
    logs = OUTPUT / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", force=True,
        handlers=[logging.FileHandler(logs / (Path(filename).stem + ".log"), mode="w", encoding="utf-8"),
                  logging.StreamHandler(sys.stdout)],
    )
    LOG.info("Python %s | %s | semilla %d", sys.version.split()[0], sys.executable, SEED)
    try:
        main()
    except Exception:
        LOG.exception("El proceso falló")
        raise
    LOG.info("FIN_OK")


def write_csv(frame, path):
    frame.to_csv(path, index=False, encoding="utf-8-sig")


def write_json(data, path):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_rois():
    frames = []
    for period, path in core.ROI.items():
        frame = core.read_polygons(path)
        codes = frame.macroclass.map({999 + code: code for code in CLASSES})
        if codes.isna().any():
            raise ValueError(f"{period}: macroclase de ROI desconocida")
        frames.append(frame[["geometry", "macroclass"]].assign(
            fuente=period, roi_id=frame.index, clase=codes.to_numpy(),
            poly_id=period + "_" + frame.index.astype(str)))
    return pd.concat(frames, ignore_index=True)


def spatial_sites(rois, period):
    geometry = rois.geometry.to_numpy()
    parent = list(range(len(geometry)))

    def root(index):
        while parent[index] != index:
            index = parent[index]
        return index

    # La distancia entre polígonos <=300 m equivale a intersecar sus buffers de 150 m.
    # dwithin evita aproximar los arcos de los buffers mediante segmentos.
    for left, right in shapely.STRtree(geometry).query(
            geometry, predicate="dwithin", distance=DISTANCE).T:
        a, b = root(left), root(right)
        parent[max(a, b)] = min(a, b)

    components = [root(index) for index in range(len(geometry))]
    ordered = {key: f"{period}_{i:03d}" for i, key in enumerate(sorted(set(components)), 1)}
    return [ordered[key] for key in components]


def roi_centers(geometry, basin, affine):
    bounds = from_bounds(*geometry.bounds, transform=affine)
    col0, row0 = max(0, int(np.floor(bounds.col_off))), max(0, int(np.floor(bounds.row_off)))
    col1 = min(basin.shape[1], int(np.ceil(bounds.col_off + bounds.width)))
    row1 = min(basin.shape[0], int(np.ceil(bounds.row_off + bounds.height)))
    if col1 <= col0 or row1 <= row0:
        return np.empty(0, dtype=np.int64)
    window = Window(col0, row0, col1 - col0, row1 - row0)
    inside = geometry_mask([geometry], (row1 - row0, col1 - col0),
                           window_transform(window, affine), invert=True, all_touched=False)
    row, col = np.nonzero(inside & basin[window.toslices()])
    return (row + row0) * basin.shape[1] + col + col0


def find_conflicts(rois, centers, period):
    fields = ("periodo", "roi_a", "roi_b", "fuente_a", "fuente_b", "macroclase_a", "macroclase_b",
              "nombre_a", "nombre_b", "sitio_id", "area_a_ha", "area_b_ha", "area_interseccion_ha",
              "geometria_identica", "centros_compartidos")
    geometry = rois.geometry.to_numpy()
    rows, disputed = [], []
    for left, right in shapely.STRtree(geometry).query(geometry, predicate="intersects").T:
        if left >= right:
            continue
        a, b = rois.iloc[left], rois.iloc[right]
        if a.clase == b.clase:
            continue
        shared = np.intersect1d(centers[a.poly_id], centers[b.poly_id], assume_unique=True)
        identical = a.geometry.equals(b.geometry)
        if identical or shared.size:
            rows.append((period, a.poly_id, b.poly_id, a.fuente, b.fuente, a.macroclass, b.macroclass,
                         CLASSES[a.clase], CLASSES[b.clase], a.sitio_id, a.geometry.area / 10_000,
                         b.geometry.area / 10_000, a.geometry.intersection(b.geometry).area / 10_000,
                         identical, shared.size))
            disputed.append(shared)
    rejected = np.unique(np.concatenate(disputed)) if disputed else np.empty(0, dtype=np.int64)
    return pd.DataFrame(rows, columns=fields).sort_values(["roi_a", "roi_b"]), rejected


def candidate_frame(rois, centers, rejected, usable, shape):
    frames = []
    for source, group in rois.groupby("fuente", sort=True):
        # Mantiene la prioridad v2 del último polígono para solapes de una etiqueta del mismo origen.
        center = np.concatenate([centers[poly] for poly in group.poly_id])
        indices = np.repeat(group.index, [len(centers[poly]) for poly in group.poly_id])
        surface = pd.DataFrame({"centro": center, "roi_pos": indices}).drop_duplicates("centro", keep="last")
        row, col = np.divmod(surface.centro.to_numpy(), shape[1])
        allowed = usable[source][row, col] & ~np.isin(surface.centro, rejected)
        selected = rois.loc[surface.roi_pos[allowed], ["poly_id", "fuente", "clase", "sitio_id"]].reset_index(drop=True)
        frames.append(selected.assign(fila=row[allowed], columna=col[allowed],
                                      centro=surface.centro.to_numpy()[allowed]))
    return pd.concat(frames, ignore_index=True)


def migration_candidates(frame, cubes, usable):
    frames = []
    for source, points in frame.groupby("fuente", sort=True):
        periods = ("P1986",) if source == "P2001" else ("P1986", "P2001")
        available = np.logical_and.reduce([usable[p][points.fila, points.columna] for p in periods])
        points = points.loc[available].copy()
        for index in ORIGIN_COLUMNS[source]:
            first, second = PAIRS[index]
            points[MAGNITUDES[index]] = core.change_magnitude(
                core.reflectance(cubes[first], points), core.reflectance(cubes[second], points))
        frames.append(points)
    return pd.concat(frames, ignore_index=True)


def save_points(frame, path, affine):
    x, y = xy(affine, frame.fila.to_numpy(), frame.columna.to_numpy())
    points = gpd.GeoDataFrame(frame, geometry=gpd.points_from_xy(x, y), crs=core.EPSG)
    points.to_file(path, layer=path.stem, driver="GPKG", index=False)


def main():
    folder = OUTPUT / "entrenamiento"
    folder.mkdir(parents=True, exist_ok=True)
    cubes, (shape, affine, _, nodata) = core.load_stacks()
    basin = core.aoi_mask(shape, affine)
    usable = {period: core.valid_pixels(values, nodata) for period, values in cubes.items()}
    thresholds = core.migration_thresholds(cubes, basin, nodata)
    write_json({column: thresholds[pair] for column, pair in zip(MAGNITUDES, PAIRS)}, folder / "otsu.json")
    rois = load_rois()
    centers = {item.poly_id: roi_centers(item.geometry, basin, affine) for item in rois.itertuples()}
    catalog = []
    for period in PERIODS:
        source = rois.copy() if period == "P1986" else rois.loc[rois.fuente == period].copy()
        source["sitio_id"] = spatial_sites(source, period)
        conflicts, rejected = find_conflicts(source, centers, period)
        write_csv(conflicts, folder / f"conflictos_ROIs_{period}.csv")
        frame = candidate_frame(source, centers, rejected, usable, shape)
        if period == "P1986":
            frame = migration_candidates(frame, cubes, usable)
        frame["origen"] = ("migrado_desde_" if period == "P1986" else "ROI_") + frame.fuente
        save_points(frame, folder / f"candidatos_{period}.gpkg", affine)
        catalog.append(pd.DataFrame(source.drop(columns="geometry")).assign(periodo=period))
        LOG.info("%s | %d ROI, %d sitios geométricos, %d pares en conflicto, %d centros excluidos, %d candidatos",
                 period, len(source), source.sitio_id.nunique(), len(conflicts), len(rejected), len(frame))
    write_csv(pd.concat(catalog, ignore_index=True), folder / "sitios_ROIs.csv")


if __name__ == "__main__":
    run(__file__, main)
