"""Extrae muestras de ROIs y migra etiquetas a P1986 por estabilidad espectral."""

import logging
import os
import sys
from importlib.util import find_spec
from pathlib import Path

# Mantener GDAL/PROJ de rasterio juntos cuando Windows expone otra instalación.
RASTERIO_DIR = Path(find_spec("rasterio").origin).parent
if (RASTERIO_DIR / "proj_data" / "proj.db").is_file():
    os.environ["PROJ_DATA"] = str(RASTERIO_DIR / "proj_data")
    os.environ["PROJ_LIB"] = os.environ["PROJ_DATA"]
if (RASTERIO_DIR / "gdal_data").is_dir():
    os.environ["GDAL_DATA"] = str(RASTERIO_DIR / "gdal_data")

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import shapely
from rasterio.features import geometry_mask, rasterize
from rasterio.transform import xy
from scipy.stats import chi2
from sklearn.covariance import MinCovDet
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "Salidas_v2"
AOI = ROOT.parent / "Sub_Cuenca" / "SubCuencas_ZE.shp"
ROI = {
    "P2001": ROOT.parent / "Landsat_7" / "Entrenamiento" / "Entrenamiento2000.shp",
    "P2025": ROOT.parent / "Landsat_9" / "Poligonos_Entrenamiento" / "Poligonos_entrenamiento.shp",
}
PERIODS = ("P1986", "P2001", "P2025")
CLASSES = {1: "Bosque", 2: "Agua", 3: "Páramo", 4: "Pastos", 5: "Urbano", 6: "Cultivo"}
COLORS = ("#1b5e20", "#1565c0", "#b08d57", "#9ccc65", "#d81b60", "#fdd835")
BANDS = ("BLUE", "GREEN", "RED", "NIR", "SWIR1", "SWIR2", "NDVI", "NDWI", "MNDWI", "NDBI", "SAVI")
EPSG = 32618
SEED = 42
COUNTS = (
    "pix_brutos", "descartados_nodata", "descartados_mahalanobis",
    "descartados_inestabilidad", "descartados_coincidencia",
)
LOG = logging.getLogger("bugalagrande")


def start_log(filename):
    folder = OUTPUT / "logs"
    folder.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", force=True,
        handlers=[logging.FileHandler(folder / (Path(filename).stem + ".log"), mode="w", encoding="utf-8"),
                  logging.StreamHandler(sys.stdout)],
    )
    LOG.info("Python %s | %s | semilla %d", sys.version.split()[0], sys.executable, SEED)


def run(filename, main):
    start_log(filename)
    try:
        main()
    except Exception:
        LOG.exception("El proceso falló")
        raise
    LOG.info("FIN_OK")


def stack_path(period):
    return ROOT / "Descargas" / f"stack_medoid_antihaze_{period}.tif"


def check_stack(src):
    if (src.crs is None or src.crs.to_epsg() != EPSG or src.descriptions != BANDS
            or src.nodatavals != (-9999.0,) * len(BANDS)
            or (src.transform.a, src.transform.b, src.transform.d, src.transform.e) != (30, 0, 0, -30)):
        raise ValueError(f"El stack no cumple el CRS, la resolución, las bandas o el NoData esperados: {src.name}")


def read_polygons(path):
    polygons = gpd.read_file(path)
    if polygons.crs is None:
        raise ValueError(f"El archivo no declara CRS: {path.name}")
    if polygons.crs.to_epsg() != EPSG:
        LOG.info("Reproyección a EPSG:%d: %s (%s)", EPSG, path.name, polygons.crs)
        polygons = polygons.to_crs(EPSG)
    invalid = ~polygons.geometry.is_valid
    if invalid.any():
        LOG.warning("ADVERTENCIA %s: geometrías reparadas en memoria con make_valid: %s",
                    path.name, polygons.index[invalid].tolist())
        polygons.loc[invalid, polygons.geometry.name] = shapely.make_valid(polygons.geometry[invalid].array)
    if polygons.geometry.is_empty.any() or not polygons.geom_type.isin(["Polygon", "MultiPolygon"]).all():
        raise ValueError(f"Se esperaban geometrías poligonales no vacías: {path.name}")
    return polygons


def aoi_mask(shape, transform):
    return geometry_mask(read_polygons(AOI).geometry, shape, transform, invert=True, all_touched=False)


def valid_pixels(values, nodata):
    return (np.isfinite(values) & (values != nodata)).all(axis=-1)


def load_stacks():
    cubes = {}
    grid = None
    for period in PERIODS:
        with rasterio.open(stack_path(period)) as src:
            check_stack(src)
            current = (src.shape, src.transform, src.crs, src.nodata)
            if grid is not None and current != grid:
                raise ValueError(f"El stack {period} no coincide con la grilla de P1986")
            grid = current
            cubes[period] = np.moveaxis(src.read(), 0, -1)
            LOG.info("%s | %s | grilla %s", period, src.name, src.shape)
    return cubes, grid


def roi_pixels(period, basin, transform):
    rois = read_polygons(ROI[period])
    codes = rois.macroclass.map({999 + code: code for code in CLASSES})
    if codes.isna().any():
        raise ValueError(f"Macroclases de ROI desconocidas o vacías en {period}")
    ids = rasterize(zip(rois.geometry, rois.index + 1), out_shape=basin.shape,
                    transform=transform, all_touched=False, dtype="int32")
    memberships = np.zeros(basin.shape, dtype=np.uint8)
    for code in codes.unique():
        memberships += geometry_mask(rois.geometry[codes == code], basin.shape, transform,
                                     invert=True, all_touched=False)
    row, col = np.nonzero((ids > 0) & basin)
    poly = ids[row, col] - 1
    conflict = memberships[row, col] > 1
    LOG.info("%s | %d ROI, %d centros de píxel en la cuenca, %d con etiquetas contradictorias",
             period, len(rois), len(row), conflict.sum())
    return pd.DataFrame({"fila": row, "columna": col, "clase": codes.iloc[poly].to_numpy(),
                         "poly_id": poly, "conflicto": conflict})


def reflectance(cube, points):
    return cube[points.fila.to_numpy(), points.columna.to_numpy(), :6]


def trim_mahalanobis(points, cube, period):
    keep = np.ones(len(points), dtype=bool)
    features = reflectance(cube, points).astype(np.float64)
    cutoff = chi2.ppf(0.975, df=6)
    for code, positions in points.groupby("clase", sort=True).indices.items():
        if len(positions) <= features.shape[1]:
            LOG.warning("ADVERTENCIA %s %s: %d muestras, insuficientes para ajustar MinCovDet",
                        period, CLASSES[code], len(positions))
            continue
        data = features[positions]
        model = MinCovDet(random_state=SEED).fit(data)
        removed = model.mahalanobis(data) > cutoff
        keep[positions[removed]] = False
        LOG.info("%s %s | Mahalanobis² > %.6f: %d de %d descartados",
                 period, CLASSES[code], cutoff, removed.sum(), len(positions))
    return points.iloc[np.flatnonzero(keep)].copy()


def change_magnitude(first, second):
    first = first.astype(np.float64)
    second = second.astype(np.float64)
    norm_first = np.linalg.norm(first, axis=1)
    norm_second = np.linalg.norm(second, axis=1)
    product = norm_first * norm_second
    dot = np.einsum("ij,ij->i", first, second)
    cosine = np.divide(dot, product, out=np.zeros_like(dot), where=product > 0)
    norm_sum = norm_first + norm_second
    cosine[norm_sum == 0] = 1
    sam = np.arccos(np.clip(cosine, -1, 1))
    distance = np.divide(np.linalg.norm(first - second, axis=1), norm_sum,
                         out=np.zeros_like(dot), where=norm_sum > 0)
    return np.hypot(sam / np.pi, distance)


def otsu(values):
    if not values.size:
        raise ValueError("No hay píxeles válidos en común para calcular Otsu")
    if values.min() == values.max():
        return float(values[0])
    counts, edges = np.histogram(values, bins=256)
    centers = (edges[:-1] + edges[1:]) / 2
    left = np.cumsum(counts)[:-1]
    right = len(values) - left
    sums = np.cumsum(counts * centers)
    usable = (left > 0) & (right > 0)
    between = np.full(len(left), -np.inf)
    delta = sums[:-1][usable] / left[usable] - (sums[-1] - sums[:-1][usable]) / right[usable]
    between[usable] = left[usable] * right[usable] * delta**2
    return float(edges[np.argmax(between) + 1])


def migration_thresholds(cubes, basin, nodata):
    pairs = (("P1986", "P2001"), ("P1986", "P2025"), ("P2001", "P2025"))
    reflect = {p: cube[basin, :6] for p, cube in cubes.items()}
    valid = {p: valid_pixels(data, nodata) for p, data in reflect.items()}
    thresholds = {}
    for first, second in pairs:
        available = valid[first] & valid[second]
        magnitude = change_magnitude(reflect[first][available], reflect[second][available])
        thresholds[first, second] = otsu(magnitude)
        LOG.info("Otsu %s↔%s | %d píxeles de cuenca | umbral %.8f",
                 first, second, available.sum(), thresholds[first, second])
    return thresholds


def stable_points(points, origin, cubes, usable, thresholds):
    pairs = [("P1986", origin)]
    if origin == "P2025":
        pairs += [("P2001", "P2025"), ("P1986", "P2001")]
    available = np.ones(len(points), dtype=bool)
    for period in {period for pair in pairs for period in pair}:
        available &= usable[period][points.fila.to_numpy(), points.columna.to_numpy()]
    candidates = points.iloc[np.flatnonzero(available)].copy()
    keep = np.ones(len(candidates), dtype=bool)
    for first, second in pairs:
        magnitude = change_magnitude(reflectance(cubes[first], candidates), reflectance(cubes[second], candidates))
        for code, positions in candidates.groupby("clase", sort=True).indices.items():
            cap = np.quantile(magnitude[positions], 0.80)
            threshold = min(cap, thresholds[first, second])
            keep[positions] &= magnitude[positions] <= threshold
            LOG.info("%s %s | %s↔%s | p80 %.8f | umbral %.8f",
                     origin, CLASSES[code], first, second, cap, threshold)
    return candidates, candidates.iloc[np.flatnonzero(keep)].copy()


def remove_migration_overlaps(points):
    position = ["fila", "columna"]
    # Dos etiquetas distintas en el mismo centro no se pueden resolver por estabilidad.
    conflict = points.groupby(position)["clase"].transform("nunique") > 1
    unique = points.loc[~conflict].drop_duplicates(position, keep="first").copy()
    LOG.info("Migración: %d registros con conflicto y %d duplicados de misma clase; prioridad P2001",
             conflict.sum(), len(points) - conflict.sum() - len(unique))
    return unique


def save_samples(points, period, transform, folder):
    x, y = xy(transform, points.fila.to_numpy(), points.columna.to_numpy())
    fields = points[["clase", "poly_id", "origen"]].copy()
    fields["nombre"] = fields.clase.map(CLASSES)
    fields["periodo"] = period
    fields = fields[["clase", "nombre", "poly_id", "origen", "periodo"]]
    result = gpd.GeoDataFrame(fields, geometry=gpd.points_from_xy(x, y), crs=EPSG)
    result.to_file(folder / f"muestras_{period}.gpkg", driver="GPKG", index=False)


def main():
    folder = OUTPUT / "entrenamiento"
    folder.mkdir(parents=True, exist_ok=True)
    cubes, (shape, transform, _, nodata) = load_stacks()
    basin = aoi_mask(shape, transform)
    usable = {p: valid_pixels(cube, nodata) for p, cube in cubes.items()}
    counts = {(p, code): dict.fromkeys(COUNTS, 0) for p in PERIODS for code in CLASSES}

    def tally(period, field, points, sign=1):
        for code, number in points.clase.value_counts().items():
            counts[period, code][field] += sign * int(number)

    samples = {}
    donors = []
    LOG.info("Magnitud = hypot(SAM en radianes / pi, ||a-b|| / (||a||+||b||)). "
             "P2025 debe pasar Otsu y p80 de clase en cada uno de los tres pares por la diferencia OLI/TM.")
    thresholds = migration_thresholds(cubes, basin, nodata)
    for period in ROI:
        raw = roi_pixels(period, basin, transform)
        tally(period, "pix_brutos", raw)
        tally("P1986", "pix_brutos", raw)
        for target in (period, "P1986"):
            tally(target, "descartados_coincidencia", raw.loc[raw.conflicto])
        raw = raw.loc[~raw.conflicto]
        valid = raw.loc[usable[period][raw.fila.to_numpy(), raw.columna.to_numpy()]]
        tally(period, "descartados_nodata", raw.loc[~raw.index.isin(valid.index)])
        tally("P1986", "descartados_nodata", raw.loc[~raw.index.isin(valid.index)])
        clean = trim_mahalanobis(valid, cubes[period], period)
        tally(period, "descartados_mahalanobis", valid.loc[~valid.index.isin(clean.index)])
        tally("P1986", "descartados_mahalanobis", valid.loc[~valid.index.isin(clean.index)])
        samples[period] = clean.assign(origen=f"ROI_{period}")
        available, stable = stable_points(clean, period, cubes, usable, thresholds)
        tally("P1986", "descartados_nodata", clean.loc[~clean.index.isin(available.index)])
        tally("P1986", "descartados_inestabilidad", available.loc[~available.index.isin(stable.index)])
        donors.append(stable.assign(poly_id=period[1:] + "_" + stable.poly_id.astype(str),
                                    origen=f"migrado_desde_{period}"))

    migrated = pd.concat(donors, ignore_index=True)
    unique = remove_migration_overlaps(migrated)
    tally("P1986", "descartados_coincidencia", migrated.loc[~migrated.index.isin(unique.index)])
    samples["P1986"] = trim_mahalanobis(unique, cubes["P1986"], "P1986")
    tally("P1986", "descartados_mahalanobis", unique.loc[~unique.index.isin(samples["P1986"].index)])

    summary = []
    for period in PERIODS:
        points = samples[period]
        save_samples(points, period, transform, folder)
        for code, name in CLASSES.items():
            selected = points.loc[points.clase == code]
            final, polygons = len(selected), selected.poly_id.nunique()
            warning = ""
            if final < 30 or polygons < 2:
                warning = f"ADVERTENCIA: {final} píxeles y {polygons} polígonos (mínimos 30 y 2)"
                LOG.warning("%s %s | %s", period, name, warning)
            count = counts[period, code]
            if final != count["pix_brutos"] - sum(count[key] for key in COUNTS[1:]):
                raise RuntimeError(f"Conteo inconsistente para {period} {name}")
            origins = selected.origen.value_counts()
            summary.append({"periodo": period, "clase": code, "nombre": name, **count,
                            "pix_finales": final, "poligonos_finales": polygons,
                            "migrados_desde_P2001": origins.get("migrado_desde_P2001", 0),
                            "migrados_desde_P2025": origins.get("migrado_desde_P2025", 0),
                            "advertencia": warning})
            LOG.info("%s %s | %d píxeles finales de %d polígonos", period, name, final, polygons)
    pd.DataFrame(summary).to_csv(folder / "resumen_entrenamiento.csv", index=False, encoding="utf-8-sig")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        run(__file__, main)
