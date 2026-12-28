"""Diseña puntos de referencia sin asignar etiquetas de validación."""

from collections import defaultdict
from importlib import import_module

core = import_module("07_entrenamiento_multitemporal")

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import shapely
from rasterio.transform import xy
from scipy.spatial import cKDTree

CLASSES, LOG, OUTPUT, PERIODS = core.CLASSES, core.LOG, core.OUTPUT, core.PERIODS
LABELS = np.array(list(CLASSES))
MIN_CLASS, DISTANCE, BUFFER = 50, 150, 60
TARGET_SE = 0.01
ASSUMED_U = np.array([0.85, 0.70, 0.85, 0.85, 0.70, 0.70])


def sample_sizes(map_counts):
    population = map_counts.sum()
    weights = map_counts / population
    stdev = np.sqrt(ASSUMED_U * (1 - ASSUMED_U))
    numerator = (weights @ stdev) ** 2
    total = int(np.ceil(numerator / (TARGET_SE**2 + (weights @ stdev**2) / population)))
    total = max(total, len(LABELS) * MIN_CLASS)
    allocation_weights = weights * stdev
    active = np.ones(len(LABELS), dtype=bool)
    quotas = np.zeros(len(LABELS), dtype=int)
    while active.any():
        eligible = np.flatnonzero(active)
        ideal = (total - quotas.sum()) * allocation_weights[active] / allocation_weights[active].sum()
        small = ideal < MIN_CLASS
        if small.any():
            quotas[eligible[small]] = MIN_CLASS
            active[eligible[small]] = False
            continue
        quota = np.floor(ideal).astype(int)
        leftover = total - quotas.sum() - quota.sum()
        quota[np.argsort(-(ideal - quota), kind="stable")[:leftover]] += 1
        quotas[eligible] = quota
        break
    return total, quotas, weights


def sample_points(eligible_rows, eligible_cols, codes, quotas, pixel_size, rng):
    pools = [np.flatnonzero(codes == code) for code in LABELS]
    order = np.argsort([len(pool) / quota for pool, quota in zip(pools, quotas)], kind="stable")
    cell_size = DISTANCE / pixel_size
    minimum_squared = cell_size**2
    best = None
    best_score = (-1, -1)
    for _ in range(24):
        selected = [[] for _ in LABELS]
        occupied = defaultdict(list)
        for index in order:
            for candidate in rng.permutation(pools[index]):
                row, col = int(eligible_rows[candidate]), int(eligible_cols[candidate])
                cell_row, cell_col = int(row / cell_size), int(col / cell_size)
                if any((row - r)**2 + (col - c)**2 < minimum_squared
                       for i in range(cell_row - 1, cell_row + 2)
                       for j in range(cell_col - 1, cell_col + 2)
                       for r, c in occupied[i, j]):
                    continue
                occupied[cell_row, cell_col].append((row, col))
                selected[index].append(candidate)
                if len(selected[index]) == quotas[index]:
                    break
        achieved = np.array([len(group) for group in selected])
        score = (np.minimum(achieved, MIN_CLASS).sum(), achieved.sum())
        if score > best_score:
            best, best_score = selected, score
        if np.array_equal(achieved, quotas):
            break
    return np.concatenate([np.asarray(group, dtype=int) for group in best])


def design(period, rois, folder, rng):
    path = OUTPUT / "clasificacion" / f"clas_{period}_svm_filtrado.tif"
    with rasterio.open(path) as src, rasterio.open(core.stack_path(period)) as stack:
        core.check_stack(stack)
        if ((src.shape, src.transform, src.crs) != (stack.shape, stack.transform, stack.crs)
                or src.nodata != 0):
            raise ValueError(f"El mapa {path.name} no coincide con la grilla de su stack")
        values = src.read(1)
        transform = src.transform
    if not np.isin(values, [0, *CLASSES]).all() or not np.any(values):
        raise ValueError(f"Mapa vacío o con clases desconocidas: {path.name}")
    row, col = np.nonzero(values)
    codes = values[row, col]
    x, y = xy(transform, row, col)
    centers = shapely.points(x, y)
    tree = shapely.STRtree(rois)
    excluded, _ = tree.query(centers, predicate="dwithin", distance=BUFFER)
    allowed = np.ones(len(centers), dtype=bool)
    allowed[excluded] = False
    map_counts = np.bincount(codes, minlength=7)[1:]
    target, quotas, map_weights = sample_sizes(map_counts)
    codes = codes[allowed]
    eligible_counts = np.bincount(codes, minlength=7)[1:]
    if not eligible_counts.sum():
        raise ValueError(f"{period}: el buffer eliminó todos los centros elegibles")
    weights = eligible_counts / eligible_counts.sum()
    selected = sample_points(row[allowed], col[allowed], codes, quotas, transform.a, rng)
    coords = np.column_stack((x[allowed][selected], y[allowed][selected]))
    selected_centers = centers[allowed][selected]
    if len(coords) < 2:
        raise ValueError(f"{period}: menos de dos centros de validación elegibles separados")
    minimum = float(cKDTree(coords).query(coords, k=2)[0][:, 1].min())
    minimum_roi = float(tree.query_nearest(selected_centers, return_distance=True)[1].min())
    if minimum < DISTANCE - 1e-8 or minimum_roi <= BUFFER:
        raise RuntimeError(f"{period}: la muestra no cumple las distancias mínimas")
    selected_codes = codes[selected]
    frame = gpd.GeoDataFrame({"id": np.arange(1, len(coords) + 1), "clase_mapa": selected_codes,
                              "clase_ref": pd.array([pd.NA] * len(coords), dtype="Int16"),
                              "peso_estrato": weights[selected_codes - 1]},
                             geometry=selected_centers, crs=core.EPSG)
    frame.to_file(folder / f"puntos_validacion_{period}.gpkg", driver="GPKG", index=False)
    counts = np.bincount(selected_codes, minlength=7)[1:]
    LOG.info("%s | n objetivo %d | n alcanzado %d | distancia mínima %.2f m | distancia mínima al ROI %.2f m",
             period, target, len(frame), minimum, minimum_roi)
    rows = []
    for index, code in enumerate(LABELS):
        LOG.info("%s %s | mapa %d | elegibles %d | objetivo %d | seleccionados %d",
                 period, CLASSES[code], map_counts[index], eligible_counts[index], quotas[index], counts[index])
        if counts[index] != quotas[index]:
            LOG.warning("ADVERTENCIA %s %s: se alcanzaron %d de %d puntos con buffer y separación",
                        period, CLASSES[code], counts[index], quotas[index])
        rows.append((CLASSES[code], map_counts[index], eligible_counts[index], f"{map_weights[index]:.6f}",
                     f"{weights[index]:.6f}", quotas[index], counts[index]))
    return target, len(frame), minimum, minimum_roi, rows


def write_readme(folder, designs):
    sections = []
    for period, (target, observed, minimum, minimum_roi, rows) in designs.items():
        lines = [f"### {period}", "", f"Tamaño objetivo {target}, obtenido {observed}. Separación observada mínima "
                 f"de {minimum:.2f} m. Distancia observada mínima al ROI más cercano de {minimum_roi:.2f} m.", "",
                 "| Clase | Píxeles mapa | Píxeles elegibles | W mapa | W elegible | n objetivo | n obtenido |",
                 "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
        lines.extend("| " + " | ".join(map(str, row)) + " |" for row in rows)
        sections.append("\n".join(lines))
    tables = "\n\n".join(sections)
    report = f"""# Muestra de validación de Bugalagrande

## Etiquetado en QGIS

1. Abra el GeoPackage del periodo y active la edición de atributos. Mantenga el `id`, la geometría, `clase_mapa` y `peso_estrato`. Para evitar sesgo de interpretación, oculte `clase_mapa` y el mapa clasificado durante el etiquetado.
2. Examine evidencia de referencia independiente, de mayor detalle cuando esté disponible, y de fecha coherente con el compuesto. Use 1984–1988 para P1986, 1999–2003 para P2001 y 2024–2026 para P2025. Interprete la cobertura en el soporte del píxel de 30 m. Registre la fuente y fecha de cada etiqueta. Si falta evidencia, deje `clase_ref` vacía y documente el motivo del dato faltante.
3. En `clase_ref` escriba 1 Bosque, 2 Agua, 3 Páramo, 4 Pastos, 5 Urbano o 6 Cultivo. Guarde la edición. Las capas se entregan con `clase_ref` nula.

## Diseño

El tamaño total por periodo sigue a Olofsson et al. (2014), con `S(Ô) = 0,01`. Para cada estrato `h`, `U_h` es 0,85 en Bosque, Páramo y Pastos, y 0,70 en Agua, Urbano y Cultivo. Se calcula `S_h = √(U_h(1 − U_h))` y `n = techo[(Σ W_h S_h)² / (S(Ô)² + Σ W_h S_h² / N)]`, con `W_h` obtenido del mapa y `N` igual a sus píxeles válidos. El reparto usa `W_h S_h`, con un mínimo objetivo de 50 puntos por clase.

El marco elegible excluye centros a 60 m o menos de los ROIs de entrenamiento. Para P1986 se usan los ROIs de ambos orígenes. Dentro de cada clase se aleatorizaron los centros elegibles con semilla 42. Se priorizaron las clases con menos centros por cupo y se rechazaron candidatos a menos de 150 m de otro punto. `peso_estrato` es la proporción exacta de píxeles elegibles del estrato sobre el total elegible de ese periodo.

{tables}

## Cálculos después del etiquetado

1. Para cada clase del mapa `h` y clase de referencia `j`, cuente `n_hj`. Con `n_h` puntos interpretados y `q_hj = n_hj/n_h`, forme la matriz ponderada `p_hj = W_h q_hj`. Para el marco elegible use `W_h` de `peso_estrato`. Documente y evalúe la no respuesta por estrato antes de estimar.
2. La exactitud global es `Σ p_hh`. La exactitud de usuario de la clase `h` es `p_hh/W_h`. La exactitud de productor de la clase `j` es `p_jj/Σ_h p_hj`. El área ajustada de referencia `j` es el área total elegible multiplicada por `Σ_h p_hj`. Cada centro representa 0,09 ha de la grilla para calcular esa área total.
3. Para cada cantidad basada en proporciones, estime el error estándar estratificado como `√Σ_h[W_h²(1 − n_h/N_h) q_h(1 − q_h)/(n_h − 1)]`, con `N_h` igual al número de píxeles elegibles del estrato y `n_h > 1`. Use `q_hh` para exactitud global y `q_hj` para el área ajustada de la clase `j`, multiplicando el último error por el área total elegible. El IC aproximado del 95 % es la estimación ± 1,96 veces su error estándar.

La separación espacial y el orden de aceptación pueden afectar las probabilidades de inclusión. Los IC que usan la fórmula de muestreo aleatorio simple por estrato son aproximaciones para este diseño. La inferencia directa queda limitada al marco elegible. Aplicar los pesos del mapa completo requiere justificar representatividad en las áreas excluidas o validarlas por separado.
"""
    (folder / "README_validacion.md").write_text(report, encoding="utf-8")


def main():
    folder = OUTPUT / "validacion"
    folder.mkdir(parents=True, exist_ok=True)
    rois = {period: core.read_polygons(path).geometry.to_numpy() for period, path in core.ROI.items()}
    rois["P1986"] = np.concatenate(list(rois.values()))
    rng = np.random.default_rng(core.SEED)
    designs = {period: design(period, rois[period], folder, rng) for period in PERIODS}
    write_readme(folder, designs)


if __name__ == "__main__":
    core.run(__file__, main)
