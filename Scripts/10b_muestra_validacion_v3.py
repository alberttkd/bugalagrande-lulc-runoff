"""Muestreo aleatorio simple sin reemplazo por clase del mapa y marco elegible."""

import json
from importlib import import_module

v3 = import_module("07b_entrenamiento_v3")
diagnostics = import_module("09_diagnostico_calidad")
core = v3.core

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import shapely
from rasterio.transform import rowcol, xy
from scipy.spatial import cKDTree

OUTPUT, LOG, PERIODS, CLASSES = v3.OUTPUT, v3.LOG, v3.PERIODS, v3.CLASSES
LABELS = np.array(list(CLASSES))
BUFFER, MIN_CLASS, TARGET_SE = 60, 50, 0.01
ASSUMED_U = np.array([0.85, 0.70, 0.85, 0.85, 0.70, 0.70])


def allocate(population):
    weight = population / population.sum()
    variance = weight**2 * ASSUMED_U * (1 - ASSUMED_U)
    quota = np.minimum(population, MIN_CLASS)
    present = population > 0

    def expected_se():
        return np.sqrt(np.sum(variance[present] * (1 / quota[present] - 1 / population[present])))

    # Al cubrir los mínimos, cada punto adicional maximiza la reducción de la varianza planificada.
    while expected_se() > TARGET_SE:
        available = quota < population
        indices = np.flatnonzero(available)
        reduction = variance[indices] / (quota[indices] * (quota[indices] + 1))
        quota[indices[reduction.argmax()]] += 1
    return quota, weight, expected_se()


def verify_sample(path, values, affine, tree, selected, eligible_counts, quota):
    frame = gpd.read_file(path)
    row, col = map(np.asarray, rowcol(affine, frame.geometry.x, frame.geometry.y))
    expected_x, expected_y = xy(affine, row, col)
    if (frame.crs.to_epsg() != core.EPSG or len(frame) != quota.sum() or not frame.clase_ref.isna().all()
            or frame.id.duplicated().any() or frame.geometry.duplicated().any()
            or not np.array_equal(frame.geometry.x, expected_x) or not np.array_equal(frame.geometry.y, expected_y)
            or not np.array_equal(row * values.shape[1] + col, selected)
            or not np.array_equal(frame.clase_mapa, values[row, col])
            or not np.array_equal(np.bincount(frame.clase_mapa, minlength=7)[1:], quota)
            or not np.allclose(frame.peso_estrato, eligible_counts[frame.clase_mapa - 1] / eligible_counts.sum())
            or not np.allclose(frame.pi_inclusion, quota[frame.clase_mapa - 1] /
                               eligible_counts[frame.clase_mapa - 1])):
        raise ValueError(f"{path.name}: geometrías, códigos, etiquetas o pesos incompatibles")
    geometry = frame.geometry.to_numpy()
    if tree.query(geometry, predicate="dwithin", distance=BUFFER).size:
        raise ValueError(f"{path.name}: centro dentro del búfer de entrenamiento")
    closest_roi = float(tree.query_nearest(geometry, return_distance=True)[1].min())
    coords = np.column_stack((frame.geometry.x, frame.geometry.y))
    closest_sample = float(cKDTree(coords).query(coords, k=2)[0][:, 1].min()) if len(coords) > 1 else None
    return closest_roi, closest_sample


def select(period, rois, folder, rng):
    folder_map = OUTPUT / "clasificacion"
    with rasterio.open(core.stack_path(period)) as stack:
        core.check_stack(stack)
        grid = stack.shape, stack.transform, stack.crs
    affine = grid[1]
    values = diagnostics.load_map(folder_map / f"clas_{period}_svm_filtrado.tif", grid)
    row, col = np.nonzero(values)
    if not len(row) or not np.isin(values[row, col], LABELS).all():
        raise ValueError(f"{period}: mapa de cobertura vacío o con clases desconocidas")
    x, y = xy(affine, row, col)
    centers = shapely.points(x, y)
    tree = shapely.STRtree(rois)
    excluded, _ = tree.query(centers, predicate="dwithin", distance=BUFFER)
    allowed = np.ones(len(row), dtype=bool)
    allowed[excluded] = False
    codes = values[row, col]
    counts = np.bincount(codes, minlength=7)[1:]
    eligible = codes[allowed]
    n = np.bincount(eligible, minlength=7)[1:]
    if not len(eligible):
        raise ValueError(f"{period}: marco elegible vacío")
    quota, weight, expected_se = allocate(n)
    chosen = np.concatenate([rng.choice(np.flatnonzero(eligible == code), size=qty, replace=False)
                             for code, qty in zip(LABELS, quota)])
    selected_codes = eligible[chosen]
    frame = gpd.GeoDataFrame({"id": np.arange(1, len(chosen) + 1), "clase_mapa": selected_codes,
                              "clase_ref": pd.array([pd.NA] * len(chosen), dtype="Int16"),
                              "peso_estrato": weight[selected_codes - 1],
                              "pi_inclusion": quota[selected_codes - 1] / n[selected_codes - 1]},
                             geometry=centers[allowed][chosen], crs=core.EPSG)
    path = folder / f"puntos_validacion_{period}.gpkg"
    frame.to_file(path, layer=path.stem, driver="GPKG", index=False)
    selected = (row[allowed] * grid[0][1] + col[allowed])[chosen]
    closest_roi, closest_sample = verify_sample(path, values, affine, tree, selected, n, quota)
    LOG.info("%s | %d puntos de %d elegibles | EE previsto %.6f | mínimo al ROI %.2f m | entre puntos %s m",
             period, len(chosen), len(eligible), expected_se, closest_roi, closest_sample)
    strata = pd.DataFrame({"periodo": period, "clase": list(CLASSES.values()), "pixeles_mapa": counts,
                           "N_h_elegible": n, "W_h_elegible": weight, "U_h_supuesta": ASSUMED_U,
                           "n_h_muestra": quota,
                           "pi_h": np.divide(quota, n, out=np.zeros(len(n), dtype=float), where=n > 0)})
    metrics = {"periodo": period, "pixeles_mapa": len(codes), "pixeles_elegibles": len(eligible),
               "pct_mapa_excluido": 100 * (1 - len(eligible) / len(codes)), "n_muestra": len(chosen),
               "ee_oa_previsto": expected_se, "distancia_min_roi_m": closest_roi,
               "distancia_min_entre_puntos_m": closest_sample}
    return strata, metrics


def write_readme(folder, strata, summary):
    report = f"""# Muestra de validación de Bugalagrande v3

## Diseño e inferencia

El marco elegible de cada periodo contiene centros con clase válida en el mapa final filtrado
y a más de 60 m de cualquier ROI de entrenamiento. En P1986 se usan los ROIs de ambos orígenes.
La inferencia directa cubre ese marco. El área elegible es su número de centros × 0,09 ha.

Dentro de cada clase se hizo muestreo aleatorio simple sin reemplazo con semilla 42.
Cada centro del estrato tiene inclusión `pi_inclusion = n_h/N_h`. Los estratos se muestrean
por separado. Se retiró la restricción de 150 m entre puntos para conservar este diseño.
`peso_estrato = W_h = N_h/Σ N_h` expresa el peso de área del estrato elegible.

Se planificó un error estándar de exactitud global de 0,01 con exactitudes de usuario supuestas
de 0,85 en Bosque, Páramo y Pastos y 0,70 en Agua, Urbano y Cultivo. El mínimo por estrato es
50 centros o el censo si quedan menos. Cada punto adicional se asignó al estrato que más reduce
`Σ W_h² U_h(1 − U_h)(1/n_h − 1/N_h)`, con corrección por población finita.
El error estándar esperado corresponde a esos supuestos de planificación.

{diagnostics.markdown(summary)}

{diagnostics.markdown(strata)}

## Etiquetado independiente en QGIS

1. Abra el GeoPackage y oculte el mapa clasificado y `clase_mapa` al interpretar. Mantenga `id`,
   geometría y campos de diseño. Use referencias independientes correspondientes a 1984–1988,
   1999–2003 o 2024–2026, según el periodo. Evalúe la cobertura en el soporte del píxel de 30 m.
2. Escriba en `clase_ref` 1 Bosque, 2 Agua, 3 Páramo, 4 Pastos, 5 Urbano o 6 Cultivo.
   Registre la fuente y fecha. Si falta evidencia, deje `clase_ref` vacía y registre el motivo.
   Las referencias se entregan vacías.

## Cálculos con las referencias

Por cada estrato de mapa h y clase de referencia j, calcule `q_hj = n_hj/n_h` y la
celda ponderada `p_hj = W_h q_hj`. Evalúe la no respuesta por estrato antes de estimar.
La exactitud global es `Σ p_hh`, la del usuario es `p_hh/W_h` y la del productor es
`p_jj/Σ_h p_hj`. El área ajustada de referencia j es `Σ_h p_hj` por el área elegible.

Para OA use `q_h = q_hh` y para una proporción de área use `q_h = q_hj`.
Con todas las referencias y `n_h > 1` en los estratos no censados, el error estándar es
`√Σ_h[W_h²(1 − n_h/N_h) q_h(1 − q_h)/(n_h − 1)]`. Un estrato censado aporta varianza cero.
El IC aproximado del 95 % es la estimación ± 1,96 veces su error estándar. Para el área,
multiplique el error estándar de la proporción por el área elegible.
La extrapolación al área excluida por el búfer requeriría su propio diseño y referencia.
"""
    (folder / "README_validacion.md").write_text(report, encoding="utf-8")


def main():
    folder = OUTPUT / "validacion"
    folder.mkdir(parents=True, exist_ok=True)
    rois = {period: core.read_polygons(path).geometry.to_numpy() for period, path in core.ROI.items()}
    rois["P1986"] = np.concatenate(list(rois.values()))
    selections = [select(period, rois[period], folder, np.random.default_rng(seed))
                  for period, seed in zip(PERIODS, np.random.SeedSequence(v3.SEED).spawn(len(PERIODS)))]
    strata = pd.concat([frame for frame, _ in selections], ignore_index=True)
    summary = pd.DataFrame([record for _, record in selections])
    v3.write_csv(strata, folder / "estratos_validacion.csv")
    v3.write_csv(summary, folder / "resumen_validacion.csv")
    write_readme(folder, strata, summary)


if __name__ == "__main__":
    v3.run(__file__, main)
