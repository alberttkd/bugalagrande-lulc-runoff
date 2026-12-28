"""Repite el diagnóstico y comprueba los productos ráster de v3."""

import json
from importlib import import_module

m = import_module("08b_clasificar_v3")
d = import_module("09_diagnostico_calidad")
v3, core = m.v3, m.core

import numpy as np
import pandas as pd
import rasterio

OUTPUT, LOG, PERIODS, CLASSES = v3.OUTPUT, v3.LOG, v3.PERIODS, v3.CLASSES


def verify_raster(path, grid, values_mask, kind, inventory, variant=None):
    with rasterio.open(path) as src:
        if (src.shape, src.transform, src.crs) != grid or src.crs.to_epsg() != core.EPSG:
            raise ValueError(f"{path.name}: CRS, dimensiones o transformada incompatibles")
        dtype = "float32" if kind == "confianza" else "uint8"
        if src.count != 1 or src.dtypes != (dtype,) or src.nodata != 0 or src.compression.value.upper() != "LZW":
            raise ValueError(f"{path.name}: bandas, tipo, NoData o compresión incompatibles")
        if variant is not None and src.tags().get("variante") != variant:
            raise ValueError(f"{path.name}: metadato de variante incorrecto")
        data = src.read(1)
        if not np.array_equal(data > 0, values_mask):
            raise ValueError(f"{path.name}: máscara de valores incompatible")
        if not np.array_equal(src.read_masks(1) > 0, values_mask):
            raise ValueError(f"{path.name}: máscara GDAL incompatible")
        if kind == "confianza":
            if not np.isfinite(data).all() or data.min() < 0 or data.max() > 1:
                raise ValueError(f"{path.name}: valores fuera de [0,1]")
            values = f"{data[values_mask].min():.8g}–{data[values_mask].max():.8g}"
        else:
            allowed = {"clases": list(CLASSES), "filtro": [1, 2], "trayectoria": [1, 2, 3, 4]}
            actual = np.unique(data)
            if not np.isin(actual, [0, *allowed[kind]]).all():
                raise ValueError(f"{path.name}: códigos desconocidos")
            if kind == "clases":
                palette = src.colormap(1)
                if any(palette[code] != rgba for code, rgba in m.legacy.PALETTE.items()):
                    raise ValueError(f"{path.name}: paleta incompatible")
            values = " ".join(map(str, actual))
        inventory.append({"archivo": str(path.relative_to(OUTPUT)), "variante": variant, "tipo": kind, "epsg":
                          src.crs.to_epsg(), "filas": src.height, "columnas": src.width,
                          "transformada": " ".join(map(str, tuple(src.transform)[:6])), "nodata": int(src.nodata),
                          "dtype": dtype, "compresion": src.compression.value, "valores": values,
                          "pixeles_validos": int(values_mask.sum())})
        return data


def describe_period(period, grid, basin, hectares, decision, inventory):
    folder = OUTPUT / "clasificacion"
    with rasterio.open(core.stack_path(period)) as src:
        core.check_stack(src)
        if (src.shape, src.transform, src.crs) != grid:
            raise ValueError(f"Grilla de referencia incompatible en {period}")
        valid = basin & core.valid_pixels(np.moveaxis(src.read(), 0, -1), src.nodata)
    areas, confidence_stats, isolation, changes = [], [], [], []
    primary = None
    for variant in m.VARIANTS:
        suffix = "" if variant == decision else "_alt"
        base = f"{period}_svm"
        raw = verify_raster(folder / f"clas_{base}_bruto{suffix}.tif", grid, valid,
                            "clases", inventory, variant)
        filtered = verify_raster(folder / f"clas_{base}_filtrado{suffix}.tif", grid, valid,
                                 "clases", inventory, variant)
        confidence = verify_raster(folder / f"confianza_{base}{suffix}.tif", grid, valid,
                                   "confianza", inventory, variant)
        change = verify_raster(folder / f"cambios_filtro_{base}{suffix}.tif", grid, valid,
                               "filtro", inventory, variant)
        if (not np.array_equal(filtered, m.modal_filter(raw))
                or not np.array_equal(change == 2, raw != filtered)):
            raise ValueError(f"{period} {variant}: discrepancia entre filtro y máscara")
        total, changed = int(valid.sum()), int((change == 2).sum())
        changes.append({"periodo": period, "variante": variant, "pixeles_validos": total,
                        "pixeles_cambiados": changed, "porcentaje_cambiado": 100 * changed / total})
        for state, values in (("bruto", raw), ("filtrado", filtered)):
            isolated = d.isolated(values)
            isolation.append({"periodo": period, "variante": variant, "mapa": state, "pixeles_aislados": isolated,
                              "pixeles_validos": total, "fraccion_aislados": isolated / total})
        for code, name in CLASSES.items():
            n = int((filtered == code).sum())
            areas.append({"periodo": period, "variante": variant, "clase": name, "pixeles": n,
                          "area_ha": n * hectares, "porcentaje": 100 * n / total})
            selected = raw == code
            probs = confidence[selected]
            p10, median = np.quantile(probs, [0.1, 0.5]).tolist() if len(probs) else (None, None)
            confidence_stats.append({"periodo": period, "variante": variant, "clase_bruta": name,
                                     "pixeles": len(probs), "mediana": median, "p10": p10,
                                     "pixeles_cambiados": int((selected & (change == 2)).sum())})
        if variant == decision:
            primary = filtered
        LOG.info("%s %s | %d píxeles válidos | %d cambios por el filtro | 4 TIF verificados",
                 period, variant, total, changed)
    return primary, [areas, confidence_stats, isolation, changes]


def main():
    folder = OUTPUT / "calidad"
    folder.mkdir(parents=True, exist_ok=True)
    with rasterio.open(core.stack_path(PERIODS[0])) as src:
        core.check_stack(src)
        grid = (src.shape, src.transform, src.crs)
        profile = src.profile.copy()
        hectares = abs(src.transform.a * src.transform.e) / 10_000
    basin = core.aoi_mask(*grid[:2])
    decisions = json.loads((OUTPUT / "metricas" / "seleccion_variantes.json").read_text(encoding="utf-8"))
    maps, inventory = {}, []
    rows = ([], [], [], [])
    for item in decisions:
        period, variant = item["periodo"], item["elegida"]
        maps[period], data = describe_period(period, grid, basin, hectares, variant, inventory)
        for group, table in zip(rows, data):
            group.extend(table)
    areas, confidence, isolation, changes = map(pd.DataFrame, rows)
    rates, pair_review, coverage = d.pair_tables(maps, hectares, folder)
    reversions, flags = d.flag_trajectories(maps, hectares, profile, folder)
    complete = np.logical_and.reduce([maps[period] > 0 for period in PERIODS])
    data = verify_raster(folder / "banderas_trayectoria.tif", grid, complete, "trayectoria", inventory)
    if not np.array_equal(np.bincount(data.ravel(), minlength=5)[1:], flags.pixeles.to_numpy()):
        raise ValueError("El ráster de trayectorias difiere de su tabla")
    review = pd.concat([pair_review, reversions], ignore_index=True)
    tables = {"areas_por_periodo": areas, "tasas_anuales_cambio": rates, "transiciones_a_revisar": review,
              "pixeles_aislados": isolation, "confianza_por_clase": confidence, "cambios_filtro": changes,
              "soporte_comun": coverage, "verificacion_tif": pd.DataFrame(inventory)}
    for name, table in tables.items():
        d.save_table(folder, name, table)
    alerts = pd.read_csv(OUTPUT / "metricas" / "alertas_topograficas.csv")
    alert_columns = ["periodo", "variante", *[f"pct_{name}" for name, _ in m.ALERTS]]
    report = f"""# Diagnóstico de calidad v3

Los mapas tienen resolución de 30 m en WGS 84 / UTM 18N (EPSG:32618).
Cada píxel ocupa {hectares:.2f} ha proyectadas. El soporte es AOI ∩ stack válido.
Las transiciones y tasas usan los mapas v3 seleccionados, en la intersección
de coberturas de cada par. Las tasas logarítmicas quedan vacías si falta alguna de las dos áreas.

## Coberturas cartografiadas

{d.markdown(areas)}

## Transiciones y tasas anuales

{d.markdown(coverage)}

{d.markdown(rates)}

## Filtro y confianza

La moda 3×3 omite NoData y conserva la clase central en caso de empate.
En la máscara de cambios, 0 indica NoData, 1 permanencia y 2 cambio de clase.
La confianza registra la probabilidad asignada por el SVM a su etiqueta bruta.
La mediana y el percentil 10 se agrupan por esa clase. La calibración de SVC es interna.

{d.markdown(changes)}

{d.markdown(isolation)}

{d.markdown(confidence)}

## Puntos a revisar

Las tasas de alerta dividen los centros señalados por el total de su clase en cada mapa filtrado.
Las cotas y la pendiente sirven para priorizar inspecciones con evidencia de referencia.

{d.markdown(alerts[alert_columns])}

Las trayectorias de revisión pueden reflejar cambio real, mezclas dentro de un píxel,
diferencias entre sensores o errores de clasificación. Un centro puede aparecer en varias filas.
La máscara de trayectorias usa el soporte común de los tres periodos.

{d.markdown(review)}

{d.markdown(flags)}

Las etiquetas de P1986 se migraron por estabilidad espectral. La exactitud de los mapas,
las áreas ajustadas y sus incertidumbres requieren referencias independientes.
El inventario `verificacion_tif.csv` registra las comprobaciones de los {len(inventory)} GeoTIFF.
"""
    (folder / "diagnostico_calidad.md").write_text(report, encoding="utf-8")
    LOG.info("%d GeoTIFF verificados | %d centros con soporte en los tres periodos", len(inventory), complete.sum())


if __name__ == "__main__":
    v3.run(__file__, main)
