"""Cuantifica cobertura, transiciones, confianza y efectos del filtro de mayoría."""

from importlib import import_module
from itertools import combinations

core = import_module("07_entrenamiento_multitemporal")

import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import convolve

CLASSES, LOG, OUTPUT, PERIODS = core.CLASSES, core.LOG, core.OUTPUT, core.PERIODS
RULES = ((5, 1), (5, 3), (2, 3), (3, 2), (3, 6))
FLAG_CODES = {1: "Trayectoria completa sin las señales evaluadas", 2: "Transición de revisión",
              3: "Reversión A→B→A", 4: "Transición de revisión y reversión A→B→A"}


def load_map(path, grid):
    with rasterio.open(path) as src:
        if (src.shape, src.transform, src.crs) != grid or src.count != 1 or src.nodata != 0:
            raise ValueError(f"Grilla o NoData incompatible: {path.name}")
        return src.read(1)


def save_table(folder, name, table):
    table.to_csv(folder / f"{name}.csv", index=False, encoding="utf-8-sig", float_format="%.8f")


def markdown(table):
    def format_cell(value):
        if pd.isna(value):
            return "—"
        if isinstance(value, float):
            return f"{value:.4f}".rstrip("0").rstrip(".")
        return str(value)

    lines = ["| " + " | ".join(table.columns) + " |", "| " + " | ".join("---" for _ in table.columns) + " |"]
    lines.extend("| " + " | ".join(map(format_cell, row)) + " |" for row in table.itertuples(index=False, name=None))
    return "\n".join(lines)


def isolated(values):
    kernel = np.ones((3, 3), dtype=np.uint8)
    kernel[1, 1] = 0
    count = 0
    for code in CLASSES:
        present = values == code
        neighbors = convolve(present.astype(np.uint8), kernel, mode="constant")
        count += np.count_nonzero(present & (neighbors == 0))
    return count


def period_tables(maps, grid, hectares):
    areas, confidence_stats, isolation = [], [], []
    folder = OUTPUT / "clasificacion"
    for period, filtered in maps.items():
        raw = load_map(folder / f"clas_{period}_svm_bruto.tif", grid)
        confidence = load_map(folder / f"confianza_{period}_svm.tif", grid)
        total = np.count_nonzero(filtered)
        if (not total or not np.array_equal(filtered > 0, raw > 0)
                or not np.array_equal(filtered > 0, confidence > 0)):
            raise ValueError(f"Máscaras inconsistentes o sin datos en {period}")
        for variant, values in (("bruto", raw), ("filtrado", filtered)):
            count = isolated(values)
            isolation.append({"periodo": period, "mapa": variant, "pixeles_aislados": count,
                              "pixeles_validos": total, "fraccion_aislados": count / total})
        for code, name in CLASSES.items():
            values = confidence[filtered == code]
            areas.append({"periodo": period, "clase": name, "pixeles": len(values),
                          "area_ha": len(values) * hectares, "porcentaje": 100 * len(values) / total})
            p10, median = np.quantile(values, [0.1, 0.5]).tolist() if len(values) else (None, None)
            confidence_stats.append({"periodo": period, "clase_filtrada": name, "pixeles": len(values),
                                     "mediana": median, "p10": p10})
        LOG.info("%s | %d píxeles válidos | %d cambiaron de clase con el filtro", period, total,
                 np.count_nonzero(raw != filtered))
    return tuple(map(pd.DataFrame, (areas, confidence_stats, isolation)))


def pair_tables(maps, hectares, folder):
    rates, review, coverage = [], [], []
    for first, last in combinations(PERIODS, 2):
        a, b = maps[first], maps[last]
        valid = (a > 0) & (b > 0)
        encoded = 7 * a[valid] + b[valid]
        counts = np.bincount(encoded, minlength=49).reshape(7, 7)[1:, 1:]
        matrix = counts * hectares
        years = int(last[1:]) - int(first[1:])
        frame = pd.DataFrame(matrix, columns=list(CLASSES.values()))
        frame.insert(0, "origen / destino", list(CLASSES.values()))
        save_table(folder, f"transicion_{first}_{last}_ha", frame)
        coverage.append({"periodo_inicial": first, "periodo_final": last, "pixeles_comunes": valid.sum(),
                         "area_comun_ha": valid.sum() * hectares})
        for code, initial, final in zip(CLASSES, matrix.sum(axis=1), matrix.sum(axis=0)):
            rate = np.log(final / initial) / years if initial > 0 and final > 0 else None
            rates.append({"periodo_inicial": first, "periodo_final": last, "clase": CLASSES[code],
                          "area_inicial_ha": initial, "area_final_ha": final, "r_anual": rate,
                          "r_anual_porcentaje": 100 * rate if rate is not None else None})
        for source, target in RULES:
            count = counts[source - 1, target - 1]
            review.append({"tipo": "Transición", "periodos": f"{first}→{last}",
                           "trayectoria": f"{CLASSES[source]}→{CLASSES[target]}",
                           "pixeles": count, "area_ha": count * hectares})
        LOG.info("%s→%s | soporte común %.2f ha", first, last, valid.sum() * hectares)
    return tuple(map(pd.DataFrame, (rates, review, coverage)))


def flag_trajectories(maps, hectares, profile, folder):
    a, b, c = (maps[period] for period in PERIODS)
    complete = (a > 0) & (b > 0) & (c > 0)
    suspicious = np.zeros(a.shape, dtype=bool)
    for first, last in ((a, b), (b, c), (a, c)):
        for source, target in RULES:
            suspicious |= (first == source) & (last == target)
    reversible = complete & (a == c) & (a != b)
    flags = np.where(complete, 1 + suspicious.astype(np.uint8) + 2 * reversible.astype(np.uint8), 0).astype(np.uint8)
    profile.update(count=1, dtype="uint8", nodata=0, compress="lzw", tiled=True, blockxsize=256, blockysize=256)
    with rasterio.open(folder / "banderas_trayectoria.tif", "w", **profile) as output:
        output.write(flags, 1)
        output.update_tags(**{f"codigo_{code}": label for code, label in FLAG_CODES.items()})
    details = []
    for start in CLASSES:
        for middle in CLASSES:
            count = np.count_nonzero(reversible & (a == start) & (b == middle))
            if count:
                details.append({"tipo": "Reversión", "periodos": "P1986→P2001→P2025",
                                "trayectoria": f"{CLASSES[start]}→{CLASSES[middle]}→{CLASSES[start]}",
                                "pixeles": count, "area_ha": count * hectares})
    flag_table = pd.DataFrame([{"codigo": code, "descripcion": label, "pixeles": np.count_nonzero(flags == code),
                               "area_ha": np.count_nonzero(flags == code) * hectares}
                              for code, label in FLAG_CODES.items()])
    return pd.DataFrame(details, columns=["tipo", "periodos", "trayectoria", "pixeles", "area_ha"]), flag_table


def main():
    folder = OUTPUT / "calidad"
    folder.mkdir(parents=True, exist_ok=True)
    with rasterio.open(core.stack_path(PERIODS[0])) as src:
        core.check_stack(src)
        grid = (src.shape, src.transform, src.crs)
        hectares = abs(src.transform.a * src.transform.e - src.transform.b * src.transform.d) / 10_000
        profile = src.profile.copy()
    maps = {p: load_map(OUTPUT / "clasificacion" / f"clas_{p}_svm_filtrado.tif", grid) for p in PERIODS}
    if not all(np.isin(m, [0, *CLASSES]).all() for m in maps.values()):
        raise ValueError("Clases fuera del catálogo de códigos 0 a 6")
    areas, confidence, isolation = period_tables(maps, grid, hectares)
    rates, pair_review, coverage = pair_tables(maps, hectares, folder)
    reversions, flags = flag_trajectories(maps, hectares, profile, folder)
    review = pd.concat([pair_review, reversions], ignore_index=True)
    for name, table in {"areas_por_periodo": areas, "tasas_anuales_cambio": rates,
                        "transiciones_a_revisar": review, "pixeles_aislados": isolation,
                        "confianza_por_clase": confidence}.items():
        save_table(folder, name, table)
    report = f"""# Diagnóstico de calidad de los mapas SVM de Bugalagrande

Los mapas filtrados tienen resolución de 30 m en WGS 84 / UTM 18N (EPSG:32618). Cada píxel ocupa {hectares:.2f} ha proyectadas. Las áreas son conteos de las clases cartografiadas dentro de la cuenca.

## Áreas cartografiadas

El porcentaje se calcula sobre los píxeles válidos del periodo.

{markdown(areas)}

## Transiciones y tasas anuales

Las matrices CSV expresan hectáreas, con clase inicial en filas y final en columnas. Cada par usa la intersección de las máscaras válidas. Las tasas usan las áreas inicial y final en ese mismo soporte, con la fórmula de Puyravaud (2003) y los años centrales. Si alguna de las dos áreas es cero, la tasa logarítmica queda vacía.

{markdown(coverage)}

{markdown(rates)}

## Fragmentación de píxeles y confianza

Un píxel válido es aislado cuando ninguno de sus ocho vecinos comparte su clase. La fracción usa todos los píxeles válidos de cada mapa.

{markdown(isolation)}

La mediana y el p10 resumen la probabilidad máxima del SVM bruto, agrupada por la clase filtrada. En los píxeles reclasificados por el filtro, dicha probabilidad procede de la predicción original. Estas probabilidades se generaron sin calibración independiente.

{markdown(confidence)}

## Puntos a revisar

Las transiciones listadas son alertas para inspeccionar en las imágenes de los periodos correspondientes. Pueden reflejar cambio real, mezclas de coberturas en el píxel, diferencias entre sensores o errores de clasificación. Las reversiones se calculan sobre la intersección de las tres máscaras. Un píxel puede aparecer en varias filas de revisión.

{markdown(review)}

`banderas_trayectoria.tif` codifica las alertas en píxeles observados en los tres periodos. El código 0 corresponde a NoData o cobertura temporal incompleta. Los códigos 2 y 4 incluyen eventos detectados en cualquiera de los tres pares.

{markdown(flags)}

La revisión de P1986 requiere atención al origen migrado de las etiquetas. Las superficies y transiciones quedan sujetas a la validación con datos de referencia independientes.
"""
    (folder / "diagnostico_calidad.md").write_text(report, encoding="utf-8")
    LOG.info("Trayectorias completas %.2f ha | reversiones %.2f ha",
             flags.area_ha.sum(), flags.loc[flags.codigo.isin([3, 4]), "area_ha"].sum())


if __name__ == "__main__":
    core.run(__file__, main)
