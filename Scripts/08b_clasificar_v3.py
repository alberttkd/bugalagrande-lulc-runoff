"""Compara dos SVM con validación espacial anidada y clasifica la cuenca."""

import json
import os
from contextlib import ExitStack
from importlib import import_module
from itertools import product
from tempfile import TemporaryDirectory

v3 = import_module("07b_entrenamiento_v3")
legacy = import_module("08_clasificar_periodos")
core = v3.core

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from joblib import Parallel, delayed
from scipy.ndimage import convolve
from scipy.spatial import cKDTree
from sklearn.metrics import confusion_matrix
from sklearn.model_selection import StratifiedGroupKFold
from threadpoolctl import threadpool_limits

CLASSES, LOG, OUTPUT, SEED = v3.CLASSES, v3.LOG, v3.OUTPUT, v3.SEED
LABELS = np.array(list(CLASSES))
DEM = core.ROOT.parent / "DEM_Copernicus_GLO30" / "DEM_GLO30_32618_grilla_stack.tif"
PARAMETERS = list(product((1, 10, 100), ("scale", 0.01, 0.1)))
DEFAULT = (1, "scale")
VARIANTS = {"espectral": 11, "topo": 16}
CV_LABEL = "CV anidada por sitio con búfer de 300 m. Etiquetas de ROI o migradas."
ALERTS = (("agua_pendiente_gt30", 2), ("paramo_elevacion_lt3000", 3), ("cultivo_elevacion_gt3000", 6))


def terrain(grid):
    with rasterio.open(DEM) as src:
        if (src.shape, src.transform, src.crs) != grid or src.count != 1:
            raise ValueError(f"DSM incompatible con los stacks: {DEM}")
        z = src.read(1, masked=True).astype(np.float32).filled(np.nan)
    pixel = grid[1].a
    valid = np.isfinite(z)
    filled = np.where(valid, z, 0)
    kernel = np.array([[-1, 0, 1], [-2, 0, 2], [-1, 0, 1]]) / (8 * pixel)
    # Los signos de convolución dan las componentes este y norte de la bajada.
    # Para Horn, completa el collar exterior de un píxel por extrapolación lineal.
    # Una celda interior NoData sigue invalidando su vecindad.
    padded = np.pad(z, 1, mode="edge")
    padded[0] = 2 * padded[1] - padded[2]
    padded[-1] = 2 * padded[-2] - padded[-3]
    padded[:, 0] = 2 * padded[:, 1] - padded[:, 2]
    padded[:, -1] = 2 * padded[:, -2] - padded[:, -3]
    east = convolve(padded, kernel, mode="constant")[1:-1, 1:-1]
    north = convolve(padded, -kernel.T, mode="constant")[1:-1, 1:-1]
    complete = convolve(np.isfinite(padded).astype(np.uint8), np.ones((3, 3)),
                        mode="constant")[1:-1, 1:-1] == 9
    gradient = np.hypot(east, north)
    slope = np.rad2deg(np.arctan(gradient))
    aspect = [np.divide(component, gradient, out=np.zeros_like(component), where=gradient > 0)
              for component in (east, north)]
    for array in (slope, *aspect):
        array[~complete] = np.nan
    radius = int(np.ceil(300 / pixel))
    row, col = np.ogrid[-radius:radius + 1, -radius:radius + 1]
    neighbors = (row**2 + col**2 <= (300 / pixel)**2) & ((row != 0) | (col != 0))
    support = convolve(valid.astype(np.int16), neighbors, mode="constant")
    total = convolve(filled, neighbors, mode="constant")
    mean = np.divide(total, support, out=np.full_like(z, np.nan), where=support > 0)
    return np.stack((z, slope, *aspect, z - mean), axis=-1)


def buffer_training(xy, train, test):
    distance, _ = cKDTree(xy[test]).query(xy[train], k=1)
    return train[distance > v3.DISTANCE]


def site_counts(y, sites, indices):
    return {int(code): int(np.unique(sites[indices[y[indices] == code]]).size) for code in LABELS}


def grouped_splits(y, sites, indices, maximum, possible):
    """Escoge la partición SGKF con más estratos representados y menor desequilibrio."""
    partitions = min(maximum, np.unique(sites[indices]).size, len(indices))
    if partitions < 2:
        return []
    rng = np.random.default_rng(SEED)
    seeds = [SEED, *rng.integers(np.iinfo(np.int32).max, size=11).tolist()]
    counts = np.bincount(y[indices[possible[indices]]], minlength=7)[1:]
    candidate_sites = site_counts(y, sites, indices[possible[indices]])
    replicated = np.array(list(candidate_sites.values())) >= 2
    for n in range(partitions, 1, -1):
        best, selected = None, []
        for seed in seeds:
            splitter = StratifiedGroupKFold(n_splits=n, shuffle=True, random_state=seed)
            splits = [(indices[a], indices[b]) for a, b in splitter.split(indices, y[indices], sites[indices])]
            heldout = np.array([np.bincount(y[test[possible[test]]], minlength=7)[1:] for _, test in splits])
            if not (heldout.sum(axis=1) > 0).all():
                continue
            absent_train = ((heldout == counts) & replicated).sum()
            absent_test = ((heldout == 0) & replicated).sum()
            shares = heldout / np.maximum(counts, 1)
            score = (absent_train, absent_test, float(shares.std(axis=0).sum()))
            if best is None or score < best:
                best, selected = score, splits
        if selected:
            return selected
    return []


class Samples:
    def __init__(self, period, cube, topo, grid, folder):
        self.period = period
        self.points = gpd.read_file(folder / f"candidatos_{period}.gpkg")
        if self.points.crs.to_epsg() != core.EPSG:
            raise ValueError(f"CRS de candidatos incorrecto en {period}")
        row, col = self.points.fila.to_numpy(), self.points.columna.to_numpy()
        self.xy = np.column_stack((self.points.geometry.x, self.points.geometry.y))
        x, y = rasterio.transform.xy(grid[1], row, col)
        if not np.array_equal(self.xy, np.column_stack((x, y))):
            raise ValueError(f"Centros de candidatos fuera de la grilla de {period}")
        self.x = np.concatenate((cube[row, col], topo[row, col]), axis=1)
        self.cube = cube
        self.y = self.points.clase.to_numpy()
        self.sites = self.points.sitio_id.to_numpy()
        self.indices = np.arange(len(self.y))
        self.possible = np.ones(len(self.y), dtype=bool)
        if period == "P1986":
            self.magnitude = self.points[list(v3.MAGNITUDES)].to_numpy()
            otsu = json.loads((folder / "otsu.json").read_text(encoding="utf-8"))
            self.otsu = np.array([otsu[key] for key in v3.MAGNITUDES])
            self.possible = np.all(np.isnan(self.magnitude) | (self.magnitude <= self.otsu), axis=1)

    def migrate(self, train, test):
        if self.period != "P1986":
            return train, test, []
        output = [self.possible[train].copy(), self.possible[test].copy()]
        sources = self.points.fuente.to_numpy()
        fallback = []
        for source, columns in v3.ORIGIN_COLUMNS.items():
            for code in LABELS:
                a = (sources[train] == source) & (self.y[train] == code)
                b = (sources[test] == source) & (self.y[test] == code)
                if a.any():
                    caps = np.quantile(self.magnitude[train[a]][:, columns], 0.8, axis=0)
                    for indices, mask, keep in ((train, a, output[0]), (test, b, output[1])):
                        keep[mask] &= (self.magnitude[indices[mask]][:, columns] <= caps).all(axis=1)
                elif b.any():
                    fallback.append(f"{source} {CLASSES[code]}")
        selected = []
        for indices, keep in zip((train, test), output):
            # Los registros se guardan por origen. En duplicados de clase se prioriza P2001.
            unique = ~self.points.centro.iloc[indices[keep]].duplicated()
            selected.append(indices[keep][unique.to_numpy()])
        return *selected, fallback

    def clean_training(self, indices, context):
        selected = self.points.iloc[indices]
        # Reutiliza el corte chi cuadrado de v2. Los índices devueltos identifican filas originales.
        clean = core.trim_mahalanobis(selected, self.cube, context)
        sampled = legacy.stratified_indices(clean)
        return clean.index.to_numpy(), sampled.astype(int)

    def prepare_fold(self, split, context):
        train, test = split
        if np.intersect1d(self.sites[train], self.sites[test]).size:
            raise RuntimeError(f"{context}: sitios compartidos entre ajuste y prueba")
        buffered = buffer_training(self.xy, train, test)
        migrated_train, migrated_test, fallback = self.migrate(buffered, test)
        clean, sampled = self.clean_training(migrated_train, context)
        if not len(migrated_test) or np.unique(self.y[sampled]).size < 2:
            LOG.warning("%s | pliegue sin prueba o con menos de dos clases de ajuste", context)
        min_distance = (float(cKDTree(self.xy[migrated_test]).query(self.xy[sampled], k=1)[0].min())
                        if len(migrated_test) and len(sampled) else None)
        if min_distance is not None and min_distance <= v3.DISTANCE:
            raise RuntimeError(f"{context}: fuga espacial")
        info = {"centros_ajuste_pre_buffer": len(train), "retirados_buffer": len(train) - len(buffered),
                "centros_ajuste_pre_mcd": len(migrated_train), "centros_ajuste_post_mcd": len(clean),
                "centros_ajuste_modelo": len(sampled), "centros_prueba_preseleccion": len(test),
                "centros_prueba_evaluables": len(migrated_test), "distancia_minima_m": min_distance,
                "prueba_migracion_solo_otsu": fallback, "sitios_prueba": sorted(set(self.sites[test])),
                "sitios_ajuste_por_clase": site_counts(self.y, self.sites, sampled),
                "sitios_prueba_por_clase": site_counts(self.y, self.sites, migrated_test)}
        LOG.info("%s | búfer retiró %d | ajuste %d | prueba %d | distancia %s | Otsu sin p80 %s",
                 context, info["retirados_buffer"], len(sampled), len(migrated_test), min_distance, fallback)
        return sampled, migrated_test, info, buffered


def metrics(matrix, macro_labels):
    n = int(matrix.sum())
    if not n:
        return {"exactitud_global": None, "kappa": None, "f1_macro": None, "n_oof": 0}
    actual, predicted = matrix.sum(axis=1), matrix.sum(axis=0)
    oa = float(matrix.trace() / n)
    chance = float((actual / n) @ (predicted / n))
    denominator = actual + predicted
    scores = np.divide(2 * matrix.diagonal(), denominator, out=np.zeros(6), where=denominator > 0)
    return {"exactitud_global": oa, "kappa": (oa - chance) / (1 - chance) if chance < 1 else None,
            "f1_macro": float(scores[np.asarray(macro_labels) - 1].mean()) if len(macro_labels) else None,
            "n_oof": n}


def predict_fold(x, y, train, test, params):
    codes = np.unique(y[train])
    if not len(codes):
        raise ValueError("No hay entrenamiento después del búfer y la limpieza")
    if len(codes) == 1:
        return np.full(len(test), codes[0])
    return legacy.svm(C=params[0], gamma=params[1]).fit(x[train], y[train]).predict(x[test])


def prepare_inner(data, indices, context):
    splits = grouped_splits(data.y, data.sites, indices, 3, data.possible)
    folds = []
    for i, split in enumerate(splits, 1):
        train, test, info, _ = data.prepare_fold(split, f"{context} interno {i}")
        if len(test) and len(train):
            folds.append((train, test, info))
    return folds


def tune(data, folds, features):
    if len(folds) < 2:
        return DEFAULT, None, []
    test = np.concatenate([test for _, test, _ in folds])
    counts = site_counts(data.y, data.sites, test)
    labels = [code for code in LABELS if counts[code] >= 2 and
              any(np.any(data.y[train] == code) and np.any(data.y[part] == code) for train, part, _ in folds)]
    if not labels:
        return DEFAULT, None, []
    valid = np.isin(data.y[test], labels)
    x = data.x[:, :features]

    def score(params):
        predictions = np.concatenate([predict_fold(x, data.y, train, test, params) for train, test, _ in folds])
        matrix = confusion_matrix(data.y[test][valid], predictions[valid], labels=LABELS)
        return metrics(matrix, labels)["f1_macro"]

    scores = Parallel(n_jobs=-1, prefer="threads")(delayed(score)(params) for params in PARAMETERS)
    best = int(np.argmax(scores))
    return PARAMETERS[best], scores[best], [{"C": c, "gamma": g, "f1_macro": value}
                                            for (c, g), value in zip(PARAMETERS, scores)]


def nested_cv(data):
    splits = grouped_splits(data.y, data.sites, data.indices, 5, data.possible)
    if len(splits) < 2:
        raise ValueError(f"{data.period}: no hay partición externa con al menos dos sitios")
    results, details = [], []
    for i, split in enumerate(splits, 1):
        context = f"{data.period} externo {i}"
        train, test, info, buffered = data.prepare_fold(split, context)
        inner = prepare_inner(data, buffered, context)
        parameters = {}
        predictions = {}
        for variant, features in VARIANTS.items():
            params, score, scores = tune(data, inner, features)
            parameters[variant] = {"C": params[0], "gamma": params[1], "f1_macro_interno": score,
                                   "rejilla": scores}
            predictions[f"pred_{variant}"] = predict_fold(data.x[:, :features], data.y, train, test, params)
            LOG.info("%s %s | parámetros %s | F1 macro interno %s", context, variant, params, score)
        table = pd.DataFrame(data.points.iloc[test][["fila", "columna", "poly_id", "sitio_id", "clase", "origen"]])
        results.append(table.assign(pliegue=i, **predictions))
        details.append(dict(info, pliegue=i, seleccion=parameters, internos=[record for _, _, record in inner]))
    oof = pd.concat(results, ignore_index=True)
    if oof.duplicated(["fila", "columna"]).any() or (oof.groupby("sitio_id").pliegue.nunique() > 1).any():
        raise RuntimeError(f"{data.period}: pruebas externas duplicadas o sitio partido")
    sites = oof.groupby("clase").sitio_id.nunique().reindex(LABELS, fill_value=0)
    return oof, details, sites


def evaluate(period, oof, sites, variant, folder):
    y = oof.clase.to_numpy()
    pred = oof[f"pred_{variant}"].to_numpy()
    estimated = sites.index[sites >= 2].to_numpy()
    full = confusion_matrix(y, pred, labels=LABELS)
    included = np.isin(y, estimated)
    reduced = confusion_matrix(y[included], pred[included], labels=LABELS)
    records = {}
    for scope, matrix, labels in (("todas", full, LABELS), ("estimables", reduced, estimated)):
        base = folder / f"confusion_{period}_{variant}_{scope}"
        pd.DataFrame(matrix, index=list(CLASSES.values()), columns=list(CLASSES.values())).to_csv(
            base.with_suffix(".csv"), index_label="referencia / predicción", encoding="utf-8-sig")
        legacy.plot_confusion(matrix, base.with_suffix(".png"), period, f"{variant} · {scope}")
        records[scope] = metrics(matrix, labels)
    for idx, code in enumerate(LABELS):
        tp, actual, predicted = full[idx, idx], full[idx, :].sum(), full[:, idx].sum()
        estimable = code in estimated
        records[str(code)] = {"nombre": CLASSES[code], "sitios_prueba": int(sites[code]), "estado":
                             "estimable" if estimable else "no estimable",
                             "f1": float(2 * tp / (actual + predicted)) if estimable else None,
                             "exactitud_productor": float(tp / actual) if estimable else None,
                             "exactitud_usuario": float(tp / predicted) if estimable and predicted else None}
    return records


def modal_filter(raw):
    kernel = np.ones((3, 3), dtype=np.uint8)
    counts = np.stack([convolve((raw == code).astype(np.uint8), kernel, mode="constant") for code in LABELS])
    best = counts.max(axis=0)
    unique = (counts == best).sum(axis=0) == 1
    return np.where((raw > 0) & unique, counts.argmax(axis=0) + 1, raw).astype(np.uint8)


def classify(src, cube, topo, valid, period, variant, model, folder):
    profile = dict(src.profile, count=1, dtype="uint8", nodata=0, compress="lzw",
                   tiled=True, blockxsize=256, blockysize=256)
    raw = np.zeros(src.shape, dtype=np.uint8)

    def classify_window(window):
        region = window.toslices()
        keep = valid[region]
        classes = np.zeros(keep.shape, dtype=np.uint8)
        confidence = np.zeros(keep.shape, dtype=np.float32)
        disagreements = 0
        if keep.any():
            x = cube[region][keep]
            if variant == "topo":
                x = np.concatenate((x, topo[region][keep]), axis=1)
            labels = model.predict(x)
            probabilities = model.predict_proba(x)
            classes[keep] = labels
            confidence[keep] = probabilities[np.arange(len(labels)), np.searchsorted(model.classes_, labels)]
            disagreements = np.count_nonzero(labels != model.classes_[probabilities.argmax(axis=1)])
        return window, classes, confidence, disagreements

    prefix = f"{period}_svm"
    with ExitStack() as stack:
        target = stack.enter_context(rasterio.open(folder / f"clas_{prefix}_bruto_{variant}.tif", "w", **profile))
        confidence = stack.enter_context(rasterio.open(folder / f"confianza_{prefix}_{variant}.tif", "w",
                                                        **dict(profile, dtype="float32", predictor=3)))
        target.write_colormap(1, legacy.PALETTE)
        target.update_tags(variante=variant)
        confidence.set_band_description(1, "Probabilidad asignada a la clase predicha bruta")
        confidence.update_tags(variante=variant, nota="SVC sin calibración independiente")
        windows = [window for _, window in target.block_windows(1)]
        results = Parallel(n_jobs=-1, prefer="threads", return_as="generator")(
            delayed(classify_window)(window) for window in windows)
        total_disagreements = 0
        for finished, (window, classes, prob, disagreements) in enumerate(results, 1):
            raw[window.toslices()] = classes
            target.write(classes, 1, window=window)
            confidence.write(prob, 1, window=window)
            total_disagreements += disagreements
            if finished % 10 == 0:
                LOG.info("%s %s | %d de %d bloques clasificados", period, variant, finished, len(windows))
    filtered = modal_filter(raw)
    with rasterio.open(folder / f"clas_{prefix}_filtrado_{variant}.tif", "w", **profile) as output:
        output.write_colormap(1, legacy.PALETTE)
        output.update_tags(variante=variant)
        output.write(filtered, 1)
    change = np.where(raw > 0, 1 + (raw != filtered).astype(np.uint8), 0).astype(np.uint8)
    with rasterio.open(folder / f"cambios_filtro_{prefix}_{variant}.tif", "w", **profile) as output:
        output.update_tags(variante=variant, codigo_0="NoData", codigo_1="sin cambio", codigo_2="cambio")
        output.write(change, 1)
    LOG.info("%s %s | %d cambios por filtro | %d discrepancias predict/argmax",
             period, variant, np.count_nonzero(change == 2), total_disagreements)
    return filtered


def alerts(values, topo, period, variant):
    valid = values > 0
    record = {"periodo": period, "variante": variant, "pixeles_validos": int(valid.sum())}
    for code in LABELS:
        record[f"pct_mapa_{code}"] = float(100 * np.mean(values[valid] == code))
    tests = (topo[..., 1] > 30, topo[..., 0] < 3000, topo[..., 0] > 3000)
    for (name, code), test in zip(ALERTS, tests):
        subset = values == code
        n = int(subset.sum())
        flagged = int((subset & test).sum())
        record[f"n_{name}"] = flagged
        record[f"pct_{name}"] = 100 * flagged / n if n else None
    return record


def decide(results, all_alerts):
    a, b = [results[name]["estimables"]["f1_macro"] for name in VARIANTS]
    if a is None or b is None:
        raise ValueError("No hay F1 macro para clases estimables en las dos variantes")
    delta = b - a
    keys = [f"pct_{name}" for name, _ in ALERTS]
    comparable = [key for key in keys if all(all_alerts[name][key] is not None for name in VARIANTS)]
    scores = {name: sum(all_alerts[name][key] for key in comparable) for name in VARIANTS}
    if abs(delta) > 0.01 + 1e-12:
        winner = "topo" if delta > 0 else "espectral"
        reason = "Mayor F1 macro de las clases estimables, con diferencia superior a 0,01."
    else:
        winner = "topo" if scores["topo"] < scores["espectral"] else "espectral"
        reason = ("F1 macro dentro de 0,01 y menor suma de las tasas de alerta con topografía."
                  if winner == "topo" else
                  "F1 macro dentro de 0,01 y sin reducción de la suma de las tasas de alerta con topografía.")
    return {"elegida": winner, "motivo": reason, "delta_f1_topo_menos_espectral": delta,
            "suma_tasas_alerta": scores, "tasas_comparadas": comparable}


def finalize_maps(period, decision, folder):
    names = (f"clas_{period}_svm_bruto", f"clas_{period}_svm_filtrado", f"confianza_{period}_svm",
             f"cambios_filtro_{period}_svm")
    for variant in VARIANTS:
        suffix = "" if variant == decision["elegida"] else "_alt"
        for base in names:
            (folder / f"{base}_{variant}.tif").replace(folder / f"{base}{suffix}.tif")


def baseline(period, estimated):
    folder = core.OUTPUT / "metricas"
    previous = json.loads((folder / f"metricas_{period}.json").read_text(encoding="utf-8"))
    matrix = np.array(previous["modelos"]["SVM"]["matriz_confusion"])
    reduced = matrix.copy()
    reduced[~np.isin(LABELS, estimated)] = 0
    return {"todas": metrics(matrix, LABELS), "estimables": metrics(reduced, estimated),
            "n_pliegues": previous["n_pliegues"]}


def process_period(period, maps, metrics_folder, training, topo, grid):
    legacy.CV_LABEL = CV_LABEL
    with rasterio.open(core.stack_path(period)) as src:
        core.check_stack(src)
        if (src.shape, src.transform, src.crs) != grid:
            raise ValueError(f"El stack {period} no coincide con la grilla común")
        cube = np.moveaxis(src.read(), 0, -1)
        valid = core.aoi_mask(src.shape, src.transform) & core.valid_pixels(cube, src.nodata)
        if not np.isfinite(topo[valid]).all():
            raise ValueError(f"El DSM o las derivadas dejan huecos dentro del mapa válido de {period}")
        edge = int(valid[[0, -1]].sum() + valid[1:-1][:, [0, -1]].sum())
        LOG.info("%s | Horn con collar lineal del DSM en %d centros válidos del borde", period, edge)
        data = Samples(period, cube, topo, grid, training)
        oof, folds, sites = nested_cv(data)
        v3.write_csv(oof, metrics_folder / f"predicciones_oof_{period}.csv")
        results = {variant: evaluate(period, oof, sites, variant, metrics_folder) for variant in VARIANTS}
        migrated, _, _ = data.migrate(data.indices, np.empty(0, dtype=int))
        clean, picked = data.clean_training(migrated, f"{period} ajuste final")
        for indices, tag in ((migrated, "previas_mahalanobis"), (clean, "muestras")):
            frame = pd.DataFrame(data.points.iloc[indices].drop(columns="geometry")).copy()
            frame["nombre"] = frame.clase.map(CLASSES)
            frame["periodo"] = period
            v3.save_points(frame, training / f"{tag}_{period}.gpkg", src.transform)
        internal = prepare_inner(data, data.indices, f"{period} ajuste final")
        all_alerts, fit = {}, {}
        for variant, features in VARIANTS.items():
            params, score, scores = tune(data, internal, features)
            fit[variant] = {"C": params[0], "gamma": params[1], "f1_macro_interno": score, "rejilla": scores}
            LOG.info("%s %s ajuste final | %s | %d píxeles", period, variant, params, len(picked))
            model = legacy.svm(C=params[0], gamma=params[1], probability=True).fit(data.x[picked, :features],
                                                                                  data.y[picked])
            filtered = classify(src, cube, topo, valid, period, variant, model, maps)
            all_alerts[variant] = alerts(filtered, topo, period, variant)
        with rasterio.open(core.OUTPUT / "clasificacion" / f"clas_{period}_svm_filtrado.tif") as ref:
            if (ref.shape, ref.transform, ref.crs) != grid or ref.nodata != 0:
                raise ValueError(f"Mapa v2 desalineado en {period}")
            previous = ref.read(1)
            if not np.array_equal(previous > 0, valid):
                raise ValueError(f"El mapa v2 de {period} tiene otro soporte espacial")
            all_alerts["v2"] = alerts(previous, topo, period, "v2")

    decision = decide(results, all_alerts)
    finalize_maps(period, decision, maps)
    LOG.info("%s | elegida %s | %s", period, decision["elegida"], decision["motivo"])
    estimated = sites.index[sites >= 2].tolist()
    results["v2"] = baseline(period, estimated)
    v3.write_json({"periodo": period, "rotulo_v3": CV_LABEL, "pliegues": folds, "ajuste_final": fit,
                   "internos_ajuste_final": [record for _, _, record in internal],
                   "metricas": results, "decision": decision}, metrics_folder / f"metricas_{period}.json")
    rows = []
    for variant, values in results.items():
        row = {"periodo": period, "variante": variant, "n_pliegues": values.get("n_pliegues", len(folds)),
               "clases_no_estimables_v3": ", ".join(CLASSES[code] for code in LABELS if code not in estimated)}
        for scope in ("todas", "estimables"):
            row.update({f"{key}_{scope}": value for key, value in values[scope].items()})
        for code in LABELS:
            row[f"f1_{code}"] = values.get(str(code), {}).get("f1")
            row[f"sitios_prueba_{code}"] = int(sites[code]) if variant != "v2" else None
            row[f"estado_{code}"] = values.get(str(code), {}).get("estado")
        rows.append(row)
    sample_rows = []
    for code in LABELS:
        before = data.points.iloc[migrated].query("clase == @code")
        after = data.points.iloc[clean].query("clase == @code")
        sample_rows.append({"periodo": period, "clase": CLASSES[code],
                            "candidatos_validos": int((data.y == code).sum()),
                            "previas_mahalanobis": len(before), "descartados_mahalanobis": len(before) - len(after),
                            "pix_finales": len(after), "sitios_finales": after.sitio_id.nunique(),
                            "sitios_prueba_cv": int(sites[code]), "poligonos_finales": after.poly_id.nunique(),
                            **{f"n_desde_{p}": int((after.fuente == p).sum()) for p in core.ROI}})
    return rows, list(all_alerts.values()), sample_rows, {"periodo": period, **decision}


def main():
    maps, metrics_folder = OUTPUT / "clasificacion", OUTPUT / "metricas"
    for folder in (maps, metrics_folder):
        folder.mkdir(parents=True, exist_ok=True)
    training = OUTPUT / "entrenamiento"
    with rasterio.open(core.stack_path(v3.PERIODS[0])) as src:
        grid = (src.shape, src.transform, src.crs)
    topo = terrain(grid)
    rows, alerts_rows, summary, decisions = [], [], [], []
    with TemporaryDirectory(dir=OUTPUT) as cache, threadpool_limits(limits=1):
        os.environ["MPLCONFIGDIR"] = cache
        os.environ["MPLBACKEND"] = "Agg"
        for period in v3.PERIODS:
            metric, alert, samples, decision = process_period(period, maps, metrics_folder, training, topo, grid)
            rows.extend(metric)
            alerts_rows.extend(alert)
            summary.extend(samples)
            decisions.append(decision)
    v3.write_csv(pd.DataFrame(rows), metrics_folder / "metricas_resumen.csv")
    v3.write_csv(pd.DataFrame(alerts_rows), metrics_folder / "alertas_topograficas.csv")
    v3.write_csv(pd.DataFrame(summary), training / "resumen_entrenamiento.csv")
    v3.write_json(decisions, metrics_folder / "seleccion_variantes.json")


if __name__ == "__main__":
    v3.run(__file__, main)
