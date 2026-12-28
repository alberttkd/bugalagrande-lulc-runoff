"""Ajusta SVM/RF, evalúa por polígono y genera mapas SVM por bloque."""

import json
import os
from contextlib import ExitStack
from importlib import import_module
from tempfile import TemporaryDirectory

core = import_module("07_entrenamiento_multitemporal")

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from joblib import parallel_config
from rasterio.transform import rowcol
from scipy.ndimage import convolve
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, cohen_kappa_score, confusion_matrix, f1_score, make_scorer
from sklearn.model_selection import GridSearchCV, StratifiedGroupKFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from threadpoolctl import threadpool_limits

CLASSES, COLORS, LOG, OUTPUT, SEED = core.CLASSES, core.COLORS, core.LOG, core.OUTPUT, core.SEED
LABELS = list(CLASSES)
MAX_PIXELS = 3000
CV_LABEL = "exactitud de validación cruzada agrupada por polígono — no sustituye la evaluación con muestra independiente"
PALETTE = {code: tuple(bytes.fromhex(color[1:])) + (255,) for code, color in zip(CLASSES, COLORS)}
PALETTE[0] = (0, 0, 0, 0)


def stratified_indices(samples):
    rng = np.random.default_rng(SEED)
    picked = []
    for code, group in samples.groupby("clase", sort=True):
        if len(group) <= MAX_PIXELS:
            picked.extend(group.index)
            continue
        polygons = list(group.groupby("poly_id", sort=True).indices.values())
        sizes = np.array([len(polygon) for polygon in polygons])
        if len(polygons) > MAX_PIXELS:
            raise ValueError(f"El límite de píxeles impide conservar todos los polígonos de {CLASSES[code]}")
        # Un píxel por polígono y reparto proporcional a la capacidad residual.
        ideal = (MAX_PIXELS - len(polygons)) * (sizes - 1) / (len(group) - len(polygons))
        extra = np.floor(ideal).astype(int)
        remainder = MAX_PIXELS - len(polygons) - extra.sum()
        extra[np.argsort(-(ideal - extra), kind="stable")[:remainder]] += 1
        for polygon, quota in zip(polygons, 1 + extra):
            picked.extend(group.index[rng.choice(polygon, quota, replace=False)])
    return np.sort(picked)


def training_data(src, period):
    path = OUTPUT / "entrenamiento" / f"muestras_{period}.gpkg"
    samples = gpd.read_file(path)
    if samples.crs is None or samples.crs.to_epsg() != core.EPSG:
        raise ValueError(f"CRS incorrecto en {path.name}")
    samples = samples.loc[stratified_indices(samples)]
    row, col = map(np.asarray, rowcol(src.transform, samples.geometry.x, samples.geometry.y))
    if not ((row >= 0) & (row < src.height) & (col >= 0) & (col < src.width)).all():
        raise ValueError(f"Puntos fuera del stack en {path.name}")
    features = src.read()[:, row, col].T.copy()
    if not core.valid_pixels(features, src.nodata).all():
        raise ValueError(f"Hay muestras con datos inválidos en {path.name}")
    target = samples.clase.to_numpy()
    groups = samples.poly_id.to_numpy()
    counts = samples.groupby("clase").poly_id.agg(["size", "nunique"])
    if set(counts.index) != set(LABELS) or samples.groupby("poly_id").clase.nunique().max() != 1:
        raise ValueError(f"Se esperaban las seis clases y una sola etiqueta por polígono en {path.name}")
    counts = {int(code): {"pixeles": int(row["size"]), "poligonos": int(row["nunique"])}
              for code, row in counts.iterrows()}
    LOG.info("%s | píxeles/polígonos para el ajuste %s", period, counts)
    return features, target, groups, counts


def grouped_folds(features, target, groups, counts, period):
    eligible = [code for code in LABELS if counts[code]["poligonos"] >= 2]
    singleton = sorted(set(LABELS) - set(eligible))
    if not eligible:
        raise ValueError(f"{period}: ninguna clase admite validación con grupos separados")
    warnings = []
    for code in singleton:
        warnings.append(f"{CLASSES[code]} tiene un solo polígono. El pliegue que lo prueba carece de ejemplos "
                        "de esa clase en entrenamiento. Sus métricas reflejan esa carencia.")
    largest = min(5, *(counts[code]["poligonos"] for code in eligible))
    rng = np.random.default_rng(SEED)
    seeds = [SEED, *rng.integers(np.iinfo(np.int32).max, size=95).tolist()]
    selected = None
    for partitions in range(largest, 1, -1):
        best_balance = np.inf
        for seed in seeds:
            splitter = StratifiedGroupKFold(n_splits=partitions, shuffle=True, random_state=seed)
            splits = list(splitter.split(features, target, groups))
            if not all(set(eligible) <= set(target[test]) and set(eligible) <= set(target[train])
                       for train, test in splits):
                continue
            fold_totals = np.array([np.bincount(target[test], minlength=7)[eligible] for _, test in splits])
            balance = (fold_totals / fold_totals.sum(axis=0)).std(axis=0).mean()
            if balance < best_balance:
                best_balance = balance
                selected = (splits, seed)
        if selected is not None:
            break
    if selected is None:
        raise ValueError(f"{period}: no se encontró una CV agrupada con representación de todas las clases replicadas")
    splits, seed = selected
    if len(splits) < 5:
        warnings.append(f"Se usaron {len(splits)} pliegues, con representación en prueba y entrenamiento "
                        "para las clases con al menos dos polígonos.")
    fold_info = []
    tested = np.zeros(len(target), dtype=int)
    for index, (train, test) in enumerate(splits, 1):
        train_groups = set(groups[train].tolist())
        test_groups = set(groups[test].tolist())
        if train_groups & test_groups:
            raise RuntimeError(f"{period}: fuga de grupos en el pliegue {index}")
        tested[test] += 1
        fold_info.append({"pliegue": index, "n_entrenamiento": len(train), "n_prueba": len(test),
                          "poligonos_prueba": sorted(test_groups),
                          "clases_ausentes_entrenamiento": sorted(set(LABELS) - set(target[train].tolist()))})
    if not (tested == 1).all():
        raise RuntimeError(f"{period}: cobertura incorrecta de las predicciones fuera de pliegue")
    LOG.info("%s | %d pliegues (semilla del reparto %d) | F1 macro de selección en %s", period, len(splits), seed, eligible)
    for warning in warnings:
        LOG.warning("ADVERTENCIA %s | %s", period, warning)
    return splits, eligible, {"n_pliegues": len(splits), "semilla_particion": seed,
                              "clases_seleccion_svm": eligible, "advertencias": warnings, "pliegues": fold_info}


def svm(**kwargs):
    return make_pipeline(StandardScaler(), SVC(kernel="rbf", class_weight="balanced", random_state=SEED, **kwargs))


def plot_confusion(matrix, path, period, model):
    from matplotlib import pyplot as plt

    fig, axis = plt.subplots(figsize=(8, 6))
    image = axis.imshow(matrix, cmap="Greys")
    fig.colorbar(image, ax=axis, label="Píxeles")
    positions = range(len(LABELS))
    names = list(CLASSES.values())
    axis.set_xticks(positions, names, rotation=35, ha="right")
    axis.set_yticks(positions, names)
    for tick, color in zip(axis.get_xticklabels(), COLORS):
        tick.set_color(color)
        tick.set_fontweight("bold")
    for tick, color in zip(axis.get_yticklabels(), COLORS):
        tick.set_color(color)
        tick.set_fontweight("bold")
    for (row, col), count in np.ndenumerate(matrix):
        axis.text(col, row, str(count), ha="center", va="center", color="white" if count > matrix.max() / 2 else "black")
    axis.set(xlabel="Clase predicha", ylabel="Etiqueta del ROI", title=f"{period} · {model}")
    fig.text(0.5, 0.02, CV_LABEL, ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(path, dpi=145)
    plt.close(fig)


def evaluate(target, predicted, period, model, folder):
    matrix = confusion_matrix(target, predicted, labels=LABELS)
    base = folder / f"confusion_{period}_{model.lower()}"
    pd.DataFrame(matrix, index=list(CLASSES.values()), columns=list(CLASSES.values())).to_csv(
        base.with_suffix(".csv"), index_label="referencia / predicción", encoding="utf-8-sig")
    plot_confusion(matrix, base.with_suffix(".png"), period, model)
    scores = f1_score(target, predicted, labels=LABELS, average=None, zero_division=0)
    by_class = {}
    for index, code in enumerate(LABELS):
        tp = int(matrix[index, index])
        reference = int(matrix[index, :].sum())
        prediction = int(matrix[:, index].sum())
        by_class[code] = {"nombre": CLASSES[code], "f1": float(scores[index]),
                          "exactitud_productor": tp / reference if reference else None,
                          "exactitud_usuario": tp / prediction if prediction else None,
                          "n_referencia": reference, "n_prediccion": prediction}
    result = {"exactitud_global": float(accuracy_score(target, predicted)),
              "kappa": float(cohen_kappa_score(target, predicted, labels=LABELS)),
              "f1_macro": float(scores.mean()), "por_clase": by_class, "matriz_confusion": matrix.tolist()}
    LOG.info("%s %s | exactitud %.5f | kappa %.5f | F1 macro %.5f",
             period, model, result["exactitud_global"], result["kappa"], result["f1_macro"])
    return result


def raster_outputs(src, basin, estimator, period, folder):
    profile = src.profile.copy()
    profile.update(count=1, dtype="uint8", nodata=0, compress="lzw", tiled=True, blockxsize=256, blockysize=256)
    raw = np.zeros(src.shape, dtype=np.uint8)
    path = folder / f"clas_{period}_svm_bruto.tif"
    with ExitStack() as stack:
        classified = stack.enter_context(rasterio.open(path, "w", **profile))
        confidence = stack.enter_context(rasterio.open(folder / f"confianza_{period}_svm.tif", "w",
                                                        **dict(profile, dtype="float32", predictor=3)))
        classified.write_colormap(1, PALETTE)
        confidence.set_band_description(1, "Probabilidad máxima estimada por SVC")
        confidence.update_tags(unidad="probabilidad de 0 a 1", nota="Confianza del SVM bruto, sin calibración independiente")
        total, disagreements = 0, 0
        for number, (_, window) in enumerate(classified.block_windows(1), 1):
            region = window.toslices()
            prediction = raw[region]
            probabilities = np.zeros(prediction.shape, dtype=np.float32)
            if basin[region].any():
                values = np.moveaxis(src.read(window=window), 0, -1)
                valid = basin[region] & core.valid_pixels(values, src.nodata)
                if valid.any():
                    features = values[valid]
                    labels = estimator.predict(features)
                    probs = estimator.predict_proba(features)
                    prediction[valid] = labels
                    probabilities[valid] = probs.max(axis=1)
                    total += len(labels)
                    disagreements += np.count_nonzero(labels != estimator.classes_[probs.argmax(axis=1)])
            classified.write(prediction, 1, window=window)
            confidence.write(probabilities, 1, window=window)
            if number % 10 == 0:
                LOG.info("%s | %d bloques procesados | %d centros válidos", period, number, total)
    # Moda en 3×3 sin contar NoData. Un empate conserva la etiqueta del centro.
    kernel = np.ones((3, 3), dtype=np.uint8)
    counts = np.stack([convolve((raw == code).astype(np.uint8), kernel, mode="constant") for code in LABELS])
    best = counts.max(axis=0)
    unique = (counts == best).sum(axis=0) == 1
    filtered = np.where((raw > 0) & unique, counts.argmax(axis=0) + 1, raw).astype(np.uint8)
    with rasterio.open(folder / f"clas_{period}_svm_filtrado.tif", "w", **profile) as output:
        output.write_colormap(1, PALETTE)
        output.write(filtered, 1)
    LOG.info("%s | %d píxeles clasificados; %d cambiaron con el filtro; argmax de probabilidad difiere de "
             "predict en %d píxeles", period, total, np.count_nonzero(filtered != raw), disagreements)
    return {"pixeles_validos": total, "pixeles_argmax_distinto_de_clase_bruta": int(disagreements)}


def process_period(period, maps, metrics):
    with rasterio.open(core.stack_path(period)) as src:
        core.check_stack(src)
        basin = core.aoi_mask(src.shape, src.transform)
        features, target, groups, counts = training_data(src, period)
        folds, eligible, cv = grouped_folds(features, target, groups, counts, period)
        grid = GridSearchCV(svm(), {"svc__C": [1, 10, 100], "svc__gamma": ["scale", 0.01, 0.1]},
                            scoring=make_scorer(f1_score, average="macro", labels=eligible, zero_division=0),
                            cv=folds, n_jobs=-1, refit=False, error_score="raise")
        with parallel_config(backend="threading"):
            grid.fit(features, target, groups=groups)
            params = {name.removeprefix("svc__"): value for name, value in grid.best_params_.items()}
            LOG.info("%s | SVM %s | F1 macro medio de selección %.5f", period, params, grid.best_score_)
            svm_oof = cross_val_predict(svm(**params), features, target, groups=groups, cv=folds, n_jobs=-1)
            forest = RandomForestClassifier(n_estimators=500, class_weight="balanced_subsample",
                                            random_state=SEED, n_jobs=-1)
            rf_oof = cross_val_predict(forest, features, target, groups=groups, cv=folds)
        models = {"SVM": evaluate(target, svm_oof, period, "SVM", metrics),
                  "RF": evaluate(target, rf_oof, period, "RF", metrics)}
        final = svm(**params, probability=True).fit(features, target)
        map_info = raster_outputs(src, basin, final, period, maps)
    info = {"periodo": period, "rotulo": CV_LABEL, "muestras_ajuste": counts, **cv,
            "seleccion_svm": {"hiperparametros": params, "f1_macro_medio": grid.best_score_,
                              "nota": "La selección y las métricas OOF del SVM reutilizan los mismos pliegues. "
                                      "La limpieza previa de ROIs se ajustó por clase con todos los polígonos."},
            "modelos": models, "mapa": map_info}
    (metrics / f"metricas_{period}.json").write_text(json.dumps(info, indent=2, ensure_ascii=False, allow_nan=False),
                                                    encoding="utf-8")
    rows = []
    for name, result in models.items():
        row = {"periodo": period, "modelo": name, "n_pliegues": len(folds), "n_oof": len(target), "rotulo": CV_LABEL,
               "exactitud_global": result["exactitud_global"], "kappa": result["kappa"], "f1_macro": result["f1_macro"],
               "advertencias": " / ".join(cv["advertencias"])}
        for code, values in result["por_clase"].items():
            for key in ("f1", "exactitud_productor", "exactitud_usuario"):
                row[f"{key}_{code}"] = values[key]
        rows.append(row)
    return rows


def main():
    maps = OUTPUT / "clasificacion"
    metrics = OUTPUT / "metricas"
    maps.mkdir(parents=True, exist_ok=True)
    metrics.mkdir(parents=True, exist_ok=True)
    LOG.info(CV_LABEL)
    with TemporaryDirectory(dir=OUTPUT) as cache, threadpool_limits(limits=1):
        os.environ["MPLCONFIGDIR"] = cache
        os.environ["MPLBACKEND"] = "Agg"
        rows = [row for period in core.PERIODS for row in process_period(period, maps, metrics)]
    pd.DataFrame(rows).to_csv(metrics / "metricas_resumen.csv", index=False, encoding="utf-8-sig")


if __name__ == "__main__":
    core.run(__file__, main)
