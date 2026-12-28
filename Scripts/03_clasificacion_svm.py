# -*- coding: utf-8 -*-
"""
03 - CLASIFICACIÓN SUPERVISADA SVM (RBF) REPRODUCIBLE
Proyecto: Análisis multitemporal LULC - Sub_Cuenca

Pipeline equivalente al SVM de SCP/Orfeo pero reproducible y documentable
para el artículo: extracción de firmas desde ROIs vectoriales, partición
estratificada entrenamiento/validación, estandarización, búsqueda de
hiperparámetros (C, gamma) por validación cruzada, clasificación del stack
completo y evaluación (matriz de confusión, exactitud global, kappa,
F1 por clase).

Requisitos de insumos:
  - STACK: GeoTIFF multibanda con NoData declarado (salida de
    01_reparar_stacks.py o de GEE/02_composite_medoid.js).
  - ROIS: shapefile/GeoPackage de polígonos de entrenamiento con un campo
    entero de clase (CAMPO_CLASE). Debe estar en el MISMO CRS del stack
    (el script reproyecta automáticamente si difiere).

Uso:
    python 03_clasificacion_svm.py <stack.tif> <rois.shp> [campo_clase]

Dependencias: rasterio, geopandas, scikit-learn, numpy
"""

import os
import sys
import numpy as np
import rasterio
from rasterio.features import rasterize

NODATA_SALIDA = 0          # clase 0 reservada para NoData en el mapa final
TEST_SIZE = 0.30           # fracción de validación (estratificada)
SEMILLA = 42               # reproducibilidad
MAX_MUESTRAS_CLASE = 5000  # submuestreo por clase (controla costo del SVM)


def cargar_rois(ruta_rois, campo, crs_stack, shape, transform):
    import geopandas as gpd
    gdf = gpd.read_file(ruta_rois)
    if campo not in gdf.columns:
        raise ValueError(
            f"Campo '{campo}' no existe en {ruta_rois}. "
            f"Campos disponibles: {list(gdf.columns)}")
    if gdf.crs is not None and crs_stack is not None and gdf.crs != crs_stack:
        gdf = gdf.to_crs(crs_stack)
    pares = [(geom, int(c)) for geom, c in zip(gdf.geometry, gdf[campo])
             if geom is not None]
    return rasterize(pares, out_shape=shape, transform=transform,
                     fill=0, dtype="int32")


def main(ruta_stack, ruta_rois, campo_clase="class"):
    from sklearn.metrics import (accuracy_score, classification_report,
                                 cohen_kappa_score, confusion_matrix)
    from sklearn.model_selection import GridSearchCV, train_test_split
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    # ---- 1. Cargar stack ------------------------------------------------------
    with rasterio.open(ruta_stack) as src:
        datos = src.read().astype("float32")
        perfil, crs, transform = src.profile, src.crs, src.transform
        nodata = src.nodata
        if nodata is None:
            raise RuntimeError(
                "El stack no tiene NoData declarado: usar primero "
                "01_reparar_stacks.py (esta era una de las causas del error "
                "de clasificación).")

    n_bandas, alto, ancho = datos.shape
    X_img = datos.reshape(n_bandas, -1).T
    valido = ~(np.isclose(X_img, nodata).any(axis=1) | np.isnan(X_img).any(axis=1))

    # ---- 2. Muestras de entrenamiento desde ROIs ------------------------------
    clases_ras = cargar_rois(ruta_rois, campo_clase, crs, (alto, ancho), transform)
    y_img = clases_ras.reshape(-1)
    sel = (y_img > 0) & valido

    X, y = X_img[sel], y_img[sel]
    print(f"Muestras totales en ROIs (válidas): {len(y)}")
    for c in np.unique(y):
        print(f"  clase {c}: {(y == c).sum()} px")

    # Submuestreo estratificado para acotar el costo computacional del SVM
    rng = np.random.default_rng(SEMILLA)
    keep = np.hstack([
        rng.choice(np.flatnonzero(y == c),
                   min(MAX_MUESTRAS_CLASE, (y == c).sum()), replace=False)
        for c in np.unique(y)])
    X, y = X[keep], y[keep]

    X_tr, X_te, y_tr, y_te = train_test_split(
        X, y, test_size=TEST_SIZE, stratify=y, random_state=SEMILLA)

    # ---- 3. Modelo: estandarización + SVM RBF con búsqueda de C y gamma -------
    modelo = make_pipeline(StandardScaler(), SVC(kernel="rbf", cache_size=512))
    grid = GridSearchCV(
        modelo,
        {"svc__C": [1, 10, 100], "svc__gamma": ["scale", 0.1, 1.0]},
        cv=5, n_jobs=-1, scoring="accuracy")
    grid.fit(X_tr, y_tr)
    print(f"\nMejores hiperparámetros: {grid.best_params_} "
          f"(exactitud CV: {grid.best_score_:.4f})")

    # ---- 4. Evaluación sobre el conjunto de validación ------------------------
    y_pred = grid.predict(X_te)
    print("\n=== EVALUACIÓN (30 % reservado, estratificado) ===")
    print(f"Exactitud global: {accuracy_score(y_te, y_pred):.4f}")
    print(f"Kappa de Cohen:   {cohen_kappa_score(y_te, y_pred):.4f}")
    print("Matriz de confusión (filas=referencia, columnas=predicción):")
    print(confusion_matrix(y_te, y_pred))
    print(classification_report(y_te, y_pred, zero_division=0))

    # ---- 5. Clasificar el stack completo --------------------------------------
    print("Clasificando stack completo...")
    mapa = np.full(X_img.shape[0], NODATA_SALIDA, dtype="uint8")
    bloque = 200_000
    idx_validos = np.flatnonzero(valido)
    for ini in range(0, idx_validos.size, bloque):
        ii = idx_validos[ini:ini + bloque]
        mapa[ii] = grid.predict(X_img[ii])

    salida = os.path.join(
        os.path.dirname(os.path.abspath(ruta_stack)),
        os.path.basename(ruta_stack).replace(".tif", "_svm.tif"))
    perfil.update(count=1, dtype="uint8", nodata=NODATA_SALIDA,
                  compress="lzw", tiled=True)
    with rasterio.open(salida, "w", **perfil) as dst:
        dst.write(mapa.reshape(alto, ancho), 1)
    print(f"\nMapa clasificado: {salida}")
    print("Validar después con puntos independientes (no usados en "
          "entrenamiento) para reportar la exactitud del artículo.")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "class")
