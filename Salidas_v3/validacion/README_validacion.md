# Muestra de validación de Bugalagrande v3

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

| periodo | pixeles_mapa | pixeles_elegibles | pct_mapa_excluido | n_muestra | ee_oa_previsto | distancia_min_roi_m | distancia_min_entre_puntos_m |
| --- | --- | --- | --- | --- | --- | --- | --- |
| P1986 | 766088 | 694939 | 9.2873 | 1369 | 0.01 | 61.265 | 30 |
| P2001 | 765337 | 727916 | 4.8895 | 1361 | 0.01 | 61.3089 | 30 |
| P2025 | 776375 | 735489 | 5.2663 | 1377 | 0.01 | 64.4613 | 30 |

| periodo | clase | pixeles_mapa | N_h_elegible | W_h_elegible | U_h_supuesta | n_h_muestra | pi_h |
| --- | --- | --- | --- | --- | --- | --- | --- |
| P1986 | Bosque | 459966 | 411170 | 0.5917 | 0.85 | 746 | 0.0018 |
| P1986 | Agua | 9508 | 7450 | 0.0107 | 0.7 | 50 | 0.0067 |
| P1986 | Páramo | 42714 | 38406 | 0.0553 | 0.85 | 70 | 0.0018 |
| P1986 | Pastos | 234755 | 221815 | 0.3192 | 0.85 | 403 | 0.0018 |
| P1986 | Urbano | 1058 | 746 | 0.0011 | 0.7 | 50 | 0.067 |
| P1986 | Cultivo | 18087 | 15352 | 0.0221 | 0.7 | 50 | 0.0033 |
| P2001 | Bosque | 443105 | 414474 | 0.5694 | 0.85 | 720 | 0.0017 |
| P2001 | Agua | 14992 | 13987 | 0.0192 | 0.7 | 50 | 0.0036 |
| P2001 | Páramo | 46573 | 44421 | 0.061 | 0.85 | 77 | 0.0017 |
| P2001 | Pastos | 241733 | 238056 | 0.327 | 0.85 | 414 | 0.0017 |
| P2001 | Urbano | 913 | 715 | 0.001 | 0.7 | 50 | 0.0699 |
| P2001 | Cultivo | 18021 | 16263 | 0.0223 | 0.7 | 50 | 0.0031 |
| P2025 | Bosque | 542137 | 510365 | 0.6939 | 0.85 | 884 | 0.0017 |
| P2025 | Agua | 4723 | 3859 | 0.0052 | 0.7 | 50 | 0.013 |
| P2025 | Páramo | 42085 | 39368 | 0.0535 | 0.85 | 68 | 0.0017 |
| P2025 | Pastos | 162333 | 158596 | 0.2156 | 0.85 | 275 | 0.0017 |
| P2025 | Urbano | 1812 | 1625 | 0.0022 | 0.7 | 50 | 0.0308 |
| P2025 | Cultivo | 23285 | 21676 | 0.0295 | 0.7 | 50 | 0.0023 |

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
