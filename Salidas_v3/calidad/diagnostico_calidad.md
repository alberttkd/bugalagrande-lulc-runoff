# Diagnóstico de calidad v3

Los mapas tienen resolución de 30 m en WGS 84 / UTM 18N (EPSG:32618).
Cada píxel ocupa 0.09 ha proyectadas. El soporte es AOI ∩ stack válido.
Las transiciones y tasas usan los mapas v3 seleccionados, en la intersección
de coberturas de cada par. Las tasas logarítmicas quedan vacías si falta alguna de las dos áreas.

## Coberturas cartografiadas

| periodo | variante | clase | pixeles | area_ha | porcentaje |
| --- | --- | --- | --- | --- | --- |
| P1986 | espectral | Bosque | 354252 | 31882.68 | 46.2417 |
| P1986 | espectral | Agua | 49568 | 4461.12 | 6.4703 |
| P1986 | espectral | Páramo | 49382 | 4444.38 | 6.446 |
| P1986 | espectral | Pastos | 251157 | 22604.13 | 32.7844 |
| P1986 | espectral | Urbano | 1864 | 167.76 | 0.2433 |
| P1986 | espectral | Cultivo | 59865 | 5387.85 | 7.8144 |
| P1986 | topo | Bosque | 459966 | 41396.94 | 60.0409 |
| P1986 | topo | Agua | 9508 | 855.72 | 1.2411 |
| P1986 | topo | Páramo | 42714 | 3844.26 | 5.5756 |
| P1986 | topo | Pastos | 234755 | 21127.95 | 30.6433 |
| P1986 | topo | Urbano | 1058 | 95.22 | 0.1381 |
| P1986 | topo | Cultivo | 18087 | 1627.83 | 2.361 |
| P2001 | espectral | Bosque | 390803 | 35172.27 | 51.0629 |
| P2001 | espectral | Agua | 15166 | 1364.94 | 1.9816 |
| P2001 | espectral | Páramo | 45811 | 4122.99 | 5.9857 |
| P2001 | espectral | Pastos | 193634 | 17427.06 | 25.3005 |
| P2001 | espectral | Urbano | 2285 | 205.65 | 0.2986 |
| P2001 | espectral | Cultivo | 117638 | 10587.42 | 15.3707 |
| P2001 | topo | Bosque | 443105 | 39879.45 | 57.8967 |
| P2001 | topo | Agua | 14992 | 1349.28 | 1.9589 |
| P2001 | topo | Páramo | 46573 | 4191.57 | 6.0853 |
| P2001 | topo | Pastos | 241733 | 21755.97 | 31.5852 |
| P2001 | topo | Urbano | 913 | 82.17 | 0.1193 |
| P2001 | topo | Cultivo | 18021 | 1621.89 | 2.3546 |
| P2025 | espectral | Bosque | 483991 | 43559.19 | 62.3398 |
| P2025 | espectral | Agua | 10499 | 944.91 | 1.3523 |
| P2025 | espectral | Páramo | 45671 | 4110.39 | 5.8826 |
| P2025 | espectral | Pastos | 190754 | 17167.86 | 24.5698 |
| P2025 | espectral | Urbano | 2495 | 224.55 | 0.3214 |
| P2025 | espectral | Cultivo | 42965 | 3866.85 | 5.5341 |
| P2025 | topo | Bosque | 542137 | 48792.33 | 69.8293 |
| P2025 | topo | Agua | 4723 | 425.07 | 0.6083 |
| P2025 | topo | Páramo | 42085 | 3787.65 | 5.4207 |
| P2025 | topo | Pastos | 162333 | 14609.97 | 20.9091 |
| P2025 | topo | Urbano | 1812 | 163.08 | 0.2334 |
| P2025 | topo | Cultivo | 23285 | 2095.65 | 2.9992 |

## Transiciones y tasas anuales

| periodo_inicial | periodo_final | pixeles_comunes | area_comun_ha |
| --- | --- | --- | --- |
| P1986 | P2001 | 753282 | 67795.38 |
| P1986 | P2025 | 761382 | 68524.38 |
| P2001 | P2025 | 760859 | 68477.31 |

| periodo_inicial | periodo_final | clase | area_inicial_ha | area_final_ha | r_anual | r_anual_porcentaje |
| --- | --- | --- | --- | --- | --- | --- |
| P1986 | P2001 | Bosque | 40347.27 | 39092.85 | -0.0021 | -0.2106 |
| P1986 | P2001 | Agua | 855.45 | 1334.34 | 0.0296 | 2.9638 |
| P1986 | P2001 | Páramo | 3842.55 | 3950.82 | 0.0019 | 0.1852 |
| P1986 | P2001 | Pastos | 21027.06 | 21714.3 | 0.0021 | 0.2144 |
| P1986 | P2001 | Urbano | 95.22 | 82.17 | -0.0098 | -0.9827 |
| P1986 | P2001 | Cultivo | 1627.83 | 1620.9 | -0.0003 | -0.0284 |
| P1986 | P2025 | Bosque | 40992.48 | 47728.62 | 0.0039 | 0.3901 |
| P1986 | P2025 | Agua | 855.09 | 416.7 | -0.0184 | -1.8432 |
| P1986 | P2025 | Páramo | 3844.08 | 3590.37 | -0.0018 | -0.1751 |
| P1986 | P2025 | Pastos | 21109.77 | 14532.3 | -0.0096 | -0.9573 |
| P1986 | P2025 | Urbano | 95.22 | 162.27 | 0.0137 | 1.3669 |
| P1986 | P2025 | Cultivo | 1627.74 | 2094.12 | 0.0065 | 0.646 |
| P2001 | P2025 | Bosque | 39479.85 | 47629.53 | 0.0078 | 0.7819 |
| P2001 | P2025 | Agua | 1347.93 | 396.99 | -0.0509 | -5.0934 |
| P2001 | P2025 | Páramo | 4191.57 | 3783.33 | -0.0043 | -0.427 |
| P2001 | P2025 | Pastos | 21754.17 | 14421.78 | -0.0171 | -1.7128 |
| P2001 | P2025 | Urbano | 82.08 | 161.37 | 0.0282 | 2.8167 |
| P2001 | P2025 | Cultivo | 1621.71 | 2084.31 | 0.0105 | 1.0457 |

## Filtro y confianza

La moda 3×3 omite NoData y conserva la clase central en caso de empate.
En la máscara de cambios, 0 indica NoData, 1 permanencia y 2 cambio de clase.
La confianza registra la probabilidad asignada por el SVM a su etiqueta bruta.
La mediana y el percentil 10 se agrupan por esa clase. La calibración de SVC es interna.

| periodo | variante | pixeles_validos | pixeles_cambiados | porcentaje_cambiado |
| --- | --- | --- | --- | --- |
| P1986 | espectral | 766088 | 94520 | 12.338 |
| P1986 | topo | 766088 | 49627 | 6.478 |
| P2001 | espectral | 765337 | 71277 | 9.3132 |
| P2001 | topo | 765337 | 45570 | 5.9542 |
| P2025 | espectral | 776375 | 71875 | 9.2578 |
| P2025 | topo | 776375 | 47655 | 6.1381 |

| periodo | variante | mapa | pixeles_aislados | pixeles_validos | fraccion_aislados |
| --- | --- | --- | --- | --- | --- |
| P1986 | espectral | bruto | 20277 | 766088 | 0.0265 |
| P1986 | espectral | filtrado | 4630 | 766088 | 0.006 |
| P1986 | topo | bruto | 6323 | 766088 | 0.0083 |
| P1986 | topo | filtrado | 924 | 766088 | 0.0012 |
| P2001 | espectral | bruto | 12065 | 765337 | 0.0158 |
| P2001 | espectral | filtrado | 2713 | 765337 | 0.0035 |
| P2001 | topo | bruto | 6567 | 765337 | 0.0086 |
| P2001 | topo | filtrado | 1223 | 765337 | 0.0016 |
| P2025 | espectral | bruto | 14824 | 776375 | 0.0191 |
| P2025 | espectral | filtrado | 3287 | 776375 | 0.0042 |
| P2025 | topo | bruto | 5828 | 776375 | 0.0075 |
| P2025 | topo | filtrado | 825 | 776375 | 0.0011 |

| periodo | variante | clase_bruta | pixeles | mediana | p10 | pixeles_cambiados |
| --- | --- | --- | --- | --- | --- | --- |
| P1986 | espectral | Bosque | 334485 | 0.9892 | 0.865 | 17041 |
| P1986 | espectral | Agua | 60966 | 0.7521 | 0.2234 | 20807 |
| P1986 | espectral | Páramo | 52602 | 0.9882 | 0.6099 | 8484 |
| P1986 | espectral | Pastos | 242298 | 0.9951 | 0.7287 | 21199 |
| P1986 | espectral | Urbano | 3638 | 0.6155 | 0.3401 | 2115 |
| P1986 | espectral | Cultivo | 72099 | 0.8384 | 0.4548 | 24874 |
| P1986 | topo | Bosque | 450721 | 0.9982 | 0.8028 | 16798 |
| P1986 | topo | Agua | 13605 | 0.7995 | 0.4603 | 5180 |
| P1986 | topo | Páramo | 44878 | 0.9861 | 0.5755 | 4269 |
| P1986 | topo | Pastos | 236303 | 0.9877 | 0.7188 | 19266 |
| P1986 | topo | Urbano | 1774 | 0.5454 | 0.248 | 905 |
| P1986 | topo | Cultivo | 18807 | 0.9103 | 0.5359 | 3209 |
| P2001 | espectral | Bosque | 377826 | 0.9961 | 0.7818 | 14694 |
| P2001 | espectral | Agua | 22452 | 0.6245 | 0.3135 | 9749 |
| P2001 | espectral | Páramo | 45904 | 0.9779 | 0.5816 | 3302 |
| P2001 | espectral | Pastos | 188975 | 0.9953 | 0.8345 | 12688 |
| P2001 | espectral | Urbano | 3294 | 0.4585 | 0.153 | 1288 |
| P2001 | espectral | Cultivo | 126886 | 0.814 | 0.3314 | 29556 |
| P2001 | topo | Bosque | 435850 | 0.998 | 0.8421 | 14679 |
| P2001 | topo | Agua | 18794 | 0.7204 | 0.345 | 5809 |
| P2001 | topo | Páramo | 48033 | 0.9917 | 0.6021 | 3338 |
| P2001 | topo | Pastos | 240127 | 0.9882 | 0.6413 | 15480 |
| P2001 | topo | Urbano | 1384 | 0.5975 | 0.2785 | 618 |
| P2001 | topo | Cultivo | 21149 | 0.8671 | 0.4849 | 5646 |
| P2025 | espectral | Bosque | 463045 | 0.9989 | 0.8682 | 15760 |
| P2025 | espectral | Agua | 15174 | 0.4987 | 0.2498 | 6347 |
| P2025 | espectral | Páramo | 47271 | 0.9864 | 0.6025 | 3781 |
| P2025 | espectral | Pastos | 185139 | 0.9866 | 0.7641 | 17003 |
| P2025 | espectral | Urbano | 3349 | 0.586 | 0.1564 | 1213 |
| P2025 | espectral | Cultivo | 62397 | 0.4515 | 0.1952 | 27771 |
| P2025 | topo | Bosque | 530444 | 0.9989 | 0.87 | 16278 |
| P2025 | topo | Agua | 6675 | 0.888 | 0.4066 | 2398 |
| P2025 | topo | Páramo | 43505 | 0.991 | 0.6394 | 3032 |
| P2025 | topo | Pastos | 168640 | 0.9564 | 0.5904 | 20900 |
| P2025 | topo | Urbano | 2465 | 0.7202 | 0.2454 | 869 |
| P2025 | topo | Cultivo | 24646 | 0.8158 | 0.4104 | 4178 |

## Puntos a revisar

Las tasas de alerta dividen los centros señalados por el total de su clase en cada mapa filtrado.
Las cotas y la pendiente sirven para priorizar inspecciones con evidencia de referencia.

| periodo | variante | pct_agua_pendiente_gt30 | pct_paramo_elevacion_lt3000 | pct_cultivo_elevacion_gt3000 |
| --- | --- | --- | --- | --- |
| P1986 | espectral | 29.1236 | 24.6588 | 11.3238 |
| P1986 | topo | 9.4026 | 3.7318 | 0 |
| P1986 | v2 | 32.4116 | 26.5351 | 11.1657 |
| P2001 | espectral | 40.6765 | 8.6311 | 10.9777 |
| P2001 | topo | 18.5366 | 6.6283 | 0 |
| P2001 | v2 | 40.0094 | 8.7225 | 10.8643 |
| P2025 | espectral | 46.6997 | 6.8074 | 2.1832 |
| P2025 | topo | 1.4186 | 3.1032 | 0 |
| P2025 | v2 | 44.9698 | 8.7059 | 0.4628 |

Las trayectorias de revisión pueden reflejar cambio real, mezclas dentro de un píxel,
diferencias entre sensores o errores de clasificación. Un centro puede aparecer en varias filas.
La máscara de trayectorias usa el soporte común de los tres periodos.

| tipo | periodos | trayectoria | pixeles | area_ha |
| --- | --- | --- | --- | --- |
| Transición | P1986→P2001 | Urbano→Bosque | 6 | 0.54 |
| Transición | P1986→P2001 | Urbano→Páramo | 0 | 0 |
| Transición | P1986→P2001 | Agua→Páramo | 62 | 5.58 |
| Transición | P1986→P2001 | Páramo→Agua | 112 | 10.08 |
| Transición | P1986→P2001 | Páramo→Cultivo | 0 | 0 |
| Transición | P1986→P2025 | Urbano→Bosque | 163 | 14.67 |
| Transición | P1986→P2025 | Urbano→Páramo | 0 | 0 |
| Transición | P1986→P2025 | Agua→Páramo | 56 | 5.04 |
| Transición | P1986→P2025 | Páramo→Agua | 5 | 0.45 |
| Transición | P1986→P2025 | Páramo→Cultivo | 0 | 0 |
| Transición | P2001→P2025 | Urbano→Bosque | 143 | 12.87 |
| Transición | P2001→P2025 | Urbano→Páramo | 1 | 0.09 |
| Transición | P2001→P2025 | Agua→Páramo | 61 | 5.49 |
| Transición | P2001→P2025 | Páramo→Agua | 7 | 0.63 |
| Transición | P2001→P2025 | Páramo→Cultivo | 0 | 0 |
| Reversión | P1986→P2001→P2025 | Bosque→Agua→Bosque | 7422 | 667.98 |
| Reversión | P1986→P2001→P2025 | Bosque→Páramo→Bosque | 3893 | 350.37 |
| Reversión | P1986→P2001→P2025 | Bosque→Pastos→Bosque | 33127 | 2981.43 |
| Reversión | P1986→P2001→P2025 | Bosque→Urbano→Bosque | 31 | 2.79 |
| Reversión | P1986→P2001→P2025 | Bosque→Cultivo→Bosque | 1647 | 148.23 |
| Reversión | P1986→P2001→P2025 | Agua→Bosque→Agua | 69 | 6.21 |
| Reversión | P1986→P2001→P2025 | Agua→Páramo→Agua | 1 | 0.09 |
| Reversión | P1986→P2001→P2025 | Agua→Pastos→Agua | 3 | 0.27 |
| Reversión | P1986→P2001→P2025 | Agua→Urbano→Agua | 98 | 8.82 |
| Reversión | P1986→P2001→P2025 | Agua→Cultivo→Agua | 146 | 13.14 |
| Reversión | P1986→P2001→P2025 | Páramo→Bosque→Páramo | 322 | 28.98 |
| Reversión | P1986→P2001→P2025 | Páramo→Agua→Páramo | 47 | 4.23 |
| Reversión | P1986→P2001→P2025 | Páramo→Pastos→Páramo | 150 | 13.5 |
| Reversión | P1986→P2001→P2025 | Páramo→Urbano→Páramo | 1 | 0.09 |
| Reversión | P1986→P2001→P2025 | Pastos→Bosque→Pastos | 8576 | 771.84 |
| Reversión | P1986→P2001→P2025 | Pastos→Agua→Pastos | 129 | 11.61 |
| Reversión | P1986→P2001→P2025 | Pastos→Páramo→Pastos | 167 | 15.03 |
| Reversión | P1986→P2001→P2025 | Pastos→Urbano→Pastos | 7 | 0.63 |
| Reversión | P1986→P2001→P2025 | Pastos→Cultivo→Pastos | 200 | 18 |
| Reversión | P1986→P2001→P2025 | Urbano→Agua→Urbano | 4 | 0.36 |
| Reversión | P1986→P2001→P2025 | Urbano→Pastos→Urbano | 17 | 1.53 |
| Reversión | P1986→P2001→P2025 | Urbano→Cultivo→Urbano | 49 | 4.41 |
| Reversión | P1986→P2001→P2025 | Cultivo→Bosque→Cultivo | 142 | 12.78 |
| Reversión | P1986→P2001→P2025 | Cultivo→Agua→Cultivo | 85 | 7.65 |
| Reversión | P1986→P2001→P2025 | Cultivo→Pastos→Cultivo | 1410 | 126.9 |
| Reversión | P1986→P2001→P2025 | Cultivo→Urbano→Cultivo | 81 | 7.29 |

| codigo | descripcion | pixeles | area_ha |
| --- | --- | --- | --- |
| 1 | Trayectoria completa sin las señales evaluadas | 691402 | 62226.18 |
| 2 | Transición de revisión | 412 | 37.08 |
| 3 | Reversión A→B→A | 57744 | 5196.96 |
| 4 | Transición de revisión y reversión A→B→A | 80 | 7.2 |

Las etiquetas de P1986 se migraron por estabilidad espectral. La exactitud de los mapas,
las áreas ajustadas y sus incertidumbres requieren referencias independientes.
El inventario `verificacion_tif.csv` registra las comprobaciones de los 25 GeoTIFF.
