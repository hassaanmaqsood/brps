# BRPS v0.1 Reproducibility Benchmark Summary
Hardware: `x86_64 (4 cores)`

## 0. Concentric Annulus O(h^2) Convergence
| N | Vertices | Faces | h | L2 Error | Linf Error | Order |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 544 | 1024 | 0.04375 | 1.241e-04 | 1.857e-04 | 0.0 |
| 32 | 2112 | 4096 | 0.02187 | 3.163e-05 | 4.672e-05 | 1.97 |
| 64 | 8320 | 16384 | 0.01094 | 7.974e-06 | 1.173e-05 | 1.99 |
| 128 | 33024 | 65536 | 0.00547 | 2.000e-06 | 2.962e-06 | 2.0 |

## 1. Cold-Start Solver Ablation (Median of 3 Cold Runs)
| Domain | V | Method | Time (ms) | Iters | Linf to u_H | Linf to v_E | Width CV | P95/P5 | Extrema |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| eccentric_square_annulus | 377 | Laplace (u_H) | 2.84 | 0 | 0.0000 | 0.2353 | 0.923 | 10.67x | 0 |
| eccentric_square_annulus | 377 | Dir-0 Raw (eps=20D) | 3.56 | 0 | 0.0791 | 0.3021 | 1.839 | 27.78x | 0 |
| eccentric_square_annulus | 377 | Neu-0 Raw (eps=0.08D) | 4.92 | 0 | 0.1355 | 0.1440 | 0.469 | 5.79x | 0 |
| eccentric_square_annulus | 377 | H1 De-warped (eps=20D) | 6.57 | 0 | 0.0000 | 0.2353 | 0.923 | 10.67x | 0 |
| eccentric_square_annulus | 377 | H2 Box-Cox (eps=20D) | 3.62 | 0 | 0.0002 | 0.2353 | 0.924 | 10.69x | 0 |
| eccentric_square_annulus | 377 | H2 Box-Cox (eps=0.08D) | 3.64 | 0 | 0.1382 | 0.1357 | 0.494 | 4.92x | 0 |
| eccentric_square_annulus | 377 | Godunov-Newton (eps=1e-5 D) | 209.27 | 4 | 0.2289 | 0.0082 | 0.356 | 3.48x | 0 |
| eccentric_square_annulus | 377 | Godunov-Newton (eps=0) | 188.49 | 4 | 0.2289 | 0.0082 | 0.356 | 3.48x | 0 |
| eccentric_square_annulus | 377 | Oberman 16-dir AMLE | 80.03 | 7 | 0.2350 | 0.0426 | 0.373 | 3.87x | 0 |
| eccentric_square_annulus | 377 | H3 Weighted Elliptic | 5.21 | 0 | 0.1062 | 0.1406 | 0.63 | 6.03x | 0 |
| eccentric_square_annulus | 377 | H5 Exact-DMP (eps=0.08D) | 6.4 | 0 | 0.3063 | 0.2996 | 0.644 | 19.72x | 0 |
| eccentric_square_annulus | 377 | p-Harmonic (p=8) | 67.95 | 29 | 0.1978 | 0.0641 | 0.416 | 4.11x | 0 |
| eccentric_square_annulus | 377 | Heat Method (2-wall) | 6.96 | 0 | 0.2290 | 0.0397 | 0.369 | 3.65x | 0 |
| eccentric_square_annulus | 377 | Exact v_E (EDT) | 1.25 | 0 | 0.2353 | 0.0000 | 0.355 | 3.47x | 0 |
| solid_l_bracket | 454 | Laplace (u_H) | 2.56 | 0 | 0.0000 | 0.1563 | 0.646 | 4.79x | 0 |
| solid_l_bracket | 454 | Dir-0 Raw (eps=20D) | 3.53 | 0 | 0.0791 | 0.2354 | 1.469 | 10.0x | 0 |
| solid_l_bracket | 454 | Neu-0 Raw (eps=0.08D) | 4.99 | 0 | 0.0692 | 0.1711 | 0.419 | 3.99x | 0 |
| solid_l_bracket | 454 | H1 De-warped (eps=20D) | 12.82 | 0 | 0.0000 | 0.1564 | 0.646 | 4.8x | 0 |
| solid_l_bracket | 454 | H2 Box-Cox (eps=20D) | 6.06 | 0 | 0.0002 | 0.1565 | 0.647 | 4.8x | 0 |
| solid_l_bracket | 454 | H2 Box-Cox (eps=0.08D) | 3.46 | 0 | 0.0607 | 0.1906 | 0.624 | 4.84x | 0 |
| solid_l_bracket | 454 | Godunov-Newton (eps=1e-5 D) | 221.44 | 4 | 0.1552 | 0.0138 | 0.275 | 3.37x | 0 |
| solid_l_bracket | 454 | Godunov-Newton (eps=0) | 194.41 | 3 | 0.1552 | 0.0138 | 0.275 | 3.37x | 0 |
| solid_l_bracket | 454 | Oberman 16-dir AMLE | 81.92 | 5 | 0.1584 | 0.0243 | 0.287 | 3.35x | 0 |
| solid_l_bracket | 454 | H3 Weighted Elliptic | 4.55 | 0 | 0.0789 | 0.1134 | 0.464 | 4.29x | 0 |
| solid_l_bracket | 454 | H5 Exact-DMP (eps=0.08D) | 5.99 | 0 | 0.3152 | 0.3010 | 0.901 | 16.42x | 0 |
| solid_l_bracket | 454 | p-Harmonic (p=8) | 61.38 | 29 | 0.1866 | 0.0508 | 0.319 | 3.58x | 0 |
| solid_l_bracket | 454 | Heat Method (2-wall) | 7.16 | 0 | 0.1473 | 0.0691 | 0.346 | 3.4x | 0 |
| solid_l_bracket | 454 | Exact v_E (EDT) | 3.57 | 0 | 0.1563 | 0.0000 | 0.275 | 3.39x | 0 |
| u_shape | 581 | Laplace (u_H) | 2.54 | 0 | 0.0000 | 0.1783 | 0.374 | 2.7x | 0 |
| u_shape | 581 | Dir-0 Raw (eps=20D) | 3.5 | 0 | 0.0791 | 0.2415 | 0.677 | 5.78x | 0 |
| u_shape | 581 | Neu-0 Raw (eps=0.08D) | 5.5 | 0 | 0.0916 | 0.1418 | 0.3 | 2.46x | 0 |
| u_shape | 581 | H1 De-warped (eps=20D) | 7.19 | 0 | 0.0000 | 0.1784 | 0.374 | 2.7x | 0 |
| u_shape | 581 | H2 Box-Cox (eps=20D) | 3.36 | 0 | 0.0002 | 0.1785 | 0.375 | 2.71x | 0 |
| u_shape | 581 | H2 Box-Cox (eps=0.08D) | 3.39 | 0 | 0.0558 | 0.1829 | 0.443 | 3.91x | 0 |
| u_shape | 581 | Godunov-Newton (eps=1e-5 D) | 268.87 | 5 | 0.1588 | 0.0394 | 0.211 | 1.92x | 0 |
| u_shape | 581 | Godunov-Newton (eps=0) | 254.6 | 5 | 0.1589 | 0.0395 | 0.211 | 1.92x | 0 |
| u_shape | 581 | Oberman 16-dir AMLE | 222.45 | 5 | 0.1802 | 0.0208 | 0.216 | 1.96x | 0 |
| u_shape | 581 | H3 Weighted Elliptic | 4.58 | 0 | 0.0628 | 0.1155 | 0.281 | 2.16x | 0 |
| u_shape | 581 | H5 Exact-DMP (eps=0.08D) | 6.48 | 0 | 0.3220 | 0.3192 | 1.414 | 24.08x | 0 |
| u_shape | 581 | p-Harmonic (p=8) | 56.45 | 28 | 0.1566 | 0.0547 | 0.221 | 1.89x | 0 |
| u_shape | 581 | Heat Method (2-wall) | 7.38 | 0 | 0.1146 | 0.0637 | 0.251 | 2.27x | 0 |
| u_shape | 581 | Exact v_E (EDT) | 8.98 | 0 | 0.1783 | 0.0000 | 0.21 | 1.92x | 0 |
| dumbbell_alcove | 524 | Laplace (u_H) | 3.57 | 0 | 0.0000 | 0.1785 | 2.859 | 216.19x | 0 |
| dumbbell_alcove | 524 | Dir-0 Raw (eps=20D) | 5.0 | 0 | 0.0791 | 0.2432 | 3.294 | 1386.83x | 0 |
| dumbbell_alcove | 524 | Neu-0 Raw (eps=0.08D) | 6.99 | 0 | 0.0806 | 0.1222 | 1.067 | 8.95x | 0 |
| dumbbell_alcove | 524 | H1 De-warped (eps=20D) | 9.21 | 0 | 0.0000 | 0.1785 | 2.856 | 215.76x | 0 |
| dumbbell_alcove | 524 | H2 Box-Cox (eps=20D) | 4.65 | 0 | 0.0002 | 0.1786 | 2.856 | 215.88x | 0 |
| dumbbell_alcove | 524 | H2 Box-Cox (eps=0.08D) | 5.57 | 0 | 0.0837 | 0.1243 | 1.164 | 10.92x | 0 |
| dumbbell_alcove | 524 | Godunov-Newton (eps=1e-5 D) | 284.1 | 3 | 0.1860 | 0.0088 | 1.073 | 3.21x | 0 |
| dumbbell_alcove | 524 | Godunov-Newton (eps=0) | 237.35 | 1 | 0.1860 | 0.0088 | 1.074 | 3.21x | 1 |
| dumbbell_alcove | 524 | Oberman 16-dir AMLE | 112.42 | 10 | 0.1806 | 0.1403 | 1.442 | 15.85x | 0 |
| dumbbell_alcove | 524 | H3 Weighted Elliptic | 6.72 | 0 | 0.0917 | 0.1628 | 2.291 | 55.62x | 0 |
| dumbbell_alcove | 524 | H5 Exact-DMP (eps=0.08D) | 7.84 | 0 | 0.3037 | 0.3166 | 0.635 | 19.75x | 0 |
| dumbbell_alcove | 524 | p-Harmonic (p=8) | 78.4 | 30 | 0.1620 | 0.1400 | 1.451 | 16.14x | 0 |
| dumbbell_alcove | 524 | Heat Method (2-wall) | 8.59 | 0 | 0.1971 | 0.0398 | 0.534 | 3.69x | 0 |
| dumbbell_alcove | 524 | Exact v_E (EDT) | 7.42 | 0 | 0.1785 | 0.0000 | 0.771 | 3.17x | 1 |

## 1b. Asymptotic Solver Runtime Scaling (Eccentric Annulus)
| Vertices | Faces | Method | Time (ms) |
| ---: | ---: | --- | ---: |
| 377 | 622 | Laplace (u_H) | 2.62 |
| 377 | 622 | H2 Box-Cox (eps=0.08D) | 3.5 |
| 377 | 622 | Heat Method (2-wall) | 6.8 |
| 377 | 622 | p-Harmonic (p=8) | 66.93 |
| 377 | 622 | Oberman 16-dir AMLE | 77.95 |
| 377 | 622 | Godunov-Newton (eps=0) | 183.04 |
| 1316 | 2432 | Laplace (u_H) | 6.5 |
| 1316 | 2432 | H2 Box-Cox (eps=0.08D) | 8.17 |
| 1316 | 2432 | Heat Method (2-wall) | 21.5 |
| 1316 | 2432 | p-Harmonic (p=8) | 179.87 |
| 1316 | 2432 | Oberman 16-dir AMLE | 324.28 |
| 1316 | 2432 | Godunov-Newton (eps=0) | 875.96 |
| 3866 | 7428 | Laplace (u_H) | 19.18 |
| 3866 | 7428 | H2 Box-Cox (eps=0.08D) | 28.15 |
| 3866 | 7428 | Heat Method (2-wall) | 83.49 |
| 3866 | 7428 | p-Harmonic (p=8) | 578.84 |
| 3866 | 7428 | Oberman 16-dir AMLE | 1120.93 |
| 3866 | 7428 | Godunov-Newton (eps=0) | 2915.65 |
| 8940 | 17388 | Laplace (u_H) | 50.3 |
| 8940 | 17388 | H2 Box-Cox (eps=0.08D) | 54.8 |
| 8940 | 17388 | Heat Method (2-wall) | 190.13 |
| 8940 | 17388 | p-Harmonic (p=8) | 1474.46 |
| 8940 | 17388 | Oberman 16-dir AMLE | 2455.38 |
| 8940 | 17388 | Godunov-Newton (eps=0) | 5911.43 |

## 1c. Regime A<->B Switch Jump (Unblended vs C1 Hermite Blended) & Pullback Jacobian Positivity
| Domain | eps | eps*/D | Unblended Jump | Blended Jump | det J > 0 (%) | Min Angle (deg) | Mean Angle (deg) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| eccentric_square_annulus | 20D | 0.072 | 0.077 | 2e-05 | 99.52 | 64.9 | 90.0 |
| eccentric_square_annulus | 0.08D | 0.072 | 0.077 | 2e-05 | 99.52 | 64.9 | 90.0 |
| eccentric_square_annulus | 0 | 0.072 | 0.077 | 2e-05 | 99.52 | 55.0 | 90.1 |
| solid_l_bracket | 20D | 0.053 | 0.1012 | 2e-05 | 100.0 | 65.3 | 90.0 |
| solid_l_bracket | 0.08D | 0.053 | 0.1012 | 2e-05 | 100.0 | 62.0 | 90.0 |
| solid_l_bracket | 0 | 0.053 | 0.1012 | 2e-05 | 100.0 | 60.2 | 90.0 |
| dumbbell_alcove | 20D | 0.0544 | 0.05 | 2e-05 | 100.0 | 55.9 | 90.0 |
| dumbbell_alcove | 0.08D | 0.0544 | 0.05 | 2e-05 | 100.0 | 36.7 | 90.0 |
| dumbbell_alcove | 0 | 0.0544 | 0.05 | 2e-05 | 99.66 | 11.4 | 90.5 |

## 2. AM Kinematics (4 Geometries), 10:1 Fin, & 2.5D Stack
| Geometry | Strategy | Tracks | Layer Time (s) | Saved (%) | Retractions | Travel (mm) | Self-Int. |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Solid L-Bracket (h=0) | BRPS Single-Stroke Spiral | 12 | 13.518 | 10.1 | 0 | 0.0 | 0 |
| Solid L-Bracket (h=0) | Classic Concentric Loops | 12 | 15.045 | 0.0 | 11 | 7.19 | 0 |
| Annular Bracket | BRPS Single-Stroke Spiral | 36 | 37.381 | 12.8 | 0 | 0.0 | 0 |
| Annular Bracket | Classic Concentric Loops | 36 | 42.893 | 0.0 | 35 | 14.58 | 0 |
| Square Bracket (90° Corners) | BRPS Single-Stroke Spiral | 22 | 16.241 | 15.9 | 0 | 0.0 | 0 |
| Square Bracket (90° Corners) | Classic Concentric Loops | 22 | 19.312 | 0.0 | 21 | 11.77 | 0 |
| Eccentric Annulus | BRPS Single-Stroke Spiral | 22 | 15.979 | 16.4 | 0 | 0.0 | 0 |
| Eccentric Annulus | Classic Concentric Loops | 22 | 19.105 | 0.0 | 21 | 21.01 | 0 |

| Tapering Fin Strategy | Transitions | Printable (%) | Void (%) | Width Range (mm) |
| --- | ---: | ---: | ---: | --- |
| Fixed-M (M=10) | 0 | 48.5 | 51.5 | [0.08, 0.8] |
| MAT Nearest-Int (Smooth) | 16 | 100.0 | 0.0 | [0.379, 0.556] |
| MAT Nearest-Int (Wavy) | 12 | 100.0 | 0.0 | [0.423, 0.481] |
| BRPS Hysteresis (Smooth) | 16 | 100.0 | 0.0 | [0.32, 0.472] |
| BRPS Hysteresis (Wavy) | 0 | 100.0 | 0.0 | [0.408, 0.442] |

| 2.5D Stack Mode | Layers | Time (ms) | Fresh CDTs | Mean PCG Iters | Speedup | Max Extrema |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fresh CDT + LU (Baseline) | 20 | 1888.2 | 20 | 0.0 | 1.0x | 0 |
| Morphed-Mesh + Lagged-LU PCG | 20 | 258.4 | 2 | 3.83 | 7.31x | 0 |

## 3. Shielded Multi-Hole Monotone-Collar & Voronoi-Screened Atlas
| Domain | Mode | min d_n u | Flux Imbalance | Patch Saddles | Collar Span (%) |
| --- | --- | ---: | ---: | ---: | ---: |
| multi_hole_collinear_3 | Unconstrained Capacity | -0.2167 | 1.0 | 2 | 0.0 |
| multi_hole_collinear_3 | Monotone-Collar Cone LP | 0.0455 | 1.162 | 2 | 100.0 |
| multi_hole_collinear_3 | Voronoi-Screened Atlas | >0 (per-patch) | 1.0 | 0 | 100.0 |
| multi_hole_disparate_2 | Unconstrained Capacity | -0.2453 | 1.0 | 1 | 0.0 |
| multi_hole_disparate_2 | Monotone-Collar Cone LP | 0.0494 | 1.08 | 1 | 100.0 |
| multi_hole_disparate_2 | Voronoi-Screened Atlas | >0 (per-patch) | 1.0 | 0 | 100.0 |
| multi_hole_asymmetric_3 | Unconstrained Capacity | -0.1754 | 1.0 | 2 | 0.0 |
| multi_hole_asymmetric_3 | Monotone-Collar Cone LP | 0.045 | 1.109 | 2 | 100.0 |
| multi_hole_asymmetric_3 | Voronoi-Screened Atlas | >0 (per-patch) | 1.0 | 0 | 100.0 |

## 4. Metamaterial Shear Cliff & Polar-Frame VAR-T (3x3 Clearance + Joint Angle)
| alpha | |mu| | Pas Ex% | Pas Ey% | Pas nu | Pas |eta| | VAR-T Ex% | VAR-T Ey% | VAR-T nu | VAR-T |eta| | rho/rho0 | Gap | Angle | Feas |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 90.0 | 0.0 | 100.0 | 100.0 | -1.662 | 0.0 | 100.0 | 100.0 | -1.662 | 0.0 | 1.0 | 0.391 | 65.0 | True |
| 75.0 | 0.1317 | 57.9 | 79.7 | -1.4 | 3.2601 | 102.9 | 93.1 | -1.595 | 0.0074 | 1.22 | 0.276 | 47.96 | True |
| 65.0 | 0.2217 | 32.6 | 57.9 | -1.241 | 3.2189 | 98.8 | 60.7 | -1.449 | 0.0379 | 1.43 | 0.275 | 43.99 | True |
| 60.0 | 0.2679 | 24.7 | 48.4 | -1.19 | 3.0466 | 80.2 | 45.9 | -1.108 | 0.0724 | 1.52 | 0.167 | 32.15 | True |
| 55.0 | 0.3153 | 19.1 | 40.3 | -1.153 | 2.8662 | 44.1 | 52.8 | -0.799 | 0.2731 | 1.74 | 0.118 | 22.0 | True |
| 50.0 | 0.364 | 14.9 | 33.4 | -1.125 | 2.6994 | 23.8 | 70.7 | -0.599 | 0.5722 | 2.04 | 0.171 | 22.0 | True |
| 45.0 | 0.4142 | 11.7 | 27.7 | -1.102 | 2.553 | 31.0 | 63.2 | -0.424 | 0.6526 | 1.83 | -0.095 | 22.0 | False |

## 4b. Full-Part BRPS-Mapped Graded VAR-T Lattice
| Domain | Cells | Passive | VAR-T | Warn | Min Alpha | Max |mu| | Pas Mean Ex% | VAR-T Mean Ex% | Pas Min Ex% | VAR-T Min Ex% | Pas |eta| | VAR-T |eta| |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| eccentric_bracket_eikonal | 64 | 36 | 28 | 0 | 75.1 | 0.131 | 88.1 | 98.0 | 57.9 | 92.6 | 1.526 | 0.61 |
| solid_l_bracket | 51 | 44 | 6 | 1 | 60.2 | 0.266 | 94.5 | 96.9 | 24.7 | 80.2 | 0.809 | 0.632 |

## 5. External Baselines (Gmsh BoundaryLayer + Q1/P1 FEM & Arachne CLI)
| Domain | Tool | Quads | Tris | Min SJ | Mean SJ | Max Skew | FEM Energy |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| concentric_annulus | BRPS O-Grid | 576 | 0 | 0.9918 | 0.9977 | 0.0814 | 5.2301 |
| naca0012_airfoil | BRPS O-Grid | 672 | 0 | 0.1405 | 0.9528 | 0.9103 | 3.129 |
| concentric_annulus | Gmsh BoundaryLayer | 512 | 1562 | 0.9988 | 0.9988 | 0.0314 | 5.223 |
| naca0012_airfoil | Gmsh BoundaryLayer | 624 | 3592 | 0.1097 | 0.9898 | 0.93 | 3.121 |
| tube_bank_3cyl | Gmsh BoundaryLayer | 1080 | 536 | 0.9978 | 0.9978 | 0.0419 | 8.7381 |
| tube_bank_3cyl | BRPS Voronoi-Atlas O-Grid | 768 | 0 | 0.4344 | 0.9106 | 0.714 |  |

| Model | Tool | Status | Layer Time (s) | Retractions | Void (%) | Overfill (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| annular_bracket | BRPS Spiral | OK | 37.381 | 0 | 0.16 | 1.05 |
| annular_bracket | PrusaSlicer 2.7.2 Arachne | OK_VERIFIED_GCODE | 39.047 | 35 | 0.16 | 0.06 |

## 6. Periodic WFC Connectivity
| Grid | Seeds | Seam Stitch Success | Zero-Island Rate | Mean Backtracks |
| --- | ---: | ---: | ---: | ---: |
| 8x4 | 40 | 100.0% | 100.0% | 0.0 |
| 12x4 | 40 | 100.0% | 100.0% | 0.0 |
