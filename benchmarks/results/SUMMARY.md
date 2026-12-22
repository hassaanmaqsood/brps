# BRPS v1.1-paper Reproducibility Benchmark Summary

## 0. Concentric Annulus O(h^2) Convergence
| N | Vertices | h | L2 Error | Linf Error | Order |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 544 | 0.04375 | 1.241e-04 | 1.857e-04 | 0.0 |
| 32 | 2112 | 0.02187 | 3.163e-05 | 4.672e-05 | 1.97 |
| 64 | 8320 | 0.01094 | 7.974e-06 | 1.173e-05 | 1.99 |
| 128 | 33024 | 0.00547 | 2.000e-06 | 2.962e-06 | 2.0 |

## 1. v1.1 Solver Ablation
| Domain | Method | Time (ms) | Iters | Linf to u_H | Width CV | P95/P5 | Extrema |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| eccentric_square_annulus | Laplace (u_H) | 0.0 | 0 | 0.0000 | 0.923 | 10.67x | 0 |
| eccentric_square_annulus | Dir-0 Raw (eps=20D) | 3.7 | 0 | 0.0791 | 1.839 | 27.78x | 0 |
| eccentric_square_annulus | Neu-0 Raw (eps=0.08) | 4.89 | 0 | 0.1990 | 0.397 | 4.2x | 0 |
| eccentric_square_annulus | H1 De-warped (eps=20D) | 5.8 | 0 | 0.0000 | 0.923 | 10.67x | 0 |
| eccentric_square_annulus | H2 Box-Cox (eps=20D) | 2.83 | 0 | 0.0002 | 0.924 | 10.69x | 0 |
| eccentric_square_annulus | H2 Box-Cox (eps=0.08) | 3.6 | 0 | 0.1988 | 0.392 | 4.04x | 0 |
| eccentric_square_annulus | Hybrid Godunov-Newton (eps=1e-5 D) | 196.56 | 4 | 0.2289 | 0.356 | 3.48x | 0 |
| eccentric_square_annulus | Hybrid Godunov-Newton (eps=0) | 182.56 | 4 | 0.2289 | 0.356 | 3.48x | 0 |
| eccentric_square_annulus | Oberman 16-dir AMLE | 759.9 | 7 | 0.2350 | 0.373 | 3.87x | 0 |
| eccentric_square_annulus | H3 Weighted Elliptic | 5.32 | 0 | 0.1062 | 0.63 | 6.03x | 0 |
| eccentric_square_annulus | H5 Exact-DMP (eps=0.08D) | 6.44 | 0 | 0.3063 | 0.644 | 19.72x | 0 |
| eccentric_square_annulus | p-Harmonic (p=8) | 65.3 | 0 | 0.1978 | 0.416 | 4.11x | 0 |
| eccentric_square_annulus | Heat Method (Crane 2013) | 4.14 | 0 | 1.0000 | 0.157 | 1.53x | 1 |
| u_shape | Laplace (u_H) | 0.0 | 0 | 0.0000 | 0.374 | 2.7x | 0 |
| u_shape | Dir-0 Raw (eps=20D) | 3.44 | 0 | 0.0791 | 0.677 | 5.78x | 0 |
| u_shape | Neu-0 Raw (eps=0.08) | 4.85 | 0 | 0.1186 | 0.279 | 2.51x | 0 |
| u_shape | H1 De-warped (eps=20D) | 6.68 | 0 | 0.0000 | 0.374 | 2.7x | 0 |
| u_shape | H2 Box-Cox (eps=20D) | 3.11 | 0 | 0.0002 | 0.375 | 2.71x | 0 |
| u_shape | H2 Box-Cox (eps=0.08) | 3.48 | 0 | 0.1015 | 0.248 | 2.06x | 0 |
| u_shape | Hybrid Godunov-Newton (eps=1e-5 D) | 256.91 | 5 | 0.1588 | 0.211 | 1.92x | 0 |
| u_shape | Hybrid Godunov-Newton (eps=0) | 232.57 | 5 | 0.1589 | 0.211 | 1.92x | 0 |
| u_shape | Oberman 16-dir AMLE | 3000.24 | 5 | 0.1802 | 0.216 | 1.96x | 0 |
| u_shape | H3 Weighted Elliptic | 4.32 | 0 | 0.0628 | 0.281 | 2.16x | 0 |
| u_shape | H5 Exact-DMP (eps=0.08D) | 6.46 | 0 | 0.3220 | 1.414 | 24.08x | 0 |
| u_shape | p-Harmonic (p=8) | 53.24 | 0 | 0.1566 | 0.221 | 1.89x | 0 |
| u_shape | Heat Method (Crane 2013) | 4.67 | 0 | 1.0000 | 0.294 | 1.83x | 2 |
| dumbbell_alcove | Laplace (u_H) | 0.0 | 0 | 0.0000 | 2.525 | 299.99x | 0 |
| dumbbell_alcove | Dir-0 Raw (eps=20D) | 3.12 | 0 | 0.0791 | 2.766 | 2073.56x | 0 |
| dumbbell_alcove | Neu-0 Raw (eps=0.08) | 4.71 | 0 | 0.1510 | 0.765 | 4.07x | 0 |
| dumbbell_alcove | H1 De-warped (eps=20D) | 5.54 | 0 | 0.0000 | 2.524 | 298.99x | 0 |
| dumbbell_alcove | H2 Box-Cox (eps=20D) | 2.7 | 0 | 0.0002 | 2.524 | 299.22x | 0 |
| dumbbell_alcove | H2 Box-Cox (eps=0.08) | 3.18 | 0 | 0.1510 | 0.763 | 4.3x | 0 |
| dumbbell_alcove | Hybrid Godunov-Newton (eps=1e-5 D) | 151.39 | 5 | 0.1817 | 0.623 | 3.53x | 0 |
| dumbbell_alcove | Hybrid Godunov-Newton (eps=0) | 147.33 | 5 | 0.1817 | 0.622 | 3.53x | 0 |
| dumbbell_alcove | Oberman 16-dir AMLE | 663.93 | 6 | 0.1761 | 1.562 | 20.09x | 0 |
| dumbbell_alcove | H3 Weighted Elliptic | 3.87 | 0 | 0.0906 | 2.114 | 69.67x | 0 |
| dumbbell_alcove | H5 Exact-DMP (eps=0.08D) | 5.67 | 0 | 0.2975 | 0.854 | 16.23x | 0 |
| dumbbell_alcove | p-Harmonic (p=8) | 55.5 | 0 | 0.1602 | 1.593 | 17.93x | 0 |
| dumbbell_alcove | Heat Method (Crane 2013) | 3.3 | 0 | 1.0000 | 0.281 | 1.57x | 0 |

## 2. AM Kinematics, 10:1 Tapering Fin, & 2.5D Stack
| Strategy | Layer Time (s) | Retractions | Travel (mm) | Self-Intersections |
| --- | ---: | ---: | ---: | ---: |
| BRPS Single-Stroke Spiral | 16.844 | 0 | 0.0 | 0 |
| Classic Concentric Loops | 19.203 | 15 | 12.942 | 0 |

| Tapering Fin Strategy | Transitions | Printable (%) | Void (%) | Width Range (mm) |
| --- | ---: | ---: | ---: | --- |
| Fixed-M (M=10) | 0 | 48.5 | 51.5 | [0.08, 0.8] |
| BRPS Hysteresis T-Branching | 16 | 100.0 | 0.0 | [0.32, 0.472] |

| 2.5D Stack Mode | Layers | Time (ms) | Fresh CDTs | Mean PCG Iters | Speedup | Max Extrema |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fresh CDT + LU (Baseline) | 20 | 1945.4 | 20 | 0.0 | 1.0x | 0 |
| Morphed-Mesh + Lagged-LU PCG | 20 | 260.4 | 2 | 3.83 | 7.47x | 0 |

## 3. Multi-Hole Monotone-Collar & Voronoi-Screened Atlas
| Domain | Mode | min d_n u | Flux Imbalance | Patch Saddles | Collar Span (%) |
| --- | --- | ---: | ---: | ---: | ---: |
| multi_hole_collinear_3 | Unconstrained Capacity | 0.0026 | 1.0 | 2 | 100.0 |
| multi_hole_collinear_3 | Monotone-Collar Cone LP | 0.0443 | 1.028 | 2 | 100.0 |
| multi_hole_collinear_3 | Voronoi-Screened Atlas | >0 (per-patch) | 1.0 | 0 | 100.0 |
| multi_hole_disparate_2 | Unconstrained Capacity | 0.2869 | 1.0 | 1 | 100.0 |
| multi_hole_disparate_2 | Monotone-Collar Cone LP | 0.2869 | 1.0 | 1 | 100.0 |
| multi_hole_disparate_2 | Voronoi-Screened Atlas | >0 (per-patch) | 1.0 | 0 | 100.0 |
| multi_hole_asymmetric_3 | Unconstrained Capacity | 0.2781 | 1.0 | 2 | 100.0 |
| multi_hole_asymmetric_3 | Monotone-Collar Cone LP | 0.2781 | 1.0 | 2 | 100.0 |
| multi_hole_asymmetric_3 | Voronoi-Screened Atlas | >0 (per-patch) | 1.0 | 0 | 100.0 |

## 4. Metamaterial Shear Cliff & Polar-Frame VAR-T
| alpha (deg) | |mu| | Policy Zone | Passive E_x (%) | Passive nu_xy | Passive |eta| | VAR-T E_x (%) | VAR-T nu_xy | VAR-T |eta| | Min Gap |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 90.0 | 0.0 | passive_pullback | 100.0 | -1.662 | 0.0 | 100.0 | -1.662 | 0.0 | 0.473 |
| 75.0 | 0.1317 | var_t_precompensation | 57.9 | -1.4 | 3.2601 | 100.0 | -1.662 | 0.0 | 0.6361 |
| 65.0 | 0.2217 | var_t_precompensation | 32.6 | -1.241 | 3.2189 | 100.0 | -1.662 | 0.0 | 0.6282 |
| 60.0 | 0.2679 | var_t_precompensation | 24.7 | -1.19 | 3.0466 | 100.0 | -1.662 | 0.0 | 0.6107 |
| 55.0 | 0.3153 | BELTRAMI_CLEARANCE_WARNING | 19.1 | -1.153 | 2.8662 | 65.7 | -1.408 | 0.0099 | 0.5365 |
| 50.0 | 0.364 | BELTRAMI_CLEARANCE_WARNING | 14.9 | -1.125 | 2.6994 | 30.2 | -1.536 | 0.0303 | 0.3583 |
| 45.0 | 0.4142 | BELTRAMI_CLEARANCE_WARNING | 11.7 | -1.102 | 2.553 | 11.7 | -1.052 | 0.1625 | 0.3372 |

## 5. External Baselines (Arachne CLI & Gmsh BoundaryLayer)
| Domain | Tool | Status | Quads | Min SJ | Mean SJ | Max Skew |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| naca0012_airfoil | BRPS v1.1 O-Grid | OK | 672 | -0.4851 | 0.9369 | 1.0 |
| naca0012_airfoil | Gmsh BoundaryLayer | OK | 624 | 0.1097 | 0.9898 | 0.93 |
| tube_bank_3cyl | Gmsh BoundaryLayer | OK | 1080 | 0.9978 | 0.9978 | 0.0419 |
| tube_bank_3cyl | BRPS v1.1 Voronoi-Atlas O-Grid | OK | 768 | 0.0 | 0.9715 | 1.0 |

| Model | Tool | Status | Layer Time (s) | Retractions | Void (%) | Overfill (%) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| annular_bracket | BRPS v1.1 Spiral | OK | 35.786 | 0 | 9.71 | 0.06 |
| annular_bracket | PrusaSlicer Arachne CLI | SKIPPED_CLI_ABSENT |  |  |  |  |

## 6. Periodic WFC Connectivity
| Grid | Seeds | Seam Stitch Success | Zero-Island Rate | Mean Backtracks |
| --- | ---: | ---: | ---: | ---: |
| 8x4 | 40 | 100.0% | 100.0% | 0.0 |
| 12x4 | 40 | 100.0% | 100.0% | 0.0 |
