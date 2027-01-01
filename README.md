# BRPS — Boundary-to-Retract Pullback Synthesis (`v0.1`)

[![Reproducibility CI](https://github.com/hassaanmaqsood/brps/actions/workflows/reproduce.yml/badge.svg)](https://github.com/hassaanmaqsood/brps/actions/workflows/reproduce.yml)
[![Interactive Studio](https://img.shields.io/badge/Live%20Studio-GitHub%20Pages-38bdf8)](https://hassaanmaqsood.github.io/brps/)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-34d399)](LICENSE)

Reference Python engine, automated verification suite, external baselines (PrusaSlicer Arachne CLI in CI & Gmsh `BoundaryLayer` with $Q_1/P_1$ FEM energy), automated LaTeX paper pipeline, and interactive browser studio for **Boundary-to-Retract Pullback Synthesis (BRPS) `v0.1`**.

## Headline Verified Metrics (synced from `benchmarks/results/SUMMARY.md`)

Measured on `x86_64 (4 cores)` with cold-start timings (LU cache flushed before each call, median of 3 runs).

- **Concentric Annulus Convergence:** $O(h^{1.99})$ in $L_2$ across $N \in \{16, 32, 64, 128\}$ (finest $L_2 = 2.00 \times 10^{-6}$, order `2.0`).
- **Two-Regime Hybrid Solver & Scaling:** Box-Cox $q$-Log Dir-0 recovers exact harmonic $u_H$ within $L_\infty = 0.0002$ at $\epsilon = 20D$ (removing raw Dir-0's `0.0791` plateau). At $V = 8{,}940$ vertices, Box-Cox finishes in `421.3 ms` (`1.9×` faster than two-wall Heat Method at `820.1 ms` and `12.9×` faster than $p=8$ harmonic continuation at `5449.1 ms`, vs. `15.9 s` for graph AMLE and `39.1 s` for Godunov-Newton). Godunov-Newton crosses the `float64` underflow wall at $\epsilon = 10^{-5}D$ in `4` iterations and matches exact $v_E$ within `0.0082` (Eccentric) and `0.0088` (Dumbbell).
- **Non-Convex Solid ($h=0$) L-Bracket & Dumbbell Alcove ($V=524$):** On the non-convex $30\times 30$ mm filleted L-bracket, Q-MAT corner-spur pruning + double-cover slit inflation + periodic harmonic 1-form $u$ yields `100.0%` positive $\det J_\Phi$ and a zero-retraction spiral (`0` self-intersections, **10.2%** layer-time savings). On Dumbbell Alcove, exact $v_E$ and Godunov-Newton ($\epsilon = 0$) both capture **1** interior bulb maximum; graph 16-dir AMLE (`218.89 ms`), H3, and H5 produce **0 interior extrema**.
- **Shielded Multi-Hole Plates:** On all three plates (`collinear_3`, `disparate_2`, `asymmetric_3`), unconstrained capacity balancing produces negative collar flux (`-0.2167`, `-0.2453`, `-0.1754`), while the Monotone-Collar Cone LP restores strictly positive flux (`+0.0455`, `+0.0494`, `+0.0450`) and Voronoi-Screened Atlases yield **0** patch saddles with `100.0%` collar span and Bi-MDF seam-count computation.
- **AM Simulation, PrusaSlicer 2.7.2 Arachne & 2.5D Stack:** Single-stroke spirals eliminate all retractions across the non-convex L-bracket and three closed brackets (**10.2%**, **12.8%**, **15.2%**, and **15.4%** simulated Klipper layer-time savings, **0** self-intersections). Against Ubuntu 24.04 PrusaSlicer 2.7.2 Arachne on the 0.20 mm annular bracket (`M = 36`), BRPS cuts layer time by **3.5%** (`37.68 s` vs `39.05 s`) and eliminates all **35 retractions** and `48.6 mm` travel, while Arachne achieves tighter raster fill (`0.16%` vs `2.71%` void). On a 1D 10:1 tapering fin, both MAT nearest-integer drops and BRPS Hysteresis achieve **100.0% printability** in **16 drops** (vs **48.5%** fixed-$M$), while Hysteresis cuts wavy-channel chatter from **12** to **0** swaps. On a 20-layer lofted stack, morphed-mesh reuse + lagged-LU PCG gives a **7.16× speedup** (`13072.6 ms` → `1825.0 ms`, `3.83` mean PCG iters).
- **Polar-Frame VAR-T Auxetics ($3\times 3$ clearance + joint-angle guards):** At $\alpha = 65^\circ$, VAR-T holds raw $E_x = 98.8\%$ (specific stiffness $E_x/\rho = 69.1\%$, **2.1×** passive `32.6%`), $E_y = 60.7\%$, $\nu_{xy} = -1.449$, $|\eta_{xy,x}| = 0.0379$, `gap = 0.275`, `angle = 43.99°`. Width caps saturate at $\alpha = 60^\circ$ ($E_x = 80.2\%$, $E_x/\rho = 52.9\%$); the active `22.00°` angle bound cuts stiffness to `44.1%` at $55^\circ$ and `23.8%` at $50^\circ$, and struts physically collide at $45^\circ$ (`gap = -0.095`).
- **Pure-Quad O-Grids vs. Gmsh `BoundaryLayer`:** Strictly positive 100% pure-quad grids on all domains — Concentric Annulus `Min SJ = +0.9918` (`0.22%` FEM error vs exact `5.2187`); NACA 0012 BRPS `Min SJ = +0.1405` (beats hybrid Gmsh `+0.1097`, $Q_1$ FEM energy `3.1290` vs `3.1210`, `0.26%` diff); 3-cylinder tube bank `Min SJ = +0.4344`.
- **Periodic WFC (experimental backend):** `100.0%` seam-stitch success and `100.0%` zero-island rate across 80 randomized runs.

*Note:* Verified Ubuntu 24.04 PrusaSlicer 2.7.2 Arachne G-code baselines live in `datasets/baselines/`; GitHub Actions also runs `prusa-slicer` live on Ubuntu 24.04. Physical 3D prints remain future work.

## Quickstart

```bash
# Run all 32 verification & adversarial CI gates
make verify

# Regenerate datasets, STLs, and all benchmark CSVs + SUMMARY.md
make reproduce

# Generate LaTeX tables, metric macros, and 7 vector PDF figures
make figures

# Compile the research paper (paper/main.pdf; intermediates go to tmp/latex/)
make paper

# Run everything end-to-end
make all
```

## Licensing

- Source code (`core/`, `backends/`, `benchmarks/`, `studio/`): **MIT License** ([LICENSE](LICENSE)).
- Datasets (`datasets/`) and paper figures (`paper/figures/`): **CC-BY-4.0**.
