# BRPS — Boundary-to-Retract Pullback Synthesis (v1.1-paper)

[![Reproducibility CI](https://github.com/hassaanmaqsood/brps/actions/workflows/reproduce.yml/badge.svg)](https://github.com/hassaanmaqsood/brps/actions/workflows/reproduce.yml)
[![Interactive Studio](https://img.shields.io/badge/Live%20Studio-GitHub%20Pages-38bdf8)](https://hassaanmaqsood.github.io/brps/)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-34d399)](LICENSE)

Reference Python implementation, automated mathematical verification suite, external incumbent baselines (PrusaSlicer Arachne CLI & Gmsh `BoundaryLayer`), zero-hand-copy LaTeX paper pipeline, and interactive browser studio for **Boundary-to-Retract Pullback Synthesis (BRPS) v1.1-paper**.

## Headline Verified Metrics (synced from `benchmarks/results/SUMMARY.md`)

- **Concentric Annulus Convergence:** $O(h^{1.99})$ in $L_2$ across $N \in \{16, 32, 64, 128\}$ (finest $L_2 = 2.00 \times 10^{-6}$).
- **Two-Regime Hybrid Solver:** Box-Cox $q$-Log Dir-0 recovers exact harmonic $u_H$ within $L_\infty = 0.0002$ at $\epsilon = 20D$ (eliminating raw Dir-0's $0.0791$ saturation plateau) and runs **20.9× faster** than $p=8$ harmonic continuation; FSM-warm-started Godunov-Newton converges in **4 iterations** to residual $< 10^{-10}$ at $\epsilon/D = 10^{-5}$ and exact $\epsilon = 0$.
- **Strict-DMP Alcove Gate:** Oberman 16-direction AMLE, H3 Weighted Elliptic, and H5 Exact-DMP guarantee **0 interior extrema** even on the `dumbbell_alcove` where exact $v_E$ develops a bulb maximum.
- **10:1 Tapering Fin & 2.5D Stack:** Hysteresis T-Branching achieves **100.0% printability** and **0.0% void** (vs. **48.5%** for fixed-$M$); 2.5D Morphed-Mesh Reuse + Warm-Started Lagged-LU PCG achieves **7.33× speedup** on `lofted_stack_20L` (3.83 mean PCG iterations, 0 extrema).
- **Polar-Frame VAR-T Auxetics:** Restores **$E_x = 100.0\%$**, **$\nu_{xy} = -1.662$**, and **$|\eta_{xy,x}| = 0.0000$** at $\alpha = 60^\circ$ ($|\mu| = 0.268$) with `gap = 0.611`, while emitting `BELTRAMI_CLEARANCE_WARNING` below $\alpha = 55^\circ$.
- **Periodic WFC:** **100.0%** seam-stitch success and **100.0%** zero-island rate across 80 randomized runs.

## Quickstart

```bash
# Run all 30 mathematical verification & adversarial CI gates
make verify

# Regenerate datasets, STLs, and all benchmark CSVs + SUMMARY.md
make reproduce

# Generate zero-hand-copy LaTeX tables, metric macros, and 7 vector PDF figures
make figures

# Compile the core research paper (paper/main.pdf)
make paper

# Run everything end-to-end
make all
```

## Licensing

- Source code (`core/`, `backends/`, `benchmarks/`, `studio/`): **MIT License** ([LICENSE](LICENSE)).
- Datasets (`datasets/`) and paper figures (`paper/figures/`): **CC-BY-4.0**.
