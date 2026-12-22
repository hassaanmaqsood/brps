---
title: 'BRPS: A Decoupled 2D/2.5D Boundary-to-Retract Pullback Synthesis Engine for Additive Manufacturing, Metamaterials, and O-Grid Meshing'
tags:
  - Python
  - computational geometry
  - additive manufacturing
  - screened Poisson
  - conformal metamaterials
  - mesh generation
authors:
  - name: Hassaan Maqsood
    orcid: 0000-0000-0000-0000
    affiliation: 1
affiliations:
  - name: Independent Researcher, Islamabad, Pakistan
    index: 1
date: 22 December 2026
bibliography: paper.bib
---

# Summary

**BRPS (Boundary-to-Retract Pullback Synthesis)** is an open-source Python library, verification suite, and browser studio. It maps arbitrary 2D planar domains and 2.5D lofted stacks to periodic canonical coordinates $[0,1]^2$. BRPS separates polygon hygiene, medial-axis retraction, harmonic-to-Eikonal PDE homotopy, pullback Jacobian limits, and canonical synthesis into six stages. Downstream operators use $[0,1]^2$ to generate single-stroke additive manufacturing toolpaths, conformal metamaterials, structured CFD/FEM O-grids, and periodic Wave Function Collapse (WFC) tilings.

# Statement of Need

Fabrication, metamaterial design, and simulation meshing all need boundary-conforming coordinates on non-convex and multi-hole planar domains. Existing open-source tools lock each workflow to one metric. Adaptive FDM slicers such as Arachne [@kuipers2020arachne] and Connected Fermat Spirals [@zhao2016cfs] use Euclidean distance fields only. They cannot shift toward angle-preserving conformal coordinates. CFD meshers such as Gmsh [@geuzaine2009gmsh] extrude boundary layers without medial retraction or toolpath operators. Conformal microstructure tools such as Quad-Foam [@quadfoam2020] do not include continuous extrusion kinematics or 2.5D stack acceleration.

Naive screened-Poisson distance morphing [@belyaev2015screened] also hits four numerical failures. Consistent mass breaks the M-matrix sign condition at $\epsilon < h/\sqrt{6}$. Raw Dirichlet-0 saturates at an asymmetry plateau near $0.0791$ as $\epsilon \to \infty$. Hopf-Cole logs underflow in `float64` when $D/\epsilon > 709.78$. Exact distance ratios create interior maxima inside non-convex dumbbell alcoves. BRPS solves or guards against each of these failures.

# State of the Field

Body-fitted grid generation [@gordon1973tfi] and medial-axis decomposition [@quadros2004laytracks] define the geometry of boundary-to-retract unwrapping. Modern PDE distance methods [@crane2013heat; @belyaev2015screened] and infinity-Laplace solvers [@oberman2013amle] compute smooth scalar fields. In fabrication, Arachne [@kuipers2020arachne], Variable-Width Contouring [@hornus2020variable], and Knöppel stripe patterns [@knoppel2015stripe] produce dense variable-width infill. Bi-MDF [@bimdf2023] quantizes integer seam counts across multi-patch layouts. BRPS unites these methods in one Python package backed by 30 automated CI tests.

# Software Design

BRPS contains four modules:

- **`core/` (Stages 1–5):** `hygiene.py` quantizes polygons to 64-bit integers, fixes winding, and removes spikes and micro-edges. `retract.py` computes Q-MAT pruned Voronoi medial trees and Euler-tour double covers. It also runs Poincaré saddle counts, Monotone-Collar Cone LP, Voronoi-Screened atlases, and Bi-MDF seam quantization. `mesh.py` builds Constrained Delaunay Triangulations with intrinsic edge flips and branch cuts. `solver.py` provides the Two-Regime Hybrid Solver: Box-Cox $q$-Log Dir-0 and Godunov-Newton down to $\epsilon=0$. It also includes Oberman 16-direction AMLE and an automatic extremum gate. `jacobian.py` and `pipeline.py` compute Jacobians and clamp core singularities. They also accelerate 2.5D stacks with morphed-mesh reuse and lagged-LU PCG.
- **`backends/` (Stage 6):** Operators compute single-stroke spirals with Klipper/Marlin G-code export and hysteresis T-branching. They also compute Nyquist-guarded Knöppel stripes, Polar-Frame VAR-T auxetics, periodic annular WFC, and VTK/Gmsh O-grids.
- **`tests/` and `benchmarks/`:** 30 pytest tests check math and edge cases (`make verify`). External harnesses run PrusaSlicer Arachne CLI and Gmsh `BoundaryLayer`. A Python script builds LaTeX tables and vector PDF figures (`make reproduce && make figures`).
- **`studio/`:** A standalone HTML5 Canvas browser studio deployed to GitHub Pages. Users can test the homotopy dial, solver modes, and Beltrami and width telemetry interactively.

# Research Impact

BRPS v1.1-paper gives researchers a reproducible benchmark platform runnable with one command (`make all`). Its CI workflow checks $O(h^2)$ convergence, discrete maximum principle compliance, Alessandrini–Magnanini saddle counts, and external baselines on every commit.

# References
