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
    orcid: 0000-0003-2328-7027
    affiliation: 1
affiliations:
  - name: Independent Researcher, Islamabad, Pakistan
    index: 1
date: 22 December 2026
bibliography: paper.bib
---

# Summary

**BRPS (Boundary-to-Retract Pullback Synthesis)** is an open-source Python library, test suite, and browser studio (`v0.1`). It maps 2D planar parts and 2.5D stacks to periodic unit-square coordinates $[0,1]^2$. BRPS separates polygon cleanup, medial retraction, harmonic-to-Eikonal PDE homotopy, Jacobian guards, and downstream synthesis into six stages. Operators on $[0,1]^2$ build single-stroke additive toolpaths, sheared auxetic lattices, and structured CFD/FEM quad O-grids.

# Statement of Need

Additive slicing, lattice design, and CFD meshing all need boundary-aligned coordinates on non-convex and multi-hole 2D shapes. Current open-source tools lock each task to one metric. Adaptive slicers such as Arachne [@kuipers2020arachne] and Connected Fermat Spirals [@zhao2016cfs] use Euclidean distance fields only. Mesh generators such as Gmsh [@geuzaine2009gmsh] extrude boundary layers without medial retraction or toolpath planners. Microstructure families such as rhombic irregular lattices [@tozoni2020rhombic] omit continuous extrusion kinematics and 2.5D stack reuse.

Raw screened-Poisson distance morphing [@belyaev2015screened] also hits four numerical limits. Consistent mass breaks the M-matrix sign condition when $\epsilon < h/\sqrt{6}$. Raw Dirichlet-0 stalls at an error plateau near $0.0791$ at large $\epsilon$. Hopf-Cole logs underflow `float64` when $D/\epsilon > 709.78$. Exact distance ratios form interior maxima inside concave dumbbell alcoves. BRPS solves or guards against each limit.

# State of the Field

Transfinite grids [@gordon1973tfi] and medial decompositions [@quadros2004laytracks] define boundary-to-skeleton unwrapping. PDE distance solvers [@crane2013heat] [@belyaev2015screened] and infinity-Laplace schemes [@oberman2013amle] compute smooth scalar fields. In fabrication, Arachne [@kuipers2020arachne], Variable-Width Contouring [@hornus2020variable], and Knöppel stripes [@knoppel2015stripe] build variable-width paths. Bi-MDF [@bimdf2023] matches integer track counts across patch seams. BRPS unites these methods in one Python package checked by 32 CI tests.

# Software Design

BRPS contains four parts:

- **`core/` (Stages 1–5):** `hygiene.py` snaps polygons to 64-bit integers, fixes winding, and removes spikes. `retract.py` runs Q-MAT Voronoi pruning, double-cover slit inflation, saddle checks, Monotone-Collar Cone LP, Voronoi-Screened atlases, and Bi-MDF quantization. `mesh.py` builds Constrained Delaunay Triangulations with intrinsic flips and wall refinement. `solver.py` implements Box-Cox $q$-Log Dir-0, FSM Godunov-Newton, Oberman 16-direction AMLE, a two-wall Heat Method, an extremum gate, and a unit-jump periodic harmonic 1-form solver. `jacobian.py` and `pipeline.py` compute Jacobians and speed up 2.5D stacks with morphed-mesh lagged-LU PCG.
- **`backends/` (Stage 6):** Modules build single-stroke spirals with G-code export and hysteresis T-branching. They also optimize Polar-Frame VAR-T auxetics with $3\times 3$ gap and angle guards, and export VTK/Gmsh O-grids with $Q_1/P_1$ FEM Laplace checks. Experimental modules cover Knöppel stripes and periodic Wave Function Collapse.
- **`tests/` and `benchmarks/`:** 32 `pytest` gates test convergence, $N_h=0$ retraction, maximum principles, multi-hole LP flux, VAR-T limits, 2.5D speedup, and positive airfoil Jacobians (`make verify`). Benchmark scripts run Gmsh `BoundaryLayer` locally and PrusaSlicer Arachne CLI in CI (`make reproduce`). A Python generator emits LaTeX tables and vector PDFs (`make figures`).
- **`studio/`:** A standalone HTML5 Canvas studio on GitHub Pages for interactive exploration of $\epsilon$, solver modes, and distortion metrics.

# Research Impact

BRPS `v0.1` provides an open benchmark platform runnable with one command (`make all`). Continuous integration checks $O(h^2)$ convergence, discrete maximum principles, saddle counts, positive O-grid Jacobians, and external baselines on every commit.

# References
