# BRPS v0.1 Formal Algorithm Specification

Scope: **2D planar domains and 2.5D lofted layer stacks** $\Omega \subset \mathbb{R}^2$ (simply connected $N_h = 0$, annular $N_h = 1$, and multi-hole $N_h \ge 2$). 3D volumetric hybrid shell inflation is bounded future work due to 3D Liouville rigidity, Bing's-house medial non-collapsibility, and 10-of-24 octahedral frame-field obstructions.

---

## Stage 1 — Geometry Hygiene (`core/hygiene.py`)

- **Input:** Raw outer polygon $\Gamma_0$ and optional hole polygons $\{\Gamma_1, \dots, \Gamma_{N_h}\}$ as 2D coordinates, plus `scale` (`10_000` units/mm), `min_edge_len`, and `collinear_tol_deg`.
- **Algorithm:** Quantize to `int64`, strip micro-edges, iteratively remove collinear vertices and 180° spikes, enforce strict CCW outer / CW hole winding, and validate zero self-intersections and strict hole containment.
- **Hard Invariants:** `signed_area(outer) > 0`; `signed_area(hole) < 0`; zero segment intersections; zero 180° spikes.

---

## Stage 2 — Zero-Boundary Retract & Multi-Hole Atlas (`core/retract.py`)

- **$N_h = 0$ (Simply Connected):** Voronoi medial-axis extraction with Q-MAT stability pruning and double-cover slit inflation ($\tilde{\Gamma}_1 \cong S^1$, normal half-width $\delta$) for non-branching spines.
- **$N_h = 1$ (Annular):** Inner boundary $\Gamma_1$ is directly the retract loop.
- **$N_h \ge 2$ (Multi-Hole):**
  1. **Alessandrini–Magnanini Saddle Detection:** Discrete Poincaré winding numbers verify $\sum m(z_k) = N_h - 1$ for equal hole potentials with 0 interior extrema.
  2. **Monotone-Collar Cone Capacity Balancing:** Compute the $N_h$ harmonic-measure basis functions $\phi_j$ ($\Delta \phi_j = 0, \phi_j|_{\Gamma_k} = \delta_{jk}, \phi_j|_{\Gamma_0} = 0$) from one sparse factorization + $N_h$ back-solves. Assemble the $N_h \times N_h$ capacity matrix $C_{jk} = \int_\Omega \nabla \phi_j \cdot \nabla \phi_k \, dA$ and per-hole boundary normal flux matrices. Solve the $N_h$-variable convex LP minimizing perimeter-normalized flux imbalance subject to the **Monotone-Collar Cone** constraint:
     $$\min_{x \in \Gamma_j} \partial_n u(x; c) \ge \delta_{\min} > 0, \qquad \forall j \in \{1, \dots, N_h\} \quad (\delta_{\min} = 0.045).$$
  3. **Voronoi-Screened Atlas Mode (`atlas_mode="voronoi_screened"`):** Partition $N_h \ge 2$ holes along power-diagram bisectors into saddle-free annular patches, solve Screened-Poisson ($\epsilon = 0.08 D$) per patch (0 interior patch saddles, 100% collar Span), and compute feasible integer seam counts via Bi-MDF.

---

## Stage 3 — Intrinsic Triangulation (`core/mesh.py`)

- **Algorithm:** Quality 2D Constrained Delaunay Triangulation at target edge spacing $h$ (with optional inner-wall refinement $h_{\text{in}}$), interior Laplacian smoothing, and **intrinsic Delaunay edge flips** enforcing strictly non-negative cotangent weights ($L_{ij} \le 0$ for $i \ne j$).
- **Hard Invariants:** Strictly diagonal lumped mass $M_L$ (never consistent mass, which violates the M-matrix sign condition at $\epsilon < h / \sqrt{6} \approx 0.408 h$); all off-diagonal cotangent entries $L_{ij} \le 0$.

---

## Stage 4 — Two-Regime Hybrid Metric Homotopy Solver (`core/solver.py`)

Addresses the three failure walls of linear screened-Poisson solvers: consistent-mass M-matrix violation ($\epsilon < h/\sqrt{6}$), grid damping ($\epsilon < h$), and `float64` Hopf-Cole underflow ($D/\epsilon > 709.78$), as well as raw Dir-0 saturation ($\approx 0.0791$) at large $\epsilon$.

- **Default Mode (`mode="hybrid"`):** Let $\epsilon^* = \max(2h, D/250)$.
  - **Regime A ($\epsilon \ge \epsilon^*$) — Box-Cox $q$-Log Dir-0 (`h2_boxcox`):**
    Solve $(M_L + \epsilon^2 L) w_k = 0$ with $w_k|_{\Gamma_k} = 1$, $w_k|_{\Gamma_{1-k}} = 0$ via one sparse factorization and two back-solves. With $D_{\text{ref}} = D/3$, $\hat{\epsilon} = \epsilon / D_{\text{ref}}$, and $\gamma = \hat{\epsilon}^2 / (1 + \hat{\epsilon}^2)$:
    $$q_k = \frac{1 - w_k^\gamma}{\gamma}, \qquad v_{\text{BC}} = \frac{q_0}{q_0 + q_1}.$$
    Recovers exact harmonic $u_H$ within $L_\infty < 10^{-3}$ as $\epsilon \to \infty$ and approaches $v_E$ as $\epsilon \to 0$.
  - **Regime B ($\epsilon \le 0.5\epsilon^*$ down to exact $\epsilon = 0$) — FSM-Initialized Godunov-Newton (`godunov_newton`):**
    Initialize $d_k^{(0)}$ via a single $O(N)$ Fast Sweeping Method (FSM) pass ($d_k|_{\Gamma_k} = 0$). Solve the viscous Eikonal PDE:
    $$-\epsilon \Delta d_k + |\nabla d_k|^2 = 1 \text{ in } \Omega, \qquad d_k|_{\Gamma_k} = 0, \qquad \partial_n d_k|_{\Gamma_{1-k}} = 0$$
    using Kimmel–Sethian acute-triangle upwind Newton steps to residual $\|R\|_\infty < 10^{-10}$, then combine via $v_\epsilon = d_0 / (d_0 + d_1)$.
  - **$C^1$ Transition Band ($\epsilon \in (0.5\epsilon^*, \epsilon^*)$):** Blends Regime B into Regime A via cubic Hermite weight $s(t) = 3t^2 - 2t^3$ with $t = \log(\epsilon / 0.5\epsilon^*) / \log 2$, staying below the `float64` underflow wall ($D / 0.5\epsilon^* \le 500 < 709.78$) and cutting the boundary-condition switching jump from `0.0770` to `0.00002`.
- **Strict-DMP & Reference Modes:**
  - `amle_oberman`: Graph 16-direction AMLE solver ($\Delta_\infty u = 0$) over visible 1-ring and 2-ring CDT vertices (exact Discrete Maximum Principle, 0 interior extrema on concave alcoves).
  - `h1_dewarped`, `h3_weighted_elliptic`, `h5_exact_dmp`, `dir0_raw`, `neu0_raw`: Retained as reference and ablation baselines.
- **Automated Post-Solve Extremum Gate (`enforce_strict_dmp=True`):** Scans all interior vertices; if any interior local extremum is detected (e.g., on `dumbbell_alcove` at $\epsilon = 0$), logs a structured telemetry flag and falls back automatically to `amle_oberman`.

---

## Stage 5 — Periodic Harmonic 1-Form, Pullback Jacobian & 2.5D Stack Reuse (`core/solver.py`, `core/jacobian.py`, `core/pipeline.py`)

- **Periodic Loop Coordinate $u$:** Cuts the shortest mesh seam $\Sigma$ from $\Gamma_0$ to $\Gamma_1$ and minimizes Dirichlet energy with exact unit jump $u^+ - u^- = 1$ across $\Sigma$ via one sparse linear solve $L u = b_{\text{jump}}$ (one pinned vertex, natural Neumann on $\Gamma_0, \Gamma_1$).
- **Pullback Jacobian:** Evaluates $J_\Phi = [\partial_u \Phi, \partial_v \Phi]$, $\det J_\Phi$, stretch $(s_u, s_v)$, shear angle $\alpha$, Beltrami dilatation $|\mu| = \tan(\pi/4 - \alpha/2)$, clamping frontier $v_{\max}(u)$, and adaptive track counts $M(u)$.
- **2.5D Morphed-Mesh Reuse + Warm-Started Lagged-LU PCG (`solve_slice_stack`):** Detects topological equivalence between consecutive slices, transfers interior mesh coordinates via harmonic boundary morphing (skipping fresh CDT), reuses the cached sparse LU factorization as a PCG preconditioner (refreshed every `refresh_every` layers), and warm-starts PCG from layer $z-1$.

---

## Stage 6 — Pluggable Canonical Synthesis Backends (`backends/`)

1. **Spiralizer, Hysteresis T-Branching & Knöppel Stripes (`spiralizer.py`):**
   - Sealed $M$-turn single-stroke spiral between outer offset $v_0 = 1/(2M)$ and inner offset $v_1 = 1 - 1/(2M)$ (`seal_boundaries=True`: 1 outer ring + $M-2$ spiral ramp turns + 1 inner ring, 0 retractions, 0 self-intersections) with Klipper/Marlin G-code export.
   - `hysteresis_t_branching()`: Hardware corridor $[0.30, 0.65]\text{ mm}$ with deadband triggers $[0.32, 0.58]\text{ mm}$, achieving 100% printability on 10:1 tapering fins and eliminating wavy-channel chatter.
   - `knoppel_stripes()`: Complex Hermitian connection-Laplacian lowest eigenvector solver with a hard **Nyquist guard** ($h \le d_{\text{nom}} / 4.0$).
2. **Polar-Frame VAR-T Metamaterial Precompensation (`metamaterial.py`):**
   - Computes Beltrami $|\mu| = \tan(\pi/4 - \alpha/2)$ and polar decomposition $F_{\text{loc}} = R^\top F$ for baseline re-entrant auxetic cells normalized to vertical strut length $h_c = 1.0$ ($l_c = 0.65, \theta_0 = 25^\circ, t_0 = 0.060$, periodic height $a_{2,y} \approx 1.45$).
   - `precompensate_auxetic_cell(F_loc, mode="var_t")`: Optimizes 3 free periodic nodes and 3 strut-width groups $t \in [0.042, 0.095]$ via 3-seed L-BFGS-B under exact $3\times 3$ periodic clearance (`gap >= 0.04`), strut length (`>= 0.22`), and joint angle (`>= 22.00°`) guards.
   - `synthesize_graded_var_t_lattice(pb_map)`: Maps spatially varying Stage 1–5 `PullbackMap` cells directly through the **Three-Zone Beltrami Policy Gate**:
     - $|\mu| \le 0.05$ ($\alpha \ge 84^\circ$): passive pullback.
     - $0.05 < |\mu| \le 0.222$ ($65^\circ \le \alpha < 84^\circ$): VAR-T precompensation.
     - $|\mu| > 0.222$ ($\alpha < 65^\circ$): emits `BELTRAMI_CLEARANCE_WARNING`.
3. **Structured O-Grid Exporter (`ogrid.py`):** Exponentially stretched wall-normal layers with Winslow elliptic smoothing, Scaled Jacobian, equiangular skewness, $Q_1/P_1$ FEM Laplace energy diagnostics, and VTK/Gmsh export.
4. **Metric-Aware Periodic WFC (`wfc.py`, experimental):** Periodic $K \times M$ backtracking AC-4 with $D_4$ orientations, boundary pinning, and 0-island connectivity pruning.
