# BRPS v0.1 Formal Algorithm Specification

Scope: **2D planar domains and 2.5D lofted layer stacks** $\Omega \subset \mathbb{R}^2$ (simply connected $h=0$, annular $h=1$, and multi-hole $h \ge 2$). 3D volumetric hybrid shell inflation is treated as a bounded future-work track due to 3D Liouville rigidity, Bing's-house medial non-collapsibility, and 10-of-24 octahedral frame-field obstructions.

---

## Stage 1 — Geometry Hygiene (`core/hygiene.py`)

- **Input:** Raw outer polygon $\Gamma_0$ and optional hole polygons $\{\Gamma_1, \dots, \Gamma_h\}$ as 2D coordinates, plus `scale` (`10_000` units/mm), `min_edge_len`, and `collinear_tol_deg`.
- **Algorithm:** Quantize to `int64`, strip micro-edges, iteratively remove collinear vertices and 180° spikes, enforce strict CCW outer / CW hole winding, and validate zero self-intersections and strict hole containment.
- **Hard Invariants:** `signed_area(outer) > 0`; `signed_area(hole) < 0`; zero segment intersections; zero 180° spikes.

---

## Stage 2 — Zero-Boundary Retract & Multi-Hole Atlas (`core/retract.py`)

- **$h = 0$ (Simply Connected):** Voronoi medial-axis extraction with Q-MAT stability pruning and Carathéodory Euler-tour prime-end double cover $\tilde{\Gamma}_1 \cong S^1$.
- **$h = 1$ (Annular):** Inner boundary $\Gamma_1$ is directly the retract loop.
- **$h \ge 2$ (Multi-Hole):**
  1. **Alessandrini–Magnanini Saddle Detection:** Discrete Poincaré winding numbers verify $\sum m(z_k) = h - 1$ with 0 interior extrema.
  2. **Monotone-Collar Cone Capacity Balancing:** Compute the $h$ harmonic-measure basis functions $\phi_j$ ($\Delta \phi_j = 0, \phi_j|_{\Gamma_k} = \delta_{jk}, \phi_j|_{\Gamma_0} = 0$) from one sparse factorization + $h$ back-solves. Assemble the $h \times h$ capacity matrix $C_{jk} = \int_\Omega \nabla \phi_j \cdot \nabla \phi_k \, dA$ and per-hole boundary normal flux matrices. Solve the $h$-variable convex LP/QP minimizing perimeter-normalized flux imbalance subject to the **Monotone-Collar Cone** constraint:
     $$\min_{x \in \Gamma_j} \partial_n u(x; c) \ge \delta_{\min} > 0, \qquad \forall j \in \{1, \dots, h\}.$$
  3. **Voronoi-Screened Atlas Mode (`atlas_mode="voronoi_screened"`):** Partition $h \ge 2$ holes along medial/Voronoi cut edges into saddle-free annular patches, solve Screened-Poisson ($\epsilon = 0.08 D$) per patch (achieving 0 interior patch saddles and 100% collar $u$-span), and quantize shared cut-edge track counts via Bi-MDF (with Half-Arc fallback).

---

## Stage 3 — Intrinsic Triangulation (`core/mesh.py`)

- **Algorithm:** Quality 2D Constrained Delaunay Triangulation with interior Laplacian smoothing, **intrinsic Delaunay edge flips** enforcing strictly non-negative cotangent weights ($L_{ij} \le 0$ for $i \ne j$), and branch-cut vertex duplication for harmonic conjugates.
- **Hard Invariants:** Strictly diagonal lumped mass $M_L$ (never consistent mass, which violates the M-matrix sign condition at $\epsilon < h / \sqrt{6} \approx 0.408 h$); all off-diagonal cotangent entries $L_{ij} \le 0$.

---

## Stage 4 — Two-Regime Hybrid Metric Homotopy Solver (`core/solver.py`)

Addresses the three failure walls of linear screened-Poisson solvers: consistent-mass M-matrix violation ($\epsilon < h/\sqrt{6}$), grid damping ($\epsilon < h$), and `float64` Hopf-Cole underflow ($D/\epsilon > 709.78$), as well as raw Dir-0/Neu-0 saturation asymmetry at large $\epsilon$.

- **Default Mode (`mode="hybrid"`):**
  - **Regime A ($\epsilon \ge \max(2h, D/250)$) — Box-Cox $q$-Log Dir-0 (`h2_boxcox`):**
    Solve $(M_L + \epsilon^2 L) w_k = 0$ with $w_k|_{\Gamma_k} = 1$, $w_k|_{\Gamma_{1-k}} = 0$ via one sparse factorization and two back-solves. With $\hat{\epsilon} = \epsilon / D_{\text{ref}}$ and $\gamma = \hat{\epsilon}^2 / (1 + \hat{\epsilon}^2)$:
    $$q_k = \frac{1 - w_k^\gamma}{\gamma}, \qquad u_{\text{H2}} = \frac{q_0}{q_0 + q_1}.$$
    Recovers exact harmonic $u_H$ within $L_\infty < 10^{-3}$ as $\epsilon \to \infty$ (eliminating raw Dir-0's $\approx 0.0791$ saturation plateau) and Eikonal $v_E$ as $\epsilon \to 0$.
  - **Regime B ($\epsilon < \max(2h, D/250)$ down to exact $\epsilon = 0$) — FSM-Warm-Started Log-Space Godunov-Newton (`godunov_newton`):**
    Warm-start $d_k^{(0)}$ via a single $O(N)$ Fast Sweeping Method (FSM) pass ($d_k|_{\Gamma_k} = 0$). Solve the viscous Eikonal PDE:
    $$-\epsilon \Delta d_k + |\nabla d_k|^2 = 1 \text{ in } \Omega, \qquad d_k|_{\Gamma_k} = 0$$
    using a monotone Godunov upwind Hamiltonian and exact analytical M-matrix Newton steps to residual $\|R\|_\infty < 10^{-10}$, then combine via $v_\epsilon = d_0 / (d_0 + d_1)$.
- **Strict-DMP & Reference Modes:**
  - `h1_dewarped`: Exact 1D slab-inverse $\Psi_{\hat{\epsilon}}^{-1}(v_\epsilon^{\text{Dir}})$ via safeguarded bisection.
  - `h3_weighted_elliptic`: $-\nabla \cdot ((|\nabla u_H| + \delta)^\lambda \nabla u) = 0$.
  - `h5_exact_dmp`: Unlogged ratio $r_\epsilon = w_1 / (w_0 + w_1)$ mapped through $\Phi_{\text{rat},\hat{\epsilon}}^{-1}(r_\epsilon)$.
  - `amle_oberman`: Oberman 16-direction wide-stencil semi-smooth Newton solver for $\Delta_\infty u = 0$ (strict $C^1$ zero-extrema mode) with midpoint interior visibility guards on knight-move stencils so stencils never bridge across concave walls or slits.
  - `dir0_raw` / `neu0_raw`: Retained strictly as ablation baselines.
- **Automated Post-Solve Extremum Gate (`enforce_strict_dmp=True`):** Scans all interior vertices; if any interior local extremum is detected (e.g., on `dumbbell_alcove` at small $\epsilon$, where exact $v_E$ provably develops a local maximum inside the bulb), logs a structured telemetry flag and falls back automatically to `amle_oberman` or `h3_weighted_elliptic`.

---

## Stage 5 — Pullback Jacobian Engine & 2.5D Stack Acceleration (`core/jacobian.py`, `core/pipeline.py`)

- Evaluates $J_\Phi = [\partial_u \Phi, \partial_v \Phi]$, $\det J_\Phi$, stretch $(s_u, s_v)$, shear angle $\alpha$, Beltrami dilatation $|\mu| = \tan(\pi/4 - \alpha/2)$, clamping frontier $v_{\max}(u)$, and adaptive track counts $M(u)$.
- **2.5D Morphed-Mesh Reuse + Warm-Started Lagged-LU PCG (`solve_slice_stack`):** Detects topological equivalence between consecutive slices, transfers interior mesh vertices via harmonic/Laplacian boundary morphing (skipping fresh CDT), reuses the cached sparse factorization as a PCG preconditioner (refreshing every `refresh_every` layers), and warm-starts PCG from layer $z-1$'s solution vector.

---

## Stage 6 — Pluggable Canonical Synthesis Backends (`backends/`)

1. **Spiralizer, Hysteresis T-Branching & Knöppel Stripes (`spiralizer.py`):**
   - Single-stroke sheared spiral $v(u) = v_0 + u/M$ with Klipper/Marlin G-code export and sweep-line 0-self-intersection check.
   - `hysteresis_t_branching()`: Hardware corridor $[0.30, 0.65]\text{ mm}$ with hysteresis triggers $[0.32, 0.58]\text{ mm}$, eliminating void gaps on 10:1 tapering fins.
   - `knoppel_stripes()`: Complex Hermitian connection-Laplacian lowest eigenvector solver with a hard **Nyquist guard** ($h \le d_{\text{nom}} / 4.0$).
2. **Polar-Frame VAR-T Metamaterial Precompensation (`metamaterial.py`):**
   - Computes Beltrami $|\mu| = \tan(\pi/4 - \alpha/2)$ and polar decomposition $F_{\text{loc}} = R^\top F$.
   - `precompensate_auxetic_cell(F_loc, mode="var_t")`: Optimizes internal re-entrant node offsets and per-strut widths $t \in [0.042, 0.105]$ under hard fabrication constraints `gap >= 0.04` and `min_strut_len >= 0.22`.
   - **Three-Zone Beltrami Policy Gate:**
     - $|\mu| \le 0.05$: passive pullback.
     - $0.05 < |\mu| \le 0.222$ ($\alpha \ge 65^\circ$): VAR-T precompensation (full $3\times 3$ periodic clearance, joint angle $\ge 22^\circ$, $t \in [0.042, 0.095]$).
     - $|\mu| > 0.222$ ($\alpha < 65^\circ$): emits `BELTRAMI_CLEARANCE_WARNING` (strut caps saturate; recommend $\pm 1/4$ singularity insertion or topology switch).
3. **Metric-Aware Periodic WFC (`wfc.py`):** Periodic $K \times M$ backtracking AC-4 with $D_4$ orientations, boundary pinning, and 0-island connectivity pruning.
4. **Structured O-Grid Exporter (`ogrid.py`):** Exponentially stretched wall-normal layers with Scaled Jacobian, Skewness, wall-orthogonality diagnostics, and VTK/Gmsh export.
