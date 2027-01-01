"""BRPS v1.1-paper Automated Verification & Adversarial CI Gates (Task 5)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from backends.metamaterial import precompensate_auxetic_cell
from backends.spiralizer import hysteresis_t_branching, knoppel_stripes
from core.hygiene import sanitize_domain
from core.mesh import TriMesh, triangulate_domain
from core.pipeline import solve_slice_stack
from core.retract import (
    build_voronoi_screened_atlas,
    extract_medial_retract,
    solve_monotone_collar_capacity,
)
from core.solver import (
    count_interior_extrema,
    solve_dir0_raw,
    solve_field,
    solve_h1_dewarped,
    solve_h2_boxcox,
    solve_h3_weighted_elliptic,
    solve_h5_exact_dmp,
    solve_laplace,
)
from datasets.presets import get_presets


def _polar_annulus_mesh(n_rad: int, r1: float = 0.3, r2: float = 1.0) -> TriMesh:
    """Exact-radius structured polar triangulation of a concentric annulus for O(h^2) convergence testing."""
    n_ang = max(24, 2 * n_rad)
    rs = np.linspace(r2, r1, n_rad + 1)  # row 0 = outer (R2), row n_rad = inner (R1)
    thetas = np.linspace(0.0, 2.0 * math.pi, n_ang, endpoint=False)
    verts = []
    for r in rs:
        for th in thetas:
            verts.append([r * math.cos(th), r * math.sin(th)])
    vertices = np.asarray(verts, dtype=np.float64)

    faces = []
    for j in range(n_rad):
        for i in range(n_ang):
            ni = (i + 1) % n_ang
            v00 = j * n_ang + i
            v10 = j * n_ang + ni
            v01 = (j + 1) * n_ang + i
            v11 = (j + 1) * n_ang + ni
            # Ensure CCW orientation
            faces.append([v00, v10, v11])
            faces.append([v00, v11, v01])

    faces_arr = np.asarray(faces, dtype=np.int64)
    # Verify CCW
    p0, p1, p2 = vertices[faces_arr[:, 0]], vertices[faces_arr[:, 1]], vertices[faces_arr[:, 2]]
    areas = (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p1[:, 1] - p0[:, 1]) * (p2[:, 0] - p0[:, 0])
    flip = areas < 0
    if np.any(flip):
        faces_arr[flip, 1], faces_arr[flip, 2] = faces_arr[flip, 2].copy(), faces_arr[flip, 1].copy()

    outer_nodes = np.arange(0, n_ang, dtype=np.int64)
    inner_nodes = np.arange(n_rad * n_ang, (n_rad + 1) * n_ang, dtype=np.int64)
    bmask = np.zeros(len(vertices), dtype=bool)
    bmask[outer_nodes] = True
    bmask[inner_nodes] = True
    return TriMesh(
        vertices=vertices,
        faces=faces_arr,
        outer_nodes=outer_nodes,
        inner_nodes=inner_nodes,
        boundary_mask=bmask,
        constrained_edges=set(),
        diag=2.0 * r2,
    )


def test_symmetric_homotopy_gate():
    """Gate 1: h2_boxcox & h1_dewarped recover u_H within Linf < 1e-3 at eps=20D; dir0_raw hits ~0.079 plateau; O(h^2) >= 1.95."""
    presets = get_presets()
    for name in ("eccentric_square_annulus", "u_shape"):
        p = presets[name]
        dom = sanitize_domain(p["outer"], p["holes"])
        tree = extract_medial_retract(dom) if dom.num_holes == 0 else None
        mesh = triangulate_domain(dom, h_max=dom.diag / 20.0, medial_tree=tree)

        u_h = solve_laplace(mesh)
        u_h2, _ = solve_h2_boxcox(mesh, eps=20.0 * dom.diag)
        u_h1, _ = solve_h1_dewarped(mesh, eps=20.0 * dom.diag)
        u_raw, _ = solve_dir0_raw(mesh, eps=20.0 * dom.diag)

        assert float(np.max(np.abs(u_h2 - u_h))) < 1e-3
        assert float(np.max(np.abs(u_h1 - u_h))) < 1e-3
        # Empirical Honesty: raw Dir-0 reproduces the ~0.0791 large-eps saturation asymmetry
        raw_err = float(np.max(np.abs(u_raw - u_h)))
        assert 0.070 < raw_err < 0.085, f"Expected raw Dir-0 saturation ~0.079, got {raw_err:.4f}"

    # O(h^2) convergence rate >= 1.95 across N in {16, 32, 64, 128}
    r1, r2 = 0.3, 1.0
    ns = [16, 32, 64, 128]
    l2_errs = []
    for n_rad in ns:
        m = _polar_annulus_mesh(n_rad=n_rad, r1=r1, r2=r2)
        v_num, _ = solve_h2_boxcox(m, eps=1000.0 * m.diag)
        r = np.clip(np.linalg.norm(m.vertices, axis=1), r1, r2)
        v_ex = np.log(r / r2) / math.log(r1 / r2)
        l2_errs.append(float(np.sqrt(np.mean((v_num - v_ex) ** 2))))

    rate = math.log(l2_errs[0] / l2_errs[-1]) / math.log(ns[-1] / ns[0])
    assert rate >= 1.95, f"Expected O(h^2) rate >= 1.95, got {rate:.3f} (errs={l2_errs})"


def test_underflow_and_grid_damping_gate():
    """Gate 2: hybrid (Godunov-Newton) at eps/D=1e-5 and eps=0 converges in <=8 iters to <1e-10 with 0 extrema."""
    p = get_presets()["concentric_annulus"]
    r1, r2 = p["meta"]["R1"], p["meta"]["R2"]
    dom = sanitize_domain(p["outer"], p["holes"])
    mesh = triangulate_domain(dom, h_max=dom.diag / 22.0)

    r = np.clip(np.linalg.norm(mesh.vertices, axis=1), r1, r2)
    v_edt = (r2 - r) / (r2 - r1)

    for ratio in (1e-5, 0.0):
        sol = solve_field(mesh, eps=ratio * dom.diag, mode="hybrid", compute_conjugate=False)
        assert sol.telemetry["max_newton_iters"] <= 8
        assert sol.telemetry["max_residual"] < 1e-10
        assert count_interior_extrema(mesh, sol.v) == 0
        l2_edt = float(np.sqrt(np.mean((sol.v - v_edt) ** 2)))
        assert l2_edt < 0.03, f"Godunov-Newton at eps/D={ratio} deviated from EDT: L2={l2_edt:.4f}"


def test_dumbbell_alcove_gate():
    """Gate 3: Exact v_E and Godunov(eps=0) both show >=1 interior max in bulb; AMLE, H3, H5 show 0."""
    p = get_presets()["dumbbell_alcove"]
    dom = sanitize_domain(p["outer"], p["holes"])
    mesh = triangulate_domain(dom, h_max=dom.diag / 36.0)

    # Exact Euclidean distance ratio v_E = d_0 / (d_0 + d_1)
    outer_dom = sanitize_domain(p["outer"], ())
    d0_ex = outer_dom.dist_to_boundary(mesh.vertices)
    hole_pts = mesh.vertices[mesh.inner_nodes]
    d1_ex = np.sqrt(np.min(np.sum((mesh.vertices[:, None, :] - hole_pts[None, :, :]) ** 2, axis=2), axis=1))
    v_e_exact = np.where(d0_ex + d1_ex > 1e-12, d0_ex / (d0_ex + d1_ex), 0.0)
    v_e_exact[mesh.outer_nodes] = 0.0
    v_e_exact[mesh.inner_nodes] = 1.0
    assert count_interior_extrema(mesh, v_e_exact) >= 1

    # Discrete Godunov-Newton at eps=0 matches exact v_E non-monotonicity inside the bulb
    sol_gn = solve_field(mesh, eps=0.0, mode="hybrid", compute_conjugate=False)
    assert count_interior_extrema(mesh, sol_gn.v) >= 1

    # Strict-DMP solvers MUST guarantee 0 interior extrema
    sol_amle = solve_field(mesh, mode="amle_oberman", compute_conjugate=False)
    v_h3 = solve_h3_weighted_elliptic(mesh, lam=0.5)
    v_h5, _ = solve_h5_exact_dmp(mesh, eps=0.08 * dom.diag)
    assert count_interior_extrema(mesh, sol_amle.v) == 0
    assert count_interior_extrema(mesh, v_h3) == 0
    assert count_interior_extrema(mesh, v_h5) == 0

    # Automated post-solve extremum gate catches Godunov extremum and falls back to AMLE
    sol_fb = solve_field(mesh, eps=0.0, mode="hybrid", compute_conjugate=False, enforce_strict_dmp=True)
    assert sol_fb.telemetry["dmp_fallback_triggered"] is True
    assert count_interior_extrema(mesh, sol_fb.v) == 0


def test_tapering_fin_10to1_and_knoppel_nyquist_gate():
    """Gate 4: Fixed-M <65% printable; hysteresis_t_branching 100% printable & 0% void; Knoppel Nyquist guard."""
    xs = np.linspace(0.0, 30.0, 301)
    span = 8.0 + (0.8 - 8.0) * (xs / 30.0)
    tb = hysteresis_t_branching(span, x_coords_mm=xs)
    assert tb.fixed_m_printable_pct < 65.0
    assert tb.printable_pct == 100.0
    assert tb.void_area_pct == 0.0
    assert tb.transitions >= 10

    p = get_presets()["concentric_annulus"]
    dom = sanitize_domain(p["outer"], p["holes"])
    coarse = triangulate_domain(dom, h_max=0.20)
    with pytest.raises(ValueError, match="Nyquist"):
        knoppel_stripes(coarse, d_nom=0.40, auto_refine=False)
    ks = knoppel_stripes(coarse, d_nom=0.40, auto_refine=True)
    assert ks.refined and ks.mesh_h <= ks.nyquist_limit


def test_multi_hole_collar_gate():
    """Gate 5: On ALL 3 shielded multi-hole geometries, unconstrained min dn < 0 and Monotone-Collar > 0."""
    presets = get_presets()
    for name, div in (("multi_hole_collinear_3", 28.0), ("multi_hole_disparate_2", 30.0), ("multi_hole_asymmetric_3", 28.0)):
        p = presets[name]
        dom = sanitize_domain(p["outer"], p["holes"])
        mesh = triangulate_domain(dom, h_max=dom.diag / div)

        uncon = solve_monotone_collar_capacity(mesh, constrained=False)
        con = solve_monotone_collar_capacity(mesh, constrained=True)
        assert float(np.min(uncon.min_normal_flux_per_hole)) < 0.0, f"{name}: expected uncon min dn < 0"
        assert con.monotone_collar_satisfied and np.all(con.min_normal_flux_per_hole > 0.0), f"{name}: LP failed"

    dom = sanitize_domain(presets["multi_hole_collinear_3"]["outer"], presets["multi_hole_collinear_3"]["holes"])
    atlas = build_voronoi_screened_atlas(dom)
    assert atlas.total_interior_saddles == 0
    assert atlas.min_collar_u_span_pct == 100.0
    assert atlas.quantization.feasible


def test_metamaterial_shear_cliff_gate():
    """Gate 6: VAR-T restores alpha=65 deg under 3x3 clearance & joint-angle guards; warns below 65 deg."""
    phi65 = math.radians((90.0 - 65.0) / 2.0)
    F65 = np.array([[math.cos(phi65), math.sin(phi65)], [math.sin(phi65), math.cos(phi65)]])
    r65 = precompensate_auxetic_cell(F65, mode="var_t")
    assert r65.policy_zone == "var_t_precompensation"
    assert 92.0 <= r65.e_x_recovery_pct <= 108.0
    assert r65.e_y_recovery_pct >= 55.0
    assert r65.homogenized["nu_xy"] <= -1.35
    assert abs(r65.homogenized["eta_xy_x"]) <= 0.06
    assert r65.min_gap >= 0.04 and r65.min_strut_len >= 0.22
    assert r65.min_joint_angle_deg >= 20.0

    phi55 = math.radians((90.0 - 55.0) / 2.0)
    F55 = np.array([[math.cos(phi55), math.sin(phi55)], [math.sin(phi55), math.cos(phi55)]])
    r55 = precompensate_auxetic_cell(F55, mode="var_t")
    assert r55.policy_zone == "BELTRAMI_CLEARANCE_WARNING"
    assert r55.warning is not None and "BELTRAMI_CLEARANCE_WARNING" in r55.warning


def test_25d_stack_speedup_gate():
    """Gate 7: solve_slice_stack on lofted_stack_20L achieves >= 2.2x speedup over fresh CDT+LU."""
    layers = get_presets()["lofted_stack_20L"]["layers"]
    base = solve_slice_stack(layers, lam=0.4, h_max=1.5, use_acceleration=False)
    accel = solve_slice_stack(layers, lam=0.4, h_max=1.5, refresh_every=10, use_acceleration=True)
    speedup = base.total_time_ms / max(accel.total_time_ms, 1e-6)
    assert speedup >= 2.2, f"Expected >= 2.2x speedup, got {speedup:.2f}x"
    assert accel.max_extrema == 0 and base.max_extrema == 0
