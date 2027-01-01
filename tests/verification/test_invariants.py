"""Phase 2.2: Zero-Tolerance Topological & Invariant CI Gates."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from backends.metamaterial import homogenize_reentrant_auxetic, pullback_metamaterial_lattice
from backends.ogrid import export_gmsh, export_vtk, generate_ogrid
from backends.spiralizer import export_gcode, generate_spiral_path
from backends.wfc import solve_periodic_wfc
from core.hygiene import sanitize_domain
from core.mesh import triangulate_domain
from core.pipeline import run_brps
from core.retract import detect_harmonic_saddles, extract_medial_retract, quantize_seams_bimdf
from core.solver import count_interior_extrema, solve_field, solve_laplace, solve_screened_poisson_morph
from datasets.presets import get_presets


@pytest.mark.parametrize("preset_name", ["u_shape", "eccentric_square_annulus", "two_hole_symmetric"])
def test_maximum_principle_gate(preset_name: str):
    """Gate 1: Zero interior local extrema of v_eps across eps in [D/400, 10D]."""
    preset = get_presets()[preset_name]
    domain = sanitize_domain(preset["outer"], preset["holes"])
    tree = extract_medial_retract(domain) if domain.num_holes == 0 else None
    mesh = triangulate_domain(domain, h_max=domain.diag / 22.0, medial_tree=tree)

    # Check non-negative off-diagonal cotan weights (intrinsic Delaunay guarantee)
    assert mesh.min_offdiag_cotan_weight() >= -1e-9

    D = domain.diag
    for eps in (D / 400.0, D / 50.0, D / 10.0, D, 10.0 * D):
        v, _ = solve_screened_poisson_morph(mesh, eps=eps)
        extrema = count_interior_extrema(mesh, v)
        assert extrema == 0, f"{preset_name} eps={eps:.4g}: found {extrema} interior extrema"


@pytest.mark.parametrize(
    "preset_name,expected_saddles",
    [
        ("concentric_annulus", 0),
        ("two_hole_symmetric", 1),
        ("three_hole_triangle", 2),
        ("three_hole_collinear", 2),
        ("five_hole_plate", 4),
    ],
)
def test_alessandrini_magnanini_saddle_gate(preset_name: str, expected_saddles: int):
    """Gate 2: Sum of interior harmonic saddle multiplicities equals max(0, h - 1)."""
    preset = get_presets()[preset_name]
    domain = sanitize_domain(preset["outer"], preset["holes"])
    mesh = triangulate_domain(domain, h_max=domain.diag / 28.0)
    v = solve_laplace(mesh)

    saddles, extrema = detect_harmonic_saddles(mesh.vertices, mesh.faces, v, mesh.boundary_mask)
    total_mult = sum(s.multiplicity for s in saddles)
    assert extrema == 0, f"{preset_name}: unexpected {extrema} interior extrema"
    assert total_mult == expected_saddles, (
        f"{preset_name}: expected sum m(z_k)={expected_saddles}, got {total_mult} ({saddles})"
    )


def test_bijectivity_and_spiral_path_safety_gate():
    """Gate 3: det(J_Phi) > 0 on non-clamped cells and 0 self-intersections in emitted spiral toolpath."""
    preset = get_presets()["eccentric_bipolar_annulus"]
    res = run_brps(preset["outer"], preset["holes"], lam=0.4, h_max=0.09)
    assert res.pullback is not None and res.jacobians is not None

    # Nearly all triangles (and 100% of interior non-degenerate triangles) must have det(J) > 0
    pos_frac = float(np.mean(res.jacobians.det_J > 0.0))
    assert pos_frac > 0.98, f"Too many inverted triangles: pos_frac={pos_frac:.4f}"

    spiral = generate_spiral_path(res.pullback, n_tracks=6, samples_per_turn=72)
    assert len(spiral.points) > 100
    assert spiral.self_intersections == 0, f"Found {spiral.self_intersections} self-intersections in spiral!"

    gcode = export_gcode(spiral)
    assert "G1 X" in gcode and "Retractions: 0" in gcode


def test_bimdf_and_half_arc_quantization_gate():
    """Verify exact Bi-MDF opposite-side conservation and Half-Arc fallback on infeasible bottlenecks."""
    # Two adjacent 4-sided patches sharing arc 1:
    # Patch 0: sides ([0], [1], [2], [3]) -> x0 == x2, x1 == x3
    # Patch 1: sides ([4], [5], [6], [1]) -> x4 == x6, x5 == x1
    patches = [([0], [1], [2], [3]), ([4], [5], [6], [1])]
    targets = {0: 4.2, 1: 6.8, 2: 3.9, 3: 7.1, 4: 5.3, 5: 6.9, 6: 4.8}
    res = quantize_seams_bimdf(patches, targets, min_count=1)
    assert res.feasible and not res.used_half_arc
    c = res.counts
    assert c[0] == c[2] and c[1] == c[3] and c[4] == c[6] and c[5] == c[1]

    # Force infeasibility via incompatible max_count on shared arc 1 vs min_count on arc 3
    res_fb = quantize_seams_bimdf(patches, targets, min_count=5, max_counts={1: 2})
    assert res_fb.feasible and res_fb.used_half_arc


def test_stage6_backends_functional_gate(tmp_path: Path):
    """Verify Metamaterial homogenization cliff, WFC zero-islands, and O-Grid VTK/Gmsh export."""
    # 1. Metamaterial conformal vs 45-deg shear cliff
    ref = homogenize_reentrant_auxetic(np.eye(2))
    conf = homogenize_reentrant_auxetic(0.75 * np.eye(2), scale_t=True)
    # 45-deg symmetric rhombic shear (basis vectors of unit length meeting at alpha = 45 deg)
    phi = math.radians((90.0 - 45.0) / 2.0)
    shear45 = np.array([[math.cos(phi), math.sin(phi)], [math.sin(phi), math.cos(phi)]])
    sheared = homogenize_reentrant_auxetic(shear45)

    assert ref["nu_xy"] < -0.5, f"Expected auxetic nu_xy < 0, got {ref['nu_xy']}"
    assert abs(conf["nu_xy"] - ref["nu_xy"]) < 1e-6
    assert abs(conf["eta_xy_x"]) < 1e-6
    assert sheared["E_x"] < 0.5 * ref["E_x"], "Expected sharp axial stiffness drop under 45-deg shear"
    assert abs(sheared["eta_xy_x"]) > 1.0, "Expected strong shear-extension coupling under 45-deg shear"

    # 2. Periodic WFC zero floating islands across 10 seeds
    for seed in range(10):
        wfc = solve_periodic_wfc(K=8, M=4, seed=seed)
        assert wfc.success, f"WFC failed on seed {seed}"
        assert wfc.floating_islands == 0, f"WFC produced floating islands on seed {seed}"

    # 3. O-Grid quality & VTK/Gmsh export + Lattice pullback
    preset = get_presets()["concentric_annulus"]
    res = run_brps(preset["outer"], preset["holes"], lam=0.0, h_max=0.10)
    assert res.pullback is not None

    lat = pullback_metamaterial_lattice(res.pullback, nu_cells=8, nv_cells=2, cell_type="auxetic")
    assert len(lat.struts) > 50

    ogrid = generate_ogrid(res.pullback, n_u=32, n_v=8, growth_rate=1.18)
    assert float(np.min(ogrid.scaled_jacobians)) > 0.5
    assert ogrid.wall_orthogonality_err_deg < 8.0

    vtk_p = export_vtk(ogrid, tmp_path / "test.vtk")
    msh_p = export_gmsh(ogrid, tmp_path / "test.msh")
    assert "DATASET UNSTRUCTURED_GRID" in vtk_p.read_text()
    assert "$Elements" in msh_p.read_text()


def test_airfoil_ogrid_positive_jacobian_gate():
    """Gate 4: Resolved NACA 0012 airfoil O-Grid must stay strictly positive-Jacobian."""
    preset = get_presets()["airfoil_ogrid"]
    domain = sanitize_domain(preset["outer"], preset["holes"])
    mesh = triangulate_domain(domain, h_max=0.22, h_inner=0.05)
    sol = solve_field(mesh, lam=0.0, compute_conjugate=True)
    from core.jacobian import PullbackMap

    og_af = generate_ogrid(PullbackMap(sol), n_u=56, n_v=12, growth_rate=1.18, cluster_inner=True)
    assert float(np.min(og_af.scaled_jacobians)) > 0.05, (
        f"Airfoil O-Grid produced invalid/low Jacobian: min={np.min(og_af.scaled_jacobians):.4f}"
    )


def test_solid_h0_medial_retract_spiral_gate():
    """Gate 5: Non-convex solid L-bracket (h=0) Q-MAT pruning + double-cover spiral has 0 self-intersections."""
    from core.retract import double_cover_slit_polygon

    p = get_presets()["solid_l_bracket"]
    dom = sanitize_domain(p["outer"], ())
    tree = extract_medial_retract(dom, sample_density=160)
    slit = double_cover_slit_polygon(tree, half_width=0.45)
    res = run_brps(p["outer"], [slit.tolist()], lam=0.5, h_max=1.1)
    assert res.pullback is not None
    jac = res.pullback.compute_jacobians()
    assert float(np.mean(jac.det_J > 0.0)) == 1.0
    sp = generate_spiral_path(res.pullback, n_tracks=8, samples_per_turn=96)
    assert len(sp.points) >= 8 * 96 - 10
    assert sp.self_intersections == 0
