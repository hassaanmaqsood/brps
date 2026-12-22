"""One-command reproducibility script (`make reproduce`) regenerating all BRPS v1.1 benchmark CSVs."""

from __future__ import annotations

import csv
import math
import time
from pathlib import Path

import numpy as np

from backends.metamaterial import homogenize_reentrant_auxetic, precompensate_auxetic_cell
from backends.ogrid import export_gmsh, export_vtk, generate_ogrid
from backends.spiralizer import generate_spiral_path, hysteresis_t_branching, simulate_klipper_kinematics
from backends.wfc import solve_periodic_wfc
from benchmarks.external_baselines import run_external_gmsh_baseline, run_external_slicer_baseline
from core.hygiene import sanitize_domain
from core.mesh import TriMesh, triangulate_domain
from core.pipeline import run_brps, solve_slice_stack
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
    solve_heat_method,
    solve_laplace,
    solve_p_harmonic,
    solve_screened_poisson_morph,
)
from datasets.presets import export_benchmark_stls, export_presets_json, get_presets

RESULTS_DIR = Path(__file__).parent / "results"


def _width_metrics(mesh: TriMesh, v: np.ndarray) -> tuple[float, float]:
    f = mesh.faces
    p0, p1, p2 = mesh.vertices[f[:, 0]], mesh.vertices[f[:, 1]], mesh.vertices[f[:, 2]]
    e1, e2 = p1 - p0, p2 - p0
    area2 = np.maximum(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0], 1e-24)
    dv1 = v[f[:, 1]] - v[f[:, 0]]
    dv2 = v[f[:, 2]] - v[f[:, 0]]
    gx = (dv1 * e2[:, 1] - dv2 * e1[:, 1]) / area2
    gy = (-dv1 * e2[:, 0] + dv2 * e1[:, 0]) / area2
    gnorm = np.sqrt(gx * gx + gy * gy)
    valid = gnorm > 1e-6
    w = 1.0 / gnorm[valid]
    cv = float(np.std(w) / max(float(np.mean(w)), 1e-12))
    p5, p95 = np.percentile(w, [5.0, 95.0])
    return cv, float(p95 / max(float(p5), 1e-12))


def _write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def run_convergence_benchmark() -> list[dict]:
    """Benchmark 0: Concentric annulus O(h^2) convergence across N in {16, 32, 64, 128}."""
    from tests.verification.test_homotopy_v11 import _polar_annulus_mesh

    r1, r2 = 0.3, 1.0
    rows = []
    prev_l2 = None
    for n_rad in (16, 32, 64, 128):
        m = _polar_annulus_mesh(n_rad=n_rad, r1=r1, r2=r2)
        v_num, _ = solve_h2_boxcox(m, eps=1000.0 * m.diag)
        r = np.clip(np.linalg.norm(m.vertices, axis=1), r1, r2)
        v_ex = np.log(r / r2) / math.log(r1 / r2)
        err = v_num - v_ex
        l2 = float(np.sqrt(np.mean(err * err)))
        linf = float(np.max(np.abs(err)))
        order = math.log2(prev_l2 / l2) if prev_l2 is not None else 0.0
        prev_l2 = l2
        rows.append(
            {
                "N": n_rad,
                "vertices": len(m.vertices),
                "h": round((r2 - r1) / n_rad, 5),
                "l2_error": f"{l2:.3e}",
                "linf_error": f"{linf:.3e}",
                "order": round(order, 2),
            }
        )
    _write_csv(RESULTS_DIR / "convergence_annulus.csv", ["N", "vertices", "h", "l2_error", "linf_error", "order"], rows)
    return rows


def run_solver_ablation() -> list[dict]:
    """Benchmark 1: v1.1 Solver Ablation across Eccentric Annulus, U-Shape, and Dumbbell Alcove."""
    presets = get_presets()
    domains = [
        ("eccentric_square_annulus", presets["eccentric_square_annulus"]),
        ("u_shape", presets["u_shape"]),
        ("dumbbell_alcove", presets["dumbbell_alcove"]),
    ]
    rows: list[dict] = []
    for name, p in domains:
        dom = sanitize_domain(p["outer"], p["holes"])
        tree = extract_medial_retract(dom) if dom.num_holes == 0 else None
        mesh = triangulate_domain(dom, h_max=dom.diag / 24.0, medial_tree=tree)
        u_h = solve_laplace(mesh)

        solvers = [
            ("Laplace (u_H)", lambda m: (u_h, 0)),
            ("Dir-0 Raw (eps=20D)", lambda m: (solve_dir0_raw(m, 20.0 * dom.diag)[0], 0)),
            ("Neu-0 Raw (eps=0.08)", lambda m: (solve_screened_poisson_morph(m, eps=0.08)[0], 0)),
            ("H1 De-warped (eps=20D)", lambda m: (solve_h1_dewarped(m, 20.0 * dom.diag)[0], 0)),
            ("H2 Box-Cox (eps=20D)", lambda m: (solve_h2_boxcox(m, 20.0 * dom.diag)[0], 0)),
            ("H2 Box-Cox (eps=0.08)", lambda m: (solve_h2_boxcox(m, 0.08)[0], 0)),
            ("Hybrid Godunov-Newton (eps=1e-5 D)", lambda m: _run_hybrid(m, 1e-5 * dom.diag)),
            ("Hybrid Godunov-Newton (eps=0)", lambda m: _run_hybrid(m, 0.0)),
            ("Oberman 16-dir AMLE", lambda m: _run_amle(m)),
            ("H3 Weighted Elliptic", lambda m: (solve_h3_weighted_elliptic(m, lam=0.5), 0)),
            ("H5 Exact-DMP (eps=0.08D)", lambda m: (solve_h5_exact_dmp(m, 0.08 * dom.diag)[0], 0)),
            ("p-Harmonic (p=8)", lambda m: (solve_p_harmonic(m, p=8.0, max_iters=15), 0)),
            ("Heat Method (Crane 2013)", lambda m: (solve_heat_method(m), 0)),
        ]
        for label, fn in solvers:
            t0 = time.perf_counter()
            v, iters = fn(mesh)
            dt_ms = (time.perf_counter() - t0) * 1000.0
            cv, p95_p5 = _width_metrics(mesh, v)
            extrema = count_interior_extrema(mesh, v)
            linf_uh = float(np.max(np.abs(v - u_h)))
            rows.append(
                {
                    "domain": name,
                    "vertices": len(mesh.vertices),
                    "method": label,
                    "time_ms": round(dt_ms, 2),
                    "iters": iters,
                    "linf_to_uH": f"{linf_uh:.4f}",
                    "width_cv": round(cv, 3),
                    "p95_p5_ratio": round(p95_p5, 2),
                    "interior_extrema": extrema,
                }
            )
    _write_csv(
        RESULTS_DIR / "solver_ablation.csv",
        ["domain", "vertices", "method", "time_ms", "iters", "linf_to_uH", "width_cv", "p95_p5_ratio", "interior_extrema"],
        rows,
    )
    return rows


def _run_hybrid(mesh: TriMesh, eps: float) -> tuple[np.ndarray, int]:
    sol = solve_field(mesh, eps=eps, mode="hybrid", compute_conjugate=False)
    return sol.v, int(sol.telemetry.get("max_newton_iters", 0))


def _run_amle(mesh: TriMesh) -> tuple[np.ndarray, int]:
    sol = solve_field(mesh, mode="amle_oberman", compute_conjugate=False)
    return sol.v, int(sol.telemetry.get("iters", 0))


def run_am_and_tapering_benchmarks() -> tuple[list[dict], list[dict], list[dict]]:
    """Benchmark 2: AM Klipper Kinematics, 10:1 Tapering Fin T-Branching, & 2.5D Stack Speedup."""
    presets = get_presets()

    # 2a. Annular Bracket Spiral vs Concentric
    p = presets["annular_bracket"]
    res = run_brps(p["outer"], p["holes"], lam=0.6, h_max=2.5)
    assert res.pullback is not None
    n_tracks = 16
    spiral = generate_spiral_path(res.pullback, n_tracks=n_tracks, samples_per_turn=96)
    kin_spiral = simulate_klipper_kinematics([spiral.points])

    concentric_loops = []
    u_loop = np.linspace(0.0, 1.0, 97)
    for k in range(n_tracks):
        v_val = 0.05 + 0.90 * (k + 0.5) / float(n_tracks)
        pts = res.pullback.eval_batch(u_loop, np.full_like(u_loop, v_val))
        pts = pts[~np.isnan(pts[:, 0])]
        if len(pts) >= 2:
            concentric_loops.append(pts)
    kin_conc = simulate_klipper_kinematics(concentric_loops)

    am_rows = [
        {"strategy": "BRPS Single-Stroke Spiral", "self_intersections": spiral.self_intersections, **{k: round(v, 3) for k, v in kin_spiral.items()}},
        {"strategy": "Classic Concentric Loops", "self_intersections": 0, **{k: round(v, 3) for k, v in kin_conc.items()}},
    ]
    _write_csv(
        RESULTS_DIR / "am_kinematics.csv",
        [
            "strategy",
            "layer_time_s",
            "print_length_mm",
            "travel_distance_mm",
            "retractions",
            "max_pa_velocity_swing_mm_s",
            "mean_corner_vel_drop_mm_s",
            "self_intersections",
        ],
        am_rows,
    )

    # 2b. 10:1 Tapering Fin Hysteresis T-Branching vs Fixed-M
    xs = np.linspace(0.0, 30.0, 301)
    span = 8.0 + (0.8 - 8.0) * (xs / 30.0)
    tb = hysteresis_t_branching(span, x_coords_mm=xs)
    fin_rows = [
        {
            "strategy": f"Fixed-M (M={tb.fixed_m})",
            "transitions": 0,
            "printable_pct": round(tb.fixed_m_printable_pct, 2),
            "void_area_pct": round(100.0 - tb.fixed_m_printable_pct, 2),
            "min_width_mm": round(float(np.min(span / tb.fixed_m)), 3),
            "max_width_mm": round(float(np.max(span / tb.fixed_m)), 3),
        },
        {
            "strategy": "BRPS Hysteresis T-Branching",
            "transitions": tb.transitions,
            "printable_pct": round(tb.printable_pct, 2),
            "void_area_pct": round(tb.void_area_pct, 2),
            "min_width_mm": round(float(np.min(tb.bead_widths_mm)), 3),
            "max_width_mm": round(float(np.max(tb.bead_widths_mm)), 3),
        },
    ]
    _write_csv(
        RESULTS_DIR / "tapering_fin_10to1.csv",
        ["strategy", "transitions", "printable_pct", "void_area_pct", "min_width_mm", "max_width_mm"],
        fin_rows,
    )

    # 2c. 2.5D Stack Speedup on lofted_stack_20L
    layers = presets["lofted_stack_20L"]["layers"]
    base = solve_slice_stack(layers, lam=0.4, h_max=1.5, use_acceleration=False)
    accel = solve_slice_stack(layers, lam=0.4, h_max=1.5, refresh_every=10, use_acceleration=True)
    speedup = base.total_time_ms / max(accel.total_time_ms, 1e-6)
    stack_rows = [
        {
            "mode": "Fresh CDT + LU (Baseline)",
            "layers": len(layers),
            "total_time_ms": round(base.total_time_ms, 1),
            "fresh_cdts": base.fresh_cdt_count,
            "morphed_reuses": base.morphed_reuse_count,
            "mean_pcg_iters": 0.0,
            "speedup": 1.0,
            "max_extrema": base.max_extrema,
        },
        {
            "mode": "Morphed-Mesh + Lagged-LU PCG",
            "layers": len(layers),
            "total_time_ms": round(accel.total_time_ms, 1),
            "fresh_cdts": accel.fresh_cdt_count,
            "morphed_reuses": accel.morphed_reuse_count,
            "mean_pcg_iters": round(accel.mean_pcg_iters, 2),
            "speedup": round(speedup, 2),
            "max_extrema": accel.max_extrema,
        },
    ]
    _write_csv(
        RESULTS_DIR / "stack_25d_speedup.csv",
        ["mode", "layers", "total_time_ms", "fresh_cdts", "morphed_reuses", "mean_pcg_iters", "speedup", "max_extrema"],
        stack_rows,
    )
    return am_rows, fin_rows, stack_rows


def run_multihole_atlas_benchmark() -> list[dict]:
    """Benchmark 3: Multi-Hole Monotone-Collar Cone vs Unconstrained vs Voronoi-Screened Atlas."""
    presets = get_presets()
    rows: list[dict] = []
    for name in ("multi_hole_collinear_3", "multi_hole_disparate_2", "multi_hole_asymmetric_3"):
        p = presets[name]
        dom = sanitize_domain(p["outer"], p["holes"])
        mesh = triangulate_domain(dom, h_max=dom.diag / 24.0)

        uncon = solve_monotone_collar_capacity(mesh, constrained=False)
        con = solve_monotone_collar_capacity(mesh, constrained=True)
        atlas = build_voronoi_screened_atlas(dom)

        rows.append(
            {
                "domain": name,
                "holes": dom.num_holes,
                "mode": "Unconstrained Capacity",
                "min_dn_u": round(float(np.min(uncon.min_normal_flux_per_hole)), 4),
                "flux_imbalance": round(uncon.flux_imbalance_ratio, 3),
                "patch_saddles": dom.num_holes - 1,
                "collar_u_span_pct": 0.0 if float(np.min(uncon.min_normal_flux_per_hole)) < 0 else 100.0,
            }
        )
        rows.append(
            {
                "domain": name,
                "holes": dom.num_holes,
                "mode": "Monotone-Collar Cone LP",
                "min_dn_u": round(float(np.min(con.min_normal_flux_per_hole)), 4),
                "flux_imbalance": round(con.flux_imbalance_ratio, 3),
                "patch_saddles": dom.num_holes - 1,
                "collar_u_span_pct": 100.0 if con.monotone_collar_satisfied else 0.0,
            }
        )
        rows.append(
            {
                "domain": name,
                "holes": dom.num_holes,
                "mode": "Voronoi-Screened Atlas",
                "min_dn_u": ">0 (per-patch)",
                "flux_imbalance": 1.0,
                "patch_saddles": atlas.total_interior_saddles,
                "collar_u_span_pct": round(atlas.min_collar_u_span_pct, 1),
            }
        )

    _write_csv(
        RESULTS_DIR / "multi_hole_atlas.csv",
        ["domain", "holes", "mode", "min_dn_u", "flux_imbalance", "patch_saddles", "collar_u_span_pct"],
        rows,
    )
    return rows


def run_metamaterial_vart_benchmark() -> list[dict]:
    """Benchmark 4: Passive Pullback vs Polar-Frame VAR-T across alpha in [45, 90] deg."""
    ref = homogenize_reentrant_auxetic(np.eye(2))
    rows: list[dict] = []
    for alpha in (90.0, 75.0, 65.0, 60.0, 55.0, 50.0, 45.0):
        phi = math.radians((90.0 - alpha) / 2.0)
        F = np.array([[math.cos(phi), math.sin(phi)], [math.sin(phi), math.cos(phi)]])
        pas = precompensate_auxetic_cell(F, mode="passive")
        vt = precompensate_auxetic_cell(F, mode="var_t")
        rows.append(
            {
                "alpha_deg": alpha,
                "beltrami_mu": round(vt.beltrami_mu, 4),
                "policy_zone": vt.policy_zone,
                "passive_Ex_pct": round(100.0 * pas.homogenized["E_x"] / ref["E_x"], 1),
                "passive_nu_xy": round(pas.homogenized["nu_xy"], 3),
                "passive_eta": round(abs(pas.homogenized["eta_xy_x"]), 4),
                "vart_Ex_pct": round(vt.e_x_recovery_pct, 1),
                "vart_nu_xy": round(vt.homogenized["nu_xy"], 3),
                "vart_eta": round(abs(vt.homogenized["eta_xy_x"]), 4),
                "vart_min_gap": round(vt.min_gap, 4),
            }
        )
    _write_csv(
        RESULTS_DIR / "metamaterial_homogenization.csv",
        [
            "alpha_deg",
            "beltrami_mu",
            "policy_zone",
            "passive_Ex_pct",
            "passive_nu_xy",
            "passive_eta",
            "vart_Ex_pct",
            "vart_nu_xy",
            "vart_eta",
            "vart_min_gap",
        ],
        rows,
    )
    return rows


def run_ogrid_benchmark() -> list[dict]:
    """Benchmark 5: Structured CFD/FEM O-Grid Quality & VTK/Gmsh Export."""
    presets = get_presets()
    cases = [
        ("concentric_annulus", 0.08, 48, 12),
        ("eccentric_bipolar_annulus", 0.08, 48, 12),
        ("airfoil_ogrid", 0.22, 56, 12),
    ]
    rows: list[dict] = []
    for name, h_max, nu, nv in cases:
        p = presets[name]
        res = run_brps(p["outer"], p["holes"], lam=0.0, h_max=h_max)
        assert res.pullback is not None
        og = generate_ogrid(res.pullback, n_u=nu, n_v=nv, growth_rate=1.18, cluster_inner=True)
        if name == "airfoil_ogrid":
            export_vtk(og, RESULTS_DIR / "airfoil_ogrid.vtk")
            export_gmsh(og, RESULTS_DIR / "airfoil_ogrid.msh")
        rows.append(
            {
                "domain": name,
                "quads": len(og.quads),
                "min_scaled_jacobian": round(float(np.min(og.scaled_jacobians)), 4),
                "mean_scaled_jacobian": round(float(np.mean(og.scaled_jacobians)), 4),
                "max_skewness": round(float(np.max(og.skewness)), 4),
                "wall_ortho_err_deg": round(og.wall_orthogonality_err_deg, 2),
            }
        )
    _write_csv(
        RESULTS_DIR / "ogrid_quality.csv",
        ["domain", "quads", "min_scaled_jacobian", "mean_scaled_jacobian", "max_skewness", "wall_ortho_err_deg"],
        rows,
    )
    return rows


def run_wfc_benchmark(n_seeds: int = 40) -> list[dict]:
    """Benchmark 6: Periodic Annular WFC Zero-Island & Seam-Stitch Reliability."""
    rows: list[dict] = []
    for K, M in ((8, 4), (12, 4)):
        ok = 0
        zero_isl = 0
        bt_list = []
        for s in range(n_seeds):
            r = solve_periodic_wfc(K=K, M=M, seed=s)
            if r.success:
                ok += 1
                bt_list.append(r.backtracks)
                if r.floating_islands == 0:
                    zero_isl += 1
        rows.append(
            {
                "grid": f"{K}x{M}",
                "seeds": n_seeds,
                "seam_stitch_success_pct": round(100.0 * ok / n_seeds, 1),
                "zero_island_rate_pct": round(100.0 * zero_isl / max(ok, 1), 1),
                "mean_backtracks": round(float(np.mean(bt_list)) if bt_list else 0.0, 2),
            }
        )
    _write_csv(
        RESULTS_DIR / "wfc_connectivity.csv",
        ["grid", "seeds", "seam_stitch_success_pct", "zero_island_rate_pct", "mean_backtracks"],
        rows,
    )
    return rows


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    export_presets_json()
    export_benchmark_stls()

    print("Running Benchmark 0: Concentric Annulus O(h^2) Convergence...")
    r_conv = run_convergence_benchmark()
    print("Running Benchmark 1: v1.1 Solver Ablation...")
    r_abl = run_solver_ablation()
    print("Running Benchmark 2: AM Kinematics, 10:1 Tapering Fin, & 2.5D Stack...")
    r_am, r_fin, r_stack = run_am_and_tapering_benchmarks()
    print("Running Benchmark 3: Multi-Hole Monotone-Collar & Voronoi-Screened Atlas...")
    r_mh = run_multihole_atlas_benchmark()
    print("Running Benchmark 4: Polar-Frame VAR-T Metamaterial Precompensation...")
    r_meta = run_metamaterial_vart_benchmark()
    print("Running Benchmark 5: Structured O-Grid Quality...")
    r_og = run_ogrid_benchmark()
    print("Running Benchmark 6: Periodic WFC Connectivity...")
    r_wfc = run_wfc_benchmark()
    print("Running Benchmark 7: External Incumbent Baselines (Arachne CLI & Gmsh)...")
    r_slicer = run_external_slicer_baseline()
    r_gmsh = run_external_gmsh_baseline()

    lines = [
        "# BRPS v1.1-paper Reproducibility Benchmark Summary",
        "",
        "## 0. Concentric Annulus O(h^2) Convergence",
        "| N | Vertices | h | L2 Error | Linf Error | Order |",
        "| ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_conv:
        lines.append(f"| {r['N']} | {r['vertices']} | {r['h']} | {r['l2_error']} | {r['linf_error']} | {r['order']} |")

    lines += [
        "",
        "## 1. v1.1 Solver Ablation",
        "| Domain | Method | Time (ms) | Iters | Linf to u_H | Width CV | P95/P5 | Extrema |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_abl:
        lines.append(
            f"| {r['domain']} | {r['method']} | {r['time_ms']} | {r['iters']} | {r['linf_to_uH']} | {r['width_cv']} | {r['p95_p5_ratio']}x | {r['interior_extrema']} |"
        )

    lines += [
        "",
        "## 2. AM Kinematics, 10:1 Tapering Fin, & 2.5D Stack",
        "| Strategy | Layer Time (s) | Retractions | Travel (mm) | Self-Intersections |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for r in r_am:
        lines.append(f"| {r['strategy']} | {r['layer_time_s']} | {int(r['retractions'])} | {r['travel_distance_mm']} | {r['self_intersections']} |")

    lines += [
        "",
        "| Tapering Fin Strategy | Transitions | Printable (%) | Void (%) | Width Range (mm) |",
        "| --- | ---: | ---: | ---: | --- |",
    ]
    for r in r_fin:
        lines.append(f"| {r['strategy']} | {r['transitions']} | {r['printable_pct']} | {r['void_area_pct']} | [{r['min_width_mm']}, {r['max_width_mm']}] |")

    lines += [
        "",
        "| 2.5D Stack Mode | Layers | Time (ms) | Fresh CDTs | Mean PCG Iters | Speedup | Max Extrema |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_stack:
        lines.append(f"| {r['mode']} | {r['layers']} | {r['total_time_ms']} | {r['fresh_cdts']} | {r['mean_pcg_iters']} | {r['speedup']}x | {r['max_extrema']} |")

    lines += [
        "",
        "## 3. Multi-Hole Monotone-Collar & Voronoi-Screened Atlas",
        "| Domain | Mode | min d_n u | Flux Imbalance | Patch Saddles | Collar Span (%) |",
        "| --- | --- | ---: | ---: | ---: | ---: |",
    ]
    for r in r_mh:
        lines.append(f"| {r['domain']} | {r['mode']} | {r['min_dn_u']} | {r['flux_imbalance']} | {r['patch_saddles']} | {r['collar_u_span_pct']} |")

    lines += [
        "",
        "## 4. Metamaterial Shear Cliff & Polar-Frame VAR-T",
        "| alpha (deg) | |mu| | Policy Zone | Passive E_x (%) | Passive nu_xy | Passive |eta| | VAR-T E_x (%) | VAR-T nu_xy | VAR-T |eta| | Min Gap |",
        "| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_meta:
        lines.append(
            f"| {r['alpha_deg']} | {r['beltrami_mu']} | {r['policy_zone']} | {r['passive_Ex_pct']} | {r['passive_nu_xy']} | {r['passive_eta']} | {r['vart_Ex_pct']} | {r['vart_nu_xy']} | {r['vart_eta']} | {r['vart_min_gap']} |"
        )

    lines += [
        "",
        "## 5. External Baselines (Arachne CLI & Gmsh BoundaryLayer)",
        "| Domain | Tool | Status | Quads | Min SJ | Mean SJ | Max Skew |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: |",
    ]
    for r in r_gmsh:
        lines.append(
            f"| {r['domain']} | {r['tool']} | {r['status']} | {r['quads']} | {r['min_scaled_jacobian']} | {r['mean_scaled_jacobian']} | {r['max_skewness']} |"
        )

    lines += [
        "",
        "| Model | Tool | Status | Layer Time (s) | Retractions | Void (%) | Overfill (%) |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: |",
    ]
    for r in r_slicer:
        lines.append(
            f"| {r['model']} | {r['tool']} | {r['status']} | {r['layer_time_s']} | {r['retractions']} | {r['void_pct']} | {r['overfill_pct']} |"
        )

    lines += [
        "",
        "## 6. Periodic WFC Connectivity",
        "| Grid | Seeds | Seam Stitch Success | Zero-Island Rate | Mean Backtracks |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for r in r_wfc:
        lines.append(
            f"| {r['grid']} | {r['seeds']} | {r['seam_stitch_success_pct']}% | {r['zero_island_rate_pct']}% | {r['mean_backtracks']} |"
        )

    summary_path = RESULTS_DIR / "SUMMARY.md"
    summary_path.write_text("\n".join(lines) + "\n")
    print(f"All v1.1 benchmarks complete. Summary written to {summary_path}")


if __name__ == "__main__":
    main()
