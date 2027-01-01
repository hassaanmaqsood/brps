"""One-command reproducibility script (`make reproduce`) regenerating all BRPS v0.1 benchmark CSVs."""

from __future__ import annotations

import csv
import math
import os
import platform
import time
from pathlib import Path

import numpy as np

from backends.metamaterial import (
    homogenize_reentrant_auxetic,
    precompensate_auxetic_cell,
    synthesize_graded_var_t_lattice,
)
from backends.ogrid import export_gmsh, export_vtk, generate_ogrid
from backends.spiralizer import (
    generate_spiral_path,
    hysteresis_t_branching,
    mat_nearest_quantization,
    simulate_klipper_kinematics,
)
from backends.wfc import solve_periodic_wfc
from benchmarks.external_baselines import run_external_gmsh_baseline, run_external_slicer_baseline
from core.hygiene import PolyDomain, sanitize_domain
from core.jacobian import PullbackMap
from core.mesh import TriMesh, triangulate_domain
from core.pipeline import run_brps, solve_slice_stack
from core.retract import (
    build_voronoi_screened_atlas,
    double_cover_slit_polygon,
    extract_medial_retract,
    solve_monotone_collar_capacity,
)
from core.solver import (
    clear_factor_cache,
    count_interior_extrema,
    mean_edge_length,
    solve_dir0_raw,
    solve_field,
    solve_godunov_newton,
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


def _cpu_label() -> str:
    proc = platform.processor() or platform.machine()
    return f"{proc} ({os.cpu_count()} cores)"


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


def _exact_v_e(mesh: TriMesh, outer_dom: PolyDomain) -> np.ndarray:
    """Exact Euclidean distance ratio v_E = d_0 / (d_0 + d_1) evaluated on mesh vertices."""
    d0_ex = outer_dom.dist_to_boundary(mesh.vertices)
    hole_pts = mesh.vertices[mesh.inner_nodes]
    d1_ex = np.sqrt(np.min(np.sum((mesh.vertices[:, None, :] - hole_pts[None, :, :]) ** 2, axis=2), axis=1))
    v = np.where(d0_ex + d1_ex > 1e-12, d0_ex / (d0_ex + d1_ex), 0.0)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    return v


def run_convergence_benchmark() -> list[dict]:
    """Benchmark 0: Concentric annulus O(h^2) convergence across N in {16, 32, 64, 128}."""
    from tests.verification.test_homotopy_v11 import _polar_annulus_mesh

    r1, r2 = 0.3, 1.0
    rows = []
    prev_l2 = None
    for n_rad in (16, 32, 64, 128):
        m = _polar_annulus_mesh(n_rad=n_rad, r1=r1, r2=r2)
        clear_factor_cache()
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
                "faces": len(m.faces),
                "h": round((r2 - r1) / n_rad, 5),
                "l2_error": f"{l2:.3e}",
                "linf_error": f"{linf:.3e}",
                "order": round(order, 2),
            }
        )
    _write_csv(
        RESULTS_DIR / "convergence_annulus.csv",
        ["N", "vertices", "faces", "h", "l2_error", "linf_error", "order"],
        rows,
    )
    return rows


def _run_hybrid(mesh: TriMesh, eps: float) -> tuple[np.ndarray, int]:
    sol = solve_field(mesh, eps=eps, mode="hybrid", compute_conjugate=False)
    return sol.v, int(sol.telemetry.get("max_newton_iters", 0))


def _run_amle(mesh: TriMesh) -> tuple[np.ndarray, int]:
    sol = solve_field(mesh, mode="amle_oberman", compute_conjugate=False)
    return sol.v, int(sol.telemetry.get("iters", 0))


def run_solver_ablation() -> list[dict]:
    """Benchmark 1: Cold-start solver ablation across Eccentric Annulus, Solid L-Bracket (h=0), U-Shape, & Dumbbell."""
    presets = get_presets()
    domains = [
        ("eccentric_square_annulus", presets["eccentric_square_annulus"], 24.0),
        ("solid_l_bracket", presets["solid_l_bracket"], 28.0),
        ("u_shape", presets["u_shape"], 24.0),
        ("dumbbell_alcove", presets["dumbbell_alcove"], 36.0),
    ]
    cpu = _cpu_label()
    rows: list[dict] = []
    for name, p, div in domains:
        dom = sanitize_domain(p["outer"], p["holes"])
        outer_dom_only = sanitize_domain(p["outer"], ())
        if name == "solid_l_bracket":
            tree = extract_medial_retract(dom, sample_density=160)
            slit = double_cover_slit_polygon(tree, half_width=0.45)
            dom_m = sanitize_domain(p["outer"], [slit.tolist()])
            mesh = triangulate_domain(dom_m, h_max=1.35)
        else:
            tree = extract_medial_retract(dom) if dom.num_holes == 0 else None
            mesh = triangulate_domain(dom, h_max=dom.diag / div, medial_tree=tree)
        clear_factor_cache()
        u_h = solve_laplace(mesh)
        v_e_ref = _exact_v_e(mesh, outer_dom_only) if len(mesh.inner_nodes) > 0 else None

        solvers: list[tuple[str, object]] = [
            ("Laplace (u_H)", lambda m: (solve_laplace(m), 0)),
            ("Dir-0 Raw (eps=20D)", lambda m: (solve_dir0_raw(m, 20.0 * dom.diag)[0], 0)),
            ("Neu-0 Raw (eps=0.08D)", lambda m: (solve_screened_poisson_morph(m, eps=0.08 * dom.diag)[0], 0)),
            ("H1 De-warped (eps=20D)", lambda m: (solve_h1_dewarped(m, 20.0 * dom.diag)[0], 0)),
            ("H2 Box-Cox (eps=20D)", lambda m: (solve_h2_boxcox(m, 20.0 * dom.diag)[0], 0)),
            ("H2 Box-Cox (eps=0.08D)", lambda m: (solve_h2_boxcox(m, 0.08 * dom.diag)[0], 0)),
            ("Godunov-Newton (eps=1e-5 D)", lambda m: _run_hybrid(m, 1e-5 * dom.diag)),
            ("Godunov-Newton (eps=0)", lambda m: _run_hybrid(m, 0.0)),
            ("Oberman 16-dir AMLE", lambda m: _run_amle(m)),
            ("H3 Weighted Elliptic", lambda m: (solve_h3_weighted_elliptic(m, lam=0.5), 0)),
            ("H5 Exact-DMP (eps=0.08D)", lambda m: (solve_h5_exact_dmp(m, 0.08 * dom.diag)[0], 0)),
            ("p-Harmonic (p=8)", lambda m: solve_p_harmonic(m, p=8.0, max_iters=15, return_iters=True)),
            ("Heat Method (2-wall)", lambda m: (solve_heat_method(m), 0)),
        ]
        if v_e_ref is not None:
            solvers.append(("Exact v_E (EDT)", lambda m, _od=outer_dom_only: (_exact_v_e(m, _od), 0)))

        for label, fn in solvers:
            times_ms = []
            v_out = None
            iters = 0
            for _ in range(3):
                clear_factor_cache()
                t0 = time.perf_counter()
                v_out, iters = fn(mesh)
                times_ms.append((time.perf_counter() - t0) * 1000.0)
            dt_ms = float(np.median(times_ms))
            cv, p95_p5 = _width_metrics(mesh, v_out)
            extrema = count_interior_extrema(mesh, v_out)
            linf_uh = float(np.max(np.abs(v_out - u_h)))
            linf_ve = float(np.max(np.abs(v_out - v_e_ref))) if v_e_ref is not None else 0.0
            rows.append(
                {
                    "domain": name,
                    "vertices": len(mesh.vertices),
                    "faces": len(mesh.faces),
                    "cpu": cpu,
                    "method": label,
                    "time_ms": round(dt_ms, 2),
                    "iters": int(iters),
                    "linf_to_uH": f"{linf_uh:.4f}",
                    "linf_to_vE": f"{linf_ve:.4f}",
                    "width_cv": round(cv, 3),
                    "p95_p5_ratio": round(p95_p5, 2),
                    "interior_extrema": extrema,
                }
            )
    _write_csv(
        RESULTS_DIR / "solver_ablation.csv",
        ["domain", "vertices", "faces", "cpu", "method", "time_ms", "iters", "linf_to_uH", "linf_to_vE", "width_cv", "p95_p5_ratio", "interior_extrema"],
        rows,
    )
    return rows


def run_solver_scaling_benchmark() -> list[dict]:
    """Benchmark 1b: Asymptotic cold-start solver runtime scaling up to V ~ 10,000 vertices."""
    p = get_presets()["eccentric_square_annulus"]
    dom = sanitize_domain(p["outer"], p["holes"])
    rows: list[dict] = []
    for div in (24.0, 48.0, 84.0, 128.0):
        mesh = triangulate_domain(dom, h_max=dom.diag / div)
        v_cnt = len(mesh.vertices)
        f_cnt = len(mesh.faces)
        methods: list[tuple[str, object]] = [
            ("Laplace (u_H)", lambda m: solve_laplace(m)),
            ("H2 Box-Cox (eps=0.08D)", lambda m: solve_h2_boxcox(m, 0.08 * dom.diag)[0]),
            ("Heat Method (2-wall)", lambda m: solve_heat_method(m)),
            ("p-Harmonic (p=8)", lambda m: solve_p_harmonic(m, p=8.0, max_iters=15)),
            ("Oberman 16-dir AMLE", lambda m: _run_amle(m)[0]),
            ("Godunov-Newton (eps=0)", lambda m: _run_hybrid(m, 0.0)[0]),
        ]
        for label, fn in methods:
            ts = []
            n_rep = 3 if v_cnt < 5000 else (2 if "Box-Cox" in label or "Laplace" in label or "Heat" in label else 1)
            for _ in range(n_rep):
                clear_factor_cache()
                t0 = time.perf_counter()
                fn(mesh)
                ts.append((time.perf_counter() - t0) * 1000.0)
            rows.append(
                {
                    "vertices": v_cnt,
                    "faces": f_cnt,
                    "method": label,
                    "time_ms": round(float(np.median(ts)), 2),
                }
            )
    _write_csv(
        RESULTS_DIR / "solver_scaling.csv",
        ["vertices", "faces", "method", "time_ms"],
        rows,
    )
    return rows


def run_homotopy_diagnostics() -> list[dict]:
    """Benchmark 1c: Regime A<->B switching jump at eps* and pullback Jacobian positivity across eps."""
    presets = get_presets()
    rows: list[dict] = []
    specs = [
        ("eccentric_square_annulus", presets["eccentric_square_annulus"], 28.0),
        ("solid_l_bracket", presets["solid_l_bracket"], 28.0),
        ("dumbbell_alcove", presets["dumbbell_alcove"], 36.0),
    ]
    for name, p, div in specs:
        dom = sanitize_domain(p["outer"], p["holes"])
        if name == "solid_l_bracket":
            tree = extract_medial_retract(dom, sample_density=160)
            slit = double_cover_slit_polygon(tree, half_width=0.45)
            dom_m = sanitize_domain(p["outer"], [slit.tolist()])
            mesh = triangulate_domain(dom_m, h_max=1.1)
        else:
            mesh = triangulate_domain(dom, h_max=dom.diag / div)

        h_mean = mean_edge_length(mesh)
        eps_star = max(2.0 * h_mean, dom.diag / 250.0)
        v_a, _ = solve_h2_boxcox(mesh, eps_star)
        v_b, _ = solve_godunov_newton(mesh, eps_star)
        unblended_jump = float(np.max(np.abs(v_a - v_b)))
        # Measure C^1 Hermite-blended hybrid continuity at both blend edges (0.5*eps_star and eps_star)
        v_l1 = solve_field(mesh, eps=eps_star * (1.0 - 1e-4), mode="hybrid", compute_conjugate=False).v
        v_r1 = solve_field(mesh, eps=eps_star * (1.0 + 1e-4), mode="hybrid", compute_conjugate=False).v
        v_l2 = solve_field(mesh, eps=0.5 * eps_star * (1.0 - 1e-4), mode="hybrid", compute_conjugate=False).v
        v_r2 = solve_field(mesh, eps=0.5 * eps_star * (1.0 + 1e-4), mode="hybrid", compute_conjugate=False).v
        blended_jump = max(float(np.max(np.abs(v_r1 - v_l1))), float(np.max(np.abs(v_r2 - v_l2))))

        for eps_lbl, eps_val in (("20D", 20.0 * dom.diag), ("0.08D", 0.08 * dom.diag), ("0", 0.0)):
            sol = solve_field(mesh, eps=eps_val, mode="hybrid", compute_conjugate=True)
            jac = PullbackMap(sol).compute_jacobians()
            pos_pct = 100.0 * float(np.mean(jac.det_J > 0.0))
            rows.append(
                {
                    "domain": name,
                    "eps_label": eps_lbl,
                    "eps_star_over_D": round(eps_star / dom.diag, 4),
                    "switch_linf_jump": round(unblended_jump, 4),
                    "blended_linf_jump": round(blended_jump, 5),
                    "pos_det_pct": round(pos_pct, 2),
                    "min_shear_angle_deg": round(float(np.min(jac.shear_angle_deg)), 1),
                    "mean_shear_angle_deg": round(float(np.mean(jac.shear_angle_deg)), 1),
                }
            )
    _write_csv(
        RESULTS_DIR / "homotopy_diagnostics.csv",
        ["domain", "eps_label", "eps_star_over_D", "switch_linf_jump", "blended_linf_jump", "pos_det_pct", "min_shear_angle_deg", "mean_shear_angle_deg"],
        rows,
    )
    return rows


def run_am_and_tapering_benchmarks() -> tuple[list[dict], list[dict], list[dict]]:
    """Benchmark 2: 4-Geometry AM Kinematics (Klipper CoreXY), 10:1 Tapering Fin, & 2.5D Stack."""
    presets = get_presets()

    # 2a. 4 parts: Non-convex Solid L-Bracket (h=0 Q-MAT pruning + double cover) + 3 closed annular parts
    p_lb = presets["solid_l_bracket"]
    dom_lb = sanitize_domain(p_lb["outer"], ())
    tree_lb = extract_medial_retract(dom_lb, sample_density=160)
    slit_lb = double_cover_slit_polygon(tree_lb, half_width=0.45)
    lbracket_dc = {"outer": p_lb["outer"], "holes": [slit_lb.tolist()]}

    sq_bracket = {
        "outer": [[-15.0, -15.0], [15.0, -15.0], [15.0, 15.0], [-15.0, 15.0]],
        "holes": [[[-5.5, -5.5], [5.5, -5.5], [5.5, 5.5], [-5.5, 5.5]]],
    }
    geom_specs = [
        ("Solid L-Bracket (h=0)", lbracket_dc, 1.0, 1.1, 12, 0.5),
        ("Annular Bracket", presets["annular_bracket"], 1.0, 2.5, 36, 1.0),
        ("Square Bracket (90° Corners)", sq_bracket, 1.0, 1.6, 22, 0.6),
        ("Eccentric Annulus", presets["eccentric_square_annulus"], 15.0, 1.5, 22, 0.6),
    ]
    am_rows: list[dict] = []
    for label, p, scale_xy, h_max, n_tracks, lam in geom_specs:
        outer_s = (np.asarray(p["outer"], dtype=np.float64) * scale_xy).tolist()
        holes_s = [(np.asarray(h, dtype=np.float64) * scale_xy).tolist() for h in p["holes"]]
        res = run_brps(outer_s, holes_s, lam=lam, h_max=h_max)
        assert res.pullback is not None
        v_lo, v_hi = 0.5 / float(n_tracks), 1.0 - 0.5 / float(n_tracks)
        spiral = generate_spiral_path(
            res.pullback,
            n_tracks=n_tracks,
            samples_per_turn=96,
            v_start=v_lo,
            v_end=v_hi,
            d_nom=0.42,
            d_max=0.65,
            seal_boundaries=True,
        )
        kin_sp = simulate_klipper_kinematics([spiral.points])

        concentric_loops = []
        u_loop = np.linspace(0.0, 1.0, 97)
        for k in range(n_tracks):
            v_val = v_lo + (v_hi - v_lo) * (k / float(max(n_tracks - 1, 1)))
            pts = res.pullback.eval_batch(u_loop, np.full_like(u_loop, v_val))
            pts = pts[~np.isnan(pts[:, 0])]
            if len(pts) >= 2:
                concentric_loops.append(pts)
        kin_co = simulate_klipper_kinematics(concentric_loops)

        saved_pct = 100.0 * (kin_co["layer_time_s"] - kin_sp["layer_time_s"]) / max(kin_co["layer_time_s"], 1e-9)
        am_rows.append(
            {
                "geometry": label,
                "tracks": n_tracks,
                "strategy": "BRPS Single-Stroke Spiral",
                "layer_time_s": round(kin_sp["layer_time_s"], 3),
                "time_saved_pct": round(saved_pct, 1),
                "retractions": int(kin_sp["retractions"]),
                "travel_distance_mm": round(kin_sp["travel_distance_mm"], 2),
                "self_intersections": spiral.self_intersections,
            }
        )
        am_rows.append(
            {
                "geometry": label,
                "tracks": n_tracks,
                "strategy": "Classic Concentric Loops",
                "layer_time_s": round(kin_co["layer_time_s"], 3),
                "time_saved_pct": 0.0,
                "retractions": int(kin_co["retractions"]),
                "travel_distance_mm": round(kin_co["travel_distance_mm"], 2),
                "self_intersections": 0,
            }
        )
    _write_csv(
        RESULTS_DIR / "am_kinematics.csv",
        ["geometry", "tracks", "strategy", "layer_time_s", "time_saved_pct", "retractions", "travel_distance_mm", "self_intersections"],
        am_rows,
    )

    # 2b. 10:1 Tapering Fin & Wavy-Wall Channel: Fixed-M vs Exact MAT Nearest-Int vs Hysteresis T-Branching
    xs = np.linspace(0.0, 30.0, 301)
    span_smooth = 8.0 + (0.8 - 8.0) * (xs / 30.0)
    # Wavy channel oscillating across the M=8<->9 midpoint (3.40 +/- 0.14 mm, 6 cycles) demonstrating chatter suppression
    span_wavy = 3.40 + 0.14 * np.sin(2.0 * math.pi * 6.0 * xs / 30.0)

    tb_smooth = hysteresis_t_branching(span_smooth, x_coords_mm=xs)
    tb_wavy = hysteresis_t_branching(span_wavy, x_coords_mm=xs)
    mat_smooth = mat_nearest_quantization(span_smooth, x_coords_mm=xs)
    mat_wavy = mat_nearest_quantization(span_wavy, x_coords_mm=xs)
    fin_rows = [
        {
            "strategy": f"Fixed-M (M={tb_smooth.fixed_m})",
            "transitions": 0,
            "printable_pct": round(tb_smooth.fixed_m_printable_pct, 2),
            "void_area_pct": round(100.0 - tb_smooth.fixed_m_printable_pct, 2),
            "min_width_mm": round(float(np.min(span_smooth / tb_smooth.fixed_m)), 3),
            "max_width_mm": round(float(np.max(span_smooth / tb_smooth.fixed_m)), 3),
        },
        {
            "strategy": "MAT Nearest-Int (Smooth)",
            "transitions": mat_smooth.transitions,
            "printable_pct": round(mat_smooth.printable_pct, 2),
            "void_area_pct": round(mat_smooth.void_area_pct, 2),
            "min_width_mm": round(float(np.min(mat_smooth.bead_widths_mm)), 3),
            "max_width_mm": round(float(np.max(mat_smooth.bead_widths_mm)), 3),
        },
        {
            "strategy": "MAT Nearest-Int (Wavy)",
            "transitions": mat_wavy.transitions,
            "printable_pct": round(mat_wavy.printable_pct, 2),
            "void_area_pct": round(mat_wavy.void_area_pct, 2),
            "min_width_mm": round(float(np.min(mat_wavy.bead_widths_mm)), 3),
            "max_width_mm": round(float(np.max(mat_wavy.bead_widths_mm)), 3),
        },
        {
            "strategy": "BRPS Hysteresis (Smooth)",
            "transitions": tb_smooth.transitions,
            "printable_pct": round(tb_smooth.printable_pct, 2),
            "void_area_pct": round(tb_smooth.void_area_pct, 2),
            "min_width_mm": round(float(np.min(tb_smooth.bead_widths_mm)), 3),
            "max_width_mm": round(float(np.max(tb_smooth.bead_widths_mm)), 3),
        },
        {
            "strategy": "BRPS Hysteresis (Wavy)",
            "transitions": tb_wavy.transitions,
            "printable_pct": round(tb_wavy.printable_pct, 2),
            "void_area_pct": round(tb_wavy.void_area_pct, 2),
            "min_width_mm": round(float(np.min(tb_wavy.bead_widths_mm)), 3),
            "max_width_mm": round(float(np.max(tb_wavy.bead_widths_mm)), 3),
        },
    ]
    _write_csv(
        RESULTS_DIR / "tapering_fin_10to1.csv",
        ["strategy", "transitions", "printable_pct", "void_area_pct", "min_width_mm", "max_width_mm"],
        fin_rows,
    )

    # 2c. 2.5D Stack Speedup on lofted_stack_20L (coarse V~212 and fine V~1752 per layer)
    layers = presets["lofted_stack_20L"]["layers"]
    dom_l0 = sanitize_domain(layers[0]["outer"], layers[0]["holes"])
    stack_rows: list[dict] = []
    for res_label, hm in (("Coarse", 1.5), ("Fine", 0.45)):
        m_l0 = triangulate_domain(dom_l0, h_max=hm)
        v_per_layer = len(m_l0.vertices)
        base = solve_slice_stack(layers, lam=0.4, h_max=hm, use_acceleration=False)
        accel = solve_slice_stack(layers, lam=0.4, h_max=hm, refresh_every=10, use_acceleration=True)
        speedup = base.total_time_ms / max(accel.total_time_ms, 1e-6)
        stack_rows.extend(
            [
                {
                    "mode": f"Fresh CDT + LU ({res_label})",
                    "layers": len(layers),
                    "vertices_per_layer": v_per_layer,
                    "total_time_ms": round(base.total_time_ms, 1),
                    "fresh_cdts": base.fresh_cdt_count,
                    "morphed_reuses": base.morphed_reuse_count,
                    "mean_pcg_iters": 0.0,
                    "speedup": 1.0,
                    "max_extrema": base.max_extrema,
                },
                {
                    "mode": f"Morphed-Mesh + Lagged-LU PCG ({res_label})",
                    "layers": len(layers),
                    "vertices_per_layer": v_per_layer,
                    "total_time_ms": round(accel.total_time_ms, 1),
                    "fresh_cdts": accel.fresh_cdt_count,
                    "morphed_reuses": accel.morphed_reuse_count,
                    "mean_pcg_iters": round(accel.mean_pcg_iters, 2),
                    "speedup": round(speedup, 2),
                    "max_extrema": accel.max_extrema,
                },
            ]
        )
    _write_csv(
        RESULTS_DIR / "stack_25d_speedup.csv",
        ["mode", "layers", "vertices_per_layer", "total_time_ms", "fresh_cdts", "morphed_reuses", "mean_pcg_iters", "speedup", "max_extrema"],
        stack_rows,
    )
    return am_rows, fin_rows, stack_rows


def run_multihole_atlas_benchmark() -> list[dict]:
    """Benchmark 3: Multi-Hole Monotone-Collar Cone vs Unconstrained vs Voronoi-Screened Atlas."""
    presets = get_presets()
    specs = [
        ("multi_hole_collinear_3", 28.0),
        ("multi_hole_disparate_2", 30.0),
        ("multi_hole_asymmetric_3", 28.0),
    ]
    rows: list[dict] = []
    for name, div in specs:
        p = presets[name]
        dom = sanitize_domain(p["outer"], p["holes"])
        mesh = triangulate_domain(dom, h_max=dom.diag / div)

        uncon = solve_monotone_collar_capacity(mesh, constrained=False)
        con = solve_monotone_collar_capacity(mesh, constrained=True)
        atlas = build_voronoi_screened_atlas(dom)

        q_vals = list(atlas.quantization.counts.values()) if atlas.quantization.counts else []
        seam_str = f"{min(q_vals)}..{max(q_vals)} ({len(q_vals)} arcs)" if q_vals else ""
        uncon_span_pct = round(
            100.0 * float(np.mean(np.asarray(uncon.min_normal_flux_per_hole, dtype=np.float64) > 0.0)), 1
        )
        con_span_pct = round(
            100.0 * float(np.mean(np.asarray(con.min_normal_flux_per_hole, dtype=np.float64) > 0.0)), 1
        )
        rows.append(
            {
                "domain": name,
                "holes": dom.num_holes,
                "mode": "Unconstrained Capacity",
                "min_dn_u": round(float(np.min(uncon.min_normal_flux_per_hole)), 4),
                "flux_imbalance": round(uncon.flux_imbalance_ratio, 3),
                "patch_saddles": dom.num_holes - 1,
                "collar_u_span_pct": uncon_span_pct,
                "bimdf_seams": "",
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
                "collar_u_span_pct": con_span_pct,
                "bimdf_seams": "",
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
                "bimdf_seams": seam_str,
            }
        )

    _write_csv(
        RESULTS_DIR / "multi_hole_atlas.csv",
        ["domain", "holes", "mode", "min_dn_u", "flux_imbalance", "patch_saddles", "collar_u_span_pct", "bimdf_seams"],
        rows,
    )
    return rows


def run_metamaterial_vart_benchmark() -> list[dict]:
    """Benchmark 4: Passive Pullback vs Polar-Frame VAR-T (3x3 clearance + joint angle) across alpha."""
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
                "passive_Ex_pct": round(pas.e_x_recovery_pct, 1),
                "passive_Ey_pct": round(pas.e_y_recovery_pct, 1),
                "passive_nu_xy": round(pas.homogenized["nu_xy"], 3),
                "passive_eta": round(abs(pas.homogenized["eta_xy_x"]), 4),
                "vart_Ex_pct": round(vt.e_x_recovery_pct, 1),
                "vart_spec_Ex_pct": round(vt.e_x_recovery_pct / max(vt.rho_ratio, 1e-6), 1),
                "vart_Ey_pct": round(vt.e_y_recovery_pct, 1),
                "vart_nu_xy": round(vt.homogenized["nu_xy"], 3),
                "vart_eta": round(abs(vt.homogenized["eta_xy_x"]), 4),
                "vart_rho_ratio": round(vt.rho_ratio, 2),
                "vart_min_gap": round(vt.min_gap, 3),
                "vart_min_len": round(vt.min_strut_len, 3),
                "vart_min_angle_deg": round(vt.min_joint_angle_deg, 2),
                "vart_feasible": str(vt.feasible),
            }
        )
    _write_csv(
        RESULTS_DIR / "metamaterial_homogenization.csv",
        [
            "alpha_deg",
            "beltrami_mu",
            "policy_zone",
            "passive_Ex_pct",
            "passive_Ey_pct",
            "passive_nu_xy",
            "passive_eta",
            "vart_Ex_pct",
            "vart_spec_Ex_pct",
            "vart_Ey_pct",
            "vart_nu_xy",
            "vart_eta",
            "vart_rho_ratio",
            "vart_min_gap",
            "vart_min_len",
            "vart_min_angle_deg",
            "vart_feasible",
        ],
        rows,
    )
    return rows


def run_ogrid_benchmark() -> list[dict]:
    """Benchmark 5: Structured CFD/FEM O-Grid Quality & VTK/Gmsh Export."""
    presets = get_presets()
    cases = [
        ("concentric_annulus", 0.12, None, 48, 12),
        ("eccentric_bipolar_annulus", 0.12, None, 48, 12),
        ("airfoil_ogrid", 0.22, 0.05, 56, 12),
    ]
    rows: list[dict] = []
    for name, h_max, h_in, nu, nv in cases:
        p = presets[name]
        dom = sanitize_domain(p["outer"], p["holes"])
        mesh = triangulate_domain(dom, h_max=h_max, h_inner=h_in)
        sol = solve_field(mesh, lam=0.0, compute_conjugate=True)
        from core.jacobian import PullbackMap

        og = generate_ogrid(PullbackMap(sol), n_u=nu, n_v=nv, growth_rate=1.18, cluster_inner=True)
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
    """Benchmark 6: Periodic Annular WFC Zero-Island & Seam-Stitch Reliability (library check)."""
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


def run_brps_graded_lattice_benchmark() -> list[dict]:
    """Benchmark 4b: Full-part BRPS-mapped spatially graded VAR-T lattice using Stage 1-5 PullbackMap & J_Phi."""
    presets = get_presets()
    p_ecc = presets["eccentric_square_annulus"]
    outer_ecc = (np.asarray(p_ecc["outer"], dtype=np.float64) * 15.0).tolist()
    holes_ecc = [(np.asarray(h, dtype=np.float64) * 15.0).tolist() for h in p_ecc["holes"]]

    p_lb = presets["solid_l_bracket"]
    dom_lb = sanitize_domain(p_lb["outer"], ())
    slit_lb = double_cover_slit_polygon(extract_medial_retract(dom_lb, sample_density=160), half_width=0.45)

    specs = [
        ("eccentric_bracket_eikonal", outer_ecc, holes_ecc, 1.0, 1.3, 16, 4),
        ("solid_l_bracket", p_lb["outer"], [slit_lb.tolist()], 0.5, 1.1, 18, 3),
    ]
    rows: list[dict] = []
    for name, outer, holes, lam, hmax, nu, nv in specs:
        res = run_brps(outer, holes, lam=lam, h_max=hmax)
        assert res.pullback is not None
        gl = synthesize_graded_var_t_lattice(res.pullback, nu_cells=nu, nv_cells=nv)
        rows.append(
            {
                "domain": name,
                "cells": len(gl.cell_zones),
                "passive_cells": gl.zone_counts.get("passive_pullback", 0),
                "vart_cells": gl.zone_counts.get("var_t_precompensation", 0),
                "warn_cells": gl.zone_counts.get("BELTRAMI_CLEARANCE_WARNING", 0),
                "min_alpha_deg": round(float(np.min(gl.cell_alpha_deg)), 1),
                "max_mu": round(float(np.max(gl.cell_mu)), 3),
                "passive_mean_Ex_pct": round(gl.passive_mean_ex_pct, 1),
                "vart_mean_Ex_pct": round(gl.vart_mean_ex_pct, 1),
                "passive_min_Ex_pct": round(gl.passive_min_ex_pct, 1),
                "vart_min_Ex_pct": round(gl.vart_min_ex_pct, 1),
                "passive_mean_eta": round(gl.passive_mean_eta, 3),
                "vart_mean_eta": round(gl.vart_mean_eta, 3),
            }
        )
    _write_csv(
        RESULTS_DIR / "brps_graded_lattice.csv",
        [
            "domain",
            "cells",
            "passive_cells",
            "vart_cells",
            "warn_cells",
            "min_alpha_deg",
            "max_mu",
            "passive_mean_Ex_pct",
            "vart_mean_Ex_pct",
            "passive_min_Ex_pct",
            "vart_min_Ex_pct",
            "passive_mean_eta",
            "vart_mean_eta",
        ],
        rows,
    )
    return rows


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    export_presets_json()
    export_benchmark_stls()

    print("Running Benchmark 0: Concentric Annulus O(h^2) Convergence...")
    r_conv = run_convergence_benchmark()
    print("Running Benchmark 1: Cold-Start Solver Ablation...")
    r_abl = run_solver_ablation()
    print("Running Benchmark 1b: Asymptotic Solver Runtime Scaling (up to V ~ 10,000)...")
    r_scale = run_solver_scaling_benchmark()
    print("Running Benchmark 1c: Regime Switching Jump & Pullback Jacobian Positivity...")
    r_hdiag = run_homotopy_diagnostics()
    print("Running Benchmark 2: 4-Geometry AM Kinematics, 10:1 Fin, & 2.5D Stack...")
    r_am, r_fin, r_stack = run_am_and_tapering_benchmarks()
    print("Running Benchmark 3: Shielded Multi-Hole Monotone-Collar & Voronoi-Screened Atlas...")
    r_mh = run_multihole_atlas_benchmark()
    print("Running Benchmark 4: Polar-Frame VAR-T Metamaterial Precompensation...")
    r_meta = run_metamaterial_vart_benchmark()
    print("Running Benchmark 4b: Full-Part BRPS-Mapped Graded VAR-T Lattice...")
    r_glat = run_brps_graded_lattice_benchmark()
    print("Running Benchmark 5: Structured O-Grid Quality...")
    r_og = run_ogrid_benchmark()
    print("Running Benchmark 6: Periodic WFC Connectivity...")
    r_wfc = run_wfc_benchmark()
    print("Running Benchmark 7: External Baselines (Arachne CLI & Gmsh BoundaryLayer + Q1 FEM)...")
    r_slicer = run_external_slicer_baseline()
    r_gmsh = run_external_gmsh_baseline()

    lines = [
        "# BRPS v0.1 Reproducibility Benchmark Summary",
        f"Hardware: `{_cpu_label()}`",
        "",
        "## 0. Concentric Annulus O(h^2) Convergence",
        "| N | Vertices | Faces | h | L2 Error | Linf Error | Order |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_conv:
        lines.append(f"| {r['N']} | {r['vertices']} | {r['faces']} | {r['h']} | {r['l2_error']} | {r['linf_error']} | {r['order']} |")

    lines += [
        "",
        "## 1. Cold-Start Solver Ablation (Median of 3 Cold Runs)",
        "| Domain | V | Method | Time (ms) | Iters | Linf to u_H | Linf to v_E | Width CV | P95/P5 | Extrema |",
        "| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_abl:
        lines.append(
            f"| {r['domain']} | {r['vertices']} | {r['method']} | {r['time_ms']} | {r['iters']} | {r['linf_to_uH']} | {r['linf_to_vE']} | {r['width_cv']} | {r['p95_p5_ratio']}x | {r['interior_extrema']} |"
        )

    lines += [
        "",
        "## 1b. Asymptotic Solver Runtime Scaling (Eccentric Annulus)",
        "| Vertices | Faces | Method | Time (ms) |",
        "| ---: | ---: | --- | ---: |",
    ]
    for r in r_scale:
        lines.append(f"| {r['vertices']} | {r['faces']} | {r['method']} | {r['time_ms']} |")

    lines += [
        "",
        "## 1c. Regime A<->B Switch Jump (Unblended vs C1 Hermite Blended) & Pullback Jacobian Positivity",
        "| Domain | eps | eps*/D | Unblended Jump | Blended Jump | det J > 0 (%) | Min Angle (deg) | Mean Angle (deg) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_hdiag:
        lines.append(
            f"| {r['domain']} | {r['eps_label']} | {r['eps_star_over_D']} | {r['switch_linf_jump']} | {r['blended_linf_jump']} | {r['pos_det_pct']} | {r['min_shear_angle_deg']} | {r['mean_shear_angle_deg']} |"
        )

    lines += [
        "",
        "## 2. AM Kinematics (4 Geometries), 10:1 Fin, & 2.5D Stack",
        "| Geometry | Strategy | Tracks | Layer Time (s) | Saved (%) | Retractions | Travel (mm) | Self-Int. |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_am:
        lines.append(
            f"| {r['geometry']} | {r['strategy']} | {r['tracks']} | {r['layer_time_s']} | {r['time_saved_pct']} | {int(r['retractions'])} | {r['travel_distance_mm']} | {r['self_intersections']} |"
        )

    lines += [
        "",
        "| Tapering Fin Strategy | Transitions | Printable (%) | Void (%) | Width Range (mm) |",
        "| --- | ---: | ---: | ---: | --- |",
    ]
    for r in r_fin:
        lines.append(f"| {r['strategy']} | {r['transitions']} | {r['printable_pct']} | {r['void_area_pct']} | [{r['min_width_mm']}, {r['max_width_mm']}] |")

    lines += [
        "",
        "| 2.5D Stack Mode | Layers | V/Layer | Time (ms) | Fresh CDTs | Mean PCG Iters | Speedup | Max Extrema |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_stack:
        lines.append(f"| {r['mode']} | {r['layers']} | {r['vertices_per_layer']} | {r['total_time_ms']} | {r['fresh_cdts']} | {r['mean_pcg_iters']} | {r['speedup']}x | {r['max_extrema']} |")

    lines += [
        "",
        "## 3. Shielded Multi-Hole Monotone-Collar & Voronoi-Screened Atlas",
        "| Domain | Mode | min d_n u | Flux Imbalance | Patch Saddles | Collar Span (%) |",
        "| --- | --- | ---: | ---: | ---: | ---: |",
    ]
    for r in r_mh:
        lines.append(f"| {r['domain']} | {r['mode']} | {r['min_dn_u']} | {r['flux_imbalance']} | {r['patch_saddles']} | {r['collar_u_span_pct']} |")

    lines += [
        "",
        "## 4. Metamaterial Shear Cliff & Polar-Frame VAR-T (3x3 Clearance + Joint Angle)",
        "| alpha | |mu| | Pas Ex% | Pas Ey% | Pas nu | Pas |eta| | VAR-T Ex% | VAR-T Ey% | VAR-T nu | VAR-T |eta| | rho/rho0 | Gap | Angle | Feas |",
        "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for r in r_meta:
        lines.append(
            f"| {r['alpha_deg']} | {r['beltrami_mu']} | {r['passive_Ex_pct']} | {r['passive_Ey_pct']} | {r['passive_nu_xy']} | {r['passive_eta']} | "
            f"{r['vart_Ex_pct']} | {r['vart_Ey_pct']} | {r['vart_nu_xy']} | {r['vart_eta']} | {r['vart_rho_ratio']} | {r['vart_min_gap']} | {r['vart_min_angle_deg']} | {r['vart_feasible']} |"
        )

    lines += [
        "",
        "## 4b. Full-Part BRPS-Mapped Graded VAR-T Lattice",
        "| Domain | Cells | Passive | VAR-T | Warn | Min Alpha | Max |mu| | Pas Mean Ex% | VAR-T Mean Ex% | Pas Min Ex% | VAR-T Min Ex% | Pas |eta| | VAR-T |eta| |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_glat:
        lines.append(
            f"| {r['domain']} | {r['cells']} | {r['passive_cells']} | {r['vart_cells']} | {r['warn_cells']} | {r['min_alpha_deg']} | {r['max_mu']} | "
            f"{r['passive_mean_Ex_pct']} | {r['vart_mean_Ex_pct']} | {r['passive_min_Ex_pct']} | {r['vart_min_Ex_pct']} | {r['passive_mean_eta']} | {r['vart_mean_eta']} |"
        )

    lines += [
        "",
        "## 5. External Baselines (Gmsh BoundaryLayer + Q1/P1 FEM & Arachne CLI)",
        "| Domain | Tool | Quads | Tris | Min SJ | Mean SJ | Max Skew | FEM Energy |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in r_gmsh:
        lines.append(
            f"| {r['domain']} | {r['tool']} | {r['quads']} | {r['tris']} | {r['min_scaled_jacobian']} | {r['mean_scaled_jacobian']} | {r['max_skewness']} | {r['fem_energy']} |"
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
    print(f"All BRPS v0.1 benchmarks complete. Summary written to {summary_path}")


if __name__ == "__main__":
    main()
