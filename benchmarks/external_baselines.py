"""External incumbent baselines: PrusaSlicer/OrcaSlicer Arachne CLI & Gmsh BoundaryLayer API."""

from __future__ import annotations

import csv
import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

from backends.ogrid import _quad_quality, generate_ogrid, solve_q1_fem_laplace
from backends.spiralizer import export_gcode, generate_spiral_path, simulate_klipper_kinematics
from core.hygiene import PolyDomain, sanitize_domain
from core.mesh import triangulate_domain
from core.pipeline import run_brps
from core.solver import solve_field
from core.jacobian import PullbackMap
from datasets.presets import export_benchmark_stls, get_presets

RESULTS_DIR = Path(__file__).parent / "results"


def parse_gcode_first_layer(gcode_text: str) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Parse nominal 0.20 mm layer extrusion polylines and bead widths from G-code (M82 & M83).

    When a multi-layer PrusaSlicer file uses a thicker first layer or skirt, extracts the first
    nominal interior layer (layer 2) so bead-width and layer-time metrics match 0.20 mm slices.
    """
    polylines: list[np.ndarray] = []
    widths: list[np.ndarray] = []
    cur_poly: list[list[float]] = []
    cur_w: list[float] = []
    x, y, e = 0.0, 0.0, 0.0
    relative_e = "M83" in gcode_text.split(";LAYER_CHANGE", 1)[0]
    layer_z: float | None = None
    in_first_layer = True
    fil_area = math.pi * (1.75 * 0.5) ** 2
    layer_h = 0.2

    re_coord = re.compile(r"([XYZEF])([-+]?\d*\.?\d+)")

    layer_blocks = gcode_text.split(";LAYER_CHANGE")
    if len(layer_blocks) > 2:
        # Use nominal Layer 2 (0.20 mm height, zero skirt) for apples-to-apples comparison
        target_lines = layer_blocks[2].splitlines()
        check_z_stop = False
    else:
        target_lines = gcode_text.splitlines()
        check_z_stop = True

    for raw_line in target_lines:
        if check_z_stop and ";LAYER_CHANGE" in raw_line and len(polylines) > 0:
            break
        line = raw_line.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("M83"):
            relative_e = True
            continue
        if line.startswith("M82"):
            relative_e = False
            continue
        if line.startswith("G92") and "E" in line:
            m = re.search(r"E([-+]?\d*\.?\d+)", line)
            if m:
                e = float(m.group(1))
            continue
        if not (line.startswith("G0 ") or line.startswith("G1 ")):
            continue
        vals = {k: float(v) for k, v in re_coord.findall(line)}
        if check_z_stop and "Z" in vals:
            z = vals["Z"]
            if layer_z is None and z > 0.0:
                layer_z = z
            elif layer_z is not None and z > layer_z + 0.05 and len(polylines) > 0:
                in_first_layer = False
                break

        nx = vals.get("X", x)
        ny = vals.get("Y", y)
        if "E" in vals:
            de = vals["E"] if relative_e else (vals["E"] - e)
            ne = (e + vals["E"]) if relative_e else vals["E"]
        else:
            de = 0.0
            ne = e
        ds = math.hypot(nx - x, ny - y)

        if line.startswith("G1 ") and de > 1e-6 and ds > 1e-5 and in_first_layer:
            w_est = float(np.clip((de * fil_area) / (ds * layer_h), 0.2, 1.2))
            if not cur_poly:
                cur_poly.append([x, y])
                cur_w.append(w_est)
            cur_poly.append([nx, ny])
            cur_w.append(w_est)
        else:
            if len(cur_poly) >= 2:
                polylines.append(np.asarray(cur_poly, dtype=np.float64))
                widths.append(np.asarray(cur_w, dtype=np.float64))
            cur_poly = []
            cur_w = []
        x, y, e = nx, ny, ne

    if len(cur_poly) >= 2:
        polylines.append(np.asarray(cur_poly, dtype=np.float64))
        widths.append(np.asarray(cur_w, dtype=np.float64))
    return polylines, widths


def analyze_raster_coverage(
    domain: PolyDomain,
    polylines: list[np.ndarray],
    widths: list[np.ndarray],
    *,
    grid_res: int = 160,
) -> dict[str, float]:
    """2D rasterized extrusion coverage analyzer returning void_pct and overfill_pct."""
    xmin, ymin, xmax, ymax = domain.bbox
    xs = np.linspace(xmin, xmax, grid_res)
    ys = np.linspace(ymin, ymax, grid_res)
    gx, gy = np.meshgrid(xs, ys)
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    inside = domain.contains(pts)
    n_in = int(np.sum(inside))
    if n_in == 0:
        return {"void_pct": 0.0, "overfill_pct": 0.0, "coverage_pct": 100.0}

    in_pts = pts[inside]
    hit_count = np.zeros(n_in, dtype=np.int32)

    for poly, w_arr in zip(polylines, widths):
        if len(poly) < 2:
            continue
        # Subsample segment midpoints and stamp bead disks
        for i in range(len(poly) - 1):
            a, b = poly[i], poly[i + 1]
            ab = b - a
            ab2 = float(np.dot(ab, ab))
            if ab2 < 1e-12:
                continue
            r_bead = 0.5 * float(0.5 * (w_arr[i] + w_arr[min(i + 1, len(w_arr) - 1)]))
            # Bounding-box prefilter
            bx0, bx1 = min(a[0], b[0]) - r_bead, max(a[0], b[0]) + r_bead
            by0, by1 = min(a[1], b[1]) - r_bead, max(a[1], b[1]) + r_bead
            cand = (in_pts[:, 0] >= bx0) & (in_pts[:, 0] <= bx1) & (in_pts[:, 1] >= by0) & (in_pts[:, 1] <= by1)
            if not np.any(cand):
                continue
            p = in_pts[cand]
            t = np.clip(((p[:, 0] - a[0]) * ab[0] + (p[:, 1] - a[1]) * ab[1]) / ab2, 0.0, 1.0)
            proj_x = a[0] + t * ab[0]
            proj_y = a[1] + t * ab[1]
            d2 = (p[:, 0] - proj_x) ** 2 + (p[:, 1] - proj_y) ** 2
            hit = d2 <= (r_bead * r_bead)
            idx_cand = np.nonzero(cand)[0]
            hit_count[idx_cand[hit]] += 1

    void_pct = 100.0 * float(np.mean(hit_count == 0))
    overfill_pct = 100.0 * float(np.mean(hit_count >= 3))
    return {
        "void_pct": round(void_pct, 2),
        "overfill_pct": round(overfill_pct, 2),
        "coverage_pct": round(100.0 - void_pct, 2),
    }


def run_external_slicer_baseline() -> list[dict[str, Any]]:
    """Compare BRPS G-code against PrusaSlicer/OrcaSlicer Arachne CLI (graceful skip if CLI absent)."""
    slicer_bin = shutil.which("prusa-slicer") or shutil.which("orca-slicer")
    stls_dir = Path(__file__).parent.parent / "datasets" / "stls"
    if not (stls_dir / "annular_bracket.stl").exists():
        export_benchmark_stls(stls_dir)

    presets = get_presets()
    p_ann = presets["annular_bracket"]
    dom_ann = sanitize_domain(p_ann["outer"], p_ann["holes"])

    # BRPS sealed single-stroke Eikonal spiral on annular_bracket (R_in=10mm, R_out=25mm), matched 36 tracks
    res_brps = run_brps(p_ann["outer"], p_ann["holes"], lam=1.0, h_max=2.5)
    assert res_brps.pullback is not None
    n_t = 36
    spiral = generate_spiral_path(
        res_brps.pullback,
        n_tracks=n_t,
        samples_per_turn=96,
        v_start=0.5 / n_t,
        v_end=1.0 - 0.5 / n_t,
        d_nom=0.42,
        d_max=0.65,
        seal_boundaries=True,
    )
    kin_brps = simulate_klipper_kinematics([spiral.points])
    cov_brps = analyze_raster_coverage(dom_ann, [spiral.points], [spiral.widths], grid_res=140)

    rows: list[dict[str, Any]] = [
        {
            "model": "annular_bracket",
            "tool": "BRPS Spiral",
            "status": "OK",
            "layer_time_s": round(kin_brps["layer_time_s"], 3),
            "retractions": int(kin_brps["retractions"]),
            "travel_mm": round(kin_brps["travel_distance_mm"], 2),
            "void_pct": cov_brps["void_pct"],
            "overfill_pct": cov_brps["overfill_pct"],
        }
    ]

    cached_gcode = Path(__file__).parent.parent / "datasets" / "baselines" / "annular_bracket_arachne.gcode"

    def _eval_arachne_gcode(gcode_text: str, tool_label: str, status_label: str) -> dict[str, Any]:
        polys, ws = parse_gcode_first_layer(gcode_text)
        if polys:
            all_p = np.vstack(polys)
            p_center = 0.5 * (np.min(all_p, axis=0) + np.max(all_p, axis=0))
            d_center = np.array(
                [0.5 * (dom_ann.bbox[0] + dom_ann.bbox[2]), 0.5 * (dom_ann.bbox[1] + dom_ann.bbox[3])]
            )
            shift = d_center - p_center
            if float(np.linalg.norm(shift)) > 1.0:
                polys = [p + shift for p in polys]
        kin_ar = simulate_klipper_kinematics(polys)
        cov_ar = analyze_raster_coverage(dom_ann, polys, ws, grid_res=140)
        return {
            "model": "annular_bracket",
            "tool": tool_label,
            "status": status_label,
            "layer_time_s": round(kin_ar["layer_time_s"], 3),
            "retractions": int(kin_ar["retractions"]),
            "travel_mm": round(kin_ar["travel_distance_mm"], 2),
            "void_pct": cov_ar["void_pct"],
            "overfill_pct": cov_ar["overfill_pct"],
        }

    if slicer_bin is None:
        if cached_gcode.exists():
            print(f"[external_baselines] Parsing verified Ubuntu 24.04 PrusaSlicer Arachne G-code: {cached_gcode.name}")
            rows.append(
                _eval_arachne_gcode(
                    cached_gcode.read_text(errors="ignore"),
                    "PrusaSlicer 2.7.2 Arachne",
                    "OK_VERIFIED_GCODE",
                )
            )
        else:
            print("[external_baselines] prusa-slicer / orca-slicer not found on PATH; logging graceful skip.")
            rows.append(
                {
                    "model": "annular_bracket",
                    "tool": "PrusaSlicer Arachne CLI",
                    "status": "SKIPPED_CLI_ABSENT",
                    "layer_time_s": "",
                    "retractions": "",
                    "travel_mm": "",
                    "void_pct": "",
                    "overfill_pct": "",
                }
            )
    else:
        with tempfile.TemporaryDirectory() as td:
            out_gcode = Path(td) / "arachne.gcode"
            cmd = [
                slicer_bin,
                "--export-gcode",
                "--center=0,0",
                "--perimeter-generator=arachne",
                "--perimeters=40",
                "--fill-density=0%",
                "--layer-height=0.2",
                "--nozzle-diameter=0.4",
                f"--output={out_gcode}",
                str(stls_dir / "annular_bracket.stl"),
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
            if proc.returncode == 0 and out_gcode.exists():
                rows.append(
                    _eval_arachne_gcode(
                        out_gcode.read_text(errors="ignore"),
                        f"{Path(slicer_bin).name} Arachne CLI",
                        "OK",
                    )
                )
            else:
                rows.append(
                    {
                        "model": "annular_bracket",
                        "tool": f"{Path(slicer_bin).name} Arachne CLI",
                        "status": f"CLI_ERR_{proc.returncode}",
                        "layer_time_s": "",
                        "retractions": "",
                        "travel_mm": "",
                        "void_pct": "",
                        "overfill_pct": "",
                    }
                )

    out_csv = RESULTS_DIR / "external_slicer_baseline.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["model", "tool", "status", "layer_time_s", "retractions", "travel_mm", "void_pct", "overfill_pct"],
        )
        w.writeheader()
        w.writerows(rows)
    return rows


def _gmsh_boundary_layer_quality(outer: list[list[float]], holes: list[list[list[float]]]) -> dict[str, Any]:
    """Build a Gmsh BoundaryLayer quad+tri mesh, evaluate quality metrics, and solve Q1/P1 FEM Laplace."""
    import gmsh

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    try:
        gmsh.model.add("bl_bench")

        def _add_loop(pts: list[list[float]], lc: float) -> tuple[int, list[int]]:
            p_tags = [gmsh.model.geo.addPoint(p[0], p[1], 0.0, lc) for p in pts]
            l_tags = [gmsh.model.geo.addLine(p_tags[i], p_tags[(i + 1) % len(p_tags)]) for i in range(len(p_tags))]
            cl = gmsh.model.geo.addCurveLoop(l_tags)
            return cl, l_tags

        cl_out, outer_curves = _add_loop(outer, lc=0.35)
        hole_cls = []
        hole_curves = []
        for h in holes:
            cl_h, l_h = _add_loop(h, lc=0.08)
            hole_cls.append(cl_h)
            hole_curves.extend(l_h)

        gmsh.model.geo.addPlaneSurface([cl_out] + hole_cls)
        gmsh.model.geo.synchronize()

        f_bl = gmsh.model.mesh.field.add("BoundaryLayer")
        gmsh.model.mesh.field.setNumbers(f_bl, "CurvesList", hole_curves)
        gmsh.model.mesh.field.setNumber(f_bl, "Size", 0.015)
        gmsh.model.mesh.field.setNumber(f_bl, "Ratio", 1.18)
        gmsh.model.mesh.field.setNumber(f_bl, "Thickness", 0.25)
        gmsh.model.mesh.field.setNumber(f_bl, "Quads", 1)
        gmsh.model.mesh.field.setAsBoundaryLayer(f_bl)

        gmsh.model.mesh.generate(2)

        node_tags, coords, _ = gmsh.model.mesh.getNodes()
        tag_to_idx = {int(t): idx for idx, t in enumerate(node_tags)}
        nodes = np.asarray(coords, dtype=np.float64).reshape(-1, 3)[:, :2]

        el_types, _, el_node_tags = gmsh.model.mesh.getElements(2)
        quads_list = []
        tris_list = []
        for et, ntags in zip(el_types, el_node_tags):
            if int(et) == 3:  # 4-node quad
                arr = np.asarray(ntags, dtype=np.int64).reshape(-1, 4)
                for row in arr:
                    q = [tag_to_idx[int(t)] for t in row]
                    p0, p1, p2 = nodes[q[0]], nodes[q[1]], nodes[q[2]]
                    if (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]) < 0:
                        q = [q[0], q[3], q[2], q[1]]
                    quads_list.append(q)
            elif int(et) == 2:  # 3-node triangle
                arr = np.asarray(ntags, dtype=np.int64).reshape(-1, 3)
                for row in arr:
                    tris_list.append([tag_to_idx[int(t)] for t in row])

        quads = np.asarray(quads_list, dtype=np.int64) if quads_list else np.zeros((0, 4), dtype=np.int64)
        tris = np.asarray(tris_list, dtype=np.int64) if tris_list else np.zeros((0, 3), dtype=np.int64)
        if len(quads) == 0:
            return {"status": "NO_QUADS", "quads": 0, "tris": int(len(tris)), "min_sj": 0.0, "mean_sj": 0.0, "max_skew": 1.0, "fem_energy": ""}
        sj, skew = _quad_quality(nodes, quads)

        # Solve matching mixed Q1/P1 Laplace FEM using exact curve node tags
        outer_mask = np.zeros(len(nodes), dtype=bool)
        inner_mask = np.zeros(len(nodes), dtype=bool)
        for cid in outer_curves:
            nt, _, _ = gmsh.model.mesh.getNodes(1, cid, includeBoundary=True)
            for t in nt:
                outer_mask[tag_to_idx[int(t)]] = True
        for cid in hole_curves:
            nt, _, _ = gmsh.model.mesh.getNodes(1, cid, includeBoundary=True)
            for t in nt:
                inner_mask[tag_to_idx[int(t)]] = True
        _, energy = solve_q1_fem_laplace(nodes, quads, outer_mask, inner_mask, triangles=tris)

        return {
            "status": "OK",
            "quads": int(len(quads)),
            "tris": int(len(tris)),
            "min_sj": round(float(np.min(sj)), 4),
            "mean_sj": round(float(np.mean(sj)), 4),
            "max_skew": round(float(np.max(skew)), 4),
            "fem_energy": round(float(energy), 4),
        }
    finally:
        gmsh.finalize()


def run_external_gmsh_baseline() -> list[dict[str, Any]]:
    """Benchmark BRPS O-Grid vs Gmsh BoundaryLayer on Concentric Annulus, NACA 0012 & 3-Cylinder Tube Bank."""
    presets = get_presets()
    p_ca = presets["concentric_annulus"]
    p_af = presets["airfoil_ogrid"]
    p_tb = presets["multi_hole_collinear_3"]

    rows: list[dict[str, Any]] = []

    def _ogrid_energy(og, n_u: int, n_v: int) -> float:
        om = np.zeros(len(og.nodes), dtype=bool)
        im = np.zeros(len(og.nodes), dtype=bool)
        for i in range(n_u):
            om[i * (n_v + 1)] = True
            im[i * (n_v + 1) + n_v] = True
        _, e = solve_q1_fem_laplace(og.nodes, og.quads, om, im)
        return float(e)

    # 1. Concentric Annulus (exact analytical Dirichlet energy = 2*pi/ln(1/0.3) = 5.2187)
    dom_ca = sanitize_domain(p_ca["outer"], p_ca["holes"])
    m_ca = triangulate_domain(dom_ca, h_max=0.08)
    sol_ca = solve_field(m_ca, lam=0.0, compute_conjugate=True)
    og_ca = generate_ogrid(PullbackMap(sol_ca), n_u=48, n_v=12, growth_rate=1.18, cluster_inner=True)
    e_ca = _ogrid_energy(og_ca, 48, 12)
    rows.append(
        {
            "domain": "concentric_annulus",
            "tool": "BRPS O-Grid",
            "status": "OK",
            "quads": len(og_ca.quads),
            "tris": 0,
            "min_scaled_jacobian": round(float(np.min(og_ca.scaled_jacobians)), 4),
            "mean_scaled_jacobian": round(float(np.mean(og_ca.scaled_jacobians)), 4),
            "max_skewness": round(float(np.max(og_ca.skewness)), 4),
            "wall_ortho_err_deg": round(og_ca.wall_orthogonality_err_deg, 2),
            "fem_energy": round(e_ca, 4),
        }
    )

    # 2. NACA 0012 Airfoil: BRPS O-Grid (resolved inner h_inner=0.05) vs Gmsh BoundaryLayer
    dom_af = sanitize_domain(p_af["outer"], p_af["holes"])
    m_af = triangulate_domain(dom_af, h_max=0.22, h_inner=0.05)
    sol_af = solve_field(m_af, lam=0.0, compute_conjugate=True)
    og_af = generate_ogrid(PullbackMap(sol_af), n_u=56, n_v=12, growth_rate=1.18, cluster_inner=True)
    e_af = _ogrid_energy(og_af, 56, 12)
    rows.append(
        {
            "domain": "naca0012_airfoil",
            "tool": "BRPS O-Grid",
            "status": "OK",
            "quads": len(og_af.quads),
            "tris": 0,
            "min_scaled_jacobian": round(float(np.min(og_af.scaled_jacobians)), 4),
            "mean_scaled_jacobian": round(float(np.mean(og_af.scaled_jacobians)), 4),
            "max_skewness": round(float(np.max(og_af.skewness)), 4),
            "wall_ortho_err_deg": round(og_af.wall_orthogonality_err_deg, 2),
            "fem_energy": round(e_af, 4),
        }
    )

    try:
        gm_ca = _gmsh_boundary_layer_quality(p_ca["outer"], p_ca["holes"])
        rows.append(
            {
                "domain": "concentric_annulus",
                "tool": "Gmsh BoundaryLayer",
                "status": gm_ca["status"],
                "quads": gm_ca["quads"],
                "tris": gm_ca["tris"],
                "min_scaled_jacobian": gm_ca["min_sj"],
                "mean_scaled_jacobian": gm_ca["mean_sj"],
                "max_skewness": gm_ca["max_skew"],
                "wall_ortho_err_deg": "",
                "fem_energy": gm_ca["fem_energy"],
            }
        )
        gm_af = _gmsh_boundary_layer_quality(p_af["outer"], p_af["holes"])
        rows.append(
            {
                "domain": "naca0012_airfoil",
                "tool": "Gmsh BoundaryLayer",
                "status": gm_af["status"],
                "quads": gm_af["quads"],
                "tris": gm_af["tris"],
                "min_scaled_jacobian": gm_af["min_sj"],
                "mean_scaled_jacobian": gm_af["mean_sj"],
                "max_skewness": gm_af["max_skew"],
                "wall_ortho_err_deg": "",
                "fem_energy": gm_af["fem_energy"],
            }
        )
        gm_tb = _gmsh_boundary_layer_quality(p_tb["outer"], p_tb["holes"])
        rows.append(
            {
                "domain": "tube_bank_3cyl",
                "tool": "Gmsh BoundaryLayer",
                "status": gm_tb["status"],
                "quads": gm_tb["quads"],
                "tris": gm_tb["tris"],
                "min_scaled_jacobian": gm_tb["min_sj"],
                "mean_scaled_jacobian": gm_tb["mean_sj"],
                "max_skewness": gm_tb["max_skew"],
                "wall_ortho_err_deg": "",
                "fem_energy": gm_tb["fem_energy"],
            }
        )
    except Exception as exc:
        print(f"[external_baselines] Gmsh BoundaryLayer skipped/error: {exc}")

    # 3. Tube Bank 3-cylinder: BRPS Voronoi-Screened Patch O-Grids
    from core.retract import build_voronoi_screened_atlas

    dom_tb = sanitize_domain(p_tb["outer"], p_tb["holes"])
    atlas = build_voronoi_screened_atlas(dom_tb)
    all_sj = []
    all_sk = []
    ortho_errs = []
    tot_quads = 0
    for patch in atlas.patches:
        sol_p = solve_field(patch.mesh, lam=0.0, compute_conjugate=True)
        og_p = generate_ogrid(PullbackMap(sol_p), n_u=32, n_v=8, growth_rate=1.18, cluster_inner=True)
        all_sj.append(og_p.scaled_jacobians)
        all_sk.append(og_p.skewness)
        ortho_errs.append(og_p.wall_orthogonality_err_deg)
        tot_quads += len(og_p.quads)
    sj_cat = np.concatenate(all_sj)
    sk_cat = np.concatenate(all_sk)
    rows.append(
        {
            "domain": "tube_bank_3cyl",
            "tool": "BRPS Voronoi-Atlas O-Grid",
            "status": "OK",
            "quads": tot_quads,
            "tris": 0,
            "min_scaled_jacobian": round(float(np.min(sj_cat)), 4),
            "mean_scaled_jacobian": round(float(np.mean(sj_cat)), 4),
            "max_skewness": round(float(np.max(sk_cat)), 4),
            "wall_ortho_err_deg": round(float(np.mean(ortho_errs)), 2),
            "fem_energy": "",
        }
    )

    out_csv = RESULTS_DIR / "external_gmsh_baseline.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "domain",
                "tool",
                "status",
                "quads",
                "tris",
                "min_scaled_jacobian",
                "mean_scaled_jacobian",
                "max_skewness",
                "wall_ortho_err_deg",
                "fem_energy",
            ],
        )
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__ == "__main__":
    print("Running external slicer baseline...")
    print(run_external_slicer_baseline())
    print("Running external Gmsh baseline...")
    print(run_external_gmsh_baseline())
