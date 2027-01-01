"""Standardized 2D & 2.5D benchmark geometry presets and binary STL exporter for BRPS v1.1."""

from __future__ import annotations

import json
import math
import struct
from pathlib import Path
from typing import Any

import numpy as np


def _circle(cx: float, cy: float, r: float, n: int = 64, ccw: bool = True) -> list[list[float]]:
    angles = np.linspace(0.0, 2.0 * math.pi, n, endpoint=False)
    if not ccw:
        angles = -angles
    return [[float(cx + r * math.cos(a)), float(cy + r * math.sin(a))] for a in angles]


def _rect(x0: float, y0: float, x1: float, y1: float, ccw: bool = True) -> list[list[float]]:
    pts = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
    return pts if ccw else list(reversed(pts))


def _naca0012(n_half: int = 40, chord: float = 1.0, cx: float = 0.0, cy: float = 0.0) -> list[list[float]]:
    """Generate a closed CW NACA 0012 airfoil hole centered near (cx, cy)."""
    beta = np.linspace(0.0, math.pi, n_half)
    x = 0.5 * (1.0 - np.cos(beta)) * chord
    t = 0.12
    yt = 5.0 * t * chord * (
        0.2969 * np.sqrt(np.maximum(x / chord, 0.0))
        - 0.1260 * (x / chord)
        - 0.3516 * (x / chord) ** 2
        + 0.2843 * (x / chord) ** 3
        - 0.1036 * (x / chord) ** 4
    )
    upper = [[float(cx + xi - 0.5 * chord), float(cy + yi)] for xi, yi in zip(x, yt)]
    lower = [[float(cx + xi - 0.5 * chord), float(cy - yi)] for xi, yi in zip(x[-2:0:-1], yt[-2:0:-1])]
    return upper + lower


def _dumbbell_alcove_outer(
    r_chamber: float = 0.85,
    r_neck: float = 0.22,
    r_bulb: float = 0.28,
    x_bulb: float = 1.25,
) -> list[list[float]]:
    """Construct CCW outer contour of a main chamber joined via a narrow neck to a wider circular bulb."""
    # Main chamber centered at (0, 0) with radius r_chamber
    # Neck runs horizontally along y in [-r_neck, +r_neck] from chamber right wall to bulb left wall
    # Bulb centered at (x_bulb, 0) with radius r_bulb (> r_neck)
    th_ch = math.asin(r_neck / r_chamber)
    th_bu = math.asin(r_neck / r_bulb)

    # 1. Main chamber arc from +th_ch CCW around to 2*pi - th_ch
    ang_ch = np.linspace(th_ch, 2.0 * math.pi - th_ch, 72)
    pts_ch = [[float(r_chamber * math.cos(a)), float(r_chamber * math.sin(a))] for a in ang_ch]

    # 2. Bottom neck edge to bulb bottom junction (x_bulb - sqrt(r_bulb^2 - r_neck^2), -r_neck)
    # 3. Bulb arc from -(pi - th_bu) CCW around right side to +(pi - th_bu)
    ang_bu = np.linspace(-math.pi + th_bu, math.pi - th_bu, 48)
    pts_bu = [[float(x_bulb + r_bulb * math.cos(a)), float(r_bulb * math.sin(a))] for a in ang_bu]

    return pts_ch + pts_bu


def _lofted_stack_20l() -> list[dict[str, Any]]:
    """Procedural 20-layer 2.5D organic slice stack with 1.5% continuous per-layer boundary deformation."""
    layers = []
    n_out = 64
    n_in = 40
    ang_o = np.linspace(0.0, 2.0 * math.pi, n_out, endpoint=False)
    ang_i = -np.linspace(0.0, 2.0 * math.pi, n_in, endpoint=False)
    for k in range(20):
        # Continuous 1.5% per-layer radial & phase evolution
        s = 1.0 + 0.015 * k
        phase = 0.06 * k
        r_out = 10.0 * s * (1.0 + 0.08 * np.cos(3.0 * ang_o + phase) + 0.04 * np.sin(2.0 * ang_o - phase))
        r_in = 3.2 * (1.0 + 0.015 * k * 0.6) * (1.0 + 0.05 * np.cos(2.0 * ang_i + phase))
        cx = 0.12 * k
        cy = 0.06 * math.sin(0.25 * k)
        outer = [[float(r * math.cos(a)), float(r * math.sin(a))] for r, a in zip(r_out, ang_o)]
        hole = [[float(cx + r * math.cos(a)), float(cy + r * math.sin(a))] for r, a in zip(r_in, ang_i)]
        layers.append({"z": round(0.2 * (k + 1), 3), "outer": outer, "holes": [hole]})
    return layers


def get_presets() -> dict[str, dict[str, Any]]:
    """Return dictionary of standardized 2D & 2.5D benchmark domains (v1.0 + v1.1)."""
    presets: dict[str, dict[str, Any]] = {}

    # --- v1.0 Presets (preserved verbatim) ---
    presets["concentric_annulus"] = {
        "description": "Concentric circular annulus R1=0.3, R2=1.0",
        "outer": _circle(0.0, 0.0, 1.0, n=96, ccw=True),
        "holes": [_circle(0.0, 0.0, 0.3, n=64, ccw=False)],
        "meta": {"R1": 0.3, "R2": 1.0},
    }

    presets["eccentric_bipolar_annulus"] = {
        "description": "Eccentric circular annulus: outer R=1 at (0,0), inner r=0.3 at (0.35, 0)",
        "outer": _circle(0.0, 0.0, 1.0, n=96, ccw=True),
        "holes": [_circle(0.35, 0.0, 0.3, n=64, ccw=False)],
        "meta": {"R_out": 1.0, "R_in": 0.3, "offset": 0.35},
    }

    presets["eccentric_square_annulus"] = {
        "description": "Square [-1,1]^2 minus off-center circular hole at (0.35, 0.25), r=0.30",
        "outer": _rect(-1.0, -1.0, 1.0, 1.0, ccw=True),
        "holes": [_circle(0.35, 0.25, 0.30, n=64, ccw=False)],
    }

    presets["u_shape"] = {
        "description": "Non-convex U-shaped polygon retracting onto a 1D medial spine",
        "outer": [
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
            [0.4, 1.0],
            [0.4, -0.3],
            [-0.4, -0.3],
            [-0.4, 1.0],
            [-1.0, 1.0],
        ],
        "holes": [],
    }

    presets["l_shape"] = {
        "description": "L-shaped polygon with 270-deg reflex corner at origin",
        "outer": [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
            [0.0, -1.0],
        ],
        "holes": [],
    }

    presets["two_hole_symmetric"] = {
        "description": "Square [-1,1]^2 with 2 symmetric holes (expected sum m = 1)",
        "outer": _rect(-1.0, -1.0, 1.0, 1.0, ccw=True),
        "holes": [
            _circle(-0.42, 0.0, 0.22, n=48, ccw=False),
            _circle(0.42, 0.0, 0.22, n=48, ccw=False),
        ],
    }

    presets["three_hole_triangle"] = {
        "description": "Square [-1,1]^2 with 3 holes in a triangle (expected sum m = 2)",
        "outer": _rect(-1.0, -1.0, 1.0, 1.0, ccw=True),
        "holes": [
            _circle(-0.42, -0.30, 0.20, n=48, ccw=False),
            _circle(0.42, -0.30, 0.20, n=48, ccw=False),
            _circle(0.0, 0.42, 0.20, n=48, ccw=False),
        ],
    }

    presets["three_hole_collinear"] = {
        "description": "Rectangle with 3 collinear holes (expected sum m = 2)",
        "outer": _rect(-1.2, -0.8, 1.2, 0.8, ccw=True),
        "holes": [
            _circle(-0.65, 0.0, 0.18, n=48, ccw=False),
            _circle(0.0, 0.0, 0.18, n=48, ccw=False),
            _circle(0.65, 0.0, 0.18, n=48, ccw=False),
        ],
    }

    presets["five_hole_plate"] = {
        "description": "Square plate with 5 bolt holes (expected sum m = 4)",
        "outer": _rect(-1.2, -1.2, 1.2, 1.2, ccw=True),
        "holes": [
            _circle(-0.55, -0.55, 0.16, n=36, ccw=False),
            _circle(0.55, -0.55, 0.16, n=36, ccw=False),
            _circle(0.55, 0.55, 0.16, n=36, ccw=False),
            _circle(-0.55, 0.55, 0.16, n=36, ccw=False),
            _circle(0.0, 0.0, 0.16, n=36, ccw=False),
        ],
    }

    presets["airfoil_ogrid"] = {
        "description": "NACA 0012 airfoil inside circular farfield R=2.5 for O-grid inflation",
        "outer": _circle(0.0, 0.0, 2.5, n=96, ccw=True),
        "holes": [_naca0012(n_half=40, chord=1.2)],
    }

    angles_out = np.linspace(-math.pi * 0.4, math.pi * 0.4, 32)
    angles_in = np.linspace(math.pi * 0.4, -math.pi * 0.4, 32)
    r_out, r_in = 1.5, 0.9
    c_beam = (
        [[float(r_out * math.cos(a)), float(r_out * math.sin(a))] for a in angles_out]
        + [[float(r_in * math.cos(a)), float(r_in * math.sin(a))] for a in angles_in]
    )
    presets["curved_c_beam"] = {
        "description": "Curved C-beam for conformal vs trimmed lattice bending comparison",
        "outer": c_beam,
        "holes": [],
    }

    presets["annular_bracket"] = {
        "description": "Circular annulus R_in=10mm, R_out=25mm (Monograph Exp 4 Klipper benchmark)",
        "outer": _circle(0.0, 0.0, 25.0, n=96, ccw=True),
        "holes": [_circle(0.0, 0.0, 10.0, n=64, ccw=False)],
        "meta": {"R_in": 10.0, "R_out": 25.0, "units": "mm"},
    }

    # --- v0.1 Shielded Multi-Hole & Benchmark Presets ---
    presets["dumbbell_alcove"] = {
        "description": "Main chamber with hole Gamma_1 connected via neck (r=0.22) to wider bulb (r=0.28) bounded by Gamma_0",
        "outer": _dumbbell_alcove_outer(r_chamber=0.85, r_neck=0.22, r_bulb=0.28, x_bulb=1.25),
        "holes": [_circle(-0.15, 0.0, 0.25, n=48, ccw=False)],
        "meta": {"r_chamber": 0.85, "r_neck": 0.22, "r_bulb": 0.28, "x_bulb": 1.25},
    }

    presets["tapering_fin_10to1"] = {
        "description": "Linearly tapering fin narrowing from W0=8.0 mm to W1=0.8 mm over L=30.0 mm",
        "outer": [
            [0.0, -4.0],
            [30.0, -0.4],
            [30.0, 0.4],
            [0.0, 4.0],
        ],
        "holes": [],
        "meta": {"W0": 8.0, "W1": 0.8, "L": 30.0, "units": "mm"},
    }

    presets["multi_hole_collinear_3"] = {
        "description": "Rectangular plate containing 3 collinear circular holes (Monotone-Collar Cone test)",
        "outer": _rect(-1.2, -0.8, 1.2, 0.8, ccw=True),
        "holes": [
            _circle(-0.65, 0.0, 0.18, n=48, ccw=False),
            _circle(0.0, 0.0, 0.18, n=48, ccw=False),
            _circle(0.65, 0.0, 0.18, n=48, ccw=False),
        ],
        "meta": {"h": 3},
    }

    presets["multi_hole_disparate_2"] = {
        "description": "Shielded domain with 2 holes of disparate radii (r1=0.30, r2=0.08)",
        "outer": _rect(-1.2, -0.75, 1.2, 0.75, ccw=True),
        "holes": [
            _circle(-0.28, 0.0, 0.30, n=56, ccw=False),
            _circle(0.24, 0.0, 0.08, n=36, ccw=False),
        ],
        "meta": {"h": 2, "radii": [0.30, 0.08]},
    }

    presets["multi_hole_asymmetric_3"] = {
        "description": "Shielded domain with 3 asymmetric collinear holes (r=0.25, 0.13, 0.09)",
        "outer": _rect(-1.2, -0.8, 1.2, 0.8, ccw=True),
        "holes": [
            _circle(-0.60, 0.0, 0.25, n=52, ccw=False),
            _circle(0.0, 0.0, 0.13, n=40, ccw=False),
            _circle(0.52, 0.0, 0.09, n=36, ccw=False),
        ],
        "meta": {"h": 3, "radii": [0.25, 0.13, 0.09]},
    }

    # Solid (h=0) rounded stadium bar (34 x 16 mm) for Stage 2 Q-MAT medial retraction & double-cover spiral
    stadium_pts = []
    _L, _R = 18.0, 8.0
    for _k in range(24):
        _th = -math.pi / 2.0 + math.pi * _k / 23.0
        stadium_pts.append([round(_L / 2.0 + _R * math.cos(_th), 6), round(_R * math.sin(_th), 6)])
    for _k in range(24):
        _th = math.pi / 2.0 + math.pi * _k / 23.0
        stadium_pts.append([round(-_L / 2.0 + _R * math.cos(_th), 6), round(_R * math.sin(_th), 6)])
    presets["solid_stadium"] = {
        "description": "Solid (h=0) 34x16 mm rounded bar retracted to its 1D Q-MAT medial spine + Euler-tour double cover",
        "outer": stadium_pts,
        "holes": [],
        "meta": {"h": 0, "L": 18.0, "R": 8.0, "units": "mm"},
    }

    # Non-convex solid (h=0) filleted L-bracket (30x30 mm, 12 mm arm width, 2 mm fillets) for Q-MAT pruning + double cover
    _l_raw = np.array([[0.0, 0.0], [30.0, 0.0], [30.0, 12.0], [12.0, 12.0], [12.0, 30.0], [0.0, 30.0]])
    _l_pts: list[list[float]] = []
    _r_fil = 2.0
    for _i in range(len(_l_raw)):
        _p_prev = _l_raw[(_i - 1) % len(_l_raw)]
        _p = _l_raw[_i]
        _p_next = _l_raw[(_i + 1) % len(_l_raw)]
        _v1 = (_p_prev - _p) / float(np.linalg.norm(_p_prev - _p))
        _v2 = (_p_next - _p) / float(np.linalg.norm(_p_next - _p))
        _p1 = _p + _r_fil * _v1
        _p2 = _p + _r_fil * _v2
        for _t in np.linspace(0.0, 1.0, 5):
            _pt = (1.0 - _t) ** 2 * _p1 + 2.0 * (1.0 - _t) * _t * _p + _t**2 * _p2
            _l_pts.append([round(float(_pt[0]), 6), round(float(_pt[1]), 6)])
    presets["solid_l_bracket"] = {
        "description": "Non-convex solid (h=0) 30x30 mm filleted L-bracket for Q-MAT corner-spur pruning + double-cover spiral",
        "outer": _l_pts,
        "holes": [],
        "meta": {"h": 0, "size": 30.0, "arm": 12.0, "fillet": 2.0, "units": "mm"},
    }

    presets["lofted_stack_20L"] = {
        "description": "Procedural 20-layer 2.5D organic slice stack with 1.5% per-layer boundary deformation",
        "layers": _lofted_stack_20l(),
        "meta": {"n_layers": 20, "deformation_pct": 1.5, "units": "mm"},
    }

    return presets


def _write_binary_stl(path: Path, triangles: np.ndarray, header_text: str = "BRPS v1.1 STL") -> Path:
    """Write an (M, 3, 3) array of 3D triangles to a binary STL file with computed outward normals."""
    path.parent.mkdir(parents=True, exist_ok=True)
    header = header_text.encode("ascii", errors="ignore")[:80].ljust(80, b"\x00")
    n_tri = len(triangles)
    with path.open("wb") as f:
        f.write(header)
        f.write(struct.pack("<I", n_tri))
        for tri in triangles:
            v0, v1, v2 = tri[0], tri[1], tri[2]
            n = np.cross(v1 - v0, v2 - v0)
            norm = float(np.linalg.norm(n))
            if norm > 1e-18:
                n = n / norm
            else:
                n = np.array([0.0, 0.0, 1.0])
            f.write(
                struct.pack(
                    "<12fH",
                    float(n[0]),
                    float(n[1]),
                    float(n[2]),
                    float(v0[0]),
                    float(v0[1]),
                    float(v0[2]),
                    float(v1[0]),
                    float(v1[1]),
                    float(v1[2]),
                    float(v2[0]),
                    float(v2[1]),
                    float(v2[2]),
                    0,
                )
            )
    return path


def extrude_domain_to_stl(
    outer: list[list[float]],
    holes: list[list[list[float]]],
    out_path: Path,
    *,
    height_mm: float = 2.0,
    scale_xy: float = 1.0,
    h_max: float | None = None,
) -> Path:
    """Extrude a 2D polygon (with optional holes) into a watertight manifold binary STL."""
    from core.hygiene import sanitize_domain
    from core.mesh import triangulate_domain

    o_scaled = (np.asarray(outer, dtype=np.float64) * scale_xy).tolist()
    h_scaled = [(np.asarray(h, dtype=np.float64) * scale_xy).tolist() for h in holes]
    dom = sanitize_domain(o_scaled, h_scaled)
    mesh = triangulate_domain(dom, h_max=h_max or (dom.diag / 18.0))

    verts = mesh.vertices
    faces = mesh.faces  # CCW in XY
    tris: list[np.ndarray] = []

    # Top cap at z = height_mm (CCW -> +z normal)
    for f in faces:
        p0, p1, p2 = verts[f[0]], verts[f[1]], verts[f[2]]
        tris.append(np.array([[p0[0], p0[1], height_mm], [p1[0], p1[1], height_mm], [p2[0], p2[1], height_mm]]))

    # Bottom cap at z = 0.0 (CW -> -z normal)
    for f in faces:
        p0, p1, p2 = verts[f[0]], verts[f[1]], verts[f[2]]
        tris.append(np.array([[p0[0], p0[1], 0.0], [p2[0], p2[1], 0.0], [p1[0], p1[1], 0.0]]))

    # Collect directed boundary half-edges from CCW faces:
    # A directed edge (a -> b) appearing in a CCW face whose reverse (b -> a) does NOT appear
    # is an exact boundary edge oriented CCW on outer loops and CW on holes -> outward wall normal!
    directed_edges: set[tuple[int, int]] = set()
    for f in faces:
        a, b, c = int(f[0]), int(f[1]), int(f[2])
        directed_edges.add((a, b))
        directed_edges.add((b, c))
        directed_edges.add((c, a))

    for a, b in directed_edges:
        if (b, a) in directed_edges:
            continue
        pa, pb = verts[a], verts[b]
        a0 = np.array([pa[0], pa[1], 0.0])
        b0 = np.array([pb[0], pb[1], 0.0])
        b1 = np.array([pb[0], pb[1], height_mm])
        a1 = np.array([pa[0], pa[1], height_mm])
        tris.append(np.array([a0, b0, b1]))
        tris.append(np.array([a0, b1, a1]))

    return _write_binary_stl(out_path, np.asarray(tris, dtype=np.float64), header_text=f"BRPS v0.1 {out_path.name}")


def export_benchmark_stls(stls_dir: Path | str | None = None) -> list[Path]:
    """Export 2.0 mm tall binary STL extrusions for external slicer baselines."""
    out_dir = Path(stls_dir) if stls_dir is not None else Path(__file__).parent / "stls"
    out_dir.mkdir(parents=True, exist_ok=True)
    presets = get_presets()

    specs = [
        ("annular_bracket.stl", presets["annular_bracket"], 1.0, 2.5),
        ("tapering_fin_10to1.stl", presets["tapering_fin_10to1"], 1.0, 1.2),
        ("u_bracket.stl", presets["u_shape"], 15.0, 2.0),
        ("multi_hole_collinear_3.stl", presets["multi_hole_collinear_3"], 15.0, 2.0),
    ]
    paths: list[Path] = []
    for fname, p, scale_xy, h_max in specs:
        paths.append(
            extrude_domain_to_stl(
                p["outer"], p["holes"], out_dir / fname, height_mm=2.0, scale_xy=scale_xy, h_max=h_max
            )
        )
    return paths


def export_presets_json(path: Path | str | None = None) -> Path:
    out_path = Path(path) if path is not None else Path(__file__).parent / "benchmarks.json"
    out_path.write_text(json.dumps(get_presets(), indent=2))
    return out_path


if __name__ == "__main__":
    p = export_presets_json()
    stls = export_benchmark_stls()
    print(f"Exported {len(get_presets())} benchmark presets to {p}")
    for sp in stls:
        print(f"  STL: {sp} ({sp.stat().st_size} bytes)")
