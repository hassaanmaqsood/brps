"""Stage 6 Backend 4: Structured CFD/FEM O-Grid Generator, Quality Metrics, & VTK/Gmsh Exporters."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import spsolve

from core.jacobian import PullbackMap


@dataclass
class OGridMesh:
    """Structured periodic O-grid quad mesh with quality diagnostics."""

    nodes: np.ndarray  # (N_nodes, 2)
    quads: np.ndarray  # (N_quads, 4) CCW vertex indices
    n_u: int
    n_v: int
    scaled_jacobians: np.ndarray  # (N_quads,) in [-1, 1]
    skewness: np.ndarray  # (N_quads,) in [0, 1], 0 = ideal orthogonal
    wall_orthogonality_err_deg: float


def _quad_quality(nodes: np.ndarray, quads: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute per-quad min Scaled Jacobian and equiangle Skewness."""
    n_q = len(quads)
    sj = np.zeros(n_q, dtype=np.float64)
    skew = np.zeros(n_q, dtype=np.float64)

    for idx, q in enumerate(quads):
        pts = nodes[q]  # (4, 2)
        corner_j = []
        angles = []
        for k in range(4):
            p_prev = pts[(k - 1) % 4]
            p_curr = pts[k]
            p_next = pts[(k + 1) % 4]
            e1 = p_next - p_curr
            e2 = p_prev - p_curr
            l1 = float(np.linalg.norm(e1))
            l2 = float(np.linalg.norm(e2))
            if l1 < 1e-12 or l2 < 1e-12:
                corner_j.append(0.0)
                angles.append(0.0)
                continue
            cross = e1[0] * e2[1] - e1[1] * e2[0]
            sin_a = cross / (l1 * l2)
            corner_j.append(sin_a)
            cos_a = float(np.clip(np.dot(e1, e2) / (l1 * l2), -1.0, 1.0))
            angles.append(math.degrees(math.acos(cos_a)))
        sj[idx] = min(corner_j)
        max_dev = max(abs(a - 90.0) for a in angles)
        skew[idx] = min(1.0, max_dev / 90.0)
    return sj, skew


def _resample_closed_by_u(
    cut_V: np.ndarray, u_cut: np.ndarray, v_cut: np.ndarray, target_v: float, n_u: int, u_vals: np.ndarray
) -> np.ndarray:
    """Extract a boundary ring (v ~= target_v) ordered strictly monotonically by periodic u."""
    mask = np.abs(v_cut - target_v) < 1e-4
    pts = cut_V[mask]
    us = np.mod(u_cut[mask], 1.0)
    if len(pts) < 3:
        return np.full((n_u, 2), np.nan, dtype=np.float64)
    # Remove duplicate cut-seam points
    order = np.argsort(us)
    us_s = us[order]
    pts_s = pts[order]
    keep = [0]
    for k in range(1, len(us_s)):
        if float(np.linalg.norm(pts_s[k] - pts_s[keep[-1]])) > 1e-7 and abs(us_s[k] - us_s[keep[-1]]) > 1e-7:
            keep.append(k)
    us_s = us_s[keep]
    pts_s = pts_s[keep]
    if len(pts_s) < 3:
        return np.full((n_u, 2), np.nan, dtype=np.float64)
    # Wrap periodically around u in [0, 1]
    u_ext = np.concatenate([[us_s[-1] - 1.0], us_s, [us_s[0] + 1.0]])
    x_ext = np.concatenate([[pts_s[-1, 0]], pts_s[:, 0], [pts_s[0, 0]]])
    y_ext = np.concatenate([[pts_s[-1, 1]], pts_s[:, 1], [pts_s[0, 1]]])
    xs = np.interp(u_vals, u_ext, x_ext)
    ys = np.interp(u_vals, u_ext, y_ext)
    return np.column_stack([xs, ys])


def _extract_ordered_boundary_ring(
    cut_V: np.ndarray, v_cut: np.ndarray, target_v: float, n_u: int, ref_angle_origin: np.ndarray
) -> np.ndarray:
    """Order unique boundary vertices around their centroid by polar angle, starting aligned with ref origin."""
    mask = np.abs(v_cut - target_v) < 1e-4
    pts = cut_V[mask]
    if len(pts) < 3:
        return np.full((n_u, 2), np.nan, dtype=np.float64)
    # Deduplicate seam vertices
    uniq: list[np.ndarray] = []
    for p in pts:
        if not any(float(np.linalg.norm(p - q)) < 1e-7 for q in uniq):
            uniq.append(p)
    arr = np.asarray(uniq, dtype=np.float64)
    c = np.mean(arr, axis=0)
    angs = np.arctan2(arr[:, 1] - c[1], arr[:, 0] - c[0])
    arr = arr[np.argsort(angs)]
    # Rotate starting index to align with ref_angle_origin (eliminates twist between outer & inner rings!)
    dists = np.linalg.norm(arr - ref_angle_origin[None, :], axis=1)
    start_idx = int(np.argmin(dists))
    arr = np.roll(arr, -start_idx, axis=0)
    # Resample uniformly by arc length
    closed = np.vstack([arr, arr[0:1]])
    ds = np.linalg.norm(np.diff(closed, axis=0), axis=1)
    cum = np.concatenate([[0.0], np.cumsum(ds)])
    s_new = np.linspace(0.0, float(cum[-1]), n_u, endpoint=False)
    return np.column_stack([np.interp(s_new, cum, closed[:, 0]), np.interp(s_new, cum, closed[:, 1])])


def _local_min_sj(grid: np.ndarray, i: int, j: int, n_u: int, n_v: int) -> float:
    """Minimum corner Scaled Jacobian across the 4 quads incident to interior node (i, j)."""
    im = (i - 1) % n_u
    ip = (i + 1) % n_u
    quads_pts = [
        (grid[im, j - 1], grid[i, j - 1], grid[i, j], grid[im, j]),
        (grid[i, j - 1], grid[ip, j - 1], grid[ip, j], grid[i, j]),
        (grid[i, j], grid[ip, j], grid[ip, j + 1], grid[i, j + 1]),
        (grid[im, j], grid[i, j], grid[i, j + 1], grid[im, j + 1]),
    ]
    # Check orientation sign matching global CCW convention
    worst = 1.0
    for pts in quads_pts:
        for k in range(4):
            e1 = pts[(k + 1) % 4] - pts[k]
            e2 = pts[(k - 1) % 4] - pts[k]
            l1 = float(np.linalg.norm(e1))
            l2 = float(np.linalg.norm(e2))
            if l1 < 1e-12 or l2 < 1e-12:
                return -1.0
            sin_a = float(e1[0] * e2[1] - e1[1] * e2[0]) / (l1 * l2)
            if sin_a < worst:
                worst = sin_a
    return worst


def _smooth_ogrid_interior(grid: np.ndarray, s_vals: np.ndarray, n_iters: int = 45) -> np.ndarray:
    """Stretched elliptic O-grid smoothing preserving exponential wall clustering and positive Jacobians."""
    g = grid.copy()
    n_u, n_p1, _ = g.shape
    n_v = n_p1 - 1

    # Ensure global CCW orientation of radial rings (j=0 outer -> j=n_v inner)
    p00, p10, p01 = g[0, 0], g[1 % n_u, 0], g[0, 1]
    if (p10[0] - p00[0]) * (p01[1] - p00[1]) - (p10[1] - p00[1]) * (p01[0] - p00[0]) < 0:
        g = g[::-1, :, :].copy()

    # Check if any initial quad is inverted/degenerate; if so, initialize cleanly from algebraic ray blend
    def _all_min_sj(arr: np.ndarray) -> float:
        def _nid(ii: int, jj: int) -> int:
            return (ii % n_u) * (n_v + 1) + jj
        qs = np.asarray(
            [[_nid(i, j), _nid(i + 1, j), _nid(i + 1, j + 1), _nid(i, j + 1)] for i in range(n_u) for j in range(n_v)],
            dtype=np.int64,
        )
        sj, _ = _quad_quality(arr.reshape(-1, 2), qs)
        return float(np.min(sj))

    # Build algebraic blend candidate (with exact exponential wall spacing ratio s_vals)
    # Note: s_vals is monotonically increasing from 0 (j=0) to 1 (j=n_v)
    g_alg = np.zeros_like(g)
    g_alg[:, 0, :] = g[:, 0, :]
    g_alg[:, n_v, :] = g[:, n_v, :]
    for i in range(n_u):
        for j in range(1, n_v):
            t = float(s_vals[j])
            g_alg[i, j, :] = (1.0 - t) * g[i, 0, :] + t * g[i, n_v, :]

    if _all_min_sj(g) <= 0.01:
        # Compare harmonic vs algebraic blend and pick the cleaner start
        if _all_min_sj(g_alg) > _all_min_sj(g):
            g = g_alg

    # Precompute target wall-normal spacing ratios at each interior ring j
    # Two-stage smoothing: first untangle any non-positive node unconditionally toward stretched target,
    # then refine keeping strictly improving/positive Jacobians.
    for it in range(n_iters):
        beta = 0.35 if it < 20 else 0.25
        omega = 0.55 if it < 20 else 0.45
        for j in range(1, n_v):
            ds_m = max(float(s_vals[j] - s_vals[j - 1]), 1e-9)
            ds_p = max(float(s_vals[j + 1] - s_vals[j]), 1e-9)
            w_m = ds_p / (ds_m + ds_p)
            w_p = ds_m / (ds_m + ds_p)
            for i in range(n_u):
                im = (i - 1) % n_u
                ip = (i + 1) % n_u
                p_rad = w_m * g[i, j - 1] + w_p * g[i, j + 1]
                p_tan = 0.5 * (g[im, j] + g[ip, j])
                target = (1.0 - beta) * p_rad + beta * p_tan
                cand = (1.0 - omega) * g[i, j] + omega * target
                old = g[i, j].copy()
                old_sj = _local_min_sj(g, i, j, n_u, n_v)
                g[i, j] = cand
                new_sj = _local_min_sj(g, i, j, n_u, n_v)
                # Accept if strictly positive or if it improves a tangled node
                if new_sj < 0.02 and new_sj < old_sj:
                    g[i, j] = old
    return g


def generate_ogrid(
    pb_map: PullbackMap,
    *,
    n_u: int = 64,
    n_v: int = 16,
    growth_rate: float = 1.18,
    cluster_inner: bool = True,
) -> OGridMesh:
    """Generate exponentially stretched periodic O-grid quad mesh around Gamma_1 (or Gamma_0)."""
    u_vals = np.linspace(0.0, 1.0, n_u, endpoint=False)
    j_idx = np.arange(n_v + 1, dtype=np.float64)
    if abs(growth_rate - 1.0) < 1e-6:
        s = j_idx / float(n_v)
    else:
        s = (growth_rate ** j_idx - 1.0) / (growth_rate ** n_v - 1.0)

    # If cluster_inner=True, cluster layers near v=1 (inner airfoil/hole wall); else near v=0
    v_vals = (1.0 - s[::-1]) if cluster_inner else s
    v_vals = np.clip(v_vals, 0.0, 1.0)

    grid = pb_map.eval_grid(u_vals, v_vals)  # (n_u, n_v+1, 2)

    # Repair any rare NaN by cyclic neighbor interpolation
    for j in range(n_v + 1):
        valid_i = [i for i in range(n_u) if not np.isnan(grid[i, j, 0])]
        if not valid_i or len(valid_i) == n_u:
            continue
        for i in range(n_u):
            if np.isnan(grid[i, j, 0]):
                prev_i = max((v for v in valid_i if v < i), default=valid_i[-1])
                next_i = min((v for v in valid_i if v > i), default=valid_i[0])
                grid[i, j] = 0.5 * (grid[prev_i, j] + grid[next_i, j])

    # Replace wall rings with duplicate-free ordered boundary loops when harmonic sampling collapsed any edge
    def _has_tiny_edge(ring: np.ndarray) -> bool:
        d = np.linalg.norm(np.roll(ring, -1, axis=0) - ring, axis=1)
        return bool(np.any(np.isnan(ring)) or np.min(d) < 1e-4 * float(np.median(d) + 1e-12))

    if _has_tiny_edge(grid[:, 0, :]) or _has_tiny_edge(grid[:, n_v, :]):
        # Extract exact ordered outer & inner loops aligned by polar angle (zero twist, zero duplicates)
        ref_pt = pb_map.cut_V[np.abs(pb_map.v_cut - 0.0) < 1e-4][0]
        outer_ring = _extract_ordered_boundary_ring(pb_map.cut_V, pb_map.v_cut, 0.0, n_u, ref_pt)
        inner_ring = _extract_ordered_boundary_ring(pb_map.cut_V, pb_map.v_cut, 1.0, n_u, outer_ring[0])
        if not (np.any(np.isnan(outer_ring)) or np.any(np.isnan(inner_ring))):
            # Re-index grid with smooth radial exponential interpolation + elliptic smoothing
            grid = np.zeros((n_u, n_v + 1, 2), dtype=np.float64)
            grid[:, 0, :] = outer_ring
            grid[:, n_v, :] = inner_ring
            for i in range(n_u):
                for j in range(1, n_v):
                    t = float(v_vals[j])
                    grid[i, j, :] = (1.0 - t) * outer_ring[i] + t * inner_ring[i]

    # Run stretched elliptic smoothing keeping wall nodes fixed and preserving positive Jacobians
    grid = _smooth_ogrid_interior(grid, v_vals, n_iters=50)

    nodes = grid.reshape(-1, 2)

    def _nid(i: int, j: int) -> int:
        return (i % n_u) * (n_v + 1) + j

    quads_list = []
    for i in range(n_u):
        for j in range(n_v):
            q = [_nid(i, j), _nid(i + 1, j), _nid(i + 1, j + 1), _nid(i, j + 1)]
            p0, p1, p2 = nodes[q[0]], nodes[q[1]], nodes[q[2]]
            if (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]) < 0:
                q = [q[0], q[3], q[2], q[1]]
            quads_list.append(q)

    quads = np.asarray(quads_list, dtype=np.int64)
    sj, skew = _quad_quality(nodes, quads)

    wall_j = n_v if cluster_inner else 0
    adj_j = n_v - 1 if cluster_inner else 1
    ortho_errs = []
    for i in range(n_u):
        t_vec = grid[(i + 1) % n_u, wall_j] - grid[(i - 1) % n_u, wall_j]
        n_vec = grid[i, adj_j] - grid[i, wall_j]
        lt, ln = float(np.linalg.norm(t_vec)), float(np.linalg.norm(n_vec))
        if lt > 1e-12 and ln > 1e-12:
            cos_a = float(np.clip(np.dot(t_vec, n_vec) / (lt * ln), -1.0, 1.0))
            ortho_errs.append(abs(90.0 - math.degrees(math.acos(cos_a))))

    return OGridMesh(
        nodes=nodes,
        quads=quads,
        n_u=n_u,
        n_v=n_v,
        scaled_jacobians=sj,
        skewness=skew,
        wall_orthogonality_err_deg=float(np.mean(ortho_errs)) if ortho_errs else 0.0,
    )


def solve_q1_fem_laplace(
    nodes: np.ndarray,
    quads: np.ndarray,
    outer_mask: np.ndarray,
    inner_mask: np.ndarray,
    triangles: np.ndarray | None = None,
) -> tuple[np.ndarray, float]:
    """Solve 2D Laplace equation (-Delta phi = 0, phi|_outer=0, phi|_inner=1) using Q1 (and optional P1) FEM.

    Returns (phi, dirichlet_energy) where dirichlet_energy = int |grad phi|^2 dA equals boundary flux.
    """
    n_pts = len(nodes)
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []

    # 2x2 Gauss-Legendre points & weights on [-1, 1]^2
    gp = (-1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0))
    for q in quads:
        pts = nodes[q]  # (4, 2)
        ke = np.zeros((4, 4), dtype=np.float64)
        for xi in gp:
            for eta in gp:
                dN_dxi = 0.25 * np.array([-(1 - eta), (1 - eta), (1 + eta), -(1 + eta)])
                dN_deta = 0.25 * np.array([-(1 - xi), -(1 + xi), (1 + xi), (1 - xi)])
                dN = np.vstack([dN_dxi, dN_deta])  # (2, 4)
                J = dN @ pts  # (2, 2): rows are dx/dxi, dx/deta
                detJ = float(J[0, 0] * J[1, 1] - J[0, 1] * J[1, 0])
                if abs(detJ) < 1e-18:
                    continue
                invJ = np.array([[J[1, 1], -J[0, 1]], [-J[1, 0], J[0, 0]]]) / detJ
                gradN = invJ @ dN  # (2, 4)
                ke += (gradN.T @ gradN) * abs(detJ)
        for a in range(4):
            for b in range(4):
                rows.append(int(q[a]))
                cols.append(int(q[b]))
                vals.append(float(ke[a, b]))

    # Optional P1 triangles for mixed quad+tri Gmsh BoundaryLayer meshes
    if triangles is not None and len(triangles) > 0:
        for t in triangles:
            p0, p1, p2 = nodes[t[0]], nodes[t[1]], nodes[t[2]]
            e1, e2 = p1 - p0, p2 - p0
            area2 = abs(float(e1[0] * e2[1] - e1[1] * e2[0]))
            if area2 < 1e-18:
                continue
            B = np.array(
                [
                    [p1[1] - p2[1], p2[1] - p0[1], p0[1] - p1[1]],
                    [p2[0] - p1[0], p0[0] - p2[0], p1[0] - p0[0]],
                ],
                dtype=np.float64,
            ) / area2
            ke_t = (B.T @ B) * (0.5 * area2)
            for a in range(3):
                for b in range(3):
                    rows.append(int(t[a]))
                    cols.append(int(t[b]))
                    vals.append(float(ke_t[a, b]))

    K = csc_matrix((vals, (rows, cols)), shape=(n_pts, n_pts))
    fixed = outer_mask | inner_mask
    free = np.nonzero(~fixed)[0]
    phi = np.zeros(n_pts, dtype=np.float64)
    phi[inner_mask] = 1.0
    if len(free) > 0:
        rhs = -np.asarray(K[free, :][:, inner_mask].sum(axis=1)).ravel()
        phi[free] = spsolve(K[free, :][:, free], rhs)
    energy = float(phi @ (K @ phi))
    return phi, energy


def export_vtk(ogrid: OGridMesh, path: Path | str) -> Path:
    """Export OGridMesh to legacy ASCII VTK UNSTRUCTURED_GRID format."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    n_pts = len(ogrid.nodes)
    n_cells = len(ogrid.quads)
    lines = [
        "# vtk DataFile Version 3.0",
        "BRPS Structured O-Grid",
        "ASCII",
        "DATASET UNSTRUCTURED_GRID",
        f"POINTS {n_pts} double",
    ]
    for x, y in ogrid.nodes:
        lines.append(f"{x:.8f} {y:.8f} 0.0")
    lines.append(f"CELLS {n_cells} {n_cells * 5}")
    for q in ogrid.quads:
        lines.append(f"4 {q[0]} {q[1]} {q[2]} {q[3]}")
    lines.append(f"CELL_TYPES {n_cells}")
    lines.extend(["9"] * n_cells)
    lines.append(f"CELL_DATA {n_cells}")
    lines.append("SCALARS scaled_jacobian double 1")
    lines.append("LOOKUP_TABLE default")
    lines.extend([f"{v:.6f}" for v in ogrid.scaled_jacobians])
    out.write_text("\n".join(lines) + "\n")
    return out


def export_gmsh(ogrid: OGridMesh, path: Path | str) -> Path:
    """Export OGridMesh to Gmsh v2.2 ASCII .msh format."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        "$MeshFormat",
        "2.2 0 8",
        "$EndMeshFormat",
        "$Nodes",
        str(len(ogrid.nodes)),
    ]
    for idx, (x, y) in enumerate(ogrid.nodes, start=1):
        lines.append(f"{idx} {x:.8f} {y:.8f} 0.0")
    lines.append("$EndNodes")
    lines.append("$Elements")
    lines.append(str(len(ogrid.quads)))
    for idx, q in enumerate(ogrid.quads, start=1):
        # Element type 3 = 4-node quadrangle
        lines.append(f"{idx} 3 2 0 1 {q[0]+1} {q[1]+1} {q[2]+1} {q[3]+1}")
    lines.append("$EndElements")
    out.write_text("\n".join(lines) + "\n")
    return out
