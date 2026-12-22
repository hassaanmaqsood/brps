"""Stage 6 Backend 4: Structured CFD/FEM O-Grid Generator, Quality Metrics, & VTK/Gmsh Exporters."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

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
    # Keep strictly inside [0, 1]
    v_vals = np.clip(v_vals, 0.0, 1.0)

    grid = pb_map.eval_grid(u_vals, v_vals)  # (n_u, n_v+1, 2)

    # Repair any rare NaN (e.g. near sharp airfoil trailing edge) by interpolating between valid u-neighbors
    for j in range(n_v + 1):
        valid_i = [i for i in range(n_u) if not np.isnan(grid[i, j, 0])]
        if not valid_i or len(valid_i) == n_u:
            continue
        for i in range(n_u):
            if np.isnan(grid[i, j, 0]):
                # Find closest valid neighbor left and right cyclically
                prev_i = max((v for v in valid_i if v < i), default=valid_i[-1])
                next_i = min((v for v in valid_i if v > i), default=valid_i[0])
                grid[i, j] = 0.5 * (grid[prev_i, j] + grid[next_i, j])

    nodes = grid.reshape(-1, 2)

    def _nid(i: int, j: int) -> int:
        return (i % n_u) * (n_v + 1) + j

    quads_list = []
    for i in range(n_u):
        for j in range(n_v):
            q = [_nid(i, j), _nid(i + 1, j), _nid(i + 1, j + 1), _nid(i, j + 1)]
            # Ensure CCW orientation
            p0, p1, p2 = nodes[q[0]], nodes[q[1]], nodes[q[2]]
            if (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]) < 0:
                q = [q[0], q[3], q[2], q[1]]
            quads_list.append(q)

    quads = np.asarray(quads_list, dtype=np.int64)
    sj, skew = _quad_quality(nodes, quads)

    # Wall orthogonality error at the clustered wall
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
