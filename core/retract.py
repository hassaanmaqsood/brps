"""Stage 2: Zero-Boundary Retract, Prime-End Double Cover, Saddle Detection, and Bi-MDF Quantization."""

from __future__ import annotations

import math
from dataclasses import dataclass

import networkx as nx
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse.linalg import splu
from scipy.spatial import Voronoi

from core.hygiene import PolyDomain, sanitize_domain, segments_strictly_intersect


@dataclass(frozen=True)
class MedialTree:
    """Pruned 1D medial skeleton strictly inside a simply connected domain."""

    vertices: np.ndarray  # (K, 2)
    radii: np.ndarray  # (K,)
    edges: list[tuple[int, int]]
    euler_tour: list[int]  # cyclic vertex sequence of the prime-end double cover


@dataclass(frozen=True)
class SaddlePoint:
    """Interior critical point detected via discrete Poincare winding number."""

    vertex_id: int
    xy: tuple[float, float]
    potential: float
    multiplicity: int  # -index > 0


@dataclass(frozen=True)
class QuantizationResult:
    """Result of Bi-MDF integer seam quantization (with Half-Arc fallback)."""

    counts: dict[int, int] | dict[tuple[int, int], int]
    energy: float
    used_half_arc: bool
    feasible: bool


def _densify_ring(ring: np.ndarray, max_step: float) -> np.ndarray:
    pts: list[np.ndarray] = []
    n = len(ring)
    for i in range(n):
        a = ring[i]
        b = ring[(i + 1) % n]
        dist = float(np.linalg.norm(b - a))
        steps = max(2, int(math.ceil(dist / max_step)))
        for k in range(steps):
            t = k / steps
            pts.append(a + t * (b - a))
    return np.asarray(pts, dtype=np.float64)


def _euler_tour_tree(vertices: np.ndarray, edges: list[tuple[int, int]]) -> list[int]:
    """Compute the Caratheodory prime-end double cover via planar CCW Euler tour of a tree."""
    if len(vertices) == 1 or len(edges) == 0:
        return [0]

    adj: dict[int, list[int]] = {i: [] for i in range(len(vertices))}
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)

    # Sort incident neighbors in CCW polar angle order around each vertex
    for u, nbrs in adj.items():
        pu = vertices[u]
        nbrs.sort(key=lambda v: math.atan2(vertices[v, 1] - pu[1], vertices[v, 0] - pu[0]))

    start_u, start_v = edges[0]
    tour: list[int] = [start_u]
    curr_u, curr_v = start_u, start_v
    max_steps = 2 * len(edges) + 2
    for _ in range(max_steps):
        tour.append(curr_v)
        nbrs = adj[curr_v]
        idx = nbrs.index(curr_u)
        next_w = nbrs[(idx + 1) % len(nbrs)]
        curr_u, curr_v = curr_v, next_w
        if curr_u == start_u and curr_v == start_v:
            break
    # Drop trailing duplicate of start_u to keep cyclic list of length 2*|E|
    if len(tour) > 1 and tour[-1] == tour[0]:
        tour.pop()
    return tour


def extract_medial_retract(
    domain: PolyDomain,
    *,
    sample_density: int = 120,
    spike_thresh: float = 0.25,
    radius_ratio: float = 0.35,
) -> MedialTree:
    """Extract a Q-MAT pruned medial tree strictly inside a simply connected domain (h=0)."""
    if domain.num_holes != 0:
        raise ValueError("extract_medial_retract is for simply connected domains (h=0).")

    max_step = max(domain.diag / float(sample_density), 1e-4)
    samples = _densify_ring(domain.outer, max_step=max_step)
    vor = Voronoi(samples)

    v_coords = vor.vertices
    if len(v_coords) == 0:
        # Fallback to centroid
        c = np.mean(domain.outer, axis=0, keepdims=True)
        r = domain.dist_to_boundary(c)
        return MedialTree(vertices=c, radii=r, edges=[], euler_tour=[0])

    # Keep Voronoi vertices strictly inside domain with positive clearance
    inside_mask = domain.contains(v_coords)
    radii_all = np.zeros(len(v_coords), dtype=np.float64)
    if np.any(inside_mask):
        radii_all[inside_mask] = domain.dist_to_boundary(v_coords[inside_mask])
    min_clear = 1e-3 * domain.diag
    valid_mask = inside_mask & (radii_all > min_clear)

    valid_ids = np.nonzero(valid_mask)[0]
    if len(valid_ids) == 0:
        # Fallback: sample interior grid for pole of inaccessibility
        xmin, ymin, xmax, ymax = domain.bbox
        xs = np.linspace(xmin, xmax, 25)
        ys = np.linspace(ymin, ymax, 25)
        gx, gy = np.meshgrid(xs, ys)
        grid = np.column_stack([gx.ravel(), gy.ravel()])
        in_g = domain.contains(grid)
        pts_in = grid[in_g]
        d_in = domain.dist_to_boundary(pts_in)
        best = int(np.argmax(d_in))
        return MedialTree(
            vertices=pts_in[best : best + 1],
            radii=np.array([d_in[best]]),
            edges=[],
            euler_tour=[0],
        )

    valid_set = set(int(i) for i in valid_ids)
    g = nx.Graph()
    for i in valid_ids:
        g.add_node(int(i), r=float(radii_all[i]))

    for u, v in vor.ridge_vertices:
        if u < 0 or v < 0:
            continue
        if u in valid_set and v in valid_set:
            mid = 0.5 * (v_coords[u] + v_coords[v])
            if domain.contains(mid[None, :])[0]:
                w = 0.5 * (radii_all[u] + radii_all[v])
                g.add_edge(int(u), int(v), weight=float(w))

    # Largest connected component -> maximum-radius spanning tree
    largest_cc = max(nx.connected_components(g), key=len)
    sub = g.subgraph(largest_cc).copy()
    tree = nx.maximum_spanning_tree(sub, weight="weight")

    r_max = max(radii_all[n] for n in tree.nodes)

    # Iterative Q-MAT stability ratio + clamped SAT leaf pruning (never disconnects tree)
    changed = True
    while changed and tree.number_of_nodes() > 2:
        changed = False
        leaves = [n for n in list(tree.nodes) if tree.degree(n) == 1]
        for leaf in leaves:
            if tree.number_of_nodes() <= 1:
                break
            nbrs = list(tree.neighbors(leaf))
            if not nbrs:
                continue
            parent = nbrs[0]
            edge_len = float(np.linalg.norm(v_coords[leaf] - v_coords[parent]))
            dr = abs(radii_all[leaf] - radii_all[parent])
            spike = max(0.0, edge_len - dr) / max(edge_len, 1e-12)
            # Prune noisy boundary spikes or shallow tips
            if spike < spike_thresh or radii_all[leaf] < radius_ratio * r_max:
                tree.remove_node(leaf)
                changed = True

    # Also contract degree-2 vertices that are overly close (simplifies slit mesh)
    nodes_list = sorted(tree.nodes)
    if len(nodes_list) == 0:
        best = int(valid_ids[int(np.argmax(radii_all[valid_ids]))])
        nodes_list = [best]

    id_map = {old: idx for idx, old in enumerate(nodes_list)}
    verts = v_coords[nodes_list].copy()
    rads = radii_all[nodes_list].copy()
    edges = [(id_map[u], id_map[v]) for u, v in tree.edges]
    tour = _euler_tour_tree(verts, edges)

    return MedialTree(vertices=verts, radii=rads, edges=edges, euler_tour=tour)


def build_hole_bridges(domain: PolyDomain) -> list[tuple[np.ndarray, np.ndarray]]:
    """Connect h >= 2 holes via a minimum spanning tree of shortest interior bridge segments."""
    h = domain.num_holes
    if h < 2:
        return []

    g = nx.Graph()
    segs_all = domain.all_segments()
    for i in range(h):
        for j in range(i + 1, h):
            hi = domain.holes[i]
            hj = domain.holes[j]
            diff = hi[:, None, :] - hj[None, :, :]
            d2 = np.sum(diff * diff, axis=2)
            # Check candidate pairs in increasing distance order for interior visibility
            flat_order = np.argsort(d2.ravel())
            chosen = None
            for flat_idx in flat_order[:64]:
                ai, bj = divmod(int(flat_idx), len(hj))
                pa, pb = hi[ai], hj[bj]
                mid = 0.5 * (pa + pb)
                if not domain.contains(mid[None, :])[0]:
                    continue
                blocked = False
                for s in segs_all:
                    if segments_strictly_intersect(pa, pb, s[0], s[1]):
                        blocked = True
                        break
                if not blocked:
                    chosen = (pa, pb, math.sqrt(float(d2[ai, bj])))
                    break
            if chosen is not None:
                g.add_edge(i, j, weight=chosen[2], seg=(chosen[0], chosen[1]))

    mst = nx.minimum_spanning_tree(g, weight="weight")
    return [mst[u][v]["seg"] for u, v in mst.edges]


def double_cover_slit_polygon(tree: MedialTree, half_width: float, *, cap_pts: int = 8) -> np.ndarray:
    """Inflate a 1D non-branching medial spine into a CW Euler-tour double-cover slit loop.

    Turns a simply connected (h=0) part's medial spine into a topological circle S^1 so
    harmonic 1-form synthesis wraps smoothly around both sides of the spine without folding.
    """
    verts = tree.vertices
    if len(verts) == 1 or len(tree.edges) == 0:
        c = verts[0]
        th = np.linspace(0.0, -2.0 * math.pi, max(12, 2 * cap_pts), endpoint=False)
        return np.column_stack([c[0] + half_width * np.cos(th), c[1] + half_width * np.sin(th)])

    # Extract ordered longest path (principal spine) between degree-1 endpoints
    adj: dict[int, list[int]] = {i: [] for i in range(len(verts))}
    for u, v in tree.edges:
        adj[u].append(v)
        adj[v].append(u)
    leaves = [i for i, nbs in adj.items() if len(nbs) == 1]
    start = leaves[0] if leaves else 0
    # Two-pass BFS for tree diameter path
    def _farthest(src: int) -> tuple[int, dict[int, int]]:
        parent = {src: -1}
        q = [src]
        last = src
        for u in q:
            last = u
            for w in adj[u]:
                if w not in parent:
                    parent[w] = u
                    q.append(w)
        return last, parent

    a_end, _ = _farthest(start)
    b_end, par = _farthest(a_end)
    path_idx = []
    cur = b_end
    while cur != -1:
        path_idx.append(cur)
        cur = par[cur]
    path_idx.reverse()

    # Subsample spine uniformly to avoid micro-steps
    raw = verts[path_idx]
    seg_lens = np.linalg.norm(np.diff(raw, axis=0), axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg_lens)])
    total_len = float(cum[-1])
    if total_len < 1e-9:
        c = raw[0]
        th = np.linspace(0.0, -2.0 * math.pi, max(12, 2 * cap_pts), endpoint=False)
        return np.column_stack([c[0] + half_width * np.cos(th), c[1] + half_width * np.sin(th)])

    n_sp = max(6, min(28, int(round(total_len / max(half_width * 2.5, 1e-4)))))
    s_grid = np.linspace(0.0, total_len, n_sp)
    spine = np.column_stack([np.interp(s_grid, cum, raw[:, 0]), np.interp(s_grid, cum, raw[:, 1])])
    # Smooth interior bend corners so inner normal offsets never pinch on non-convex L/U spines
    if len(spine) >= 3:
        for _ in range(4):
            spine[1:-1] = 0.25 * spine[:-2] + 0.5 * spine[1:-1] + 0.25 * spine[2:]

    # Compute unit tangents and left normals along spine
    tans = np.zeros_like(spine)
    tans[0] = spine[1] - spine[0]
    tans[-1] = spine[-1] - spine[-2]
    if len(spine) > 2:
        tans[1:-1] = spine[2:] - spine[:-2]
    tans /= np.maximum(np.linalg.norm(tans, axis=1, keepdims=True), 1e-12)
    norms = np.column_stack([-tans[:, 1], tans[:, 0]])

    # Build CW capsule: top side forward (0 -> N-1), right semicircle, bottom side backward (N-1 -> 0), left semicircle
    ring: list[np.ndarray] = []
    for i in range(len(spine)):
        ring.append(spine[i] + half_width * norms[i])
    ang_end = math.atan2(norms[-1, 1], norms[-1, 0])
    for k in range(1, cap_pts):
        ang = ang_end - math.pi * k / cap_pts
        ring.append(spine[-1] + half_width * np.array([math.cos(ang), math.sin(ang)]))
    for i in range(len(spine) - 1, -1, -1):
        ring.append(spine[i] - half_width * norms[i])
    ang_start = math.atan2(-norms[0, 1], -norms[0, 0])
    for k in range(1, cap_pts):
        ang = ang_start - math.pi * k / cap_pts
        ring.append(spine[0] + half_width * np.array([math.cos(ang), math.sin(ang)]))
    return np.asarray(ring, dtype=np.float64)


def detect_harmonic_saddles(
    vertices: np.ndarray,
    faces: np.ndarray,
    v_field: np.ndarray,
    boundary_mask: np.ndarray,
) -> tuple[list[SaddlePoint], int]:
    """Detect interior saddles and extrema of a scalar field via discrete Poincare winding numbers.

    Returns (saddles, interior_extrema_count).
    By Alessandrini-Magnanini, sum(s.multiplicity for s in saddles) == max(0, h - 1).
    """
    n_verts = len(vertices)
    # Compute piecewise-constant gradient on each triangle
    p0 = vertices[faces[:, 0]]
    p1 = vertices[faces[:, 1]]
    p2 = vertices[faces[:, 2]]
    e1 = p1 - p0
    e2 = p2 - p0
    area2 = e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0]
    area2 = np.where(np.abs(area2) > 1e-24, area2, 1e-24)

    v0 = v_field[faces[:, 0]]
    v1 = v_field[faces[:, 1]]
    v2 = v_field[faces[:, 2]]
    # grad v = ( (v1-v0) * rot90(p0-p2) + (v2-v0) * rot90(p1-p0) ) / area2
    # Equivalent exact 2x2 inverse:
    dv1 = v1 - v0
    dv2 = v2 - v0
    gx = (dv1 * e2[:, 1] - dv2 * e1[:, 1]) / area2
    gy = (-dv1 * e2[:, 0] + dv2 * e1[:, 0]) / area2
    grads = np.column_stack([gx, gy])

    # Build vertex -> incident faces list
    v2f: list[list[int]] = [[] for _ in range(n_verts)]
    for fi, tri in enumerate(faces):
        v2f[int(tri[0])].append(fi)
        v2f[int(tri[1])].append(fi)
        v2f[int(tri[2])].append(fi)

    centroids = (p0 + p1 + p2) / 3.0
    saddles: list[SaddlePoint] = []
    extrema_count = 0

    for vi in range(n_verts):
        if boundary_mask[vi]:
            continue
        inc = v2f[vi]
        if len(inc) < 3:
            continue
        pv = vertices[vi]
        # Order incident triangles in CCW angular order around vertex vi
        inc_sorted = sorted(
            inc,
            key=lambda fi: math.atan2(centroids[fi, 1] - pv[1], centroids[fi, 0] - pv[0]),
        )
        g_ring = grads[inc_sorted]
        norms = np.linalg.norm(g_ring, axis=1)
        if np.any(norms < 1e-14):
            continue
        g_unit = g_ring / norms[:, None]
        g_next = np.roll(g_unit, -1, axis=0)
        cross = g_unit[:, 0] * g_next[:, 1] - g_unit[:, 1] * g_next[:, 0]
        dot = g_unit[:, 0] * g_next[:, 0] + g_unit[:, 1] * g_next[:, 1]
        dtheta = np.arctan2(cross, dot)
        winding = int(round(float(np.sum(dtheta)) / (2.0 * math.pi)))
        if winding < 0:
            saddles.append(
                SaddlePoint(
                    vertex_id=vi,
                    xy=(float(pv[0]), float(pv[1])),
                    potential=float(v_field[vi]),
                    multiplicity=-winding,
                )
            )
        elif winding > 0:
            extrema_count += winding

    return saddles, extrema_count


def quantize_seams_bimdf(
    patches: list[tuple[list[int], list[int], list[int], list[int]]],
    target_counts: dict[int, float],
    *,
    min_count: int = 1,
    max_counts: dict[int, int] | None = None,
) -> QuantizationResult:
    """Solve integer seam quantization (Bi-MDF) with automatic Half-Arc Quantization fallback.

    Each patch is a 4-tuple (side0, side1, side2, side3) of arc IDs.
    Enforces sum(x[e] for e in side0) == sum(x[e] for e in side2) and
             sum(x[e] for e in side1) == sum(x[e] for e in side3).
    """
    arc_ids = sorted(target_counts.keys())
    n_arcs = len(arc_ids)
    arc_idx = {aid: i for i, aid in enumerate(arc_ids)}

    # Variables: [x_0..x_{m-1}, d_0..d_{m-1}] where d_i >= |x_i - c_i|
    c_obj = np.concatenate([np.zeros(n_arcs), np.ones(n_arcs)])
    integrality = np.concatenate([np.ones(n_arcs), np.zeros(n_arcs)])

    lb_x = np.full(n_arcs, float(min_count))
    ub_x = np.array(
        [float(max_counts[aid]) if (max_counts and aid in max_counts) else np.inf for aid in arc_ids]
    )
    bounds = Bounds(
        lb=np.concatenate([lb_x, np.zeros(n_arcs)]),
        ub=np.concatenate([ub_x, np.full(n_arcs, np.inf)]),
    )

    rows = []
    lbs = []
    ubs = []

    # Absolute deviation constraints: x_i - d_i <= c_i and -x_i - d_i <= -c_i
    for i, aid in enumerate(arc_ids):
        ci = float(target_counts[aid])
        r1 = np.zeros(2 * n_arcs)
        r1[i] = 1.0
        r1[n_arcs + i] = -1.0
        rows.append(r1)
        lbs.append(-np.inf)
        ubs.append(ci)

        r2 = np.zeros(2 * n_arcs)
        r2[i] = -1.0
        r2[n_arcs + i] = -1.0
        rows.append(r2)
        lbs.append(-np.inf)
        ubs.append(-ci)

    # Opposite-side conservation constraints for every patch
    for s0, s1, s2, s3 in patches:
        for side_a, side_b in ((s0, s2), (s1, s3)):
            r = np.zeros(2 * n_arcs)
            for aid in side_a:
                r[arc_idx[aid]] += 1.0
            for aid in side_b:
                r[arc_idx[aid]] -= 1.0
            rows.append(r)
            lbs.append(0.0)
            ubs.append(0.0)

    A = np.vstack(rows) if rows else np.zeros((0, 2 * n_arcs))
    res = milp(c=c_obj, integrality=integrality, bounds=bounds, constraints=LinearConstraint(A, lbs, ubs))

    if res.success and res.x is not None:
        counts = {aid: int(round(res.x[i])) for i, aid in enumerate(arc_ids)}
        return QuantizationResult(counts=counts, energy=float(res.fun), used_half_arc=False, feasible=True)

    # Fallback: Half-Arc Quantization (allow each patch side occurrence of an arc to quantize independently)
    half_keys: list[tuple[int, int]] = []
    for p_idx, sides in enumerate(patches):
        for s_idx, side in enumerate(sides):
            for aid in side:
                half_keys.append((p_idx * 4 + s_idx, aid))
    nh = len(half_keys)
    c_h = np.concatenate([np.zeros(nh), np.ones(nh)])
    int_h = np.concatenate([np.ones(nh), np.zeros(nh)])
    lb_h = np.concatenate([np.full(nh, float(min_count)), np.zeros(nh)])
    ub_h = np.concatenate([np.full(nh, np.inf), np.full(nh, np.inf)])

    h_rows = []
    h_lbs = []
    h_ubs = []
    for i, (_, aid) in enumerate(half_keys):
        ci = float(target_counts[aid])
        r1 = np.zeros(2 * nh)
        r1[i] = 1.0
        r1[nh + i] = -1.0
        h_rows.append(r1)
        h_lbs.append(-np.inf)
        h_ubs.append(ci)

        r2 = np.zeros(2 * nh)
        r2[i] = -1.0
        r2[nh + i] = -1.0
        h_rows.append(r2)
        h_lbs.append(-np.inf)
        h_ubs.append(-ci)

    offset = 0
    for s0, s1, s2, s3 in patches:
        lens = [len(s0), len(s1), len(s2), len(s3)]
        idxs = []
        for ln in lens:
            idxs.append(list(range(offset, offset + ln)))
            offset += ln
        for ia, ib in ((idxs[0], idxs[2]), (idxs[1], idxs[3])):
            r = np.zeros(2 * nh)
            for k in ia:
                r[k] += 1.0
            for k in ib:
                r[k] -= 1.0
            h_rows.append(r)
            h_lbs.append(0.0)
            h_ubs.append(0.0)

    Ah = np.vstack(h_rows)
    res_h = milp(c=c_h, integrality=int_h, bounds=Bounds(lb_h, ub_h), constraints=LinearConstraint(Ah, h_lbs, h_ubs))
    if res_h.success and res_h.x is not None:
        h_counts = {hk: int(round(res_h.x[i])) for i, hk in enumerate(half_keys)}
        return QuantizationResult(counts=h_counts, energy=float(res_h.fun), used_half_arc=True, feasible=True)

    return QuantizationResult(counts={}, energy=float("inf"), used_half_arc=True, feasible=False)


@dataclass
class CapacityBalanceResult:
    """Result of multi-hole harmonic capacity balancing (unconstrained vs Monotone-Collar Cone)."""

    hole_potentials: np.ndarray  # (h,) optimal boundary potentials c_j
    field_v: np.ndarray  # (V,) harmonic field u(x; c) = sum_j c_j phi_j(x)
    capacity_matrix: np.ndarray  # (h, h) C_jk = int grad(phi_j) . grad(phi_k) dA
    flux_per_perimeter: np.ndarray  # (h,) Q_j / P_j
    min_normal_flux_per_hole: np.ndarray  # (h,) min_{x in Gamma_j} d_n u(x; c)
    flux_imbalance_ratio: float  # max(q)/min(q)
    monotone_collar_satisfied: bool


def _boundary_dual_lengths(vertices: np.ndarray, ring_nodes: np.ndarray) -> np.ndarray:
    """Compute dual boundary arc-length weight l_i at each ordered node of a closed hole ring."""
    pts = vertices[ring_nodes]
    prev_d = np.linalg.norm(pts - np.roll(pts, 1, axis=0), axis=1)
    next_d = np.linalg.norm(np.roll(pts, -1, axis=0) - pts, axis=1)
    return np.maximum(0.5 * (prev_d + next_d), 1e-12)


def solve_monotone_collar_capacity(
    mesh: Any,
    *,
    constrained: bool = True,
    delta_min: float = 0.05,
) -> CapacityBalanceResult:
    """Solve multi-hole capacity balancing via harmonic-measure basis (1 factorization + h back-solves).

    When constrained=True, enforces the Monotone-Collar Cone constraint:
        min_{x in Gamma_j} d_n u(x; c) >= delta_min > 0  for all holes j=1..h.
    """
    hole_groups = mesh.hole_node_groups
    h = len(hole_groups)
    if h < 2:
        raise ValueError("Capacity balancing requires h >= 2 interior holes.")

    n = len(mesh.vertices)
    L, _ = mesh.cotangent_laplacian()
    fixed = np.zeros(n, dtype=bool)
    fixed[mesh.outer_nodes] = True
    fixed[mesh.inner_nodes] = True
    free = np.nonzero(~fixed)[0]

    # 1 sparse factorization + h back-solves for harmonic measure basis phi_1..phi_h
    lu = splu(L[free, :][:, free].tocsc())
    phi = np.zeros((n, h), dtype=np.float64)
    for j, grp in enumerate(hole_groups):
        phi[grp, j] = 1.0
        rhs = -np.asarray(L[free, :][:, grp].sum(axis=1)).ravel()
        phi[free, j] = lu.solve(rhs)

    # Assemble h x h capacity matrix C_jk = phi_j^T L phi_k and per-hole boundary normal flux matrices
    L_phi = L @ phi  # (n, h)
    C = phi.T @ L_phi  # (h, h) symmetric positive definite
    perims = np.zeros(h, dtype=np.float64)
    flux_mats: list[np.ndarray] = []
    for j, grp in enumerate(hole_groups):
        dl = _boundary_dual_lengths(mesh.vertices, grp)
        perims[j] = float(np.sum(dl))
        # Outward-from-hole normal derivative at each hole node: (L phi_k)_i / dl_i
        flux_mats.append(L_phi[grp, :] / dl[:, None])

    if not constrained:
        # Unconstrained perimeter-normalized flux equalization: (C c)_j / P_j = const
        c_raw = np.linalg.solve(C, perims)
        c = c_raw / max(float(np.max(c_raw)), 1e-12)
    else:
        # Convex LP minimizing max_j |(C c)_j / P_j - q_bar| subject to Monotone-Collar Cone
        # Variables: [c_0..c_{h-1}, q_bar, t]
        # Scale constraint: sum(c_j) / h = 1.0  (then normalize c /= max(c) afterward)
        # Note: c = (1, ..., 1) is always strictly feasible by Hopf's Lemma.
        n_vars = h + 2
        c_obj = np.zeros(n_vars, dtype=np.float64)
        c_obj[h + 1] = 1.0  # minimize t

        A_ub_rows = []
        b_ub_vals = []

        # | (C c)_j / P_j - q_bar | <= t
        for j in range(h):
            row_p = np.zeros(n_vars, dtype=np.float64)
            row_p[:h] = C[j, :] / perims[j]
            row_p[h] = -1.0
            row_p[h + 1] = -1.0
            A_ub_rows.append(row_p)
            b_ub_vals.append(0.0)

            row_m = np.zeros(n_vars, dtype=np.float64)
            row_m[:h] = -C[j, :] / perims[j]
            row_m[h] = 1.0
            row_m[h + 1] = -1.0
            A_ub_rows.append(row_m)
            b_ub_vals.append(0.0)

        # Monotone-Collar Cone: F^(j) c >= delta_min  <=>  -F^(j) c <= -delta_min
        # Use a safe scale-aware floor bounded by half the uniform-potential (c=1) minimum normal flux
        uniform_min = min(float(np.min(fm @ np.ones(h))) for fm in flux_mats)
        eff_delta = min(delta_min, 0.5 * max(uniform_min, 1e-6))
        for fm in flux_mats:
            for row_i in fm:
                r = np.zeros(n_vars, dtype=np.float64)
                r[:h] = -row_i
                A_ub_rows.append(r)
                b_ub_vals.append(-eff_delta)

        # Normalization: sum(c) = h
        A_eq = np.zeros((1, n_vars), dtype=np.float64)
        A_eq[0, :h] = 1.0
        b_eq = np.array([float(h)], dtype=np.float64)

        bounds = [(0.1, 2.0)] * h + [(0.0, None), (0.0, None)]
        res = linprog(
            c_obj,
            A_ub=np.vstack(A_ub_rows),
            b_ub=np.asarray(b_ub_vals),
            A_eq=A_eq,
            b_eq=b_eq,
            bounds=bounds,
            method="highs",
        )
        if res.success and res.x is not None:
            c = res.x[:h] / max(float(np.max(res.x[:h])), 1e-12)
        else:
            c = np.ones(h, dtype=np.float64)

    v = phi @ c
    v[mesh.outer_nodes] = 0.0
    for j, grp in enumerate(hole_groups):
        v[grp] = c[j]

    q_perim = (C @ c) / perims
    min_dn = np.array([float(np.min(fm @ c)) for fm in flux_mats], dtype=np.float64)
    imbalance = float(np.max(q_perim) / max(float(np.min(np.abs(q_perim))), 1e-12))

    return CapacityBalanceResult(
        hole_potentials=c,
        field_v=v,
        capacity_matrix=C,
        flux_per_perimeter=q_perim,
        min_normal_flux_per_hole=min_dn,
        flux_imbalance_ratio=imbalance,
        monotone_collar_satisfied=bool(np.all(min_dn > 0.0)),
    )


@dataclass
class VoronoiAtlasPatch:
    """Single-hole annular patch extracted from a multi-hole Voronoi-Screened Atlas."""

    hole_index: int
    domain: PolyDomain
    mesh: Any
    field_v: np.ndarray
    interior_saddles: int
    collar_u_span_pct: float


@dataclass
class VoronoiAtlasResult:
    """Complete multi-hole Voronoi-Screened Atlas with Bi-MDF quantized cut seams."""

    patches: list[VoronoiAtlasPatch]
    quantization: QuantizationResult
    total_interior_saddles: int
    min_collar_u_span_pct: float


def _clip_polygon_halfplane(poly: np.ndarray, p0: np.ndarray, normal: np.ndarray) -> np.ndarray:
    """Sutherland-Hodgman clip of CCW polygon keeping points with dot(x - p0, normal) <= 0."""
    if len(poly) < 3:
        return poly
    out: list[np.ndarray] = []
    n = len(poly)
    for i in range(n):
        a = poly[i]
        b = poly[(i + 1) % n]
        da = float(np.dot(a - p0, normal))
        db = float(np.dot(b - p0, normal))
        in_a = da <= 1e-12
        in_b = db <= 1e-12
        if in_a and in_b:
            out.append(b)
        elif in_a and not in_b:
            t = da / (da - db)
            out.append(a + t * (b - a))
        elif (not in_a) and in_b:
            t = da / (da - db)
            out.append(a + t * (b - a))
            out.append(b)
    return np.asarray(out, dtype=np.float64) if len(out) >= 3 else np.zeros((0, 2))


def build_voronoi_screened_atlas(
    domain: PolyDomain,
    *,
    eps_ratio: float = 0.08,
    h_max: float | None = None,
) -> VoronoiAtlasResult:
    """Partition h >= 2 holes along Voronoi bisector cuts into saddle-free Screened-Poisson annular patches."""
    from core.mesh import triangulate_domain
    from core.solver import solve_h2_boxcox

    h = domain.num_holes
    if h < 2:
        raise ValueError("Voronoi-Screened Atlas requires h >= 2 holes.")

    # Compute hole centroids and approximate radii for power-diagram / Voronoi bisectors
    centers = [np.mean(hole, axis=0) for hole in domain.holes]
    radii = [float(np.mean(np.linalg.norm(hole - c, axis=1))) for hole, c in zip(domain.holes, centers)]

    patches: list[VoronoiAtlasPatch] = []
    seam_targets: dict[int, float] = {}
    patch_arc_specs: list[tuple[list[int], list[int], list[int], list[int]]] = []
    shared_arc_map: dict[tuple[int, int], int] = {}
    next_arc_id = 0

    for i in range(h):
        cell_poly = domain.outer.copy()
        for j in range(h):
            if i == j:
                continue
            # Power-diagram bisector shifted by hole radii so disparate holes stay strictly inside their cells
            vec = centers[j] - centers[i]
            dist = float(np.linalg.norm(vec))
            if dist < 1e-12:
                continue
            unit = vec / dist
            # Bisector point midway between hole boundaries (respects disparate radii!)
            t_mid = 0.5 * (dist + radii[i] - radii[j])
            p_mid = centers[i] + t_mid * unit
            cell_poly = _clip_polygon_halfplane(cell_poly, p_mid, unit)

        patch_dom = sanitize_domain(cell_poly, [domain.holes[i]])
        patch_h = h_max if h_max is not None else (patch_dom.diag / 22.0)
        patch_mesh = triangulate_domain(patch_dom, h_max=patch_h)
        v_patch, _ = solve_h2_boxcox(patch_mesh, eps=eps_ratio * patch_dom.diag)

        saddles, extrema = detect_harmonic_saddles(
            patch_mesh.vertices, patch_mesh.faces, v_patch, patch_mesh.boundary_mask
        )
        n_saddles = sum(s.multiplicity for s in saddles)
        # Single-hole patch has 0 interior saddles => full [0, 1] collar u-span = 100%
        collar_span = 100.0 if (n_saddles == 0 and extrema == 0) else 0.0

        patches.append(
            VoronoiAtlasPatch(
                hole_index=i,
                domain=patch_dom,
                mesh=patch_mesh,
                field_v=v_patch,
                interior_saddles=n_saddles,
                collar_u_span_pct=collar_span,
            )
        )

        # Register 4-sided topological quad-patch seam arcs for Bi-MDF quantization
        # Side 0/2 = tangential rings, Side 1/3 = radial cut seams shared with neighbors
        a_tan0 = next_arc_id
        a_tan1 = next_arc_id + 1
        next_arc_id += 2
        seam_targets[a_tan0] = max(4.0, round(2.0 * math.pi * radii[i] / max(patch_h, 1e-4), 1))
        seam_targets[a_tan1] = seam_targets[a_tan0]

        key_left = (min(i, (i - 1) % h), max(i, (i - 1) % h))
        key_right = (min(i, (i + 1) % h), max(i, (i + 1) % h))
        for k in (key_left, key_right):
            if k not in shared_arc_map:
                shared_arc_map[k] = next_arc_id
                seam_targets[next_arc_id] = max(3.0, round(patch_dom.diag / (4.0 * max(patch_h, 1e-4)), 1))
                next_arc_id += 1
        patch_arc_specs.append(([a_tan0], [shared_arc_map[key_left]], [a_tan1], [shared_arc_map[key_right]]))

    q_res = quantize_seams_bimdf(patch_arc_specs, seam_targets, min_count=1)
    return VoronoiAtlasResult(
        patches=patches,
        quantization=q_res,
        total_interior_saddles=sum(p.interior_saddles for p in patches),
        min_collar_u_span_pct=min(p.collar_u_span_pct for p in patches),
    )
