"""Stage 3: Quality Constrained Delaunay Triangulation with intrinsic Delaunay edge flips and branch cuts."""

from __future__ import annotations

import hashlib
import math
from collections import deque
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csc_matrix, diags
from scipy.spatial import Delaunay

from core.hygiene import PolyDomain, segments_strictly_intersect
from core.retract import MedialTree


@dataclass
class TriMesh:
    """2D triangular mesh with outer/inner boundary tags and cotangent Laplacian operators."""

    vertices: np.ndarray  # (V, 2)
    faces: np.ndarray  # (F, 3) CCW
    outer_nodes: np.ndarray  # (No,) int vertex indices on Gamma_0
    inner_nodes: np.ndarray  # (Ni,) int vertex indices on Gamma_1 (hole(s) or medial retract)
    boundary_mask: np.ndarray  # (V,) bool
    constrained_edges: set[tuple[int, int]]
    diag: float
    hole_node_groups: tuple[np.ndarray, ...] = ()

    def fingerprint(self) -> str:
        h = hashlib.sha256()
        h.update(self.vertices.tobytes())
        h.update(self.faces.tobytes())
        h.update(self.outer_nodes.tobytes())
        h.update(self.inner_nodes.tobytes())
        return h.hexdigest()[:16]

    def triangle_angles_deg(self) -> np.ndarray:
        """Return (F, 3) interior angles in degrees."""
        p0 = self.vertices[self.faces[:, 0]]
        p1 = self.vertices[self.faces[:, 1]]
        p2 = self.vertices[self.faces[:, 2]]
        e0 = p2 - p1
        e1 = p0 - p2
        e2 = p1 - p0
        l0 = np.linalg.norm(e0, axis=1)
        l1 = np.linalg.norm(e1, axis=1)
        l2 = np.linalg.norm(e2, axis=1)

        def _ang(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
            cos_v = np.clip((a * a + b * b - c * c) / np.maximum(2.0 * a * b, 1e-24), -1.0, 1.0)
            return np.degrees(np.arccos(cos_v))

        return np.column_stack([_ang(l1, l2, l0), _ang(l2, l0, l1), _ang(l0, l1, l2)])

    def min_angle_deg(self) -> float:
        return float(np.min(self.triangle_angles_deg()))

    def cotangent_laplacian(self) -> tuple[csc_matrix, csc_matrix]:
        """Assemble symmetric positive-semidefinite cotangent stiffness L and lumped mass M."""
        n = len(self.vertices)
        f = self.faces
        p0 = self.vertices[f[:, 0]]
        p1 = self.vertices[f[:, 1]]
        p2 = self.vertices[f[:, 2]]

        e0 = p2 - p1  # opposite v0
        e1 = p0 - p2  # opposite v1
        e2 = p1 - p0  # opposite v2

        # 2 * signed area (positive for CCW triangles)
        area2 = e2[:, 0] * (-e1[:, 1]) - e2[:, 1] * (-e1[:, 0])
        area = 0.5 * np.maximum(area2, 1e-24)

        # cot(angle at v0) = dot(-e1, e2) / (2*area)
        cot0 = np.sum((-e1) * e2, axis=1) / np.maximum(area2, 1e-24)
        cot1 = np.sum((-e2) * e0, axis=1) / np.maximum(area2, 1e-24)
        cot2 = np.sum((-e0) * e1, axis=1) / np.maximum(area2, 1e-24)

        w0 = 0.5 * cot0  # edge (v1, v2)
        w1 = 0.5 * cot1  # edge (v2, v0)
        w2 = 0.5 * cot2  # edge (v0, v1)

        i_idx = np.concatenate([f[:, 1], f[:, 2], f[:, 2], f[:, 0], f[:, 0], f[:, 1]])
        j_idx = np.concatenate([f[:, 2], f[:, 1], f[:, 0], f[:, 2], f[:, 1], f[:, 0]])
        vals = np.concatenate([w0, w0, w1, w1, w2, w2])

        W = csc_matrix((vals, (i_idx, j_idx)), shape=(n, n))
        deg = np.asarray(W.sum(axis=1)).ravel()
        L = diags(deg, format="csc") - W

        # Barycentric lumped mass matrix (1/3 of each incident triangle area)
        m_diag = np.zeros(n, dtype=np.float64)
        np.add.at(m_diag, f[:, 0], area / 3.0)
        np.add.at(m_diag, f[:, 1], area / 3.0)
        np.add.at(m_diag, f[:, 2], area / 3.0)
        M = diags(m_diag, format="csc")
        return L, M

    def min_offdiag_cotan_weight(self) -> float:
        """Return minimum off-diagonal cotangent weight w_ij (>= 0 guarantees discrete max principle)."""
        L, _ = self.cotangent_laplacian()
        L_coo = L.tocoo()
        off = L_coo.row != L_coo.col
        if not np.any(off):
            return 0.0
        # L_ij = -w_ij => w_ij = -L_ij
        return float(np.min(-L_coo.data[off]))


def _subdivide_ring(ring: np.ndarray, h_max: float) -> np.ndarray:
    pts: list[np.ndarray] = []
    n = len(ring)
    for i in range(n):
        a = ring[i]
        b = ring[(i + 1) % n]
        dist = float(np.linalg.norm(b - a))
        steps = max(1, int(math.ceil(dist / h_max)))
        for k in range(steps):
            pts.append(a + (k / steps) * (b - a))
    return np.asarray(pts, dtype=np.float64)


def _subdivide_medial_tree(tree: MedialTree, h_max: float) -> tuple[np.ndarray, list[tuple[int, int]]]:
    """Subdivide medial tree edges to <= h_max and return (pts, segment_pairs)."""
    if len(tree.edges) == 0:
        return tree.vertices.copy(), []
    pts = [p.copy() for p in tree.vertices]
    segs: list[tuple[int, int]] = []
    for u, v in tree.edges:
        pa, pb = tree.vertices[u], tree.vertices[v]
        dist = float(np.linalg.norm(pb - pa))
        steps = max(1, int(math.ceil(dist / h_max)))
        prev = u
        for k in range(1, steps):
            idx = len(pts)
            pts.append(pa + (k / steps) * (pb - pa))
            segs.append((prev, idx))
            prev = idx
        segs.append((prev, v))
    return np.asarray(pts, dtype=np.float64), segs


def _dist_to_points_or_segments(pts: np.ndarray, seg_pts: np.ndarray, seg_pairs: list[tuple[int, int]]) -> np.ndarray:
    if len(seg_pairs) == 0:
        d2 = np.sum((pts[:, None, :] - seg_pts[None, :, :]) ** 2, axis=2)
        return np.sqrt(np.min(d2, axis=1))
    a = seg_pts[[p[0] for p in seg_pairs]]
    b = seg_pts[[p[1] for p in seg_pairs]]
    ab = b - a
    ab_len2 = np.maximum(np.sum(ab * ab, axis=1), 1e-24)
    out = np.full(len(pts), np.inf)
    for start in range(0, len(pts), 512):
        p = pts[start : start + 512]
        ap = p[:, None, :] - a[None, :, :]
        t = np.clip(np.sum(ap * ab[None, :, :], axis=2) / ab_len2[None, :], 0.0, 1.0)
        proj = a[None, :, :] + t[:, :, None] * ab[None, :, :]
        d2 = np.sum((p[:, None, :] - proj) ** 2, axis=2)
        out[start : start + 512] = np.sqrt(np.min(d2, axis=1))
    return out


def _build_edge_to_faces(faces: np.ndarray) -> dict[tuple[int, int], list[tuple[int, int]]]:
    """Map undirected edge (min, max) -> list of (face_idx, opposite_vertex)."""
    e2f: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for fi, tri in enumerate(faces):
        v0, v1, v2 = int(tri[0]), int(tri[1]), int(tri[2])
        for a, b, opp in ((v0, v1, v2), (v1, v2, v0), (v2, v0, v1)):
            key = (a, b) if a < b else (b, a)
            e2f.setdefault(key, []).append((fi, opp))
    return e2f


def _orient2d(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    return float((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))


def _enforce_constrained_edges(
    vertices: np.ndarray, faces: np.ndarray, constrained: set[tuple[int, int]]
) -> np.ndarray:
    """Recover missing constrained edges via Lawson edge flips."""
    faces = faces.copy()
    for _ in range(8):
        e2f = _build_edge_to_faces(faces)
        missing = [e for e in constrained if e not in e2f]
        if not missing:
            break
        flipped_any = False
        for a, b in missing:
            pa, pb = vertices[a], vertices[b]
            # Find an interior edge crossing (a, b)
            for edge, adj in list(e2f.items()):
                if edge in constrained or len(adj) != 2:
                    continue
                u, v = edge
                if u in (a, b) or v in (a, b):
                    continue
                if not segments_strictly_intersect(pa, pb, vertices[u], vertices[v]):
                    continue
                (f1, k), (f2, l) = adj
                # Check strict convexity of quad (u, k, v, l)
                o1 = _orient2d(vertices[k], vertices[l], vertices[u])
                o2 = _orient2d(vertices[k], vertices[l], vertices[v])
                if o1 * o2 >= -1e-14:
                    continue
                # Ensure CCW orientation for both new triangles
                t1 = [k, l, u] if _orient2d(vertices[k], vertices[l], vertices[u]) > 0 else [l, k, u]
                t2 = [k, l, v] if _orient2d(vertices[k], vertices[l], vertices[v]) > 0 else [l, k, v]
                faces[f1] = t1
                faces[f2] = t2
                flipped_any = True
                break
        if not flipped_any:
            break
    return faces


def _intrinsic_delaunay_flips(
    vertices: np.ndarray, faces: np.ndarray, constrained: set[tuple[int, int]], max_passes: int = 30
) -> np.ndarray:
    """Flip interior edges with negative cotangent weight until all interior edges are Delaunay."""
    faces = faces.copy()
    for _ in range(max_passes):
        e2f = _build_edge_to_faces(faces)
        flipped = 0
        used_faces: set[int] = set()
        for edge, adj in e2f.items():
            if edge in constrained or len(adj) != 2:
                continue
            (f1, k), (f2, l) = adj
            if f1 in used_faces or f2 in used_faces:
                continue
            u, v = edge
            pu, pv, pk, pl = vertices[u], vertices[v], vertices[k], vertices[l]

            # cot(angle at k) + cot(angle at l)
            ku, kv = pu - pk, pv - pk
            lu, lv = pu - pl, pv - pl
            area_k = abs(ku[0] * kv[1] - ku[1] * kv[0])
            area_l = abs(lu[0] * lv[1] - lu[1] * lv[0])
            if area_k < 1e-18 or area_l < 1e-18:
                continue
            cot_sum = float(np.dot(ku, kv)) / area_k + float(np.dot(lu, lv)) / area_l
            if cot_sum >= -1e-10:
                continue

            # Check strict convexity before flipping (u,v) -> (k,l)
            o1 = _orient2d(pk, pl, pu)
            o2 = _orient2d(pk, pl, pv)
            if o1 * o2 >= -1e-14:
                continue
            t1 = [k, l, u] if o1 > 0 else [l, k, u]
            t2 = [k, l, v] if o2 > 0 else [l, k, v]
            faces[f1] = t1
            faces[f2] = t2
            used_faces.add(f1)
            used_faces.add(f2)
            flipped += 1
        if flipped == 0:
            break
    return faces


def _laplacian_smooth(
    vertices: np.ndarray, faces: np.ndarray, fixed_mask: np.ndarray, iterations: int = 5
) -> np.ndarray:
    """Smooth free interior vertices while strictly preserving positive triangle orientation."""
    verts = vertices.copy()
    n = len(verts)
    nbrs: list[set[int]] = [set() for _ in range(n)]
    v2f: list[list[int]] = [[] for _ in range(n)]
    for fi, tri in enumerate(faces):
        a, b, c = int(tri[0]), int(tri[1]), int(tri[2])
        nbrs[a].update((b, c))
        nbrs[b].update((a, c))
        nbrs[c].update((a, b))
        v2f[a].append(fi)
        v2f[b].append(fi)
        v2f[c].append(fi)

    for _ in range(iterations):
        for vi in range(n):
            if fixed_mask[vi] or not nbrs[vi]:
                continue
            target = np.mean(verts[list(nbrs[vi])], axis=0)
            old = verts[vi].copy()
            verts[vi] = 0.5 * old + 0.5 * target
            # Verify all incident triangles stay positively oriented
            ok = True
            for fi in v2f[vi]:
                t = faces[fi]
                if _orient2d(verts[t[0]], verts[t[1]], verts[t[2]]) <= 1e-12:
                    ok = False
                    break
            if not ok:
                verts[vi] = old
    return verts


def triangulate_domain(
    domain: PolyDomain,
    *,
    h_max: float | None = None,
    h_inner: float | None = None,
    medial_tree: MedialTree | None = None,
    smooth_iters: int = 5,
) -> TriMesh:
    """Build a quality intrinsic-Delaunay TriMesh over domain (with optional medial retract for h=0)."""
    if h_max is None:
        h_max = domain.diag / 28.0
    h_hole = min(h_max, h_inner) if h_inner is not None else h_max

    # 1. Discretize outer boundary
    outer_pts = _subdivide_ring(domain.outer, h_max)
    pts_list: list[np.ndarray] = [outer_pts]
    constrained: set[tuple[int, int]] = set()
    n_outer = len(outer_pts)
    for i in range(n_outer):
        a, b = i, (i + 1) % n_outer
        constrained.add((a, b) if a < b else (b, a))
    outer_nodes = np.arange(0, n_outer, dtype=np.int64)

    # 2. Discretize inner boundary (holes or medial retract)
    inner_indices: list[int] = []
    hole_groups: list[np.ndarray] = []
    offset = n_outer
    slit_pts: np.ndarray | None = None
    slit_segs: list[tuple[int, int]] = []

    if domain.num_holes > 0:
        for hole in domain.holes:
            h_pts = _subdivide_ring(hole, h_hole)
            nh = len(h_pts)
            pts_list.append(h_pts)
            for i in range(nh):
                a = offset + i
                b = offset + ((i + 1) % nh)
                constrained.add((a, b) if a < b else (b, a))
            grp = np.arange(offset, offset + nh, dtype=np.int64)
            hole_groups.append(grp)
            inner_indices.extend(range(offset, offset + nh))
            offset += nh
    elif medial_tree is not None:
        slit_pts, local_segs = _subdivide_medial_tree(medial_tree, h_max)
        ns = len(slit_pts)
        pts_list.append(slit_pts)
        for u, v in local_segs:
            a, b = offset + u, offset + v
            constrained.add((a, b) if a < b else (b, a))
            slit_segs.append((u, v))
        inner_indices.extend(range(offset, offset + ns))
        offset += ns

    # 3. Seed interior Steiner points on a staggered hex grid
    xmin, ymin, xmax, ymax = domain.bbox
    dy = h_max * math.sqrt(3.0) / 2.0
    ys = np.arange(ymin + 0.5 * dy, ymax, dy)
    grid_rows: list[np.ndarray] = []
    for r_idx, y in enumerate(ys):
        x_shift = 0.5 * h_max if (r_idx % 2 == 1) else 0.0
        xs = np.arange(xmin + x_shift, xmax, h_max)
        if len(xs) > 0:
            grid_rows.append(np.column_stack([xs, np.full_like(xs, y)]))

    if grid_rows:
        candidates = np.vstack(grid_rows)
        in_mask = domain.contains(candidates)
        candidates = candidates[in_mask]
        if len(candidates) > 0:
            d_bnd = domain.dist_to_boundary(candidates)
            keep = d_bnd >= 0.55 * h_max
            if slit_pts is not None:
                d_slit = _dist_to_points_or_segments(candidates, slit_pts, slit_segs)
                keep &= d_slit >= 0.55 * h_max
            interior_pts = candidates[keep]
            if len(interior_pts) > 0:
                pts_list.append(interior_pts)

    vertices = np.vstack(pts_list)
    n_verts = len(vertices)
    fixed_mask = np.zeros(n_verts, dtype=bool)
    fixed_mask[:offset] = True

    # 4. Delaunay triangulation + constrained edge recovery + exterior removal
    tri = Delaunay(vertices)
    faces = tri.simplices.astype(np.int64)

    # Ensure CCW orientation for all triangles
    p0, p1, p2 = vertices[faces[:, 0]], vertices[faces[:, 1]], vertices[faces[:, 2]]
    areas = (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p1[:, 1] - p0[:, 1]) * (p2[:, 0] - p0[:, 0])
    flip_mask = areas < 0
    if np.any(flip_mask):
        faces[flip_mask, 1], faces[flip_mask, 2] = faces[flip_mask, 2].copy(), faces[flip_mask, 1].copy()

    faces = _enforce_constrained_edges(vertices, faces, constrained)

    # Filter out exterior triangles (centroids outside domain)
    centroids = (vertices[faces[:, 0]] + vertices[faces[:, 1]] + vertices[faces[:, 2]]) / 3.0
    keep_f = domain.contains(centroids)
    faces = faces[keep_f]

    # 5. Smooth interior vertices & enforce intrinsic Delaunay (non-negative cotan weights)
    if smooth_iters > 0:
        vertices = _laplacian_smooth(vertices, faces, fixed_mask, iterations=smooth_iters)
    faces = _intrinsic_delaunay_flips(vertices, faces, constrained)

    inner_nodes = np.array(inner_indices, dtype=np.int64)
    boundary_mask = np.zeros(n_verts, dtype=bool)
    boundary_mask[outer_nodes] = True
    boundary_mask[inner_nodes] = True

    return TriMesh(
        vertices=vertices,
        faces=faces,
        outer_nodes=outer_nodes,
        inner_nodes=inner_nodes,
        boundary_mask=boundary_mask,
        constrained_edges=constrained,
        diag=domain.diag,
        hole_node_groups=tuple(hole_groups),
    )


def cut_annular_mesh(mesh: TriMesh) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[int]]:
    """Slice an annular mesh along a shortest interior path from Gamma_0 to Gamma_1.

    Returns (cut_vertices, cut_faces, orig_vertex_map, cut_path_orig) where vertices along the
    cut path are duplicated into left/right banks so the cut mesh is topologically a simple disk.
    """
    n = len(mesh.vertices)
    adj: list[set[int]] = [set() for _ in range(n)]
    for tri in mesh.faces:
        a, b, c = int(tri[0]), int(tri[1]), int(tri[2])
        adj[a].update((b, c))
        adj[b].update((a, c))
        adj[c].update((a, b))

    outer_set = set(int(i) for i in mesh.outer_nodes)
    inner_set = set(int(i) for i in mesh.inner_nodes)
    if not outer_set or not inner_set:
        raise ValueError("Mesh must have both outer and inner boundary nodes to build a branch cut.")

    # BFS from outer_nodes[0] to nearest inner node
    start = int(mesh.outer_nodes[0])
    parent: dict[int, int | None] = {start: None}
    q: deque[int] = deque([start])
    end_node: int | None = None
    while q:
        curr = q.popleft()
        if curr in inner_set:
            end_node = curr
            break
        for nb in adj[curr]:
            if nb not in parent:
                # Prefer not walking along outer boundary
                if nb in outer_set and curr != start:
                    continue
                parent[nb] = curr
                q.append(nb)

    if end_node is None:
        raise RuntimeError("Failed to find interior path between Gamma_0 and Gamma_1.")

    path: list[int] = []
    cur: int | None = end_node
    while cur is not None:
        path.append(cur)
        cur = parent[cur]
    path.reverse()

    # Duplicate every vertex on the cut path; assign triangles touching the path to left/right bank
    cut_edges = set()
    for a, b in zip(path[:-1], path[1:]):
        cut_edges.add((a, b) if a < b else (b, a))

    # Build dual graph of faces excluding crossings across cut_edges
    e2f = _build_edge_to_faces(mesh.faces)
    n_faces = len(mesh.faces)
    face_adj: list[list[int]] = [[] for _ in range(n_faces)]
    for edge, f_list in e2f.items():
        if edge in cut_edges or len(f_list) != 2:
            continue
        f1, f2 = f_list[0][0], f_list[1][0]
        face_adj[f1].append(f2)
        face_adj[f2].append(f1)

    # For each cut edge (path[k], path[k+1]), label the two incident faces as side +1 (left) and -1 (right)
    # Use orientation of triangle centroid relative to directed cut segment (path[k] -> path[k+1])
    path_set = set(path)
    dup_map: dict[int, int] = {}
    new_verts = list(mesh.vertices)
    orig_map = list(range(n))
    for v in path:
        dup_id = len(new_verts)
        dup_map[v] = dup_id
        new_verts.append(mesh.vertices[v].copy())
        orig_map.append(v)

    # Determine for each vertex v on the cut path which incident faces lie on the "right" bank
    # by walking around the fan of triangles around v starting from the outgoing cut edge.
    v_to_faces: dict[int, list[int]] = {v: [] for v in path}
    for fi, tri in enumerate(mesh.faces):
        for v in tri:
            iv = int(v)
            if iv in v_to_faces:
                v_to_faces[iv].append(fi)

    cut_faces = mesh.faces.copy()
    path_pos = {v: idx for idx, v in enumerate(path)}

    for vi_idx, v in enumerate(path):
        inc = v_to_faces[v]
        if not inc:
            continue
        # Partition incident faces around v into connected components across non-cut edges incident to v
        inc_set = set(inc)
        comp_id: dict[int, int] = {}
        comps: list[list[int]] = []
        for fi in inc:
            if fi in comp_id:
                continue
            cid = len(comps)
            comp: list[int] = []
            dq = deque([fi])
            comp_id[fi] = cid
            while dq:
                cf = dq.popleft()
                comp.append(cf)
                for nf in face_adj[cf]:
                    if nf in inc_set and nf not in comp_id:
                        comp_id[nf] = cid
                        dq.append(nf)
            comps.append(comp)

        if len(comps) < 2:
            continue

        # Reference direction along cut path at v
        if vi_idx < len(path) - 1:
            p_a, p_b = mesh.vertices[path[vi_idx]], mesh.vertices[path[vi_idx + 1]]
        else:
            p_a, p_b = mesh.vertices[path[vi_idx - 1]], mesh.vertices[path[vi_idx]]
        d_vec = p_b - p_a

        # Pick the component whose average centroid lies to the right (cross < 0) of d_vec
        for comp in comps:
            cent = np.mean(
                [
                    (mesh.vertices[mesh.faces[fi, 0]] + mesh.vertices[mesh.faces[fi, 1]] + mesh.vertices[mesh.faces[fi, 2]]) / 3.0
                    for fi in comp
                ],
                axis=0,
            )
            rel = cent - p_a
            side = d_vec[0] * rel[1] - d_vec[1] * rel[0]
            if side < 0:
                for fi in comp:
                    for k in range(3):
                        if cut_faces[fi, k] == v:
                            cut_faces[fi, k] = dup_map[v]

    return (
        np.asarray(new_verts, dtype=np.float64),
        cut_faces,
        np.asarray(orig_map, dtype=np.int64),
        path,
    )
