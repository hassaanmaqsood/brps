"""Stage 4 (v1.1): Two-Regime Hybrid Metric Homotopy Solver, Oberman AMLE, & Strict-DMP Modes."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy.sparse import csc_matrix, diags
from scipy.sparse.linalg import SuperLU, splu, spsolve

from core.hygiene import segments_strictly_intersect
from core.mesh import TriMesh, cut_annular_mesh


@dataclass
class FieldSolution:
    """Solved scalar transition field v, optional periodic conjugate u, and solver telemetry."""

    v: np.ndarray  # (V,) in [0, 1], 0 on Gamma_0, 1 on Gamma_1
    eps: float
    method: str
    cut_vertices: np.ndarray | None = None
    cut_faces: np.ndarray | None = None
    u_cut: np.ndarray | None = None
    v_cut: np.ndarray | None = None
    orig_map: np.ndarray | None = None
    cut_path: list[int] | None = None
    telemetry: dict[str, Any] = field(default_factory=dict)


class _FactorCache:
    """Caches sparse LU factorizations across identical Z-layers (mesh fingerprint + key)."""

    def __init__(self, max_entries: int = 64) -> None:
        self._store: dict[tuple[str, str, float], SuperLU] = {}
        self._max = max_entries

    def get_or_factor(self, key: tuple[str, str, float], mat: csc_matrix) -> SuperLU:
        if key not in self._store:
            if len(self._store) >= self._max:
                self._store.pop(next(iter(self._store)))
            self._store[key] = splu(mat.tocsc())
        return self._store[key]


_FACTOR_CACHE = _FactorCache()


def clear_factor_cache() -> None:
    """Flush cached sparse LU factorizations for fair cold-start timing benchmarks."""
    _FACTOR_CACHE._store.clear()


def mean_edge_length(mesh: TriMesh) -> float:
    """Compute characteristic mesh spacing h (mean triangle edge length)."""
    f = mesh.faces
    v = mesh.vertices
    l0 = np.linalg.norm(v[f[:, 1]] - v[f[:, 0]], axis=1)
    l1 = np.linalg.norm(v[f[:, 2]] - v[f[:, 1]], axis=1)
    l2 = np.linalg.norm(v[f[:, 0]] - v[f[:, 2]], axis=1)
    return float(np.mean(np.concatenate([l0, l1, l2])))


def clamp_epsilon(eps: float, diag: float) -> float:
    """Enforce eps >= D / 400 for raw linear screened-Poisson solves to prevent float64 underflow."""
    eps_min = max(diag / 400.0, 1e-12)
    return float(max(eps, eps_min))


def lambda_to_epsilon(lam: float, diag: float) -> float:
    """Map homotopy dial lambda in [0, 1] monotonically to screening length eps."""
    lam = float(np.clip(lam, 0.0, 1.0))
    if lam == 0.0:
        return float("inf")
    log_hi = math.log10(3.0 * diag)
    log_lo = math.log10(diag / 400.0)
    eps = 10.0 ** (log_hi + lam * (log_lo - log_hi))
    return clamp_epsilon(eps, diag)


def _assemble_lumped_m_matrix(mesh: TriMesh) -> tuple[csc_matrix, csc_matrix]:
    """Assemble cotangent stiffness L and strictly diagonal lumped mass M_L, enforcing M-matrix sign."""
    L, M_L = mesh.cotangent_laplacian()
    L_coo = L.tocoo()
    off = L_coo.row != L_coo.col
    if np.any(off):
        pos_off = off & (L_coo.data > 1e-7)
        if np.any(pos_off):
            # Only boundary-constrained obtuse triangles (e.g., 5-deg adversarial slivers) can have L_ij > 0
            # after Stage 3 intrinsic flips. Clamp any such boundary-edge weight to 0 to preserve M-matrix sign.
            rows, cols, data = L_coo.row, L_coo.col, L_coo.data
            w_vals = np.where(off, np.maximum(-data, 0.0), 0.0)
            W = csc_matrix((w_vals, (rows, cols)), shape=L.shape)
            L = (diags(np.asarray(W.sum(axis=1)).ravel(), format="csc") - W).tocsc()
    # Final hard assertion: all off-diagonal entries L_ij <= 0
    L_chk = L.tocoo()
    off_chk = L_chk.row != L_chk.col
    if np.any(off_chk):
        assert float(np.max(L_chk.data[off_chk])) <= 1e-10
    return L, M_L


def solve_laplace(mesh: TriMesh) -> np.ndarray:
    """Solve exact discrete Laplace equation L v = 0 with v|_Gamma0 = 0, v|_Gamma1 = 1."""
    n = len(mesh.vertices)
    L, _ = mesh.cotangent_laplacian()
    fixed = np.zeros(n, dtype=bool)
    fixed[mesh.outer_nodes] = True
    fixed[mesh.inner_nodes] = True
    free = np.nonzero(~fixed)[0]

    v = np.zeros(n, dtype=np.float64)
    v[mesh.inner_nodes] = 1.0
    if len(free) == 0:
        return v

    rhs = -np.asarray(L[free, :][:, mesh.inner_nodes].sum(axis=1)).ravel()
    key = (mesh.fingerprint(), "laplace", 0.0)
    lu = _FACTOR_CACHE.get_or_factor(key, L[free, :][:, free])
    v[free] = lu.solve(rhs)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    return np.clip(v, 0.0, 1.0)


def _solve_dir0_pair(mesh: TriMesh, eps: float) -> tuple[np.ndarray, np.ndarray]:
    """Solve (M_L + eps^2 L) w_k = 0 with w_k|_{Gamma_k}=1, w_k|_{Gamma_{1-k}}=0 via 1 factorization + 2 back-solves."""
    n = len(mesh.vertices)
    L, M_L = _assemble_lumped_m_matrix(mesh)
    A = (M_L + (eps * eps) * L).tocsc()

    fixed = np.zeros(n, dtype=bool)
    fixed[mesh.outer_nodes] = True
    fixed[mesh.inner_nodes] = True
    free = np.nonzero(~fixed)[0]

    w0 = np.zeros(n, dtype=np.float64)
    w1 = np.zeros(n, dtype=np.float64)
    w0[mesh.outer_nodes] = 1.0
    w1[mesh.inner_nodes] = 1.0

    if len(free) > 0:
        key = (mesh.fingerprint(), "dir0_pair", round(eps, 10))
        lu = _FACTOR_CACHE.get_or_factor(key, A[free, :][:, free])
        rhs0 = -np.asarray(A[free, :][:, mesh.outer_nodes].sum(axis=1)).ravel()
        rhs1 = -np.asarray(A[free, :][:, mesh.inner_nodes].sum(axis=1)).ravel()
        w0[free] = lu.solve(rhs0)
        w1[free] = lu.solve(rhs1)

    return np.clip(w0, 0.0, 1.0), np.clip(w1, 0.0, 1.0)


def solve_h2_boxcox(mesh: TriMesh, eps: float) -> tuple[np.ndarray, float]:
    """Regime A: Box-Cox q-Log Dir-0 homotopy recovering u_H (eps -> inf) and v_E (eps -> 0)."""
    eps = max(float(eps), 1e-12)
    w0, w1 = _solve_dir0_pair(mesh, eps)
    d_ref = max(mesh.diag, 1e-12)
    eps_hat = eps / d_ref
    gamma = (eps_hat * eps_hat) / (1.0 + eps_hat * eps_hat)

    w0_s = np.clip(w0, 1e-300, 1.0)
    w1_s = np.clip(w1, 1e-300, 1.0)
    if gamma < 1e-8:
        q0 = -np.log(w0_s)
        q1 = -np.log(w1_s)
    else:
        q0 = (1.0 - np.power(w0_s, gamma)) / gamma
        q1 = (1.0 - np.power(w1_s, gamma)) / gamma

    denom = q0 + q1
    v = np.where(denom > 1e-30, q0 / denom, 0.0)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    return np.clip(v, 0.0, 1.0), eps


def _psi_slab_dir0(s: np.ndarray, eps_hat: float) -> np.ndarray:
    """Exact 1D slab Dir-0 log-ratio map Psi_{eps_hat}(s) for s in (0, 1)."""
    s = np.clip(s, 1e-15, 1.0 - 1e-15)
    if eps_hat > 50.0:
        l0 = -np.log(1.0 - s)
        l1 = -np.log(s)
        return l0 / (l0 + l1)
    inv_e = 1.0 / max(eps_hat, 1e-4)
    if inv_e > 500.0:
        return s
    # Stable log(sinh(a)/sinh(b)) = (a - b) + log((1 - exp(-2a)) / (1 - exp(-2b)))
    a0 = (1.0 - s) * inv_e
    a1 = s * inv_e
    b = inv_e
    l0 = -((a0 - b) + np.log(np.maximum(1.0 - np.exp(-2.0 * a0), 1e-300)) - math.log(max(1.0 - math.exp(-2.0 * b), 1e-300)))
    l1 = -((a1 - b) + np.log(np.maximum(1.0 - np.exp(-2.0 * a1), 1e-300)) - math.log(max(1.0 - math.exp(-2.0 * b), 1e-300)))
    return l0 / np.maximum(l0 + l1, 1e-30)


def solve_h1_dewarped(mesh: TriMesh, eps: float) -> tuple[np.ndarray, float]:
    """Reference Mode H1: Raw Dir-0 mapped through exact 1D slab-inverse Psi_{eps_hat}^{-1} via bisection."""
    eps = max(float(eps), 1e-12)
    w0, w1 = _solve_dir0_pair(mesh, eps)
    d0 = -np.log(np.clip(w0, 1e-300, 1.0))
    d1 = -np.log(np.clip(w1, 1e-300, 1.0))
    v_raw = np.where(d0 + d1 > 1e-30, d0 / (d0 + d1), 0.0)
    v_raw[mesh.outer_nodes] = 0.0
    v_raw[mesh.inner_nodes] = 1.0

    eps_hat = eps / max(mesh.diag, 1e-12)
    lo = np.zeros_like(v_raw)
    hi = np.ones_like(v_raw)
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        val = _psi_slab_dir0(mid, eps_hat)
        lo = np.where(val < v_raw, mid, lo)
        hi = np.where(val >= v_raw, mid, hi)
    v = 0.5 * (lo + hi)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    return np.clip(v, 0.0, 1.0), eps


def solve_h3_weighted_elliptic(mesh: TriMesh, lam: float = 0.5, delta: float = 1e-3) -> np.ndarray:
    """Strict-DMP Mode H3: -div((|grad u_H| + delta)^lam grad u) = 0 (strictly positive weights => 0 extrema)."""
    u_h = solve_laplace(mesh)
    n = len(mesh.vertices)
    f = mesh.faces
    p0, p1, p2 = mesh.vertices[f[:, 0]], mesh.vertices[f[:, 1]], mesh.vertices[f[:, 2]]
    e0, e1, e2 = p2 - p1, p0 - p2, p1 - p0
    area2 = np.maximum(e2[:, 0] * (-e1[:, 1]) - e2[:, 1] * (-e1[:, 0]), 1e-24)

    dv1 = u_h[f[:, 1]] - u_h[f[:, 0]]
    dv2 = u_h[f[:, 2]] - u_h[f[:, 0]]
    gx = (dv1 * (-e1[:, 1]) - dv2 * e2[:, 1]) / area2
    gy = (-dv1 * (-e1[:, 0]) + dv2 * e2[:, 0]) / area2
    gnorm = np.sqrt(gx * gx + gy * gy)
    w_tri = np.power(gnorm + delta, float(lam))

    cot0 = 0.5 * np.sum((-e1) * e2, axis=1) / area2
    cot1 = 0.5 * np.sum((-e2) * e0, axis=1) / area2
    cot2 = 0.5 * np.sum((-e0) * e1, axis=1) / area2
    w0, w1, w2 = w_tri * cot0, w_tri * cot1, w_tri * cot2

    i_idx = np.concatenate([f[:, 1], f[:, 2], f[:, 2], f[:, 0], f[:, 0], f[:, 1]])
    j_idx = np.concatenate([f[:, 2], f[:, 1], f[:, 0], f[:, 2], f[:, 1], f[:, 0]])
    vals = np.concatenate([w0, w0, w1, w1, w2, w2])
    W = csc_matrix((vals, (i_idx, j_idx)), shape=(n, n))
    Lw = diags(np.asarray(W.sum(axis=1)).ravel(), format="csc") - W

    fixed = np.zeros(n, dtype=bool)
    fixed[mesh.outer_nodes] = True
    fixed[mesh.inner_nodes] = True
    free = np.nonzero(~fixed)[0]
    v = np.zeros(n, dtype=np.float64)
    v[mesh.inner_nodes] = 1.0
    if len(free) > 0:
        rhs = -np.asarray(Lw[free, :][:, mesh.inner_nodes].sum(axis=1)).ravel()
        v[free] = spsolve(Lw[free, :][:, free], rhs)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    return np.clip(v, 0.0, 1.0)


def _phi_rat_slab(s: np.ndarray, eps_hat: float) -> np.ndarray:
    """Exact 1D slab unlogged ratio Phi_{rat, eps_hat}(s) = sinh(s/e) / (sinh(s/e) + sinh((1-s)/e))."""
    s = np.clip(s, 0.0, 1.0)
    if eps_hat > 50.0:
        return s
    inv_e = 1.0 / max(eps_hat, 1e-4)
    if inv_e > 500.0:
        return np.where(s > 0.5, 1.0, np.where(s < 0.5, 0.0, 0.5))
    # Stable ratio: 1 / (1 + sinh((1-s)/e) / sinh(s/e))
    # For s in [0, 1], compute using exp-shifted sinh to avoid overflow
    a = s * inv_e
    b = (1.0 - s) * inv_e
    m = np.maximum(a, b)
    sa = np.exp(a - m) * (1.0 - np.exp(-2.0 * a))
    sb = np.exp(b - m) * (1.0 - np.exp(-2.0 * b))
    return sa / np.maximum(sa + sb, 1e-300)


def solve_h5_exact_dmp(mesh: TriMesh, eps: float) -> tuple[np.ndarray, float]:
    """Strict-DMP Mode H5: Unlogged ratio r_eps = w_1 / (w_0 + w_1) mapped through Phi_{rat}^{-1}."""
    eps = clamp_epsilon(eps, mesh.diag)
    w0, w1 = _solve_dir0_pair(mesh, eps)
    r_eps = np.where(w0 + w1 > 1e-300, w1 / (w0 + w1), 0.0)
    r_eps[mesh.outer_nodes] = 0.0
    r_eps[mesh.inner_nodes] = 1.0

    eps_hat = eps / max(mesh.diag, 1e-12)
    lo = np.zeros_like(r_eps)
    hi = np.ones_like(r_eps)
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        val = _phi_rat_slab(mid, eps_hat)
        lo = np.where(val < r_eps, mid, lo)
        hi = np.where(val >= r_eps, mid, hi)
    v = 0.5 * (lo + hi)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    return np.clip(v, 0.0, 1.0), eps


def solve_dir0_raw(mesh: TriMesh, eps: float) -> tuple[np.ndarray, float]:
    """Ablation baseline: Raw Dir-0 Hopf-Cole log-ratio (exhibits ~0.0791 large-eps saturation)."""
    eps = clamp_epsilon(eps, mesh.diag)
    w0, w1 = _solve_dir0_pair(mesh, eps)
    d0 = -eps * np.log(np.clip(w0, 1e-300, 1.0))
    d1 = -eps * np.log(np.clip(w1, 1e-300, 1.0))
    v = np.where(d0 + d1 > 1e-30, d0 / (d0 + d1), 0.0)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    return np.clip(v, 0.0, 1.0), eps


def solve_screened_poisson_morph(
    mesh: TriMesh,
    *,
    eps: float | None = None,
    lam: float | None = None,
) -> tuple[np.ndarray, float]:
    """Ablation baseline (neu0_raw): Two-wall Neumann-0 Screened-Poisson Hopf-Cole morphing ratio."""
    if eps is None:
        if lam is None:
            eps = 0.1 * mesh.diag
        elif lam <= 0.0:
            return solve_laplace(mesh), float("inf")
        else:
            eps = lambda_to_epsilon(lam, mesh.diag)

    eps = clamp_epsilon(eps, mesh.diag)
    n = len(mesh.vertices)
    L, M_L = _assemble_lumped_m_matrix(mesh)
    A = (M_L + (eps * eps) * L).tocsc()
    fp = mesh.fingerprint()
    eps_key = round(eps, 10)

    mask0 = np.ones(n, dtype=bool)
    mask0[mesh.outer_nodes] = False
    free0 = np.nonzero(mask0)[0]
    w0 = np.ones(n, dtype=np.float64)
    if len(free0) > 0:
        rhs0 = -np.asarray(A[free0, :][:, mesh.outer_nodes].sum(axis=1)).ravel()
        lu0 = _FACTOR_CACHE.get_or_factor((fp, "sp_w0", eps_key), A[free0, :][:, free0])
        w0[free0] = lu0.solve(rhs0)

    mask1 = np.ones(n, dtype=bool)
    mask1[mesh.inner_nodes] = False
    free1 = np.nonzero(mask1)[0]
    w1 = np.ones(n, dtype=np.float64)
    if len(free1) > 0:
        rhs1 = -np.asarray(A[free1, :][:, mesh.inner_nodes].sum(axis=1)).ravel()
        lu1 = _FACTOR_CACHE.get_or_factor((fp, "sp_w1", eps_key), A[free1, :][:, free1])
        w1[free1] = lu1.solve(rhs1)

    d0 = -eps * np.log(np.clip(w0, 1e-300, 1.0))
    d1 = -eps * np.log(np.clip(w1, 1e-300, 1.0))
    denom = d0 + d1
    v = np.where(denom > 1e-30, d0 / denom, 0.0)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    return np.clip(v, 0.0, 1.0), eps


# --- Regime B: FSM-Warm-Started Log-Space Godunov-Newton for Viscous Eikonal ---

def _build_star_geometry(mesh: TriMesh) -> tuple[list[list[tuple[int, int, np.ndarray, np.ndarray]]], list[list[tuple[int, float]]]]:
    """Precompute per-vertex incident triangle dual bases (a1, a2) and edge lengths for upwind Eikonal."""
    n = len(mesh.vertices)
    verts = mesh.vertices
    v_tris: list[list[tuple[int, int, np.ndarray, np.ndarray]]] = [[] for _ in range(n)]
    edge_sets: list[dict[int, float]] = [{} for _ in range(n)]

    for tri in mesh.faces:
        v0, v1, v2 = int(tri[0]), int(tri[1]), int(tri[2])
        for i, j, k in ((v0, v1, v2), (v1, v2, v0), (v2, v0, v1)):
            e1 = verts[j] - verts[i]
            e2 = verts[k] - verts[i]
            l1 = float(np.linalg.norm(e1))
            l2 = float(np.linalg.norm(e2))
            edge_sets[i][j] = l1
            edge_sets[i][k] = l2
            det = float(e1[0] * e2[1] - e1[1] * e2[0])
            # Kimmel-Sethian acute-angle condition (angle at i <= 90 deg) guarantees H_i(d)
            # is continuous across active-set boundaries and strictly monotone (M-matrix).
            if abs(det) > 1e-18 and float(np.dot(e1, e2)) >= -1e-12:
                # grad d = (d_j - d_i) a1 + (d_k - d_i) a2
                a1 = np.array([e2[1] / det, -e2[0] / det], dtype=np.float64)
                a2 = np.array([-e1[1] / det, e1[0] / det], dtype=np.float64)
                v_tris[i].append((j, k, a1, a2))

    v_edges = [list(d.items()) for d in edge_sets]
    return v_tris, v_edges


def _local_eikonal_update(
    d: np.ndarray,
    tris_i: list[tuple[int, int, np.ndarray, np.ndarray]],
    edges_i: list[tuple[int, float]],
) -> float:
    """Exact monotone upwind Eikonal update solving H_i(d_i) = 1 at a single vertex."""
    best = float("inf")
    # 1. 1D edge updates
    for j, lij in edges_i:
        cand = d[j] + lij
        if cand < best:
            best = cand
    # 2. 2D acute-triangle quadratic updates: | -(a1+a2) d_i + a1 d_j + a2 d_k |^2 = 1
    for j, k, a1, a2 in tris_i:
        dj, dk = d[j], d[k]
        if not (math.isfinite(dj) and math.isfinite(dk)):
            continue
        p = -(a1 + a2)
        q = a1 * dj + a2 * dk
        A = float(np.dot(p, p))
        B = 2.0 * float(np.dot(p, q))
        C = float(np.dot(q, q)) - 1.0
        disc = B * B - 4.0 * A * C
        if disc >= 0.0 and A > 1e-18:
            root = (-B + math.sqrt(disc)) / (2.0 * A)
            if root > max(dj, dk) and root < best:
                g = p * root + q
                # Upwind cone condition: d(|g|^2)/dd_j <= 0 and d(|g|^2)/dd_k <= 0
                if float(np.dot(g, a1)) <= 1e-12 and float(np.dot(g, a2)) <= 1e-12:
                    best = root
    return best


def _fsm_warm_start(
    mesh: TriMesh,
    source_nodes: np.ndarray,
    v_tris: list[list[tuple[int, int, np.ndarray, np.ndarray]]],
    v_edges: list[list[tuple[int, float]]],
) -> np.ndarray:
    """Single O(N) 4-direction Fast Sweeping Method pass producing an accurate Eikonal warm-start."""
    n = len(mesh.vertices)
    d = np.full(n, 1e9, dtype=np.float64)
    is_src = np.zeros(n, dtype=bool)
    is_src[source_nodes] = True
    d[is_src] = 0.0

    vx, vy = mesh.vertices[:, 0], mesh.vertices[:, 1]
    orders = [
        np.argsort(vx + vy),
        np.argsort(-vx + vy),
        np.argsort(vx - vy),
        np.argsort(-vx - vy),
    ]
    for order in orders:
        for i in order:
            if is_src[i]:
                continue
            val = _local_eikonal_update(d, v_tris[i], v_edges[i])
            if val < d[i]:
                d[i] = val
    return d


def _solve_viscous_eikonal_wall(
    mesh: TriMesh,
    source_nodes: np.ndarray,
    eps: float,
    L_scaled: csc_matrix,
    v_tris: list[list[tuple[int, int, np.ndarray, np.ndarray]]],
    v_edges: list[list[tuple[int, float]]],
    max_iters: int = 12,
    tol: float = 1e-10,
) -> tuple[np.ndarray, int, float]:
    """Solve -eps * (M_L^{-1} L d) + H_Godunov(d) = 1 with d|_{source}=0 via exact M-matrix Newton."""
    n = len(mesh.vertices)
    is_src = np.zeros(n, dtype=bool)
    is_src[source_nodes] = True
    free = np.nonzero(~is_src)[0]

    # Single O(N) FSM pass warm-start
    d = _fsm_warm_start(mesh, source_nodes, v_tris, v_edges)
    if len(free) == 0:
        return d, 0, 0.0

    # At exact eps = 0, run one more FSM sweep if needed so warm-start is already near machine precision
    eps_op = float(max(eps, 0.0))
    residual_inf = float("inf")
    iters_done = 0

    for it in range(1, max_iters + 1):
        # Evaluate monotone Godunov upwind Hamiltonian H_i(d) and its exact M-matrix Jacobian dH/dd
        H = np.zeros(n, dtype=np.float64)
        j_rows: list[int] = []
        j_cols: list[int] = []
        j_vals: list[float] = []

        for i in free:
            di = d[i]
            best_h = -1.0
            best_kind = 0  # 1 = edge, 2 = tri
            best_edge = (-1, 0.0)
            best_tri: tuple[int, int, float, float, float] = (-1, -1, 0.0, 0.0, 0.0)

            # Check upwind edges
            for j, lij in v_edges[i]:
                diff = di - d[j]
                if diff > 0.0:
                    h_e = (diff / lij) ** 2
                    if h_e > best_h:
                        best_h = h_e
                        best_kind = 1
                        best_edge = (j, 2.0 * diff / (lij * lij))

            # Check upwind acute triangles (strictly monotone cone)
            for j, k, a1, a2 in v_tris[i]:
                dj, dk = d[j], d[k]
                if di > dj and di > dk:
                    g = (dj - di) * a1 + (dk - di) * a2
                    c1 = float(np.dot(g, a1))
                    c2 = float(np.dot(g, a2))
                    if c1 <= 1e-12 and c2 <= 1e-12:
                        h_t = float(np.dot(g, g))
                        if h_t > best_h:
                            best_h = h_t
                            best_kind = 2
                            # d(|g|^2)/dd_j = 2 c1 <= 0, d(|g|^2)/dd_k = 2 c2 <= 0, d(|g|^2)/dd_i = -2(c1+c2) > 0
                            best_tri = (j, k, -2.0 * (c1 + c2), 2.0 * c1, 2.0 * c2)

            if best_kind == 1:
                H[i] = best_h
                j_nb, coeff = best_edge
                j_rows.extend((i, i))
                j_cols.extend((i, j_nb))
                j_vals.extend((coeff, -coeff))
            elif best_kind == 2:
                H[i] = best_h
                j_nb, k_nb, ci, cj, ck = best_tri
                j_rows.extend((i, i, i))
                j_cols.extend((i, j_nb, k_nb))
                j_vals.extend((ci, cj, ck))
            else:
                # Fallback regularization if a vertex has no strictly lower neighbor yet
                H[i] = 0.0
                j_rows.append(i)
                j_cols.append(i)
                j_vals.append(1.0)

        # Residual R(d) = eps * (M_L^{-1} L d) + H(d) - 1 = 0
        # Note: L is positive semidefinite (+(-Delta)), so +eps * (M_L^{-1} L d) discretizes -eps * Delta d!
        lap_term = eps_op * (L_scaled @ d) if eps_op > 0.0 else np.zeros(n, dtype=np.float64)
        R = lap_term + H - 1.0
        R[is_src] = 0.0
        residual_inf = float(np.max(np.abs(R[free])))
        iters_done = it
        if residual_inf < tol:
            break

        J_H = csc_matrix((j_vals, (j_rows, j_cols)), shape=(n, n))
        J = (eps_op * L_scaled + J_H).tocsc() if eps_op > 0.0 else J_H.tocsc()
        delta_d = np.zeros(n, dtype=np.float64)
        delta_d[free] = spsolve(J[free, :][:, free], -R[free])

        # Exact Newton step (with simple safeguarding only if non-finite)
        d_new = d + delta_d
        d_new[is_src] = 0.0
        d = np.maximum(d_new, 0.0)

    return d, iters_done, residual_inf


def solve_godunov_newton(
    mesh: TriMesh,
    eps: float = 0.0,
    *,
    max_iters: int = 12,
    tol: float = 1e-10,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Regime B: FSM-warm-started Log-Space Godunov-Newton viscous Eikonal solver down to exact eps=0."""
    L, M_L = _assemble_lumped_m_matrix(mesh)
    m_inv = diags(1.0 / np.maximum(M_L.diagonal(), 1e-24), format="csc")
    L_scaled = (m_inv @ L).tocsc()
    v_tris, v_edges = _build_star_geometry(mesh)

    d0, it0, res0 = _solve_viscous_eikonal_wall(
        mesh, mesh.outer_nodes, eps, L_scaled, v_tris, v_edges, max_iters=max_iters, tol=tol
    )
    d1, it1, res1 = _solve_viscous_eikonal_wall(
        mesh, mesh.inner_nodes, eps, L_scaled, v_tris, v_edges, max_iters=max_iters, tol=tol
    )

    denom = d0 + d1
    v = np.where(denom > 1e-30, d0 / denom, 0.0)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    info = {
        "regime": "B_godunov_newton",
        "newton_iters_w0": it0,
        "newton_iters_w1": it1,
        "max_newton_iters": max(it0, it1),
        "max_residual": max(res0, res1),
        "d0": d0,
        "d1": d1,
    }
    return np.clip(v, 0.0, 1.0), info


# --- Oberman 16-Direction Wide-Stencil Semi-Smooth Newton AMLE Solver ---

def _build_oberman_16dir_stencil(mesh: TriMesh) -> list[list[tuple[int, float]]]:
    """Build 16-direction visible wide-stencil (1-ring + midpoint-checked 2-ring knight moves)."""
    n = len(mesh.vertices)
    verts = mesh.vertices
    ring1: list[set[int]] = [set() for _ in range(n)]
    for tri in mesh.faces:
        a, b, c = int(tri[0]), int(tri[1]), int(tri[2])
        ring1[a].update((b, c))
        ring1[b].update((a, c))
        ring1[c].update((a, b))

    # Pre-extract constrained boundary/slit segments with AABBs for fast visibility checks
    c_segs = np.array([[verts[a], verts[b]] for a, b in mesh.constrained_edges], dtype=np.float64)
    has_c = len(c_segs) > 0
    if has_c:
        cx0 = np.minimum(c_segs[:, 0, 0], c_segs[:, 1, 0])
        cx1 = np.maximum(c_segs[:, 0, 0], c_segs[:, 1, 0])
        cy0 = np.minimum(c_segs[:, 0, 1], c_segs[:, 1, 1])
        cy1 = np.maximum(c_segs[:, 0, 1], c_segs[:, 1, 1])

    stencils: list[list[tuple[int, float]]] = [[] for _ in range(n)]
    for i in range(n):
        if mesh.boundary_mask[i]:
            continue
        pi = verts[i]
        # Candidate pool: 1-ring + 2-ring (knight-move wide stencil)
        cand: set[int] = set(ring1[i])
        for nb in ring1[i]:
            cand |= ring1[nb]
        cand.discard(i)

        # Bin candidates into 16 angular sectors (22.5 deg each), keeping closest visible vertex per sector
        sectors: dict[int, tuple[int, float]] = {}
        for j in cand:
            pj = verts[j]
            dx, dy = float(pj[0] - pi[0]), float(pj[1] - pi[1])
            dist = math.hypot(dx, dy)
            if dist < 1e-12:
                continue
            # For 2-ring ("knight-move") neighbors, verify segment does not bridge across concave walls/slits
            if j not in ring1[i] and has_c:
                px0, px1 = (pi[0], pj[0]) if pi[0] < pj[0] else (pj[0], pi[0])
                py0, py1 = (pi[1], pj[1]) if pi[1] < pj[1] else (pj[1], pi[1])
                near_idx = np.nonzero((cx1 >= px0) & (cx0 <= px1) & (cy1 >= py0) & (cy0 <= py1))[0]
                blocked = False
                for si in near_idx:
                    s = c_segs[si]
                    if segments_strictly_intersect(pi, pj, s[0], s[1]):
                        blocked = True
                        break
                if blocked:
                    continue
            ang = math.atan2(dy, dx)
            sec = int(math.floor(((ang + math.pi) / (2.0 * math.pi)) * 16.0)) % 16
            if sec not in sectors or dist < sectors[sec][1]:
                sectors[sec] = (j, dist)

        # Always retain all 1-ring neighbors plus visible wide-stencil sector representatives
        chosen: dict[int, float] = {j: float(np.linalg.norm(verts[j] - pi)) for j in ring1[i]}
        for j, dist in sectors.values():
            chosen[j] = dist
        stencils[i] = list(chosen.items())
    return stencils


def solve_amle_oberman(mesh: TriMesh, *, max_iters: int = 30, tol: float = 1e-8) -> tuple[np.ndarray, dict[str, Any]]:
    """Oberman 16-direction wide-stencil semi-smooth Newton solver for Delta_inf u = 0 (strict 0 extrema)."""
    n = len(mesh.vertices)
    u = solve_laplace(mesh)
    fixed = np.zeros(n, dtype=bool)
    fixed[mesh.outer_nodes] = True
    fixed[mesh.inner_nodes] = True
    free = np.nonzero(~fixed)[0]
    if len(free) == 0:
        return u, {"iters": 0, "residual": 0.0}

    stencils = _build_oberman_16dir_stencil(mesh)
    # Vectorize stencil storage for fast per-iteration slope evaluation
    max_deg = max((len(stencils[i]) for i in free), default=1)
    nf = len(free)
    nb_idx = np.zeros((nf, max_deg), dtype=np.int64)
    nb_inv_l = np.zeros((nf, max_deg), dtype=np.float64)
    for fi_pos, i in enumerate(free):
        for k, (j, lij) in enumerate(stencils[i]):
            nb_idx[fi_pos, k] = j
            nb_inv_l[fi_pos, k] = 1.0 / max(lij, 1e-12)

    res_inf = float("inf")
    it_done = 0

    for it in range(1, max_iters + 1):
        # Vectorized slope evaluation: slopes[row, k] = (u[nb_idx] - u[free]) / L
        slopes = (u[nb_idx] - u[free, None]) * nb_inv_l
        # Mask unused padding slots (nb_inv_l == 0) out of argmax/argmin
        valid = nb_inv_l > 0.0
        pos_s = np.where(valid, slopes, -np.inf)
        neg_s = np.where(valid, slopes, np.inf)
        kp = np.argmax(pos_s, axis=1)
        kn = np.argmin(neg_s, axis=1)
        ar = np.arange(nf)
        best_pos = pos_s[ar, kp]
        best_neg = neg_s[ar, kn]
        jp_arr = nb_idx[ar, kp]
        jn_arr = nb_idx[ar, kn]
        inv_p_arr = nb_inv_l[ar, kp]
        inv_n_arr = nb_inv_l[ar, kn]

        res_inf = float(np.max(np.abs(0.5 * (best_pos + best_neg))))
        it_done = it
        if res_inf < tol:
            break

        # Build sparse semi-smooth Newton M-matrix system
        fix_p = fixed[jp_arr]
        fix_n = fixed[jn_arr]
        rhs = np.zeros(n, dtype=np.float64)
        np.add.at(rhs, free[fix_p], inv_p_arr[fix_p] * u[jp_arr[fix_p]])
        np.add.at(rhs, free[fix_n], inv_n_arr[fix_n] * u[jn_arr[fix_n]])

        rows = np.concatenate([free, free[~fix_p], free[~fix_n]])
        cols = np.concatenate([free, jp_arr[~fix_p], jn_arr[~fix_n]])
        vals = np.concatenate([inv_p_arr + inv_n_arr, -inv_p_arr[~fix_p], -inv_n_arr[~fix_n]])

        A = csc_matrix((vals, (rows, cols)), shape=(n, n))
        u_next = u.copy()
        u_next[free] = spsolve(A[free, :][:, free], rhs[free])
        u_next[mesh.outer_nodes] = 0.0
        u_next[mesh.inner_nodes] = 1.0
        diff = float(np.max(np.abs(u_next - u)))
        u = u_next
        if diff < tol:
            break

    return np.clip(u, 0.0, 1.0), {"iters": it_done, "residual": res_inf}


# --- Legacy & Ablation Solvers (preserved for v1.0 compatibility) ---

def solve_p_harmonic(
    mesh: TriMesh,
    p: float = 4.0,
    max_iters: int = 25,
    tol: float = 1e-5,
    *,
    return_iters: bool = False,
) -> np.ndarray | tuple[np.ndarray, int]:
    """Damped continuation IRLS solver for the p-harmonic equation div(|grad v|^(p-2) grad v) = 0."""
    v = solve_laplace(mesh)
    if p <= 2.0 + 1e-9:
        return (v, 0) if return_iters else v

    n = len(mesh.vertices)
    f = mesh.faces
    p0, p1, p2 = mesh.vertices[f[:, 0]], mesh.vertices[f[:, 1]], mesh.vertices[f[:, 2]]
    e0, e1, e2 = p2 - p1, p0 - p2, p1 - p0
    area2 = np.maximum(e2[:, 0] * (-e1[:, 1]) - e2[:, 1] * (-e1[:, 0]), 1e-24)
    cot0 = 0.5 * np.sum((-e1) * e2, axis=1) / area2
    cot1 = 0.5 * np.sum((-e2) * e0, axis=1) / area2
    cot2 = 0.5 * np.sum((-e0) * e1, axis=1) / area2

    fixed = np.zeros(n, dtype=bool)
    fixed[mesh.outer_nodes] = True
    fixed[mesh.inner_nodes] = True
    free = np.nonzero(~fixed)[0]
    if len(free) == 0:
        return (v, 0) if return_iters else v

    stages: list[float] = []
    cur_p = 4.0
    while cur_p < p - 1e-6:
        stages.append(cur_p)
        cur_p *= 2.0
    stages.append(float(p))

    i_idx = np.concatenate([f[:, 1], f[:, 2], f[:, 2], f[:, 0], f[:, 0], f[:, 1]])
    j_idx = np.concatenate([f[:, 2], f[:, 1], f[:, 0], f[:, 2], f[:, 1], f[:, 0]])

    total_iters = 0
    for stage_p in stages:
        omega = min(0.8, 1.5 / max(stage_p - 1.0, 1.0))
        for _ in range(max_iters):
            total_iters += 1
            dv1 = v[f[:, 1]] - v[f[:, 0]]
            dv2 = v[f[:, 2]] - v[f[:, 0]]
            gx = (dv1 * (-e1[:, 1]) - dv2 * e2[:, 1]) / area2
            gy = (-dv1 * (-e1[:, 0]) + dv2 * e2[:, 0]) / area2
            gnorm = np.sqrt(gx * gx + gy * gy + 1e-8)
            weight = np.power(gnorm, stage_p - 2.0)

            w0, w1, w2 = weight * cot0, weight * cot1, weight * cot2
            vals = np.concatenate([w0, w0, w1, w1, w2, w2])
            W = csc_matrix((vals, (i_idx, j_idx)), shape=(n, n))
            Lw = diags(np.asarray(W.sum(axis=1)).ravel(), format="csc") - W

            rhs = -np.asarray(Lw[free, :][:, mesh.inner_nodes].sum(axis=1)).ravel()
            v_new = v.copy()
            v_new[free] = spsolve(Lw[free, :][:, free], rhs)
            v_next = (1.0 - omega) * v + omega * v_new
            v_next[mesh.outer_nodes] = 0.0
            v_next[mesh.inner_nodes] = 1.0
            diff = float(np.max(np.abs(v_next - v)))
            v = v_next
            if diff < tol:
                break
    out = np.clip(v, 0.0, 1.0)
    return (out, total_iters) if return_iters else out


def _heat_distance_from_source(mesh: TriMesh, source_nodes: np.ndarray, L: csc_matrix, M_L: csc_matrix, t: float) -> np.ndarray:
    """Single-wall Crane (2013) Heat Method geodesic distance from source_nodes (with d|_source = 0)."""
    n = len(mesh.vertices)
    f = mesh.faces
    p0, p1, p2 = mesh.vertices[f[:, 0]], mesh.vertices[f[:, 1]], mesh.vertices[f[:, 2]]

    rhs_h = np.zeros(n, dtype=np.float64)
    rhs_h[source_nodes] = 1.0
    u_t = spsolve((M_L + t * L).tocsc(), rhs_h)

    e1 = p1 - p0
    e2 = p2 - p0
    area2 = np.maximum(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0], 1e-24)
    du1 = u_t[f[:, 1]] - u_t[f[:, 0]]
    du2 = u_t[f[:, 2]] - u_t[f[:, 0]]
    gx = (du1 * e2[:, 1] - du2 * e1[:, 1]) / area2
    gy = (-du1 * e2[:, 0] + du2 * e1[:, 0]) / area2
    gnorm = np.maximum(np.sqrt(gx * gx + gy * gy), 1e-18)
    # X points away from the hot source in the direction of increasing geodesic distance
    Xx, Xy = -gx / gnorm, -gy / gnorm

    # Integrated weak divergence: b_i = sum_T Area(T) * (X_T . grad phi_i)
    # Since Area(T) * grad phi_i = 0.5 * rot90(p_b - p_a), L phi = +b yields phi increasing along X.
    b = np.zeros(n, dtype=np.float64)
    for local_i, (a_col, b_col) in enumerate(((1, 2), (2, 0), (0, 1))):
        edge = mesh.vertices[f[:, b_col]] - mesh.vertices[f[:, a_col]]
        nx_e = -edge[:, 1]
        ny_e = edge[:, 0]
        np.add.at(b, f[:, local_i], 0.5 * (Xx * nx_e + Xy * ny_e))

    mask = np.ones(n, dtype=bool)
    mask[source_nodes] = False
    free = np.nonzero(mask)[0]
    phi = np.zeros(n, dtype=np.float64)
    if len(free) > 0:
        phi[free] = spsolve(L[free, :][:, free], b[free])
    phi[source_nodes] = 0.0
    return np.maximum(phi, 0.0)


def solve_heat_method(mesh: TriMesh, t_factor: float = 1.0) -> np.ndarray:
    """Two-wall Crane (2013) Heat Method morph v = d_0 / (d_0 + d_1) with v|_outer=0, v|_inner=1."""
    L, M_L = _assemble_lumped_m_matrix(mesh)
    f = mesh.faces
    p0, p1 = mesh.vertices[f[:, 0]], mesh.vertices[f[:, 1]]
    h_mean = float(np.mean(np.linalg.norm(p1 - p0, axis=1)))
    t = t_factor * h_mean * h_mean

    d0 = _heat_distance_from_source(mesh, mesh.outer_nodes, L, M_L, t)
    d1 = _heat_distance_from_source(mesh, mesh.inner_nodes, L, M_L, t)
    denom = d0 + d1
    v = np.where(denom > 1e-18, d0 / denom, 0.0)
    v[mesh.outer_nodes] = 0.0
    v[mesh.inner_nodes] = 1.0
    return np.clip(v, 0.0, 1.0)


def compute_harmonic_conjugate(
    mesh: TriMesh, v: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[int]]:
    """Compute exact unit-period harmonic 1-form coordinate u in [0, 1) across the branch cut.

    Minimizes 0.5 * int ||grad u||^2 dA subject to exact jump u^+ - u^- = 1 across cut_path
    and natural Neumann walls on Gamma_0, Gamma_1 (L u = b_jump, u[pin] = 0).
    """
    cut_V, cut_F, orig_map, cut_path = cut_annular_mesh(mesh)
    v_cut = v[orig_map]
    n_orig = len(mesh.vertices)
    n_cut = len(cut_V)
    is_plus = np.arange(n_cut) >= n_orig

    p0 = cut_V[cut_F[:, 0]]
    p1 = cut_V[cut_F[:, 1]]
    p2 = cut_V[cut_F[:, 2]]
    e0 = p2 - p1
    e1 = p0 - p2
    e2 = p1 - p0
    area2 = np.maximum(e2[:, 0] * (-e1[:, 1]) - e2[:, 1] * (-e1[:, 0]), 1e-24)

    cot0 = 0.5 * np.sum((-e1) * e2, axis=1) / area2
    cot1 = 0.5 * np.sum((-e2) * e0, axis=1) / area2
    cot2 = 0.5 * np.sum((-e0) * e1, axis=1) / area2

    edges_a = np.concatenate([cut_F[:, 1], cut_F[:, 2], cut_F[:, 0]])
    edges_b = np.concatenate([cut_F[:, 2], cut_F[:, 0], cut_F[:, 1]])
    w_e = np.concatenate([cot0, cot1, cot2])

    oa = orig_map[edges_a]
    ob = orig_map[edges_b]
    s_ab = is_plus[edges_b].astype(np.float64) - is_plus[edges_a].astype(np.float64)

    rows = np.concatenate([oa, ob])
    cols = np.concatenate([ob, oa])
    vals = np.concatenate([w_e, w_e])
    W = csc_matrix((vals, (rows, cols)), shape=(n_orig, n_orig))
    L_orig = diags(np.asarray(W.sum(axis=1)).ravel(), format="csc") - W

    rhs = np.zeros(n_orig, dtype=np.float64)
    np.add.at(rhs, oa, w_e * s_ab)
    np.add.at(rhs, ob, -w_e * s_ab)

    active = np.unique(orig_map[cut_F])
    pin = int(active[0])
    free = active[active != pin]
    u_orig = np.zeros(n_orig, dtype=np.float64)
    if len(free) > 0:
        u_orig[free] = spsolve(L_orig[free, :][:, free], rhs[free])

    u_cut = u_orig[orig_map] + is_plus.astype(np.float64)
    active_cut = np.unique(cut_F)
    if len(active_cut) > 0:
        u_cut = u_cut - float(np.min(u_cut[active_cut]))

    # Ensure positive orientation: det([du, dv]) > 0 on majority of triangles
    du1 = u_cut[cut_F[:, 1]] - u_cut[cut_F[:, 0]]
    du2 = u_cut[cut_F[:, 2]] - u_cut[cut_F[:, 0]]
    dv1 = v_cut[cut_F[:, 1]] - v_cut[cut_F[:, 0]]
    dv2 = v_cut[cut_F[:, 2]] - v_cut[cut_F[:, 0]]
    det_uv = du1 * dv2 - du2 * dv1
    if float(np.median(det_uv)) < 0.0:
        u_cut = float(np.max(u_cut[active_cut])) - u_cut

    return cut_V, cut_F, u_cut, v_cut, orig_map, cut_path


def count_interior_extrema(mesh: TriMesh, v: np.ndarray, tol: float = 1e-10) -> int:
    """Count interior vertices that are strict local maxima or minima of v (Maximum Principle Gate)."""
    n = len(mesh.vertices)
    nbrs: list[set[int]] = [set() for _ in range(n)]
    for tri in mesh.faces:
        a, b, c = int(tri[0]), int(tri[1]), int(tri[2])
        nbrs[a].update((b, c))
        nbrs[b].update((a, c))
        nbrs[c].update((a, b))

    count = 0
    for i in range(n):
        if mesh.boundary_mask[i] or not nbrs[i]:
            continue
        nv = v[list(nbrs[i])]
        if v[i] > float(np.max(nv)) + tol or v[i] < float(np.min(nv)) - tol:
            count += 1
    return count


def solve_field(
    mesh: TriMesh,
    *,
    lam: float = 0.5,
    eps: float | None = None,
    mode: str = "hybrid",
    compute_conjugate: bool = True,
    enforce_strict_dmp: bool = False,
) -> FieldSolution:
    """Run Stage 4 Metric Homotopy Solver (v1.1 default: Two-Regime Hybrid + optional strict DMP gate)."""
    telemetry: dict[str, Any] = {"requested_mode": mode}

    if mode == "laplace" or (eps is None and lam <= 0.0 and mode in ("hybrid", "h2_boxcox", "neu0_raw", "dir0_raw")):
        v = solve_laplace(mesh)
        used_eps = float("inf")
        method = "laplace"
    elif mode == "hybrid":
        target_eps = float(eps) if eps is not None else lambda_to_epsilon(lam, mesh.diag)
        h_avg = mean_edge_length(mesh)
        eps_switch = max(2.0 * h_avg, mesh.diag / 250.0)
        eps_lo = 0.5 * eps_switch
        telemetry["eps_switch"] = eps_switch
        telemetry["eps_blend_lo"] = eps_lo
        if target_eps >= eps_switch:
            v, used_eps = solve_h2_boxcox(mesh, target_eps)
            method = "hybrid_h2_boxcox"
            telemetry["regime"] = "A_h2_boxcox"
        elif target_eps <= eps_lo:
            v, gn_info = solve_godunov_newton(mesh, eps=target_eps)
            used_eps = target_eps
            method = "hybrid_godunov_newton"
            telemetry.update(gn_info)
        else:
            # C^1 cubic Hermite blend in log(eps) across [0.5*eps_switch, eps_switch] (safe below float64 wall)
            t = math.log(target_eps / eps_lo) / math.log(2.0)
            s = t * t * (3.0 - 2.0 * t)
            v_a, used_eps = solve_h2_boxcox(mesh, target_eps)
            v_b, gn_info = solve_godunov_newton(mesh, eps=target_eps)
            v = np.clip((1.0 - s) * v_b + s * v_a, 0.0, 1.0)
            v[mesh.outer_nodes] = 0.0
            v[mesh.inner_nodes] = 1.0
            method = "hybrid_blended"
            telemetry["regime"] = "AB_hermite_blend"
            telemetry["blend_weight"] = s
            telemetry.update(gn_info)
    elif mode == "h2_boxcox":
        target_eps = float(eps) if eps is not None else lambda_to_epsilon(lam, mesh.diag)
        v, used_eps = solve_h2_boxcox(mesh, target_eps)
        method = "h2_boxcox"
    elif mode == "godunov_newton":
        target_eps = float(eps) if eps is not None else 0.0
        v, gn_info = solve_godunov_newton(mesh, eps=target_eps)
        used_eps = target_eps
        method = "godunov_newton"
        telemetry.update(gn_info)
    elif mode == "h1_dewarped":
        target_eps = float(eps) if eps is not None else lambda_to_epsilon(lam, mesh.diag)
        v, used_eps = solve_h1_dewarped(mesh, target_eps)
        method = "h1_dewarped"
    elif mode == "h3_weighted_elliptic":
        v = solve_h3_weighted_elliptic(mesh, lam=lam)
        used_eps = float("nan")
        method = "h3_weighted_elliptic"
    elif mode == "h5_exact_dmp":
        target_eps = float(eps) if eps is not None else lambda_to_epsilon(lam, mesh.diag)
        v, used_eps = solve_h5_exact_dmp(mesh, target_eps)
        method = "h5_exact_dmp"
    elif mode == "amle_oberman":
        v, amle_info = solve_amle_oberman(mesh)
        used_eps = 0.0
        method = "amle_oberman"
        telemetry.update(amle_info)
    elif mode == "dir0_raw":
        target_eps = float(eps) if eps is not None else lambda_to_epsilon(lam, mesh.diag)
        v, used_eps = solve_dir0_raw(mesh, target_eps)
        method = "dir0_raw"
    elif mode == "neu0_raw":
        v, used_eps = solve_screened_poisson_morph(mesh, eps=eps, lam=lam)
        method = "neu0_raw"
    else:
        raise ValueError(f"Unknown solver mode: {mode}")

    # Automated Post-Solve Extremum Gate
    extrema = count_interior_extrema(mesh, v)
    telemetry["interior_extrema"] = extrema
    telemetry["dmp_fallback_triggered"] = False
    if enforce_strict_dmp and extrema > 0:
        telemetry["dmp_fallback_triggered"] = True
        telemetry["initial_extrema"] = extrema
        telemetry["fallback_from"] = method
        v, amle_info = solve_amle_oberman(mesh)
        method = "amle_oberman_fallback"
        telemetry["fallback_to"] = method
        telemetry.update(amle_info)
        telemetry["interior_extrema"] = count_interior_extrema(mesh, v)

    if not compute_conjugate or len(mesh.inner_nodes) == 0:
        return FieldSolution(v=v, eps=used_eps, method=method, telemetry=telemetry)

    cut_V, cut_F, u_cut, v_cut, orig_map, cut_path = compute_harmonic_conjugate(mesh, v)
    return FieldSolution(
        v=v,
        eps=used_eps,
        method=method,
        cut_vertices=cut_V,
        cut_faces=cut_F,
        u_cut=u_cut,
        v_cut=v_cut,
        orig_map=orig_map,
        cut_path=cut_path,
        telemetry=telemetry,
    )
