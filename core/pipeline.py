"""End-to-end 6-stage BRPS Pipeline orchestrator & 2.5D Morphed-Mesh Lagged-LU PCG stack solver."""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Any, Sequence

import numpy as np
from scipy.sparse.linalg import LinearOperator, cg, splu

from core.hygiene import PolyDomain, sanitize_domain
from core.jacobian import JacobianDiagnostics, PullbackMap
from core.mesh import TriMesh, _subdivide_ring, triangulate_domain
from core.retract import MedialTree, extract_medial_retract
from core.solver import (
    FieldSolution,
    _assemble_lumped_m_matrix,
    count_interior_extrema,
    lambda_to_epsilon,
    solve_field,
)


@dataclass
class BRPSResult:
    """Complete result of running Stages 1-5 of the BRPS pipeline."""

    domain: PolyDomain
    medial_tree: MedialTree | None
    mesh: TriMesh
    solution: FieldSolution
    pullback: PullbackMap | None
    jacobians: JacobianDiagnostics | None


@dataclass
class SliceStackResult:
    """Result of 2.5D stack acceleration via morphed-mesh reuse + warm-started lagged-LU PCG."""

    layer_fields: list[np.ndarray]
    total_time_ms: float
    fresh_cdt_count: int
    morphed_reuse_count: int
    mean_pcg_iters: float
    max_extrema: int
    telemetry: dict[str, Any] = field(default_factory=dict)


def run_brps(
    outer: Sequence[Sequence[float]] | np.ndarray,
    holes: Sequence[Sequence[Sequence[float]] | np.ndarray] = (),
    *,
    lam: float = 0.5,
    eps: float | None = None,
    mode: str = "hybrid",
    h_max: float | None = None,
    compute_conjugate: bool = True,
    enforce_strict_dmp: bool = False,
) -> BRPSResult:
    """Execute Stages 1-5 of BRPS on an arbitrary 2D planar domain."""
    # Stage 1: Geometry Hygiene
    domain = sanitize_domain(outer, holes)

    # Stage 2: Zero-Boundary Retract (for h=0)
    medial_tree: MedialTree | None = None
    if domain.num_holes == 0:
        medial_tree = extract_medial_retract(domain)

    # Stage 3: Intrinsic Triangulation
    mesh = triangulate_domain(domain, h_max=h_max, medial_tree=medial_tree)

    # Stage 4: Metric Homotopy Solver
    do_conj = compute_conjugate and (domain.num_holes <= 1)
    solution = solve_field(
        mesh,
        lam=lam,
        eps=eps,
        mode=mode,
        compute_conjugate=do_conj,
        enforce_strict_dmp=enforce_strict_dmp,
    )

    # Stage 5: Pullback Jacobian Engine
    pullback: PullbackMap | None = None
    jacobians: JacobianDiagnostics | None = None
    if do_conj and solution.u_cut is not None:
        pullback = PullbackMap(solution)
        jacobians = pullback.compute_jacobians()

    return BRPSResult(
        domain=domain,
        medial_tree=medial_tree,
        mesh=mesh,
        solution=solution,
        pullback=pullback,
        jacobians=jacobians,
    )


def _resample_ring_to_count(ring: np.ndarray, target_n: int) -> np.ndarray:
    """Uniformly resample a closed 2D polygon ring to exactly target_n vertices."""
    if len(ring) == target_n:
        return ring.copy()
    closed = np.vstack([ring, ring[0:1]])
    diffs = np.diff(closed, axis=0)
    seg_lens = np.linalg.norm(diffs, axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg_lens)])
    total = float(cum[-1])
    s_new = np.linspace(0.0, total, target_n, endpoint=False)
    x_new = np.interp(s_new, cum, closed[:, 0])
    y_new = np.interp(s_new, cum, closed[:, 1])
    return np.column_stack([x_new, y_new])


def solve_slice_stack(
    layers: Sequence[dict[str, Any]],
    *,
    lam: float = 0.5,
    eps: float | None = None,
    h_max: float | None = None,
    refresh_every: int = 10,
    use_acceleration: bool = True,
) -> SliceStackResult:
    """Solve a 2.5D lofted slice stack using morphed-mesh reuse + warm-started lagged-LU PCG.

    When use_acceleration=False, runs fresh CDT + LU factorization on every layer (baseline).
    """
    t0 = time.perf_counter()
    fields: list[np.ndarray] = []
    fresh_count = 0
    morphed_count = 0
    pcg_iters: list[int] = []
    max_extrema = 0

    # Cached state for morphed-mesh reuse & lagged-LU PCG
    tpl_mesh: TriMesh | None = None
    tpl_lap_lu = None
    tpl_L_fb = None
    tpl_precond_lu = None
    tpl_free: np.ndarray | None = None
    tpl_bnd: np.ndarray | None = None
    tpl_nbrs: list[np.ndarray] | None = None
    prev_w0: np.ndarray | None = None
    prev_w1: np.ndarray | None = None
    prev_n_holes: int = -1

    for idx, layer in enumerate(layers):
        raw_holes = layer.get("holes", ())
        n_holes_cur = len(raw_holes)
        need_fresh = (
            (not use_acceleration)
            or (tpl_mesh is None)
            or (idx % max(1, refresh_every) == 0)
            or (n_holes_cur != prev_n_holes)
        )

        if need_fresh:
            dom = sanitize_domain(layer["outer"], raw_holes)
            target_eps = float(eps) if eps is not None else lambda_to_epsilon(lam, dom.diag)
            tree = extract_medial_retract(dom) if dom.num_holes == 0 else None
            layer_h = h_max if h_max is not None else (dom.diag / 20.0)
            mesh = triangulate_domain(dom, h_max=layer_h, medial_tree=tree)
            L, M_L = _assemble_lumped_m_matrix(mesh)
            A = (M_L + (target_eps * target_eps) * L).tocsc()

            n = len(mesh.vertices)
            fixed = np.zeros(n, dtype=bool)
            fixed[mesh.outer_nodes] = True
            fixed[mesh.inner_nodes] = True
            free = np.nonzero(~fixed)[0]
            bnd = np.nonzero(fixed)[0]

            lu_a = splu(A[free, :][:, free])
            w0 = np.zeros(n, dtype=np.float64)
            w1 = np.zeros(n, dtype=np.float64)
            w0[mesh.outer_nodes] = 1.0
            w1[mesh.inner_nodes] = 1.0
            rhs0 = -np.asarray(A[free, :][:, mesh.outer_nodes].sum(axis=1)).ravel()
            rhs1 = -np.asarray(A[free, :][:, mesh.inner_nodes].sum(axis=1)).ravel()
            w0[free] = lu_a.solve(rhs0)
            w1[free] = lu_a.solve(rhs1)

            # Cache template mesh, neighbor lists & factorizations for subsequent morphed layers
            tpl_mesh = mesh
            tpl_precond_lu = lu_a
            tpl_free = free
            tpl_bnd = bnd
            tpl_lap_lu = splu(L[free, :][:, free]) if len(free) > 0 else None
            tpl_L_fb = L[free, :][:, bnd]
            nbr_sets: list[set[int]] = [set() for _ in range(n)]
            for tri in mesh.faces:
                a_i, b_i, c_i = int(tri[0]), int(tri[1]), int(tri[2])
                nbr_sets[a_i].update((b_i, c_i))
                nbr_sets[b_i].update((a_i, c_i))
                nbr_sets[c_i].update((a_i, b_i))
            tpl_nbrs = [np.fromiter(s, dtype=np.int64) for s in nbr_sets]
            prev_w0, prev_w1 = w0, w1
            prev_n_holes = dom.num_holes
            diag_cur = dom.diag
            fresh_count += 1
        else:
            assert tpl_mesh is not None and tpl_free is not None and tpl_bnd is not None
            assert tpl_precond_lu is not None and prev_w0 is not None and prev_w1 is not None

            outer_arr = np.asarray(layer["outer"], dtype=np.float64)
            xmin, ymin = float(np.min(outer_arr[:, 0])), float(np.min(outer_arr[:, 1]))
            xmax, ymax = float(np.max(outer_arr[:, 0])), float(np.max(outer_arr[:, 1]))
            diag_cur = float(np.hypot(xmax - xmin, ymax - ymin))
            target_eps = float(eps) if eps is not None else lambda_to_epsilon(lam, diag_cur)

            # 1. Harmonic boundary-to-interior mesh morphing (skips fresh CDT!)
            new_verts = tpl_mesh.vertices.copy()
            new_verts[tpl_mesh.outer_nodes] = _resample_ring_to_count(outer_arr, len(tpl_mesh.outer_nodes))
            for h_idx, grp in enumerate(tpl_mesh.hole_node_groups):
                h_arr = np.asarray(raw_holes[h_idx], dtype=np.float64)
                new_verts[grp] = _resample_ring_to_count(h_arr, len(grp))

            d_bnd = new_verts[tpl_bnd] - tpl_mesh.vertices[tpl_bnd]
            if tpl_lap_lu is not None and len(tpl_free) > 0:
                rhs_x = -(tpl_L_fb @ d_bnd[:, 0])
                rhs_y = -(tpl_L_fb @ d_bnd[:, 1])
                new_verts[tpl_free, 0] = tpl_mesh.vertices[tpl_free, 0] + tpl_lap_lu.solve(rhs_x)
                new_verts[tpl_free, 1] = tpl_mesh.vertices[tpl_free, 1] + tpl_lap_lu.solve(rhs_y)

            mesh = TriMesh(
                vertices=new_verts,
                faces=tpl_mesh.faces,
                outer_nodes=tpl_mesh.outer_nodes,
                inner_nodes=tpl_mesh.inner_nodes,
                boundary_mask=tpl_mesh.boundary_mask,
                constrained_edges=tpl_mesh.constrained_edges,
                diag=diag_cur,
                hole_node_groups=tpl_mesh.hole_node_groups,
            )

            # 2. Assemble updated operator & solve with warm-started Lagged-LU PCG
            L, M_L = mesh.cotangent_laplacian()
            A = (M_L + (target_eps * target_eps) * L).tocsc()
            A_ff = A[tpl_free, :][:, tpl_free]
            nf = len(tpl_free)
            M_op = LinearOperator((nf, nf), matvec=tpl_precond_lu.solve, dtype=np.float64)

            n = len(mesh.vertices)
            w0 = np.zeros(n, dtype=np.float64)
            w1 = np.zeros(n, dtype=np.float64)
            w0[mesh.outer_nodes] = 1.0
            w1[mesh.inner_nodes] = 1.0

            rhs0 = -np.asarray(A[tpl_free, :][:, mesh.outer_nodes].sum(axis=1)).ravel()
            rhs1 = -np.asarray(A[tpl_free, :][:, mesh.inner_nodes].sum(axis=1)).ravel()

            it_counter = [0]

            def _cb(_xk: np.ndarray) -> None:
                it_counter[0] += 1

            sol0, _ = cg(A_ff, rhs0, x0=prev_w0[tpl_free], M=M_op, rtol=1e-7, maxiter=50, callback=_cb)
            it0 = it_counter[0]
            it_counter[0] = 0
            sol1, _ = cg(A_ff, rhs1, x0=prev_w1[tpl_free], M=M_op, rtol=1e-7, maxiter=50, callback=_cb)
            it1 = it_counter[0]

            w0[tpl_free] = sol0
            w1[tpl_free] = sol1
            prev_w0, prev_w1 = w0, w1
            pcg_iters.append(0.5 * (it0 + it1))
            morphed_count += 1

        # Box-Cox q-Log combination
        eps_hat = target_eps / max(diag_cur, 1e-12)
        gamma = (eps_hat * eps_hat) / (1.0 + eps_hat * eps_hat)
        w0_s = np.clip(w0, 1e-300, 1.0)
        w1_s = np.clip(w1, 1e-300, 1.0)
        q0 = (1.0 - np.power(w0_s, gamma)) / gamma
        q1 = (1.0 - np.power(w1_s, gamma)) / gamma
        v = np.where(q0 + q1 > 1e-30, q0 / (q0 + q1), 0.0)
        v[mesh.outer_nodes] = 0.0
        v[mesh.inner_nodes] = 1.0
        v = np.clip(v, 0.0, 1.0)

        if tpl_nbrs is not None and len(tpl_nbrs) == len(v):
            ext = 0
            for vi in tpl_free if tpl_free is not None else ():
                nv = v[tpl_nbrs[vi]]
                if v[vi] > float(np.max(nv)) + 1e-10 or v[vi] < float(np.min(nv)) - 1e-10:
                    ext += 1
        else:
            ext = count_interior_extrema(mesh, v)
        if ext > max_extrema:
            max_extrema = ext
        fields.append(v)

    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    return SliceStackResult(
        layer_fields=fields,
        total_time_ms=elapsed_ms,
        fresh_cdt_count=fresh_count,
        morphed_reuse_count=morphed_count,
        mean_pcg_iters=float(np.mean(pcg_iters)) if pcg_iters else 0.0,
        max_extrema=max_extrema,
    )
