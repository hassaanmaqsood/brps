"""Stage 6 Backend 3: Metric-Aware Periodic Wave Function Collapse (Backtracking AC-4 + Connectivity)."""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass

import numpy as np

from core.jacobian import PullbackMap


@dataclass(frozen=True)
class WFCTile:
    """Square tile with (N, E, S, W) binary strut sockets and rotation index in D_4."""

    tile_id: int
    name: str
    sockets: tuple[int, int, int, int]  # (N, E, S, W)
    rotation: int  # 0, 1, 2, 3 (multiples of 90 deg CW)


@dataclass
class WFCResult:
    """Solved periodic annular WFC grid and pulled-back physical segments."""

    grid: np.ndarray  # (K, M) int tile_id
    success: bool
    backtracks: int
    connected_components: int
    floating_islands: int
    segments: list[np.ndarray]


def build_structural_tileset() -> list[WFCTile]:
    """Build D_4-expanded structural infill tileset (void, straight, corner, T-junction, cross)."""
    # Base prototypes: (name, (N, E, S, W))
    prototypes = [
        ("void", (0, 0, 0, 0)),
        ("straight", (1, 0, 1, 0)),
        ("corner", (1, 1, 0, 0)),
        ("tee", (1, 1, 1, 0)),
        ("cross", (1, 1, 1, 1)),
    ]
    tiles: list[WFCTile] = []
    seen: set[tuple[int, int, int, int]] = set()
    for name, sock in prototypes:
        cur = sock
        for rot in range(4):
            if cur not in seen:
                seen.add(cur)
                tiles.append(WFCTile(tile_id=len(tiles), name=name, sockets=cur, rotation=rot))
            # Rotate 90 deg CW: (N, E, S, W) -> (W, N, E, S)
            cur = (cur[3], cur[0], cur[1], cur[2])
    return tiles


def _count_components_and_islands(grid: np.ndarray, tiles: list[WFCTile]) -> tuple[int, int]:
    """Count connected components of active strut cells and floating islands not anchored to v=0 or v=M-1."""
    K, M = grid.shape
    visited = np.zeros((K, M), dtype=bool)
    components = 0
    floating = 0

    for i in range(K):
        for j in range(M):
            tid = int(grid[i, j])
            if visited[i, j] or tiles[tid].sockets == (0, 0, 0, 0):
                continue
            components += 1
            anchored = False
            q = deque([(i, j)])
            visited[i, j] = True
            while q:
                ci, cj = q.popleft()
                if cj == 0 or cj == M - 1:
                    anchored = True
                n_s, e_s, s_s, w_s = tiles[int(grid[ci, cj])].sockets
                # Neighbors: N=(ci, cj+1), S=(ci, cj-1), E=((ci+1)%K, cj), W=((ci-1)%K, cj)
                nbrs = []
                if n_s and cj + 1 < M:
                    nbrs.append((ci, cj + 1))
                if s_s and cj - 1 >= 0:
                    nbrs.append((ci, cj - 1))
                if e_s:
                    nbrs.append(((ci + 1) % K, cj))
                if w_s:
                    nbrs.append(((ci - 1) % K, cj))
                for ni, nj in nbrs:
                    if not visited[ni, nj] and tiles[int(grid[ni, nj])].sockets != (0, 0, 0, 0):
                        visited[ni, nj] = True
                        q.append((ni, nj))
            if not anchored:
                floating += 1
    return components, floating


def _partial_has_floating_island(domains: list[list[set[int]]], tiles: list[WFCTile]) -> bool:
    """Prune branches where a collapsed strut component is already sealed off from boundaries and uncollapsed cells."""
    K = len(domains)
    M = len(domains[0])
    collapsed_active = np.zeros((K, M), dtype=bool)
    for i in range(K):
        for j in range(M):
            if len(domains[i][j]) == 1:
                tid = next(iter(domains[i][j]))
                if tiles[tid].sockets != (0, 0, 0, 0):
                    collapsed_active[i, j] = True

    visited = np.zeros((K, M), dtype=bool)
    for i in range(K):
        for j in range(M):
            if not collapsed_active[i, j] or visited[i, j]:
                continue
            q = deque([(i, j)])
            visited[i, j] = True
            can_reach_boundary = False
            while q:
                ci, cj = q.popleft()
                if cj == 0 or cj == M - 1:
                    can_reach_boundary = True
                tid = next(iter(domains[ci][cj]))
                n_s, e_s, s_s, w_s = tiles[tid].sockets
                for has_s, ni, nj in (
                    (n_s, ci, cj + 1),
                    (s_s, ci, cj - 1),
                    (e_s, (ci + 1) % K, cj),
                    (w_s, (ci - 1) % K, cj),
                ):
                    if not has_s or nj < 0 or nj >= M:
                        continue
                    if len(domains[ni][nj]) > 1:
                        # Still connected to uncollapsed frontier
                        can_reach_boundary = True
                    elif collapsed_active[ni, nj] and not visited[ni, nj]:
                        visited[ni, nj] = True
                        q.append((ni, nj))
            if not can_reach_boundary:
                return True
    return False


def solve_periodic_wfc(
    K: int,
    M: int,
    *,
    seed: int = 42,
    aspect_ratios: np.ndarray | None = None,
    max_backtracks: int = 400,
    pb_map: PullbackMap | None = None,
) -> WFCResult:
    """Solve periodic annular WFC (wrapping u: K-1 <-> 0) with boundary pinning and zero floating islands."""
    tiles = build_structural_tileset()
    n_tiles = len(tiles)
    rng = np.random.default_rng(seed)

    # Precompute directional compatibility tables: compat[dir][t1] = set of allowed t2
    # dir: 0=N (t1.N == t2.S), 1=E (t1.E == t2.W), 2=S (t1.S == t2.N), 3=W (t1.W == t2.E)
    opp = (2, 3, 0, 1)
    compat: list[list[set[int]]] = [[set() for _ in range(n_tiles)] for _ in range(4)]
    for d in range(4):
        for t1 in tiles:
            for t2 in tiles:
                if t1.sockets[d] == t2.sockets[opp[d]]:
                    compat[d][t1.tile_id].add(t2.tile_id)

    # Initialize domains with boundary pinning at v=0 (Gamma_0: S==1) and v=M-1 (Gamma_1: N==1)
    # and metric aspect-ratio filtering
    all_ids = set(range(n_tiles))
    domains: list[list[set[int]]] = [[set(all_ids) for _ in range(M)] for _ in range(K)]
    for i in range(K):
        # Pin bottom row (j=0) to anchor to Gamma_0 (S==1)
        domains[i][0] = {t.tile_id for t in tiles if t.sockets[2] == 1}
        # Pin top row (j=M-1) to anchor to Gamma_1 (N==1)
        if M > 1:
            domains[i][M - 1] = {t.tile_id for t in tiles if t.sockets[0] == 1}

    if aspect_ratios is not None:
        for i in range(K):
            for j in range(M):
                rho = float(aspect_ratios[i, j])
                if rho > 2.2:
                    # Strongly stretched tangentially -> prefer tiles with horizontal continuity or void
                    filtered = {tid for tid in domains[i][j] if tiles[tid].name in ("straight", "tee", "cross", "void")}
                    if filtered:
                        domains[i][j] = filtered

    def propagate(dom: list[list[set[int]]], queue: deque[tuple[int, int]]) -> bool:
        while queue:
            ci, cj = queue.popleft()
            cur_dom = dom[ci][cj]
            if not cur_dom:
                return False
            for d, (ni, nj) in (
                (0, (ci, cj + 1)),
                (1, ((ci + 1) % K, cj)),
                (2, (ci, cj - 1)),
                (3, ((ci - 1) % K, cj)),
            ):
                if nj < 0 or nj >= M:
                    continue
                allowed: set[int] = set()
                for tid in cur_dom:
                    allowed |= compat[d][tid]
                new_ndom = dom[ni][nj] & allowed
                if len(new_ndom) < len(dom[ni][nj]):
                    if not new_ndom:
                        return False
                    dom[ni][nj] = new_ndom
                    queue.append((ni, nj))
        return not _partial_has_floating_island(dom, tiles)

    # Initial AC-4 propagation from pinned boundaries
    init_q = deque([(i, 0) for i in range(K)] + [(i, M - 1) for i in range(K)])
    if not propagate(domains, init_q):
        return WFCResult(np.zeros((K, M), dtype=np.int64), False, 0, 0, 0, [])

    backtracks = 0

    def backtrack(dom: list[list[set[int]]]) -> list[list[set[int]]] | None:
        nonlocal backtracks
        # Pick uncollapsed cell with minimum entropy
        best_cell: tuple[int, int] | None = None
        best_len = n_tiles + 1
        for i in range(K):
            for j in range(M):
                ln = len(dom[i][j])
                if 1 < ln < best_len:
                    best_len = ln
                    best_cell = (i, j)
        if best_cell is None:
            return dom

        ci, cj = best_cell
        candidates = sorted(dom[ci][cj])
        rng.shuffle(candidates)
        for tid in candidates:
            new_dom = [[set(cell) for cell in col] for col in dom]
            new_dom[ci][cj] = {tid}
            if propagate(new_dom, deque([(ci, cj)])):
                sol = backtrack(new_dom)
                if sol is not None:
                    return sol
            backtracks += 1
            if backtracks >= max_backtracks:
                return None
        return None

    solved = backtrack(domains)
    if solved is None:
        return WFCResult(np.zeros((K, M), dtype=np.int64), False, backtracks, 0, 0, [])

    grid = np.array([[next(iter(solved[i][j])) for j in range(M)] for i in range(K)], dtype=np.int64)
    comps, islands = _count_components_and_islands(grid, tiles)

    # Pull back tile struts through Phi(u, v) if pb_map is provided
    segments: list[np.ndarray] = []
    if pb_map is not None:
        for i in range(K):
            for j in range(M):
                t = tiles[int(grid[i, j])]
                uc = (i + 0.5) / float(K)
                vc = 0.03 + 0.94 * (j + 0.5) / float(M)
                p_center = pb_map.eval_single(uc, vc)
                if p_center is None:
                    continue
                for has_s, du, dv in (
                    (t.sockets[0], 0.0, 0.5 / M),
                    (t.sockets[1], 0.5 / K, 0.0),
                    (t.sockets[2], 0.0, -0.5 / M),
                    (t.sockets[3], -0.5 / K, 0.0),
                ):
                    if has_s:
                        p_end = pb_map.eval_single(uc + du, float(np.clip(vc + 0.94 * dv, 0.0, 1.0)))
                        if p_end is not None:
                            segments.append(np.vstack([p_center, p_end]))

    return WFCResult(
        grid=grid,
        success=True,
        backtracks=backtracks,
        connected_components=comps,
        floating_islands=islands,
        segments=segments,
    )
