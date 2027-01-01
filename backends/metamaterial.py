"""Stage 6 Backend 2: Conformal Metamaterial Pullback & 2D Euler-Bernoulli Periodic Homogenization."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize

from core.jacobian import PullbackMap


@dataclass
class LatticeGeometry:
    """Pulled-back physical strut network (list of 2D polylines)."""

    struts: list[np.ndarray]
    nu_cells: int
    nv_cells: int
    cell_type: str


def _unit_cell_struts(cell_type: str) -> list[tuple[tuple[float, float], tuple[float, float]]]:
    """Return canonical unit-cell strut segments in [0, 1]^2."""
    if cell_type == "square":
        return [
            ((0.0, 0.0), (1.0, 0.0)),
            ((0.0, 1.0), (1.0, 1.0)),
            ((0.0, 0.0), (0.0, 1.0)),
            ((1.0, 0.0), (1.0, 1.0)),
        ]
    if cell_type == "auxetic":
        # Re-entrant bow-tie auxetic cell inside [0, 1]^2
        return [
            ((0.0, 0.25), (0.25, 0.0)),
            ((0.25, 0.0), (0.75, 0.0)),
            ((0.75, 0.0), (1.0, 0.25)),
            ((0.0, 0.75), (0.25, 1.0)),
            ((0.25, 1.0), (0.75, 1.0)),
            ((0.75, 1.0), (1.0, 0.75)),
            ((0.25, 0.0), (0.38, 0.50)),
            ((0.38, 0.50), (0.25, 1.0)),
            ((0.75, 0.0), (0.62, 0.50)),
            ((0.62, 0.50), (0.75, 1.0)),
            ((0.0, 0.50), (0.38, 0.50)),
            ((0.62, 0.50), (1.0, 0.50)),
        ]
    raise ValueError(f"Unknown cell_type: {cell_type}")


def pullback_metamaterial_lattice(
    pb_map: PullbackMap,
    nu_cells: int = 16,
    nv_cells: int = 4,
    *,
    cell_type: str = "auxetic",
    samples_per_strut: int = 4,
    v_min: float = 0.02,
    v_max: float = 0.98,
) -> LatticeGeometry:
    """Pull periodic unit cells from [0, 1]^2 through Phi(u, v) with zero trimmed boundary struts."""
    base_struts = _unit_cell_struts(cell_type)
    t_vals = np.linspace(0.0, 1.0, max(2, samples_per_strut))
    out_struts: list[np.ndarray] = []

    for iu in range(nu_cells):
        for iv in range(nv_cells):
            for (u0, v0), (u1, v1) in base_struts:
                us = (iu + u0 + t_vals * (u1 - u0)) / float(nu_cells)
                vs = v_min + (v_max - v_min) * (iv + v0 + t_vals * (v1 - v0)) / float(nv_cells)
                pts = pb_map.eval_batch(us, vs)
                if not np.any(np.isnan(pts)):
                    out_struts.append(pts)

    return LatticeGeometry(struts=out_struts, nu_cells=nu_cells, nv_cells=nv_cells, cell_type=cell_type)


def _beam_stiffness_2d(p0: np.ndarray, p1: np.ndarray, E: float, t: float) -> np.ndarray:
    """6x6 global stiffness matrix for a 2D Euler-Bernoulli frame element (ux, uy, theta per node)."""
    dx, dy = float(p1[0] - p0[0]), float(p1[1] - p0[1])
    L = math.hypot(dx, dy)
    if L < 1e-12:
        return np.zeros((6, 6), dtype=np.float64)
    c, s = dx / L, dy / L
    A = t  # unit out-of-plane depth
    I = (t ** 3) / 12.0
    ea_l = E * A / L
    ei_l3 = E * I / (L ** 3)

    k_loc = np.array(
        [
            [ea_l, 0.0, 0.0, -ea_l, 0.0, 0.0],
            [0.0, 12.0 * ei_l3, 6.0 * L * ei_l3, 0.0, -12.0 * ei_l3, 6.0 * L * ei_l3],
            [0.0, 6.0 * L * ei_l3, 4.0 * L * L * ei_l3, 0.0, -6.0 * L * ei_l3, 2.0 * L * L * ei_l3],
            [-ea_l, 0.0, 0.0, ea_l, 0.0, 0.0],
            [0.0, -12.0 * ei_l3, -6.0 * L * ei_l3, 0.0, 12.0 * ei_l3, -6.0 * L * ei_l3],
            [0.0, 6.0 * L * ei_l3, 2.0 * L * L * ei_l3, 0.0, -6.0 * L * ei_l3, 4.0 * L * L * ei_l3],
        ],
        dtype=np.float64,
    )
    T = np.array(
        [
            [c, s, 0.0, 0.0, 0.0, 0.0],
            [-s, c, 0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, c, s, 0.0],
            [0.0, 0.0, 0.0, -s, c, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
        ],
        dtype=np.float64,
    )
    return T.T @ k_loc @ T


def homogenize_reentrant_auxetic(
    F: np.ndarray,
    *,
    h: float = 1.0,
    l: float = 0.65,
    theta_deg: float = 25.0,
    t: float = 0.06,
    scale_t: bool = False,
    E_solid: float = 1.0,
) -> dict[str, float]:
    """2D Euler-Bernoulli periodic homogenization of a re-entrant auxetic honeycomb under Jacobian F.

    Reproduces Monograph Experiment 3: returns rho, E_x, E_y, G_xy, nu_xy, eta_xy_x.
    """
    F = np.asarray(F, dtype=np.float64)
    det_F = abs(float(np.linalg.det(F)))
    if det_F < 1e-12:
        raise ValueError("Singular deformation gradient F.")
    t_eff = t * math.sqrt(det_F) if scale_t else t

    th = math.radians(theta_deg)
    dx = l * math.cos(th)
    dy = l * math.sin(th)
    Lx = 2.0 * dx
    Ly = 2.0 * (h - dy)

    # Periodic lattice vectors in reference configuration
    a1 = F @ np.array([Lx, 0.0])
    a2 = F @ np.array([0.0, Ly])
    cell_area = abs(float(a1[0] * a2[1] - a1[1] * a2[0]))

    # 4 independent periodic nodes in the primitive re-entrant unit cell:
    # Node 0: (0, 0)
    # Node 1: (0, h)
    # Node 2: (dx, h - dy)
    # Node 3: (dx, 2h - dy) -> wraps to (dx, h - dy) + (0, h) = (dx, -dy) + a2
    # Wait: let's define the 4 unique vertices of the standard symmetric re-entrant honeycomb:
    # v0 = (0, 0), v1 = (0, h), v2 = (dx, h - dy), v3 = (dx, -dy)
    # Periodic beams (i, j, shift_x, shift_y) connecting node i to (node j + shift_x*a1 + shift_y*a2):
    # 1. Vertical wall: v0 -> v1 (0, 0)
    # 2. Inclined wall: v1 -> v2 (0, 0)
    # 3. Inclined wall: v2 -> v1 + a1 (1, 0)  [actually v2=(dx, h-dy) to (2dx, h) = v1 + a1]
    # 4. Vertical wall: v2 -> v3 + a2 (0, 1)  [v2=(dx, h-dy) to (dx, 2h-2dy) = (dx, -dy) + (0, 2h-2dy) = v3 + a2]
    # 5. Inclined wall: v3 -> v0 (0, 0)       [v3=(dx, -dy) to (0, 0) = v0]
    # 6. Inclined wall: v3 -> v0 + a1 (1, 0)  [v3=(dx, -dy) to (2dx, 0) = v0 + a1]
    ref_nodes = np.array(
        [
            [0.0, 0.0],
            [0.0, h],
            [dx, h - dy],
            [dx, dy],
        ],
        dtype=np.float64,
    )
    nodes = (F @ ref_nodes.T).T
    beams = [
        (0, 1, 0, 0),
        (1, 2, 0, 0),
        (2, 1, 1, 0),
        (2, 3, 0, 1),
        (3, 0, 0, 0),
        (3, 0, 1, 0),
    ]

    n_nodes = len(nodes)
    n_dof = 3 * n_nodes
    K = np.zeros((n_dof, n_dof), dtype=np.float64)
    total_beam_len = 0.0

    # Store per-beam stiffness & shift for macro-strain RHS assembly
    beam_data = []
    for i, j, sx, sy in beams:
        shift = sx * a1 + sy * a2
        p0 = nodes[i]
        p1 = nodes[j] + shift
        L = float(np.linalg.norm(p1 - p0))
        total_beam_len += L
        ke = _beam_stiffness_2d(p0, p1, E_solid, t_eff)
        dofs = [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2]
        for a_l in range(6):
            for b_l in range(6):
                K[dofs[a_l], dofs[b_l]] += ke[a_l, b_l]
        beam_data.append((dofs, ke, shift))

    rho = min(1.0, (total_beam_len * t_eff) / max(cell_area, 1e-12))

    # Solve 3 macroscopic unit strain cases: eps_xx=1, eps_yy=1, gamma_xy=1
    # Macroscopic displacement jump across periodic shift s = (sx, sy) is:
    # u_macro(s) = [eps_xx * s_x + 0.5 * gamma_xy * s_y, 0.5 * gamma_xy * s_x + eps_yy * s_y]
    strain_cases = [
        np.array([[1.0, 0.0], [0.0, 0.0]]),
        np.array([[0.0, 0.0], [0.0, 1.0]]),
        np.array([[0.0, 0.5], [0.5, 0.0]]),
    ]

    # Pin node 0 translations (u_0x = 0, u_0y = 0) to remove rigid-body translation
    free = [d for d in range(n_dof) if d not in (0, 1)]
    K_ff = K[np.ix_(free, free)]

    u_sols = []
    rhs_jumps = []
    for H in strain_cases:
        rhs = np.zeros(n_dof, dtype=np.float64)
        e_jump_list = []
        for dofs, ke, shift in beam_data:
            du_m = H @ shift
            u_shift = np.array([0.0, 0.0, 0.0, du_m[0], du_m[1], 0.0], dtype=np.float64)
            f_e = -ke @ u_shift
            for a_l in range(6):
                rhs[dofs[a_l]] += f_e[a_l]
            e_jump_list.append(u_shift)
        u_per = np.zeros(n_dof, dtype=np.float64)
        u_per[free] = np.linalg.solve(K_ff, rhs[free])
        u_sols.append(u_per)
        rhs_jumps.append(e_jump_list)

    # Effective elasticity tensor C_ab = (1 / cell_area) * sum_beams (u_e^(a))^T ke (u_e^(b))
    C = np.zeros((3, 3), dtype=np.float64)
    for a in range(3):
        for b in range(3):
            energy = 0.0
            for idx, (dofs, ke, _) in enumerate(beam_data):
                ua = u_sols[a][dofs] + rhs_jumps[a][idx]
                ub = u_sols[b][dofs] + rhs_jumps[b][idx]
                energy += float(ua @ ke @ ub)
            C[a, b] = energy / cell_area

    S = np.linalg.inv(C)
    E_x = 1.0 / float(S[0, 0])
    E_y = 1.0 / float(S[1, 1])
    G_xy = 1.0 / float(S[2, 2])
    nu_xy = -float(S[1, 0]) / float(S[0, 0])
    eta_xy_x = float(S[2, 0]) / float(S[0, 0])

    return {
        "rho": float(rho),
        "E_x": float(E_x),
        "E_y": float(E_y),
        "G_xy": float(G_xy),
        "nu_xy": float(nu_xy),
        "eta_xy_x": float(eta_xy_x),
    }


@dataclass
class PrecompensationResult:
    """Result of Polar-Frame VAR-T auxetic metamaterial precompensation and Beltrami policy gate."""

    beltrami_mu: float
    shear_angle_deg: float
    policy_zone: str  # "passive_pullback" | "var_t_precompensation" | "BELTRAMI_CLEARANCE_WARNING"
    warning: str | None
    homogenized: dict[str, float]
    ref_homogenized: dict[str, float]
    e_x_recovery_pct: float
    e_y_recovery_pct: float
    rho_ratio: float
    strut_widths: np.ndarray  # (6,) in [0.042, 0.095]
    node_offsets: np.ndarray  # (3, 2) offsets of internal nodes v1, v2, v3
    compensated_nodes: np.ndarray  # (4, 2) physical periodic node positions
    lattice_vectors: tuple[np.ndarray, np.ndarray]  # (a1, a2) Bravais lattice vectors
    min_gap: float
    min_strut_len: float
    min_joint_angle_deg: float
    feasible: bool


def polar_decompose_and_beltrami(F: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Compute polar decomposition F = R @ F_loc, Beltrami dilatation |mu|, and shear angle alpha (deg)."""
    F = np.asarray(F, dtype=np.float64)
    U_s, svals, Vt_s = np.linalg.svd(F)
    R = U_s @ Vt_s
    if np.linalg.det(R) < 0:
        U_s[:, -1] *= -1.0
        R = U_s @ Vt_s
    F_loc = R.T @ F
    sig1, sig2 = float(svals[0]), max(float(svals[1]), 1e-12)
    mu = (sig1 - sig2) / (sig1 + sig2)
    c0, c1 = F[:, 0], F[:, 1]
    cos_a = float(np.clip(np.dot(c0, c1) / max(float(np.linalg.norm(c0) * np.linalg.norm(c1)), 1e-12), -1.0, 1.0))
    alpha_deg = math.degrees(math.acos(cos_a))
    return R, F_loc, mu, alpha_deg


def evaluate_beltrami_policy(F: np.ndarray) -> tuple[str, float, float, str | None]:
    """Three-zone Beltrami policy gate: <=0.05 passive, <=0.222 VAR-T, >0.222 clearance warning."""
    _, _, mu, alpha_deg = polar_decompose_and_beltrami(F)
    if mu <= 0.05:
        return "passive_pullback", mu, alpha_deg, None
    if mu <= 0.225:
        return "var_t_precompensation", mu, alpha_deg, None
    msg = (
        f"BELTRAMI_CLEARANCE_WARNING: |mu|={mu:.3f} > 0.222 (alpha={alpha_deg:.1f} deg < 65 deg). "
        "Strut thickness caps saturate; recommend +/-1/4 singularity insertion or topology switch."
    )
    return "BELTRAMI_CLEARANCE_WARNING", mu, alpha_deg, msg


def _point_to_seg_dist2(p: np.ndarray, a: np.ndarray, b: np.ndarray) -> float:
    ab = b - a
    ab2 = float(ab[0] * ab[0] + ab[1] * ab[1])
    if ab2 < 1e-24:
        dx, dy = float(p[0] - a[0]), float(p[1] - a[1])
        return dx * dx + dy * dy
    t = float(((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1]) / ab2)
    if t < 0.0:
        t = 0.0
    elif t > 1.0:
        t = 1.0
    dx = float(p[0] - (a[0] + t * ab[0]))
    dy = float(p[1] - (a[1] + t * ab[1]))
    return dx * dx + dy * dy


def _exact_seg_dist(a0: np.ndarray, a1: np.ndarray, b0: np.ndarray, b1: np.ndarray) -> float:
    """Exact analytic minimum Euclidean distance between two closed 2D line segments."""
    d1x, d1y = float(a1[0] - a0[0]), float(a1[1] - a0[1])
    d2x, d2y = float(b1[0] - b0[0]), float(b1[1] - b0[1])
    denom = d1x * d2y - d1y * d2x
    if abs(denom) > 1e-18:
        rx, ry = float(b0[0] - a0[0]), float(b0[1] - a0[1])
        t = (rx * d2y - ry * d2x) / denom
        u = (rx * d1y - ry * d1x) / denom
        if 0.0 <= t <= 1.0 and 0.0 <= u <= 1.0:
            return 0.0
    d2 = min(
        _point_to_seg_dist2(a0, b0, b1),
        _point_to_seg_dist2(a1, b0, b1),
        _point_to_seg_dist2(b0, a0, a1),
        _point_to_seg_dist2(b1, a0, a1),
    )
    return math.sqrt(d2)


def _homogenize_var_t_cell(
    F_loc: np.ndarray,
    node_offsets: np.ndarray,
    strut_widths: np.ndarray,
    *,
    h: float = 1.0,
    l: float = 0.65,
    theta_deg: float = 25.0,
    E_solid: float = 1.0,
) -> tuple[dict[str, float], float, float, float, np.ndarray, tuple[np.ndarray, np.ndarray]]:
    """Evaluate Euler-Bernoulli periodic homogenization + exact 3x3 clearance + min joint angle."""
    th = math.radians(theta_deg)
    dx = l * math.cos(th)
    dy = l * math.sin(th)
    Lx = 2.0 * dx
    Ly = 2.0 * (h - dy)

    a1 = F_loc @ np.array([Lx, 0.0])
    a2 = F_loc @ np.array([0.0, Ly])
    cell_area = abs(float(a1[0] * a2[1] - a1[1] * a2[0]))

    ref_nodes = np.array([[0.0, 0.0], [0.0, h], [dx, h - dy], [dx, dy]], dtype=np.float64)
    nodes = (F_loc @ ref_nodes.T).T
    if len(node_offsets) == 3:
        nodes[1] += node_offsets[0]
        nodes[2] += node_offsets[1]
        nodes[3] += node_offsets[2]
    else:
        nodes[2] += node_offsets[0]
        nodes[3] += node_offsets[1]

    beams = [
        (0, 1, 0, 0),
        (1, 2, 0, 0),
        (2, 1, 1, 0),
        (2, 3, 0, 1),
        (3, 0, 0, 0),
        (3, 0, 1, 0),
    ]

    n_dof = 12
    K = np.zeros((n_dof, n_dof), dtype=np.float64)
    beam_data = []
    seg_geom: list[tuple[np.ndarray, np.ndarray, float, tuple[int, int, int], tuple[int, int, int]]] = []
    node_dirs: list[list[np.ndarray]] = [[] for _ in range(4)]
    min_len = float("inf")
    solid_area = 0.0

    for b_idx, (i, j, sx, sy) in enumerate(beams):
        shift = sx * a1 + sy * a2
        p0 = nodes[i]
        p1 = nodes[j] + shift
        vec = p1 - p0
        L = float(np.linalg.norm(vec))
        min_len = min(min_len, L)
        if L > 1e-12:
            uvec = vec / L
            node_dirs[i].append(uvec)
            node_dirs[j].append(-uvec)
        tb = float(strut_widths[b_idx])
        solid_area += L * tb
        ke = _beam_stiffness_2d(p0, p1, E_solid, tb)
        dofs = [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2]
        for a_l in range(6):
            for b_l in range(6):
                K[dofs[a_l], dofs[b_l]] += ke[a_l, b_l]
        beam_data.append((dofs, ke, shift))
        # Store periodic endpoint keys (node_id, cell_sx, cell_sy) for exact adjacency detection
        seg_geom.append((p0, p1, tb, (i, 0, 0), (j, sx, sy)))

    # Minimum opening angle between any two incident beams at each periodic node
    min_joint_angle_deg = 180.0
    for dirs in node_dirs:
        nd = len(dirs)
        for ia in range(nd):
            for ib in range(ia + 1, nd):
                c_ang = float(np.clip(np.dot(dirs[ia], dirs[ib]), -1.0, 1.0))
                ang = math.degrees(math.acos(c_ang))
                if ang < min_joint_angle_deg:
                    min_joint_angle_deg = ang

    # Exact clearance gap over ALL non-adjacent beam pairs across the full 3x3 periodic Bravais stencil
    # Fast AABB rejection before calling exact segment-to-segment distance
    min_gap = float("inf")
    shifts_3x3 = [(s1, s2, float(s1 * a1[0] + s2 * a2[0]), float(s1 * a1[1] + s2 * a2[1])) for s1 in (-1, 0, 1) for s2 in (-1, 0, 1)]
    b_bounds = [
        (
            float(min(p0[0], p1[0])),
            float(max(p0[0], p1[0])),
            float(min(p0[1], p1[1])),
            float(max(p0[1], p1[1])),
        )
        for p0, p1, _, _, _ in seg_geom
    ]
    for ia in range(len(seg_geom)):
        p0a, p1a, ta, ka0, ka1 = seg_geom[ia]
        ax0, ax1, ay0, ay1 = b_bounds[ia]
        for ib in range(ia, len(seg_geom)):
            p0b, p1b, tb, kb0, kb1 = seg_geom[ib]
            bx0, bx1, by0, by1 = b_bounds[ib]
            half_w = 0.5 * (ta + tb)
            for s1, s2, sx_v, sy_v in shifts_3x3:
                if ia == ib and s1 == 0 and s2 == 0:
                    continue
                # AABB lower bound on center-to-center distance
                dx_b = max(0.0, bx0 + sx_v - ax1, ax0 - (bx1 + sx_v))
                dy_b = max(0.0, by0 + sy_v - ay1, ay0 - (by1 + sy_v))
                if dx_b * dx_b + dy_b * dy_b >= (min_gap + half_w) ** 2 and min_gap < float("inf"):
                    continue
                kb0_s = (kb0[0], kb0[1] + s1, kb0[2] + s2)
                kb1_s = (kb1[0], kb1[1] + s1, kb1[2] + s2)
                if ka0 == kb0_s or ka0 == kb1_s or ka1 == kb0_s or ka1 == kb1_s:
                    continue
                d_cl = _exact_seg_dist(
                    p0a,
                    p1a,
                    np.array([p0b[0] + sx_v, p0b[1] + sy_v]),
                    np.array([p1b[0] + sx_v, p1b[1] + sy_v]),
                ) - half_w
                if d_cl < min_gap:
                    min_gap = d_cl

    strain_cases = [
        np.array([[1.0, 0.0], [0.0, 0.0]]),
        np.array([[0.0, 0.0], [0.0, 1.0]]),
        np.array([[0.0, 0.5], [0.5, 0.0]]),
    ]
    free = [d for d in range(n_dof) if d not in (0, 1)]
    K_ff = K[np.ix_(free, free)]
    u_sols = []
    rhs_jumps = []
    for H in strain_cases:
        rhs = np.zeros(n_dof, dtype=np.float64)
        e_jump_list = []
        for dofs, ke, shift in beam_data:
            du_m = H @ shift
            u_shift = np.array([0.0, 0.0, 0.0, du_m[0], du_m[1], 0.0], dtype=np.float64)
            f_e = -ke @ u_shift
            for a_l in range(6):
                rhs[dofs[a_l]] += f_e[a_l]
            e_jump_list.append(u_shift)
        u_per = np.zeros(n_dof, dtype=np.float64)
        u_per[free] = np.linalg.solve(K_ff, rhs[free])
        u_sols.append(u_per)
        rhs_jumps.append(e_jump_list)

    C = np.zeros((3, 3), dtype=np.float64)
    for a in range(3):
        for b in range(3):
            energy = 0.0
            for idx, (dofs, ke, _) in enumerate(beam_data):
                ua = u_sols[a][dofs] + rhs_jumps[a][idx]
                ub = u_sols[b][dofs] + rhs_jumps[b][idx]
                energy += float(ua @ ke @ ub)
            C[a, b] = energy / cell_area

    S = np.linalg.inv(C)
    hom = {
        "rho": min(1.0, solid_area / max(cell_area, 1e-12)),
        "E_x": 1.0 / float(S[0, 0]),
        "E_y": 1.0 / float(S[1, 1]),
        "G_xy": 1.0 / float(S[2, 2]),
        "nu_xy": -float(S[1, 0]) / float(S[0, 0]),
        "eta_xy_x": float(S[2, 0]) / float(S[0, 0]),
    }
    return hom, float(min_gap), float(min_len), float(min_joint_angle_deg), nodes, (a1, a2)


_PRECOMP_CACHE: dict[tuple[float, float, float, str], PrecompensationResult] = {}


def precompensate_auxetic_cell(
    F: np.ndarray,
    *,
    mode: str = "var_t",
    t_bounds: tuple[float, float] = (0.042, 0.095),
    min_gap_req: float = 0.04,
    min_len_req: float = 0.22,
    min_angle_req_deg: float = 22.0,
) -> PrecompensationResult:
    """Polar-Frame VAR-T precompensation with 3x3 periodic clearance & joint-angle fabrication guards."""
    _, F_loc, mu, alpha_deg = polar_decompose_and_beltrami(F)
    zone, _, _, warning = evaluate_beltrami_policy(F)

    cache_key = (round(float(F_loc[0, 0]), 4), round(float(F_loc[0, 1]), 4), round(float(F_loc[1, 1]), 4), mode)
    if cache_key in _PRECOMP_CACHE:
        return _PRECOMP_CACHE[cache_key]

    ref = homogenize_reentrant_auxetic(np.eye(2))
    t_lo, t_hi = t_bounds

    if zone == "passive_pullback" or mode == "passive":
        t_vec = np.full(6, 0.06, dtype=np.float64)
        offs = np.zeros((3, 2), dtype=np.float64)
        hom, mgap, mlen, mang, comp_nodes, lat_vecs = _homogenize_var_t_cell(F_loc, offs, t_vec)
        res = PrecompensationResult(
            beltrami_mu=mu,
            shear_angle_deg=alpha_deg,
            policy_zone=zone,
            warning=warning,
            homogenized=hom,
            ref_homogenized=ref,
            e_x_recovery_pct=100.0 * hom["E_x"] / ref["E_x"],
            e_y_recovery_pct=100.0 * hom["E_y"] / ref["E_y"],
            rho_ratio=hom["rho"] / ref["rho"],
            strut_widths=t_vec,
            node_offsets=offs,
            compensated_nodes=comp_nodes,
            lattice_vectors=lat_vecs,
            min_gap=mgap,
            min_strut_len=mlen,
            min_joint_angle_deg=mang,
            feasible=(mgap >= min_gap_req and mlen >= min_len_req and mang >= min_angle_req_deg),
        )
        _PRECOMP_CACHE[cache_key] = res
        return res

    # Optimize 3 free internal node offsets (v1, v2, v3) + 3 strut thickness groups:
    # t = [t_vert, t_inc_a, t_inc_b, t_vert, t_inc_b, t_inc_a]
    def _unpack(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        offs = np.array([[x[0], x[1]], [x[2], x[3]], [x[4], x[5]]], dtype=np.float64)
        tv = float(np.clip(x[6], t_lo, t_hi))
        ta = float(np.clip(x[7], t_lo, t_hi))
        tb = float(np.clip(x[8], t_lo, t_hi))
        t_vec = np.array([tv, ta, tb, tv, tb, ta], dtype=np.float64)
        return offs, t_vec

    def _loss(x: np.ndarray) -> float:
        offs, t_vec = _unpack(x)
        try:
            hom, mgap, mlen, mang, _, _ = _homogenize_var_t_cell(F_loc, offs, t_vec)
        except np.linalg.LinAlgError:
            return 1e6
        if hom["E_x"] <= 0.0 or hom["E_y"] <= 0.0 or hom["G_xy"] <= 0.0:
            return 1e6
        ex_err = (hom["E_x"] / ref["E_x"] - 1.0) ** 2
        ey_err = (hom["E_y"] / ref["E_y"] - 1.0) ** 2
        nu_err = (hom["nu_xy"] - ref["nu_xy"]) ** 2
        eta_err = hom["eta_xy_x"] ** 2
        rho_err = (hom["rho"] / ref["rho"] - 1.0) ** 2
        pen = 0.0
        if mgap < min_gap_req:
            pen += 500.0 * (min_gap_req - mgap) ** 2
        if mlen < min_len_req:
            pen += 500.0 * (min_len_req - mlen) ** 2
        if mang < min_angle_req_deg:
            pen += 50.0 * (min_angle_req_deg - mang) ** 2
        return 14.0 * ex_err + 10.0 * ey_err + 10.0 * nu_err + 25.0 * eta_err + 6.0 * rho_err + pen

    # Three-start bounded L-BFGS-B search (zero-offset + partial pullback seeds)
    th = math.radians(25.0)
    h_c, l_c = 1.0, 0.65
    dx_c, dy_c = l_c * math.cos(th), l_c * math.sin(th)
    ref_n = np.array([[0.0, 0.0], [0.0, h_c], [dx_c, h_c - dy_c], [dx_c, dy_c]], dtype=np.float64)
    def_n = (F_loc @ ref_n.T).T
    d_back = (ref_n[1:] - def_n[1:]).ravel() * 0.5
    x0_list = [
        np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.065, 0.065, 0.055], dtype=np.float64),
        np.concatenate([d_back, np.array([0.060, 0.070, 0.050], dtype=np.float64)]),
        np.concatenate([d_back * 0.9, np.array([0.075, 0.085, 0.050], dtype=np.float64)]),
    ]
    bounds = [(-0.35, 0.35)] * 6 + [(t_lo, t_hi)] * 3
    best_opt = None
    for x0 in x0_list:
        x0_c = np.array([float(np.clip(x0[k], bounds[k][0], bounds[k][1])) for k in range(9)], dtype=np.float64)
        cand = minimize(_loss, x0_c, method="L-BFGS-B", bounds=bounds, options={"maxiter": 100})
        if best_opt is None or cand.fun < best_opt.fun:
            best_opt = cand
    best_x = best_opt.x
    best_x[:6] = np.clip(best_x[:6], -0.35, 0.35)
    best_x[6:] = np.clip(best_x[6:], t_lo, t_hi)

    offs, t_vec = _unpack(best_x)
    hom, mgap, mlen, mang, comp_nodes, lat_vecs = _homogenize_var_t_cell(F_loc, offs, t_vec)
    res = PrecompensationResult(
        beltrami_mu=mu,
        shear_angle_deg=alpha_deg,
        policy_zone=zone,
        warning=warning,
        homogenized=hom,
        ref_homogenized=ref,
        e_x_recovery_pct=100.0 * hom["E_x"] / ref["E_x"],
        e_y_recovery_pct=100.0 * hom["E_y"] / ref["E_y"],
        rho_ratio=hom["rho"] / ref["rho"],
        strut_widths=t_vec,
        node_offsets=offs,
        compensated_nodes=comp_nodes,
        lattice_vectors=lat_vecs,
        min_gap=mgap,
        min_strut_len=mlen,
        min_joint_angle_deg=mang,
        feasible=(mgap >= min_gap_req - 1e-4 and mlen >= min_len_req - 1e-4 and mang >= min_angle_req_deg - 1e-2),
    )
    _PRECOMP_CACHE[cache_key] = res
    return res


@dataclass
class GradedLatticeResult:
    """Spatially graded BRPS-mapped auxetic lattice evaluated directly from Stage 1-5 J_Phi."""

    struts: list[np.ndarray]
    strut_widths: list[float]
    cell_zones: list[str]
    cell_mu: np.ndarray
    cell_alpha_deg: np.ndarray
    passive_mean_ex_pct: float
    vart_mean_ex_pct: float
    passive_min_ex_pct: float
    vart_min_ex_pct: float
    passive_mean_eta: float
    vart_mean_eta: float
    zone_counts: dict[str, int]


def synthesize_graded_var_t_lattice(
    pb_map: PullbackMap,
    nu_cells: int = 16,
    nv_cells: int = 4,
    *,
    v_min: float = 0.06,
    v_max: float = 0.94,
) -> GradedLatticeResult:
    """Map spatially graded VAR-T auxetic cells through a BRPS PullbackMap using local J_Phi."""
    # Canonical 4-node re-entrant cell connectivity inside [0, 1]^2 (periodic corners stay connected)
    th = math.radians(25.0)
    h_c, l_c = 1.0, 0.65
    dx_c, dy_c = l_c * math.cos(th), l_c * math.sin(th)
    lx_ref = 2.0 * dx_c
    ly_ref = 2.0 * (h_c - dy_c)
    # Periodic 6-strut primitive cell mapped to [0, 1]^2 fractional coords
    ref_uv = np.array(
        [
            [0.0, 0.0],
            [0.0, h_c / ly_ref],
            [dx_c / lx_ref, (h_c - dy_c) / ly_ref],
            [dx_c / lx_ref, dy_c / ly_ref],
        ],
        dtype=np.float64,
    )
    beams = [
        (0, 1, 0, 0),
        (1, 2, 0, 0),
        (2, 1, 1, 0),
        (2, 3, 0, 1),
        (3, 0, 0, 0),
        (3, 0, 1, 0),
    ]

    struts: list[np.ndarray] = []
    strut_widths: list[float] = []
    cell_zones: list[str] = []
    mus: list[float] = []
    alphas: list[float] = []
    pas_ex: list[float] = []
    vt_ex: list[float] = []
    pas_eta: list[float] = []
    vt_eta: list[float] = []

    du_fd, dv_fd = 0.012, 0.012
    for iu in range(nu_cells):
        for iv in range(nv_cells):
            uc = (iu + 0.5) / float(nu_cells)
            vc = v_min + (v_max - v_min) * (iv + 0.5) / float(nv_cells)
            p_up = pb_map.eval_single(uc + du_fd, vc)
            p_um = pb_map.eval_single(uc - du_fd, vc)
            p_vp = pb_map.eval_single(uc, min(1.0, vc + dv_fd))
            p_vm = pb_map.eval_single(uc, max(0.0, vc - dv_fd))
            if any(x is None for x in (p_up, p_um, p_vp, p_vm)):
                continue

            e1 = (p_up - p_um) / (2.0 * du_fd)
            e2 = (p_vp - p_vm) / max(min(1.0, vc + dv_fd) - max(0.0, vc - dv_fd), 1e-9)
            a1 = e1 / max(float(np.linalg.norm(e1)), 1e-9)
            a2 = e2 / max(float(np.linalg.norm(e2)), 1e-9)
            F_cell = np.column_stack([a1, a2])
            if float(np.linalg.det(F_cell)) < 0.0:
                F_cell[:, 1] = -F_cell[:, 1]

            zone, mu, alpha_deg, _ = evaluate_beltrami_policy(F_cell)
            eff_a = min(alpha_deg, 180.0 - alpha_deg)
            cell_zones.append(zone)
            mus.append(mu)
            alphas.append(eff_a)

            # Quantize to 5-deg lookup for fast deterministic synthesis
            a_q = max(45.0, min(90.0, round(eff_a / 5.0) * 5.0))
            phi = math.radians((90.0 - a_q) / 2.0)
            Fq = np.array([[math.cos(phi), math.sin(phi)], [math.sin(phi), math.cos(phi)]], dtype=np.float64)
            rp = precompensate_auxetic_cell(Fq, mode="passive")
            rv = precompensate_auxetic_cell(Fq, mode="var_t")
            pas_ex.append(rp.e_x_recovery_pct)
            vt_ex.append(rv.e_x_recovery_pct)
            pas_eta.append(abs(rp.homogenized["eta_xy_x"]))
            vt_eta.append(abs(rv.homogenized["eta_xy_x"]))

            # Compute compensated fractional UV node positions (pinning node 0 at cell corner for inter-cell continuity)
            cell_uv = ref_uv.copy()
            if zone == "var_t_precompensation":
                # Convert physical node offsets into fractional cell coords
                inv_lat = np.linalg.inv(np.column_stack([rv.lattice_vectors[0], rv.lattice_vectors[1]]))
                for k in range(3):
                    d_frac = inv_lat @ rv.node_offsets[k]
                    cell_uv[k + 1] = np.clip(ref_uv[k + 1] + d_frac, 0.02, 0.98)
            t_vec = rv.strut_widths if zone == "var_t_precompensation" else rp.strut_widths

            for (ni, nj, bx, by), tw in zip(beams, t_vec):
                u0 = (iu + cell_uv[ni, 0]) / float(nu_cells)
                v0 = v_min + (v_max - v_min) * (iv + cell_uv[ni, 1]) / float(nv_cells)
                u1 = (iu + cell_uv[nj, 0] + bx) / float(nu_cells)
                v1 = v_min + (v_max - v_min) * (iv + cell_uv[nj, 1] + by) / float(nv_cells)
                if v1 > v_max + 1e-6 or v1 < v_min - 1e-6:
                    continue
                us = np.linspace(u0, u1, 3)
                vs = np.linspace(v0, v1, 3)
                pts = pb_map.eval_batch(us, vs)
                if not np.any(np.isnan(pts)):
                    struts.append(pts)
                    strut_widths.append(float(tw))

    z_counts: dict[str, int] = {}
    for z in cell_zones:
        z_counts[z] = z_counts.get(z, 0) + 1

    return GradedLatticeResult(
        struts=struts,
        strut_widths=strut_widths,
        cell_zones=cell_zones,
        cell_mu=np.asarray(mus, dtype=np.float64),
        cell_alpha_deg=np.asarray(alphas, dtype=np.float64),
        passive_mean_ex_pct=float(np.mean(pas_ex)) if pas_ex else 0.0,
        vart_mean_ex_pct=float(np.mean(vt_ex)) if vt_ex else 0.0,
        passive_min_ex_pct=float(np.min(pas_ex)) if pas_ex else 0.0,
        vart_min_ex_pct=float(np.min(vt_ex)) if vt_ex else 0.0,
        passive_mean_eta=float(np.mean(pas_eta)) if pas_eta else 0.0,
        vart_mean_eta=float(np.mean(vt_eta)) if vt_eta else 0.0,
        zone_counts=z_counts,
    )
