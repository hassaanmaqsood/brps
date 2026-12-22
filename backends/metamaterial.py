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
    strut_widths: np.ndarray  # (6,) in [0.042, 0.105]
    node_offsets: np.ndarray  # (2, 2) offsets of internal re-entrant nodes v2, v3
    min_gap: float
    min_strut_len: float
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
    """Three-zone Beltrami policy gate: <=0.05 passive, <=0.268 VAR-T, >0.27 BELTRAMI_CLEARANCE_WARNING."""
    _, _, mu, alpha_deg = polar_decompose_and_beltrami(F)
    if mu <= 0.05:
        return "passive_pullback", mu, alpha_deg, None
    if mu <= 0.2685:
        return "var_t_precompensation", mu, alpha_deg, None
    msg = (
        f"BELTRAMI_CLEARANCE_WARNING: |mu|={mu:.3f} > 0.27 (alpha={alpha_deg:.1f} deg < 55 deg). "
        "Recommend +/-1/4 singularity insertion or topology switch."
    )
    return "BELTRAMI_CLEARANCE_WARNING", mu, alpha_deg, msg


def _seg_to_seg_dist(a0: np.ndarray, a1: np.ndarray, b0: np.ndarray, b1: np.ndarray) -> float:
    """Approximate minimum Euclidean distance between two 2D line segments via dense sampling."""
    ts = np.linspace(0.15, 0.85, 7)
    pa = a0[None, :] + ts[:, None] * (a1 - a0)[None, :]
    pb = b0[None, :] + ts[:, None] * (b1 - b0)[None, :]
    d2 = np.sum((pa[:, None, :] - pb[None, :, :]) ** 2, axis=2)
    return float(math.sqrt(float(np.min(d2))))


def _homogenize_var_t_cell(
    F_loc: np.ndarray,
    node_offsets: np.ndarray,
    strut_widths: np.ndarray,
    *,
    h: float = 1.0,
    l: float = 0.65,
    theta_deg: float = 25.0,
    E_solid: float = 1.0,
) -> tuple[dict[str, float], float, float]:
    """Evaluate Euler-Bernoulli periodic homogenization + min_gap + min_strut_len for VAR-T cell."""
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
    # Apply internal node offsets to free internal nodes (v1, v2, v3) keeping periodic lattice vectors fixed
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
    seg_geom: list[tuple[np.ndarray, np.ndarray, float]] = []
    min_len = float("inf")
    solid_area = 0.0

    for b_idx, (i, j, sx, sy) in enumerate(beams):
        shift = sx * a1 + sy * a2
        p0 = nodes[i]
        p1 = nodes[j] + shift
        L = float(np.linalg.norm(p1 - p0))
        min_len = min(min_len, L)
        tb = float(strut_widths[b_idx])
        solid_area += L * tb
        ke = _beam_stiffness_2d(p0, p1, E_solid, tb)
        dofs = [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2]
        for a_l in range(6):
            for b_l in range(6):
                K[dofs[a_l], dofs[b_l]] += ke[a_l, b_l]
        beam_data.append((dofs, ke, shift))
        seg_geom.append((p0, p1, tb))

    # Fabrication clearance gap between non-adjacent struts (re-entrant apex-to-apex & inclined pairs)
    non_adj_pairs = [(1, 4), (2, 5), (0, 3), (1, 5), (2, 4)]
    min_gap = float("inf")
    for ia, ib in non_adj_pairs:
        p0a, p1a, ta = seg_geom[ia]
        p0b, p1b, tb = seg_geom[ib]
        d_cl = _seg_to_seg_dist(p0a, p1a, p0b, p1b) - 0.5 * (ta + tb)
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
    return hom, float(min_gap), float(min_len)


_PRECOMP_CACHE: dict[tuple[float, float, float, str], PrecompensationResult] = {}


def precompensate_auxetic_cell(
    F: np.ndarray,
    *,
    mode: str = "var_t",
    t_bounds: tuple[float, float] = (0.042, 0.105),
    min_gap_req: float = 0.04,
    min_len_req: float = 0.22,
) -> PrecompensationResult:
    """Polar-Frame VAR-T precompensation with three-zone Beltrami policy gate and hard clearance guards."""
    _, F_loc, mu, alpha_deg = polar_decompose_and_beltrami(F)
    zone, _, _, warning = evaluate_beltrami_policy(F)

    cache_key = (round(float(F_loc[0, 0]), 4), round(float(F_loc[0, 1]), 4), round(float(F_loc[1, 1]), 4), mode)
    if cache_key in _PRECOMP_CACHE:
        return _PRECOMP_CACHE[cache_key]

    ref = homogenize_reentrant_auxetic(np.eye(2))
    t_lo, t_hi = t_bounds

    if zone == "passive_pullback" or mode == "passive":
        t_vec = np.full(6, 0.06, dtype=np.float64)
        offs = np.zeros((2, 2), dtype=np.float64)
        hom, mgap, mlen = _homogenize_var_t_cell(F_loc, offs, t_vec)
        res = PrecompensationResult(
            beltrami_mu=mu,
            shear_angle_deg=alpha_deg,
            policy_zone=zone,
            warning=warning,
            homogenized=hom,
            ref_homogenized=ref,
            e_x_recovery_pct=100.0 * hom["E_x"] / ref["E_x"],
            strut_widths=t_vec,
            node_offsets=offs,
            min_gap=mgap,
            min_strut_len=mlen,
            feasible=(mgap >= min_gap_req and mlen >= min_len_req),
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
            hom, mgap, mlen = _homogenize_var_t_cell(F_loc, offs, t_vec)
        except np.linalg.LinAlgError:
            return 1e6
        if hom["E_x"] <= 0.0 or hom["E_y"] <= 0.0 or hom["G_xy"] <= 0.0:
            return 1e6
        ex_err = (hom["E_x"] / ref["E_x"] - 1.0) ** 2
        nu_err = (hom["nu_xy"] - ref["nu_xy"]) ** 2
        eta_err = hom["eta_xy_x"] ** 2
        pen = 0.0
        if mgap < min_gap_req:
            pen += 500.0 * (min_gap_req - mgap) ** 2
        if mlen < min_len_req:
            pen += 500.0 * (min_len_req - mlen) ** 2
        return 14.0 * ex_err + 12.0 * nu_err + 25.0 * eta_err + pen

    x0 = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.072, 0.080, 0.050], dtype=np.float64)
    bounds = [(-0.45, 0.45)] * 6 + [(t_lo, t_hi)] * 3
    opt = minimize(_loss, x0, method="Powell", bounds=bounds, options={"maxiter": 80, "ftol": 1e-6})
    opt2 = minimize(_loss, opt.x, method="Nelder-Mead", options={"maxiter": 300, "xatol": 1e-4, "fatol": 1e-6})
    best_x = opt2.x if opt2.fun < opt.fun else opt.x
    best_x[6:] = np.clip(best_x[6:], t_lo, t_hi)

    offs, t_vec = _unpack(best_x)
    hom, mgap, mlen = _homogenize_var_t_cell(F_loc, offs, t_vec)
    res = PrecompensationResult(
        beltrami_mu=mu,
        shear_angle_deg=alpha_deg,
        policy_zone=zone,
        warning=warning,
        homogenized=hom,
        ref_homogenized=ref,
        e_x_recovery_pct=100.0 * hom["E_x"] / ref["E_x"],
        strut_widths=t_vec,
        node_offsets=offs,
        min_gap=mgap,
        min_strut_len=mlen,
        feasible=(mgap >= min_gap_req - 1e-4 and mlen >= min_len_req - 1e-4),
    )
    _PRECOMP_CACHE[cache_key] = res
    return res
