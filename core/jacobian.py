"""Stage 5: Pullback Jacobian Engine — J_Phi, transverse span, bead width, clamping, T-junction branching."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from core.solver import FieldSolution


@dataclass
class JacobianDiagnostics:
    """Element-wise pullback Jacobian metrics."""

    J: np.ndarray  # (F, 2, 2) where col 0 = dPhi/du, col 1 = dPhi/dv
    det_J: np.ndarray  # (F,)
    s_u: np.ndarray  # (F,) tangential stretch ||dPhi/du||
    s_v: np.ndarray  # (F,) transverse stretch ||dPhi/dv|| = 1 / ||grad v||
    shear_angle_deg: np.ndarray  # (F,) angle between dPhi/du and dPhi/dv (90 deg = orthogonal)
    conformal_ratio: np.ndarray  # (F,) sigma_max / sigma_min (>= 1.0, 1.0 = conformal)
    grad_v_norm: np.ndarray  # (F,) ||grad v||


@dataclass
class BranchingPlan:
    """Adaptive track-count profile M(u) with smooth T-junction transition zones."""

    u_grid: np.ndarray
    w_u: np.ndarray
    track_counts: np.ndarray  # integer M(u)
    transition_zones: list[tuple[float, float, int, int]]  # (u_start, u_end, M_before, M_after)


class PullbackMap:
    """Continuous pullback map Phi: [0, 1]^2 -> Omega with fast barycentric evaluation and Jacobian queries."""

    def __init__(self, solution: FieldSolution) -> None:
        if solution.cut_vertices is None or solution.cut_faces is None or solution.u_cut is None or solution.v_cut is None:
            raise ValueError("PullbackMap requires a FieldSolution with harmonic conjugate u_cut computed.")
        self.cut_V = solution.cut_vertices
        self.cut_F = solution.cut_faces
        self.u_cut = solution.u_cut
        self.v_cut = solution.v_cut
        self.uv = np.column_stack([self.u_cut, self.v_cut])

        # Build UV triangle centroids and bounding boxes for fast barycentric lookup
        q0 = self.uv[self.cut_F[:, 0]]
        q1 = self.uv[self.cut_F[:, 1]]
        q2 = self.uv[self.cut_F[:, 2]]
        self._q0 = q0
        self._e1 = q1 - q0
        self._e2 = q2 - q0
        self._det_uv = self._e1[:, 0] * self._e2[:, 1] - self._e1[:, 1] * self._e2[:, 0]
        self._centroids_uv = (q0 + q1 + q2) / 3.0
        self._tree = cKDTree(self._centroids_uv)

        # Normalize u range [u_min, u_max] (typically [0, 1])
        self.u_min = float(np.min(self.u_cut))
        self.u_max = float(np.max(self.u_cut))
        self.u_span = max(self.u_max - self.u_min, 1e-12)

    def eval_single(self, u: float, v: float) -> np.ndarray | None:
        """Evaluate Phi(u, v) for periodic u (mod 1) and v in [0, 1], seamless across the branch cut."""
        u_mod = u % 1.0
        v_c = float(np.clip(v, 0.0, 1.0))
        k = min(32, len(self.cut_F))

        best_idx = -1
        best_err = float("inf")
        best_bary = (1.0, 0.0, 0.0)

        for u_try in (u_mod, u_mod + 1.0, u_mod - 1.0):
            q = np.array([u_try, v_c], dtype=np.float64)
            _, cand = self._tree.query(q, k=k)
            cand = np.atleast_1d(cand)
            for fi in cand:
                det = self._det_uv[fi]
                if abs(det) < 1e-18:
                    continue
                r = q - self._q0[fi]
                a = (r[0] * self._e2[fi, 1] - r[1] * self._e2[fi, 0]) / det
                b = (self._e1[fi, 0] * r[1] - self._e1[fi, 1] * r[0]) / det
                c = 1.0 - a - b
                if a >= -1e-6 and b >= -1e-6 and c >= -1e-6:
                    f = self.cut_F[fi]
                    return c * self.cut_V[f[0]] + a * self.cut_V[f[1]] + b * self.cut_V[f[2]]
                err = max(0.0, -a) + max(0.0, -b) + max(0.0, -c)
                if err < best_err:
                    best_err = err
                    best_idx = int(fi)
                    best_bary = (c, a, b)

        if best_idx >= 0 and best_err < 0.25:
            c, a, b = best_bary
            c, a, b = max(c, 0.0), max(a, 0.0), max(b, 0.0)
            s = c + a + b
            if s > 1e-12:
                f = self.cut_F[best_idx]
                return (c * self.cut_V[f[0]] + a * self.cut_V[f[1]] + b * self.cut_V[f[2]]) / s
        return None

    def eval_batch(self, u_arr: np.ndarray, v_arr: np.ndarray) -> np.ndarray:
        """Evaluate Phi on arrays of (u, v) coordinates; returns (N, 2) with NaN for unmapped."""
        u_arr = np.asarray(u_arr, dtype=np.float64)
        v_arr = np.asarray(v_arr, dtype=np.float64)
        out = np.full((len(u_arr), 2), np.nan, dtype=np.float64)
        for i in range(len(u_arr)):
            pt = self.eval_single(float(u_arr[i]), float(v_arr[i]))
            if pt is not None:
                out[i] = pt
        return out

    def eval_grid(self, u_vals: np.ndarray, v_vals: np.ndarray) -> np.ndarray:
        """Evaluate Phi on tensor grid (len(u_vals), len(v_vals), 2)."""
        nu, nv = len(u_vals), len(v_vals)
        grid = np.full((nu, nv, 2), np.nan, dtype=np.float64)
        for i, u in enumerate(u_vals):
            for j, v in enumerate(v_vals):
                pt = self.eval_single(float(u), float(v))
                if pt is not None:
                    grid[i, j] = pt
        return grid

    def compute_jacobians(self) -> JacobianDiagnostics:
        """Compute exact per-triangle pullback Jacobian J_Phi = [dPhi/du, dPhi/dv]."""
        f = self.cut_F
        p0 = self.cut_V[f[:, 0]]
        p1 = self.cut_V[f[:, 1]]
        p2 = self.cut_V[f[:, 2]]
        dp1 = p1 - p0
        dp2 = p2 - p0

        q0 = self.uv[f[:, 0]]
        q1 = self.uv[f[:, 1]]
        q2 = self.uv[f[:, 2]]
        dq1 = q1 - q0
        dq2 = q2 - q0

        det_uv = dq1[:, 0] * dq2[:, 1] - dq1[:, 1] * dq2[:, 0]
        safe_det = np.where(np.abs(det_uv) > 1e-18, det_uv, np.where(det_uv >= 0, 1e-18, -1e-18))

        # dX = J * dU => J = dX * inv(dU)
        # dU = [[dq1_u, dq2_u], [dq1_v, dq2_v]]
        # inv(dU) = (1/det_uv) * [[dq2_v, -dq2_u], [-dq1_v, dq1_u]]
        inv00 = dq2[:, 1] / safe_det
        inv01 = -dq2[:, 0] / safe_det
        inv10 = -dq1[:, 1] / safe_det
        inv11 = dq1[:, 0] / safe_det

        # Col 0 = dPhi/du, Col 1 = dPhi/dv
        j00 = dp1[:, 0] * inv00 + dp2[:, 0] * inv10
        j10 = dp1[:, 1] * inv00 + dp2[:, 1] * inv10
        j01 = dp1[:, 0] * inv01 + dp2[:, 0] * inv11
        j11 = dp1[:, 1] * inv01 + dp2[:, 1] * inv11

        J = np.zeros((len(f), 2, 2), dtype=np.float64)
        J[:, 0, 0] = j00
        J[:, 1, 0] = j10
        J[:, 0, 1] = j01
        J[:, 1, 1] = j11

        det_J = j00 * j11 - j01 * j10
        s_u = np.sqrt(j00 * j00 + j10 * j10)
        s_v = np.sqrt(j01 * j01 + j11 * j11)

        cos_a = np.clip((j00 * j01 + j10 * j11) / np.maximum(s_u * s_v, 1e-18), -1.0, 1.0)
        shear_deg = np.degrees(np.arccos(cos_a))

        # Singular values of 2x2 matrix J
        # Frobenius norm^2 = s1^2 + s2^2, det = s1 * s2
        frob2 = j00 * j00 + j10 * j10 + j01 * j01 + j11 * j11
        disc = np.sqrt(np.maximum(frob2 * frob2 - 4.0 * det_J * det_J, 0.0))
        sig_max = np.sqrt(np.maximum(0.5 * (frob2 + disc), 1e-24))
        sig_min = np.sqrt(np.maximum(0.5 * (frob2 - disc), 1e-24))
        conf_ratio = sig_max / sig_min

        # Exact ||grad v|| directly from physical triangle
        area2 = dp1[:, 0] * dp2[:, 1] - dp1[:, 1] * dp2[:, 0]
        safe_a2 = np.where(np.abs(area2) > 1e-24, area2, 1e-24)
        dv1 = self.v_cut[f[:, 1]] - self.v_cut[f[:, 0]]
        dv2 = self.v_cut[f[:, 2]] - self.v_cut[f[:, 0]]
        gvx = (dv1 * dp2[:, 1] - dv2 * dp1[:, 1]) / safe_a2
        gvy = (-dv1 * dp2[:, 0] + dv2 * dp1[:, 0]) / safe_a2
        grad_v_norm = np.sqrt(gvx * gvx + gvy * gvy)

        return JacobianDiagnostics(
            J=J,
            det_J=det_J,
            s_u=s_u,
            s_v=s_v,
            shear_angle_deg=shear_deg,
            conformal_ratio=conf_ratio,
            grad_v_norm=grad_v_norm,
        )


def compute_transverse_span(
    pb_map: PullbackMap, n_u: int = 64, n_v: int = 32
) -> tuple[np.ndarray, np.ndarray]:
    """Compute transverse arc-length span w(u) = integral_0^1 ||dPhi/dv|| dv."""
    u_grid = np.linspace(0.0, 1.0, n_u, endpoint=False)
    v_grid = np.linspace(0.0, 1.0, n_v)
    pts = pb_map.eval_grid(u_grid, v_grid)
    w_u = np.zeros(n_u, dtype=np.float64)
    for i in range(n_u):
        row = pts[i]
        valid = ~np.isnan(row[:, 0])
        if np.sum(valid) >= 2:
            diffs = np.diff(row[valid], axis=0)
            w_u[i] = float(np.sum(np.linalg.norm(diffs, axis=1)))
    return u_grid, w_u


def compute_clamping_frontier(
    pb_map: PullbackMap,
    d_min: float,
    *,
    n_u: int = 64,
    n_v: int = 32,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute v_max(u) where local tangential circumference or opposite-bank clearance drops to d_min."""
    u_grid = np.linspace(0.0, 1.0, n_u, endpoint=False)
    v_grid = np.linspace(0.0, 1.0, n_v)
    pts = pb_map.eval_grid(u_grid, v_grid)
    v_max = np.ones(n_u, dtype=np.float64)

    for j in range(n_v):
        ring = pts[:, j, :]
        if np.any(np.isnan(ring)):
            continue
        # Opposite-bank clearance: distance between point u and antipodal point u + 0.5
        opp = np.roll(ring, n_u // 2, axis=0)
        clearance = np.linalg.norm(ring - opp, axis=1)
        clamped = clearance <= d_min
        for i in range(n_u):
            if clamped[i] and v_grid[j] < v_max[i]:
                v_max[i] = float(v_grid[j])
    return u_grid, v_max


def plan_track_branching(
    u_grid: np.ndarray,
    w_u: np.ndarray,
    *,
    d_min: float,
    d_nom: float,
    d_max: float,
    hysteresis: float = 0.15,
    l_trans_factor: float = 2.0,
) -> BranchingPlan:
    """Assign integer track counts M(u) with hysteresis and smooth T-junction transition ramps."""
    n = len(u_grid)
    M_u = np.zeros(n, dtype=np.int64)
    prev_m: int | None = None

    for i in range(n):
        w = max(float(w_u[i]), d_min)
        m_lo = max(1, int(math.ceil(w / d_max)))
        m_hi = max(m_lo, int(math.floor(w / d_min)))
        raw = w / d_nom
        if prev_m is None:
            m = int(round(raw))
        else:
            # Hysteresis deadband prevents transition chatter
            if raw > prev_m + 0.5 + hysteresis:
                m = int(round(raw))
            elif raw < prev_m - 0.5 - hysteresis:
                m = int(round(raw))
            else:
                m = prev_m
        m = max(m_lo, min(m_hi, m))
        M_u[i] = m
        prev_m = m

    # Identify transition zones with physical transition length >= 2 * d_nom
    du_trans = min(0.15, max(1.0 / n, (l_trans_factor * d_nom) / max(float(np.mean(w_u)) * 2.0 * math.pi, 1e-6)))
    transitions: list[tuple[float, float, int, int]] = []
    for i in range(n):
        nxt = (i + 1) % n
        if M_u[i] != M_u[nxt]:
            u_star = float(u_grid[nxt])
            transitions.append((max(0.0, u_star - 0.5 * du_trans), min(1.0, u_star + 0.5 * du_trans), int(M_u[i]), int(M_u[nxt])))

    return BranchingPlan(u_grid=u_grid, w_u=w_u, track_counts=M_u, transition_zones=transitions)


def bead_width_stats(diag: JacobianDiagnostics, n_tracks: int) -> dict[str, float]:
    """Summarize physical bead width distribution d = 1 / (M * ||grad v||)."""
    valid = diag.grad_v_norm > 1e-9
    d = 1.0 / (max(n_tracks, 1) * diag.grad_v_norm[valid])
    mean_d = float(np.mean(d))
    std_d = float(np.std(d))
    p5, p50, p95 = np.percentile(d, [5.0, 50.0, 95.0])
    return {
        "mean": mean_d,
        "cv": std_d / max(mean_d, 1e-12),
        "p5": float(p5),
        "p50": float(p50),
        "p95": float(p95),
        "p95_p5_ratio": float(p95 / max(p5, 1e-12)),
    }
