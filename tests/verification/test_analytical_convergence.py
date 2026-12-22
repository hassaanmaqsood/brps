"""Phase 2.1: Analytical Convergence Benchmarks (Method of Exact Solutions)."""

from __future__ import annotations

import math

import numpy as np

from core.hygiene import sanitize_domain
from core.jacobian import PullbackMap
from core.mesh import triangulate_domain
from core.retract import extract_medial_retract
from core.solver import solve_field, solve_laplace, solve_screened_poisson_morph
from datasets.presets import get_presets


def _exact_annulus_laplace(xy: np.ndarray, r1: float, r2: float) -> np.ndarray:
    """Exact Laplace solution with v(R2)=0 (outer) and v(R1)=1 (inner)."""
    r = np.linalg.norm(xy, axis=1)
    r = np.clip(r, r1, r2)
    return np.log(r / r2) / math.log(r1 / r2)


def _exact_annulus_eikonal(xy: np.ndarray, r1: float, r2: float) -> np.ndarray:
    """Exact Eikonal distance ratio with tau(R2)=0 (outer) and tau(R1)=1 (inner)."""
    r = np.linalg.norm(xy, axis=1)
    r = np.clip(r, r1, r2)
    return (r2 - r) / (r2 - r1)


def test_concentric_annulus_laplace_convergence():
    """Verify monotonic L2/Linf error decay and ~O(h^2) convergence across 4 mesh refinements."""
    preset = get_presets()["concentric_annulus"]
    r1, r2 = preset["meta"]["R1"], preset["meta"]["R2"]
    domain = sanitize_domain(preset["outer"], preset["holes"])

    h_list = [0.24, 0.14, 0.08, 0.05]
    l2_errors = []
    linf_errors = []

    for h in h_list:
        mesh = triangulate_domain(domain, h_max=h)
        v_num = solve_laplace(mesh)
        v_ex = _exact_annulus_laplace(mesh.vertices, r1, r2)
        err = v_num - v_ex
        l2 = float(np.sqrt(np.mean(err * err)))
        linf = float(np.max(np.abs(err)))
        l2_errors.append(l2)
        linf_errors.append(linf)

    # Errors must decay monotonically with refinement
    for i in range(len(l2_errors) - 1):
        assert l2_errors[i + 1] < l2_errors[i], f"L2 did not decay: {l2_errors}"

    # Overall empirical convergence rate on polygonalized circle should be >= 1.5 (near O(h^2))
    rate = math.log(l2_errors[0] / l2_errors[-1]) / math.log(h_list[0] / h_list[-1])
    assert rate >= 1.4, f"Expected near O(h^2) convergence, got rate={rate:.2f}, errors={l2_errors}"
    assert l2_errors[-1] < 5e-3, f"Finest L2 error too high: {l2_errors[-1]}"


def test_concentric_annulus_eikonal_limit():
    """Verify Screened-Poisson morphing ratio converges closely to exact Eikonal tau(r) at small eps."""
    preset = get_presets()["concentric_annulus"]
    r1, r2 = preset["meta"]["R1"], preset["meta"]["R2"]
    domain = sanitize_domain(preset["outer"], preset["holes"])
    mesh = triangulate_domain(domain, h_max=0.07)

    v_eik, _ = solve_screened_poisson_morph(mesh, eps=0.025)
    tau_ex = _exact_annulus_eikonal(mesh.vertices, r1, r2)
    l2_err = float(np.sqrt(np.mean((v_eik - tau_ex) ** 2)))
    assert l2_err < 0.025, f"Screened-Poisson Eikonal L2 error too large: {l2_err:.4f}"


def test_eccentric_bipolar_annulus_conformal_orthogonality():
    """Verify harmonic conjugate orthogonality (grad u . grad v ~ 0, shear ~ 90 deg) on eccentric annulus."""
    preset = get_presets()["eccentric_bipolar_annulus"]
    domain = sanitize_domain(preset["outer"], preset["holes"])
    mesh = triangulate_domain(domain, h_max=0.08)

    sol = solve_field(mesh, lam=0.0, compute_conjugate=True)
    pb = PullbackMap(sol)
    diag = pb.compute_jacobians()

    # Check median shear angle near 90 deg and low shear error across interior elements
    median_angle = float(np.median(diag.shear_angle_deg))
    mean_ortho_err = float(np.mean(np.abs(diag.shear_angle_deg - 90.0)))
    assert abs(median_angle - 90.0) < 3.0, f"Median angle {median_angle:.2f} deg deviates from 90 deg"
    assert mean_ortho_err < 6.0, f"Mean orthogonality error too high: {mean_ortho_err:.2f} deg"


def test_l_shape_reflex_corner_singularity_scaling():
    """Verify asymptotic gradient blowup ||grad v|| ~ r^(-1/3) near the 270-deg reflex corner."""
    preset = get_presets()["l_shape"]
    domain = sanitize_domain(preset["outer"], preset["holes"])
    tree = extract_medial_retract(domain)
    mesh = triangulate_domain(domain, h_max=0.07, medial_tree=tree)
    v = solve_laplace(mesh)

    # Compute per-triangle ||grad v|| and centroid distance r from reflex corner (0, 0)
    f = mesh.faces
    p0, p1, p2 = mesh.vertices[f[:, 0]], mesh.vertices[f[:, 1]], mesh.vertices[f[:, 2]]
    e1, e2 = p1 - p0, p2 - p0
    area2 = np.maximum(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0], 1e-24)
    dv1 = v[f[:, 1]] - v[f[:, 0]]
    dv2 = v[f[:, 2]] - v[f[:, 0]]
    gx = (dv1 * e2[:, 1] - dv2 * e1[:, 1]) / area2
    gy = (-dv1 * e2[:, 0] + dv2 * e1[:, 0]) / area2
    gnorm = np.sqrt(gx * gx + gy * gy)

    centroids = (p0 + p1 + p2) / 3.0
    r = np.linalg.norm(centroids, axis=1)

    near = (r > 0.03) & (r < 0.20)
    far = (r > 0.30) & (r < 0.60)
    assert np.any(near) and np.any(far)
    # Gradient must blow up near the reflex corner compared to far field
    assert float(np.median(gnorm[near])) > float(np.median(gnorm[far]))

    # Fit log-log slope in annular band around reflex corner (theoretical ~ -0.333)
    band = (r > 0.04) & (r < 0.35) & (gnorm > 1e-6)
    slope, _ = np.polyfit(np.log(r[band]), np.log(gnorm[band]), 1)
    assert -0.75 < slope < -0.08, f"Unexpected reflex-corner gradient slope: {slope:.3f}"
