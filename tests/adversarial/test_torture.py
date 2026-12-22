"""Phase 2.3: Adversarial Geometry Torture Suite & Numerical Underflow Guards."""

from __future__ import annotations

import math

import numpy as np
import pytest

from core.hygiene import sanitize_domain, signed_area
from core.mesh import triangulate_domain
from core.retract import extract_medial_retract
from core.solver import clamp_epsilon, count_interior_extrema, solve_screened_poisson_morph


def test_collinear_and_180_deg_spike_stripping():
    """Strip 180-deg spikes and collinear redundant vertices cleanly."""
    # Square with a 180-deg spike jutting out and back along the bottom edge, plus collinear points
    dirty = [
        [0.0, 0.0],
        [0.5, 0.0],
        [0.5, -0.3],  # spike tip? No, true 180-deg needle goes out and back along same line:
        [0.5, 0.0],
        [1.0, 0.0],
        [1.0, 0.5],  # collinear midpoint
        [1.0, 1.0],
        [0.0, 1.0],
    ]
    # Note: the spike (0.5, 0) -> (0.5, -0.3) -> (0.5, 0) has a 180-deg turn at (0.5, -0.3)
    dom = sanitize_domain(dirty)
    assert len(dom.outer) == 4, f"Expected clean 4-vertex square, got {len(dom.outer)} vertices: {dom.outer}"
    assert signed_area(dom.outer) == pytest.approx(1.0, abs=1e-4)


def test_micro_edges_removal():
    """Remove 1e-5 mm micro-edges without breaking polygon validity."""
    dirty = [
        [0.0, 0.0],
        [1e-5, 0.0],
        [2e-5, 1e-5],
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
    ]
    dom = sanitize_domain(dirty, min_edge_len=1e-3)
    assert len(dom.outer) == 4
    assert signed_area(dom.outer) == pytest.approx(1.0, abs=1e-3)


def test_cw_outer_and_ccw_hole_auto_reorientation():
    """Automatically normalize reversed winding orders (CW outer -> CCW, CCW hole -> CW)."""
    cw_outer = [[0.0, 0.0], [0.0, 2.0], [2.0, 2.0], [2.0, 0.0]]
    ccw_hole = [[0.6, 0.6], [1.4, 0.6], [1.4, 1.4], [0.6, 1.4]]
    dom = sanitize_domain(cw_outer, [ccw_hole])
    assert signed_area(dom.outer) > 0
    assert signed_area(dom.holes[0]) < 0


def test_self_intersecting_bowtie_rejected():
    """Reject self-intersecting bowtie polygon at Stage 1."""
    bowtie = [[0.0, 0.0], [1.0, 1.0], [1.0, 0.0], [0.0, 1.0]]
    with pytest.raises(ValueError, match="self-intersection"):
        sanitize_domain(bowtie)


def test_acute_5_deg_sliver_survives_pipeline():
    """Survive an acute 5-degree sliver wedge without NaN or interior extrema."""
    ang = math.radians(5.0)
    sliver = [
        [0.0, 0.0],
        [2.0, 0.0],
        [2.0 * math.cos(ang), 2.0 * math.sin(ang)],
    ]
    dom = sanitize_domain(sliver)
    tree = extract_medial_retract(dom, sample_density=160)
    assert len(tree.vertices) >= 1
    assert np.all(dom.contains(tree.vertices))

    mesh = triangulate_domain(dom, h_max=0.12, medial_tree=tree)
    v, _ = solve_screened_poisson_morph(mesh, eps=0.05)
    assert not np.any(np.isnan(v))
    assert count_interior_extrema(mesh, v) == 0


def test_sub_nozzle_neck_domain():
    """Dumbbell with narrow neck (w < 1.2 d_min) produces valid medial tree and finite field."""
    dumbbell = [
        [-2.0, -1.0],
        [-0.3, -1.0],
        [-0.3, -0.12],
        [0.3, -0.12],
        [0.3, -1.0],
        [2.0, -1.0],
        [2.0, 1.0],
        [0.3, 1.0],
        [0.3, 0.12],
        [-0.3, 0.12],
        [-0.3, 1.0],
        [-2.0, 1.0],
    ]
    dom = sanitize_domain(dumbbell)
    tree = extract_medial_retract(dom, sample_density=140)
    assert np.all(dom.contains(tree.vertices))
    mesh = triangulate_domain(dom, h_max=0.18, medial_tree=tree)
    v, _ = solve_screened_poisson_morph(mesh, eps=0.08)
    assert not np.any(np.isnan(v))
    assert count_interior_extrema(mesh, v) == 0


def test_epsilon_underflow_guard():
    """Verify eps is clamped to >= D/400 so exp(-d/eps) never underflows float64."""
    D = 100.0
    clamped = clamp_epsilon(1e-9, D)
    assert clamped == pytest.approx(D / 400.0)
    # exp(-D / clamped) = exp(-400) > 1e-175 >> 1e-308 (safe float64)
    assert math.exp(-D / clamped) > 1e-200


def test_high_resolution_contour_hygiene():
    """Sanitize a high-resolution N=5,000 vertex contour cleanly and quickly."""
    angles = np.linspace(0.0, 2.0 * math.pi, 5000, endpoint=False)
    r = 10.0 + 0.5 * np.sin(5.0 * angles)
    pts = np.column_stack([r * np.cos(angles), r * np.sin(angles)])
    dom = sanitize_domain(pts, min_edge_len=1e-4, collinear_tol_deg=0.05)
    assert len(dom.outer) > 500
    assert signed_area(dom.outer) > 0
