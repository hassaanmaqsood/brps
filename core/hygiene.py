"""Stage 1: Geometry Hygiene — integer quantization, winding normalization, spike/micro-edge stripping."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

import numpy as np


def signed_area(ring: np.ndarray) -> float:
    """Compute signed area of a closed 2D polygon ring (>0 CCW, <0 CW)."""
    if len(ring) < 3:
        return 0.0
    x = ring[:, 0]
    y = ring[:, 1]
    return 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))


def points_in_ring(pts: np.ndarray, ring: np.ndarray) -> np.ndarray:
    """Vectorized ray-casting point-in-polygon test for an array of 2D points (N, 2)."""
    pts = np.asarray(pts, dtype=np.float64)
    if pts.ndim == 1:
        pts = pts[None, :]
    x = pts[:, 0]
    y = pts[:, 1]
    n = len(ring)
    inside = np.zeros(len(pts), dtype=bool)
    x1 = ring[:, 0]
    y1 = ring[:, 1]
    x2 = np.roll(x1, -1)
    y2 = np.roll(y1, -1)
    for i in range(n):
        yi, yj = y1[i], y2[i]
        xi, xj = x1[i], x2[i]
        cond = (yi > y) != (yj > y)
        denom = (yj - yi) if yj != yi else 1e-30
        x_int = (xj - xi) * (y - yi) / denom + xi
        inside ^= cond & (x < x_int)
    return inside


def _orient2d(ax: float, ay: float, bx: float, by: float, cx: float, cy: float) -> float:
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)


def segments_strictly_intersect(
    a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray, eps: float = 1e-12
) -> bool:
    """Return True if open segments (a,b) and (c,d) properly intersect (excluding shared endpoints)."""
    if (
        max(a[0], b[0]) < min(c[0], d[0]) - eps
        or max(c[0], d[0]) < min(a[0], b[0]) - eps
        or max(a[1], b[1]) < min(c[1], d[1]) - eps
        or max(c[1], d[1]) < min(a[1], b[1]) - eps
    ):
        return False
    o1 = _orient2d(a[0], a[1], b[0], b[1], c[0], c[1])
    o2 = _orient2d(a[0], a[1], b[0], b[1], d[0], d[1])
    o3 = _orient2d(c[0], c[1], d[0], d[1], a[0], a[1])
    o4 = _orient2d(c[0], c[1], d[0], d[1], b[0], b[1])
    return (o1 * o2 < -eps * eps) and (o3 * o4 < -eps * eps)


def count_segment_intersections(segments: np.ndarray, skip_adjacent_pairs: set[tuple[int, int]] | None = None) -> int:
    """Count proper intersections among segments of shape (M, 2, 2) using sweep-line x-sorting."""
    m = len(segments)
    if m < 2:
        return 0
    xmin = np.minimum(segments[:, 0, 0], segments[:, 1, 0])
    xmax = np.maximum(segments[:, 0, 0], segments[:, 1, 0])
    order = np.argsort(xmin)
    count = 0
    skip = skip_adjacent_pairs or set()
    for idx_a in range(m):
        i = int(order[idx_a])
        xi_max = xmax[i]
        a0, a1 = segments[i, 0], segments[i, 1]
        for idx_b in range(idx_a + 1, m):
            j = int(order[idx_b])
            if xmin[j] > xi_max + 1e-12:
                break
            pair = (i, j) if i < j else (j, i)
            if pair in skip:
                continue
            b0, b1 = segments[j, 0], segments[j, 1]
            # Skip segments sharing an endpoint
            if (
                np.allclose(a0, b0, atol=1e-11)
                or np.allclose(a0, b1, atol=1e-11)
                or np.allclose(a1, b0, atol=1e-11)
                or np.allclose(a1, b1, atol=1e-11)
            ):
                continue
            if segments_strictly_intersect(a0, a1, b0, b1):
                count += 1
    return count


def ring_has_self_intersection(ring: np.ndarray) -> bool:
    """Return True if a closed polygon ring has any non-adjacent segment intersections."""
    n = len(ring)
    if n < 4:
        return False
    segs = np.stack([ring, np.roll(ring, -1, axis=0)], axis=1)
    adj = {(i, (i + 1) % n) if i < (i + 1) % n else ((i + 1) % n, i) for i in range(n)}
    return count_segment_intersections(segs, skip_adjacent_pairs=adj) > 0


def clean_ring(
    coords: Sequence[Sequence[float]] | np.ndarray,
    *,
    ccw: bool = True,
    scale: int = 10_000,
    min_edge_len: float = 1e-4,
    collinear_tol_deg: float = 0.25,
) -> np.ndarray:
    """Quantize to int64, strip micro-edges, collinear vertices, and 180-deg spikes, and orient."""
    pts = np.asarray(coords, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[1] != 2 or len(pts) < 3:
        raise ValueError("Polygon ring must have shape (N, 2) with N >= 3.")

    # Drop closing duplicate if provided
    if np.allclose(pts[0], pts[-1], atol=1e-12):
        pts = pts[:-1]

    # Integer-coordinate quantization (Clipper2 Path64 semantics)
    q = np.rint(pts * scale).astype(np.int64)
    pts = q.astype(np.float64) / float(scale)

    sin_tol = math.sin(math.radians(collinear_tol_deg))

    # Fixed-point cleanup of consecutive duplicates, micro-edges, collinear vertices, and 180-deg spikes
    for _ in range(32):
        changed = False
        # 1. Remove micro-edges / consecutive duplicates
        if len(pts) >= 3:
            kept = [pts[0]]
            for p in pts[1:]:
                if float(np.linalg.norm(p - kept[-1])) >= min_edge_len:
                    kept.append(p)
            while len(kept) > 1 and float(np.linalg.norm(kept[-1] - kept[0])) < min_edge_len:
                kept.pop()
            if len(kept) != len(pts):
                pts = np.asarray(kept, dtype=np.float64)
                changed = True

        if len(pts) < 3:
            break

        # 2. Remove collinear points and 180-deg spikes
        n = len(pts)
        keep_mask = np.ones(n, dtype=bool)
        for i in range(n):
            p_prev = pts[(i - 1) % n]
            p_curr = pts[i]
            p_next = pts[(i + 1) % n]
            v1 = p_curr - p_prev
            v2 = p_next - p_curr
            n1 = float(np.linalg.norm(v1))
            n2 = float(np.linalg.norm(v2))
            if n1 < min_edge_len or n2 < min_edge_len:
                keep_mask[i] = False
                continue
            cross = abs(v1[0] * v2[1] - v1[1] * v2[0]) / (n1 * n2)
            dot = (v1[0] * v2[0] + v1[1] * v2[1]) / (n1 * n2)
            # Collinear continuation (dot > 0, cross ~ 0) OR 180-deg spike (dot < 0, cross ~ 0)
            if cross < sin_tol and abs(dot) > 1.0 - 1e-3:
                keep_mask[i] = False
        if not np.all(keep_mask):
            pts = pts[keep_mask]
            changed = True
        if not changed:
            break

    if len(pts) < 3:
        raise ValueError("Polygon collapsed to fewer than 3 vertices after hygiene.")

    if ring_has_self_intersection(pts):
        raise ValueError("Polygon has self-intersections.")

    area = signed_area(pts)
    if abs(area) < 1e-12:
        raise ValueError("Polygon has zero area after hygiene.")
    if ccw and area < 0:
        pts = pts[::-1].copy()
    elif (not ccw) and area > 0:
        pts = pts[::-1].copy()
    return pts


@dataclass(frozen=True)
class PolyDomain:
    """Strictly simple 2D planar domain (CCW outer boundary, CW holes)."""

    outer: np.ndarray
    holes: tuple[np.ndarray, ...]
    bbox: tuple[float, float, float, float]
    diag: float

    @property
    def num_holes(self) -> int:
        return len(self.holes)

    def contains(self, pts: np.ndarray) -> np.ndarray:
        """Return boolean mask of points strictly inside outer and outside all holes."""
        inside = points_in_ring(pts, self.outer)
        for hole in self.holes:
            inside &= ~points_in_ring(pts, hole)
        return inside

    def all_segments(self) -> np.ndarray:
        """Return all boundary segments as shape (M, 2, 2)."""
        rings = [self.outer, *self.holes]
        return np.concatenate([np.stack([r, np.roll(r, -1, axis=0)], axis=1) for r in rings], axis=0)

    def dist_to_boundary(self, pts: np.ndarray) -> np.ndarray:
        """Exact Euclidean distance from points (N, 2) to the closest boundary segment."""
        pts = np.asarray(pts, dtype=np.float64)
        if pts.ndim == 1:
            pts = pts[None, :]
        segs = self.all_segments()
        a = segs[:, 0, :]  # (M, 2)
        b = segs[:, 1, :]  # (M, 2)
        ab = b - a
        ab_len2 = np.sum(ab * ab, axis=1)
        ab_len2 = np.where(ab_len2 > 1e-24, ab_len2, 1.0)
        # Vectorized chunking to stay memory-light on large contours
        out = np.full(len(pts), np.inf, dtype=np.float64)
        chunk = 512
        for start in range(0, len(pts), chunk):
            p = pts[start : start + chunk]  # (C, 2)
            ap = p[:, None, :] - a[None, :, :]  # (C, M, 2)
            t = np.sum(ap * ab[None, :, :], axis=2) / ab_len2[None, :]
            t = np.clip(t, 0.0, 1.0)
            proj = a[None, :, :] + t[:, :, None] * ab[None, :, :]
            d2 = np.sum((p[:, None, :] - proj) ** 2, axis=2)
            out[start : start + chunk] = np.sqrt(np.min(d2, axis=1))
        return out

    def validate(self) -> None:
        """Enforce Stage 1 hard invariants."""
        if signed_area(self.outer) <= 0:
            raise ValueError("Outer boundary must be strictly CCW.")
        if ring_has_self_intersection(self.outer):
            raise ValueError("Outer boundary has self-intersections.")
        for idx, hole in enumerate(self.holes):
            if signed_area(hole) >= 0:
                raise ValueError(f"Hole {idx} must be strictly CW.")
            if ring_has_self_intersection(hole):
                raise ValueError(f"Hole {idx} has self-intersections.")
            if not np.all(points_in_ring(hole, self.outer)):
                raise ValueError(f"Hole {idx} is not strictly inside outer boundary.")
        # Check cross-ring intersections
        segs = self.all_segments()
        if count_segment_intersections(segs) > 0:
            raise ValueError("Boundary rings intersect each other.")


def sanitize_domain(
    outer: Sequence[Sequence[float]] | np.ndarray,
    holes: Sequence[Sequence[Sequence[float]] | np.ndarray] = (),
    *,
    scale: int = 10_000,
    min_edge_len: float = 1e-4,
    collinear_tol_deg: float = 0.25,
) -> PolyDomain:
    """Run Stage 1 Geometry Hygiene and return a validated PolyDomain."""
    clean_outer = clean_ring(
        outer, ccw=True, scale=scale, min_edge_len=min_edge_len, collinear_tol_deg=collinear_tol_deg
    )
    clean_holes = tuple(
        clean_ring(h, ccw=False, scale=scale, min_edge_len=min_edge_len, collinear_tol_deg=collinear_tol_deg)
        for h in holes
    )
    xmin, ymin = float(np.min(clean_outer[:, 0])), float(np.min(clean_outer[:, 1]))
    xmax, ymax = float(np.max(clean_outer[:, 0])), float(np.max(clean_outer[:, 1]))
    diag = math.hypot(xmax - xmin, ymax - ymin)
    dom = PolyDomain(
        outer=clean_outer,
        holes=clean_holes,
        bbox=(xmin, ymin, xmax, ymax),
        diag=diag,
    )
    dom.validate()
    return dom
