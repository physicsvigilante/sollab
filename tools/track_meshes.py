"""Parametric native binary STL mesh generator for arbitrary curved tracks, grooves, and 3-D surfaces.

Extends Sollab's BSD binary STL writer (tools/arc_meshes.py) with:
  1. Adaptive chordal + normal-angle sampling of smooth C^2 planar curves q(u), extruded into closed watertight bands
     with configurable wall thickness and z-depth (for planar tracks and opposing two-wall grooves).
  2. Watertight 3-D parametric surface shells S(u, v) thickened along the negative outward normal (for 3-D bowls,
     paraboloids, V-grooves, and swept curved channels).
  3. Built-in independent geometric verification: watertight manifold edge audit (every directed half-edge matched
     with its reverse), bounding-box audit, and maximum analytic surface deviation on the contact face.

Deterministic: identical parameters produce byte-identical binary STL files.
"""
from __future__ import annotations

import hashlib
import math
import struct
from collections import Counter
from pathlib import Path
from typing import Callable, Iterable, Sequence

Vec3 = tuple[float, float, float]
Tri = tuple[Vec3, Vec3, Vec3]


def _sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _cross(u: Vec3, v: Vec3) -> Vec3:
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def _norm(v: Vec3) -> float:
    return math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def _unit(v: Vec3) -> Vec3:
    m = _norm(v)
    return (v[0] / m, v[1] / m, v[2] / m) if m > 1e-15 else (0.0, 0.0, 1.0)


def tri_normal(a: Vec3, b: Vec3, c: Vec3) -> Vec3:
    return _unit(_cross(_sub(b, a), _sub(c, a)))


def write_stl(path: Path, tris: Sequence[Tri], header: str = "Sollab parametric track mesh (tools/track_meshes.py)") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = bytearray(header.encode("ascii", "replace")[:80].ljust(80, b" "))
    data += struct.pack("<I", len(tris))
    for a, b, c in tris:
        n = tri_normal(a, b, c)
        data += struct.pack("<12fH", n[0], n[1], n[2], a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2], 0)
    path.write_bytes(bytes(data))
    return path


def verify_watertight(tris: Sequence[Tri], quant: float = 1e-6) -> dict:
    """Verify closed 2-manifold topology: every directed half-edge occurs once and matches its reverse."""
    def qv(p: Vec3) -> tuple[int, int, int]:
        return (round(p[0] / quant), round(p[1] / quant), round(p[2] / quant))

    edges: Counter[tuple[tuple[int, int, int], tuple[int, int, int]]] = Counter()
    degen = 0
    for a, b, c in tris:
        qa, qb, qc = qv(a), qv(b), qv(c)
        if qa == qb or qb == qc or qc == qa:
            degen += 1
            continue
        edges[(qa, qb)] += 1
        edges[(qb, qc)] += 1
        edges[(qc, qa)] += 1
    unmatched = sum(1 for (u, v), cnt in edges.items() if cnt != 1 or edges.get((v, u), 0) != 1)
    xs = [p[0] for tri in tris for p in tri]
    ys = [p[1] for tri in tris for p in tri]
    zs = [p[2] for tri in tris for p in tri]
    return {
        "n_tris": len(tris),
        "degenerate": degen,
        "unmatched_half_edges": unmatched,
        "watertight": degen == 0 and unmatched == 0,
        "bbox_min": (min(xs), min(ys), min(zs)),
        "bbox_max": (max(xs), max(ys), max(zs)),
    }


def sample_curve_adaptive(
    eval_fn: Callable[[float], tuple[float, float, float, float]],
    u_min: float,
    u_max: float,
    *,
    max_chord_err: float = 2e-4,
    max_angle_deg: float = 2.0,
    min_segs: int = 16,
    max_depth: int = 10,
) -> list[float]:
    """Adaptively sample u in [u_min, u_max] until midpoint chord error <= max_chord_err and tangent turn <= max_angle_deg.

    eval_fn(u) returns (x, y, dx, dy).
    """
    cos_lim = math.cos(math.radians(max_angle_deg))

    def tangent(dx: float, dy: float) -> tuple[float, float]:
        m = math.hypot(dx, dy) or 1.0
        return (dx / m, dy / m)

    def refine(u0: float, p0, u1: float, p1, depth: int, acc: list[float]):
        um = 0.5 * (u0 + u1)
        pm = eval_fn(um)
        # Chord midpoint distance to q(um)
        mx, my = 0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])
        err = math.hypot(pm[0] - mx, pm[1] - my)
        t0, t1 = tangent(p0[2], p0[3]), tangent(p1[2], p1[3])
        dot = t0[0] * t1[0] + t0[1] * t1[1]
        if depth < max_depth and (err > max_chord_err or dot < cos_lim):
            refine(u0, p0, um, pm, depth + 1, acc)
            refine(um, pm, u1, p1, depth + 1, acc)
        else:
            acc.append(u1)

    us = [u_min]
    base = [u_min + (u_max - u_min) * i / min_segs for i in range(min_segs + 1)]
    pts = [eval_fn(u) for u in base]
    for i in range(min_segs):
        refine(base[i], pts[i], base[i + 1], pts[i + 1], 0, us)
    return us


def extrude_planar_curve(
    eval_fn: Callable[[float], tuple[float, float, float, float]],
    u_min: float,
    u_max: float,
    *,
    side: float = 1.0,
    thickness: float = 0.04,
    depth: float = 0.4,
    max_chord_err: float = 2e-4,
    max_angle_deg: float = 2.0,
) -> tuple[list[Tri], list[float]]:
    """Build a closed watertight extruded band whose contact face lies exactly on q(u) and backs off along -side*n."""
    us = sample_curve_adaptive(eval_fn, u_min, u_max, max_chord_err=max_chord_err, max_angle_deg=max_angle_deg)
    z0, z1 = -0.5 * depth, 0.5 * depth
    ring = []
    for u in us:
        x, y, dx, dy = eval_fn(u)
        m = math.hypot(dx, dy) or 1.0
        tx, ty = dx / m, dy / m
        nx, ny = -side * ty, side * tx  # outward normal into free side
        bx, by = x - thickness * nx, y - thickness * ny  # backing face behind surface
        ring.append(((x, y, z0), (x, y, z1), (bx, by, z0), (bx, by, z1)))

    tris: list[Tri] = []

    def quad(a: Vec3, b: Vec3, c: Vec3, d: Vec3):
        tris.extend([(a, b, c), (a, c, d)])

    # Ensure outward winding matches side (+1 or -1)
    flip = side < 0
    for i in range(len(ring) - 1):
        c0, c1, b0, b1 = ring[i]
        d0, d1, e0, e1 = ring[i + 1]
        if not flip:
            quad(c0, c1, d1, d0)  # contact face (+n)
            quad(b0, e0, e1, b1)  # backing face (-n)
            quad(c0, d0, e0, b0)  # z = z0 face (-z)
            quad(c1, b1, e1, d1)  # z = z1 face (+z)
        else:
            quad(c0, d0, d1, c1)
            quad(b0, b1, e1, e0)
            quad(c0, b0, e0, d0)
            quad(c1, d1, e1, b1)
    # Start and end caps
    c0, c1, b0, b1 = ring[0]
    if not flip:
        quad(c0, b0, b1, c1)
    else:
        quad(c0, c1, b1, b0)
    c0, c1, b0, b1 = ring[-1]
    if not flip:
        quad(c0, c1, b1, b0)
    else:
        quad(c0, b0, b1, c1)
    return tris, us


def thicken_parametric_surface(
    eval_surf: Callable[[float, float], tuple[Vec3, Vec3, Vec3]],
    u_vals: Sequence[float],
    v_vals: Sequence[float],
    *,
    side: float = 1.0,
    thickness: float = 0.03,
) -> list[Tri]:
    """Build a closed watertight 3-D shell from S(u, v) thickened by `thickness` along -side*n.

    eval_surf(u, v) returns (S, Su, Sv).
    """
    nu, nv = len(u_vals), len(v_vals)
    top: list[list[Vec3]] = []
    bot: list[list[Vec3]] = []
    for u in u_vals:
        row_t, row_b = [], []
        for v in v_vals:
            S, Su, Sv = eval_surf(u, v)
            n = _unit(_cross(Su, Sv))
            n = (side * n[0], side * n[1], side * n[2])
            row_t.append(S)
            row_b.append((S[0] - thickness * n[0], S[1] - thickness * n[1], S[2] - thickness * n[2]))
        top.append(row_t)
        bot.append(row_b)

    tris: list[Tri] = []
    flip = side < 0

    def quad(a: Vec3, b: Vec3, c: Vec3, d: Vec3):
        if not flip:
            tris.extend([(a, b, c), (a, c, d)])
        else:
            tris.extend([(a, c, b), (a, d, c)])

    # Top (contact) and bottom (backing) faces
    for i in range(nu - 1):
        for j in range(nv - 1):
            quad(top[i][j], top[i + 1][j], top[i + 1][j + 1], top[i][j + 1])
            quad(bot[i][j], bot[i][j + 1], bot[i + 1][j + 1], bot[i + 1][j])
    # 4 perimeter walls
    for i in range(nu - 1):
        quad(top[i][0], bot[i][0], bot[i + 1][0], top[i + 1][0])
        quad(top[i][nv - 1], top[i + 1][nv - 1], bot[i + 1][nv - 1], bot[i][nv - 1])
    for j in range(nv - 1):
        quad(top[0][j], top[0][j + 1], bot[0][j + 1], bot[0][j])
        quad(top[nu - 1][j], bot[nu - 1][j], bot[nu - 1][j + 1], top[nu - 1][j + 1])
    return tris


def max_planar_contact_deviation(
    eval_fn: Callable[[float], tuple[float, float, float, float]],
    us: Sequence[float],
) -> float:
    """Independent check of maximum midpoint chord error between the generated polyline and analytic q(u)."""
    worst = 0.0
    for u0, u1 in zip(us[:-1], us[1:]):
        p0, p1 = eval_fn(u0), eval_fn(u1)
        for frac in (0.25, 0.5, 0.75):
            pm = eval_fn(u0 + frac * (u1 - u0))
            lx = (1.0 - frac) * p0[0] + frac * p1[0]
            ly = (1.0 - frac) * p0[1] + frac * p1[1]
            # Perpendicular deviation from segment p0->p1
            sx, sy = p1[0] - p0[0], p1[1] - p0[1]
            L = math.hypot(sx, sy) or 1.0
            perp = abs((pm[0] - p0[0]) * (-sy / L) + (pm[1] - p0[1]) * (sx / L))
            worst = max(worst, perp)
    return worst


def asset_key(tag: str, params: dict) -> str:
    payload = tag + ":" + ",".join(f"{k}={params[k]:.12g}" if isinstance(params[k], float) else f"{k}={params[k]}" for k in sorted(params))
    return f"{tag}_{hashlib.sha256(payload.encode('utf-8')).hexdigest()[:12]}.stl"
