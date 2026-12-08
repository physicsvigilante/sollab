"""Adaptive watertight binary STL mesh generator for Sollab curved tracks, grooves, and 3-D surfaces.

Extends Sollab's deterministic binary STL pipeline (tools/arc_meshes.py) with:
  1. Adaptive sampled curvature/chord/angle refinement of C^2 planar curves q(u) (including exact CubicSpline2D
     Bernstein spans), raising ValueError by default (strict=True) whenever max_depth is exhausted with unmet
     sampled chord or normal-angle criteria, extruded into closed watertight open bands or seamless periodic rings.
  2. Watertight 3-D parametric surface shells S(u, v) thickened along -side*n (or -z), supporting both open
     patches (Paraboloid3D rectangular charts, arbitrary shells) and seamless periodic-in-u rings (CircularArcFlank3D).
  3. Canonical shipped unit meshes (`Sollab/Resources/Meshes/tracks/`):
     - `unit_paraboloid_rect.stl`: Z = X^2 + Y^2 on the square [-1, 1]^2; scaling by (sqrt(H/a), sqrt(H/b), H)
       maps vertices and boundary domain exactly onto Paraboloid3D's rectangular chart [-sqrt(H/a), sqrt(H/a)] x
       [-sqrt(H/b), sqrt(H/b)] (axis-edge midpoints at z = H, corners at z = 2*H).
     - `unit_vgroove_ring.stl`: Rc = 1, Z = |R - 1| on R in [0.75, 1.25]; scaling by (Rc, Rc, Rc*tan(alpha))
       matches CircularVGroovePort3D's default full ring (periodicU=true, vMin=0, vMax=0.25*Rc/cos(alpha)).
  4. Independent topology & fidelity audits: quantized oriented half-edge check (0 degenerate tris, 0 unmatched
     half-edges, positive signed volume), sampled planar contact deviation, and mid-facet 3-D surface deviation.
     Note: sampled criteria and vertex affine exactness do not eliminate finite-facet interior discretization error.

Deterministic: identical parameters produce byte-identical binary STL files.
Usage:
  python tools/track_meshes.py --ship      # regenerate canonical shipped meshes in Sollab/Resources/Meshes/tracks/
"""
from __future__ import annotations

import argparse
import hashlib
import math
import struct
from collections import Counter
from pathlib import Path
from typing import Callable, Sequence

Vec2 = tuple[float, float]
Vec3 = tuple[float, float, float]
Tri = tuple[Vec3, Vec3, Vec3]

REPO = Path(__file__).resolve().parents[1]
SHIPPED_DIR = REPO / "Sollab" / "Resources" / "Meshes" / "tracks"


def _sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _cross(u: Vec3, v: Vec3) -> Vec3:
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def _dot(u: Vec3, v: Vec3) -> float:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _norm(v: Vec3) -> float:
    return math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])


def _unit(v: Vec3) -> Vec3:
    m = _norm(v)
    return (v[0] / m, v[1] / m, v[2] / m) if m > 1e-15 else (0.0, 0.0, 1.0)


def tri_normal(a: Vec3, b: Vec3, c: Vec3) -> Vec3:
    return _unit(_cross(_sub(b, a), _sub(c, a)))


def signed_volume(tris: Sequence[Tri]) -> float:
    """Signed volume of a closed triangle mesh (> 0 iff outward-facing right-handed winding)."""
    acc = 0.0
    for a, b, c in tris:
        acc += _dot(a, _cross(b, c))
    return acc / 6.0


def write_stl(
    path: Path,
    tris: Sequence[Tri],
    header: str = "Sollab track mesh (tools/track_meshes.py)",
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    data = bytearray(header.encode("ascii", "replace")[:80].ljust(80, b" "))
    data += struct.pack("<I", len(tris))
    for a, b, c in tris:
        n = tri_normal(a, b, c)
        data += struct.pack(
            "<12fH",
            n[0], n[1], n[2],
            a[0], a[1], a[2],
            b[0], b[1], b[2],
            c[0], c[1], c[2],
            0,
        )
    path.write_bytes(bytes(data))
    return path


def verify_watertight(tris: Sequence[Tri], quant: float = 1e-6) -> dict:
    """Verify closed oriented 2-manifold topology: 0 degenerate tris, 0 unmatched half-edges, positive volume."""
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
    vol = signed_volume(tris)
    xs = [p[0] for tri in tris for p in tri]
    ys = [p[1] for tri in tris for p in tri]
    zs = [p[2] for tri in tris for p in tri]
    return {
        "n_tris": len(tris),
        "degenerate": degen,
        "unmatched_half_edges": unmatched,
        "signed_volume": vol,
        "watertight": degen == 0 and unmatched == 0 and vol > 0.0,
        "bbox_min": (min(xs), min(ys), min(zs)),
        "bbox_max": (max(xs), max(ys), max(zs)),
    }


# ---------------------------------------------------------------------------
# 1. Exact CubicSpline2D Bernstein evaluator matching Sollab.Mechanics.Geometry
# ---------------------------------------------------------------------------

def eval_cubic_spline_2d(
    u_knots: Sequence[float],
    bx: Sequence[Sequence[float]],
    by: Sequence[Sequence[float]],
    u: float,
) -> tuple[float, float, float, float, float, float]:
    """Evaluate CubicSpline2D.Spec at u, returning (x, y, dx/du, dy/du, d2x/du2, d2y/du2)."""
    n_spans = len(bx)
    idx = n_spans - 1
    for i in range(n_spans):
        if u <= u_knots[i + 1] or i == n_spans - 1:
            idx = i
            break
    h = u_knots[idx + 1] - u_knots[idx]
    t = max(0.0, min(1.0, (u - u_knots[idx]) / h))
    s = 1.0 - t
    px, py = bx[idx], by[idx]
    x = s**3 * px[0] + 3 * s**2 * t * px[1] + 3 * s * t**2 * px[2] + t**3 * px[3]
    y = s**3 * py[0] + 3 * s**2 * t * py[1] + 3 * s * t**2 * py[2] + t**3 * py[3]
    dx = (3 * s**2 * (px[1] - px[0]) + 6 * s * t * (px[2] - px[1]) + 3 * t**2 * (px[3] - px[2])) / h
    dy = (3 * s**2 * (py[1] - py[0]) + 6 * s * t * (py[2] - py[1]) + 3 * t**2 * (py[3] - py[2])) / h
    ddx = (6 * s * (px[2] - 2 * px[1] + px[0]) + 6 * t * (px[3] - 2 * px[2] + px[1])) / (h * h)
    ddy = (6 * s * (py[2] - 2 * py[1] + py[0]) + 6 * t * (py[3] - 2 * py[2] + py[1])) / (h * h)
    return (x, y, dx, dy, ddx, ddy)


def _eval_curve_6(
    eval_fn: Callable[[float], Sequence[float]],
    u: float,
) -> tuple[float, float, float, float, float, float]:
    """Accept either 4-tuple (x,y,dx,dy) or 6-tuple (x,y,dx,dy,ddx,ddy)."""
    val = eval_fn(u)
    if len(val) == 6:
        return (val[0], val[1], val[2], val[3], val[4], val[5])
    return (val[0], val[1], val[2], val[3], 0.0, 0.0)


def sample_curve_derivative_bounded(
    eval_fn: Callable[[float], Sequence[float]],
    u_min: float,
    u_max: float,
    *,
    knots: Sequence[float] | None = None,
    max_chord_err: float = 2e-4,
    max_angle_deg: float = 1.5,
    min_segs: int = 16,
    max_depth: int = 12,
    strict: bool = True,
) -> list[float]:
    """Adaptive sampled curvature/chord/angle curve sampler (raises ValueError on unmet budget when strict=True).

    Evaluates curvature kappa = |q' x q''| / ||q'||^3 at 5 sample points and perpendicular chord deviation at
    quarter/midpoint samples. These are sampled criteria (not a formal global interval supremum), and when
    strict=True any segment reaching max_depth with unmet criteria fails closed with ValueError.
    """
    cos_lim = math.cos(math.radians(max_angle_deg))
    unmet: list[tuple[float, float, float, float]] = []

    def unit_t(p) -> Vec2:
        m = math.hypot(p[2], p[3]) or 1.0
        return (p[2] / m, p[3] / m)

    def kappa(p) -> float:
        spd = math.hypot(p[2], p[3])
        if spd <= 1e-15:
            return 0.0
        return abs(p[2] * p[5] - p[3] * p[4]) / (spd**3)

    def chord_perp(p0, p1, pm) -> float:
        sx, sy = p1[0] - p0[0], p1[1] - p0[1]
        L = math.hypot(sx, sy)
        if L <= 1e-15:
            return math.hypot(pm[0] - p0[0], pm[1] - p0[1])
        return abs((pm[0] - p0[0]) * (-sy / L) + (pm[1] - p0[1]) * (sx / L))

    def refine(u0: float, p0, u1: float, p1, depth: int, acc: list[float]):
        um = 0.5 * (u0 + u1)
        pm = _eval_curve_6(eval_fn, um)
        p_q1 = _eval_curve_6(eval_fn, 0.75 * u0 + 0.25 * u1)
        p_q3 = _eval_curve_6(eval_fn, 0.25 * u0 + 0.75 * u1)
        err = max(chord_perp(p0, p1, p_q1), chord_perp(p0, p1, pm), chord_perp(p0, p1, p_q3))
        ds = math.hypot(p1[0] - p0[0], p1[1] - p0[1])
        k_max = max(kappa(p0), kappa(p_q1), kappa(pm), kappa(p_q3), kappa(p1))
        sag_est = 0.125 * ds * ds * k_max
        t0, tm, t1 = unit_t(p0), unit_t(pm), unit_t(p1)
        min_dot = min(t0[0] * t1[0] + t0[1] * t1[1], t0[0] * tm[0] + t0[1] * tm[1], tm[0] * t1[0] + tm[1] * t1[1])
        turn_est = ds * k_max  # radians
        needs_refine = (
            err > max_chord_err
            or sag_est > max_chord_err
            or min_dot < cos_lim
            or turn_est > math.radians(max_angle_deg)
        )
        if needs_refine:
            if depth < max_depth:
                refine(u0, p0, um, pm, depth + 1, acc)
                refine(um, pm, u1, p1, depth + 1, acc)
            else:
                unmet.append((u0, u1, max(err, sag_est), math.degrees(max(turn_est, math.acos(max(-1.0, min(1.0, min_dot)))))))
                acc.append(u1)
        else:
            acc.append(u1)

    if knots is not None and len(knots) >= 2:
        seed = sorted({float(u_min), float(u_max), *(float(k) for k in knots if u_min < k < u_max)})
    else:
        seed = [u_min + (u_max - u_min) * i / min_segs for i in range(min_segs + 1)]
    base: list[float] = [seed[0]]
    sub = max(1, math.ceil(min_segs / max(1, len(seed) - 1)))
    for a, b in zip(seed[:-1], seed[1:]):
        for j in range(1, sub + 1):
            base.append(a + (b - a) * j / sub)

    us = [base[0]]
    pts = [_eval_curve_6(eval_fn, u) for u in base]
    for i in range(len(base) - 1):
        refine(base[i], pts[i], base[i + 1], pts[i + 1], 0, us)
    if strict and unmet:
        worst_err = max(item[2] for item in unmet)
        worst_deg = max(item[3] for item in unmet)
        raise ValueError(
            f"sample_curve_derivative_bounded exhausted max_depth={max_depth} with {len(unmet)} unmet segment(s): "
            f"worst sampled chord/sagitta={worst_err:.3e} (limit {max_chord_err:.3e}), "
            f"worst turn={worst_deg:.2f} deg (limit {max_angle_deg:.2f} deg)"
        )
    return us


def extrude_planar_curve(
    eval_fn: Callable[[float], Sequence[float]],
    u_min: float,
    u_max: float,
    *,
    knots: Sequence[float] | None = None,
    side: float = 1.0,
    periodic: bool = False,
    thickness: float = 0.04,
    depth: float = 0.4,
    max_chord_err: float = 2e-4,
    max_angle_deg: float = 1.5,
) -> tuple[list[Tri], list[float]]:
    """Build a closed watertight extruded band whose contact face lies on q(u) and backs off along -side*n.

    When periodic=True, stitches the last ring seamlessly to the first with no internal end caps.
    """
    us = sample_curve_derivative_bounded(
        eval_fn, u_min, u_max, knots=knots, max_chord_err=max_chord_err, max_angle_deg=max_angle_deg
    )
    sample_us = us[:-1] if periodic else us
    z0, z1 = -0.5 * depth, 0.5 * depth
    ring = []
    for u in sample_us:
        p = _eval_curve_6(eval_fn, u)
        x, y, dx, dy = p[0], p[1], p[2], p[3]
        m = math.hypot(dx, dy) or 1.0
        tx, ty = dx / m, dy / m
        nx, ny = -side * ty, side * tx  # outward normal into free side
        bx, by = x - thickness * nx, y - thickness * ny
        ring.append(((x, y, z0), (x, y, z1), (bx, by, z0), (bx, by, z1)))

    tris: list[Tri] = []

    def quad(a: Vec3, b: Vec3, c: Vec3, d: Vec3):
        tris.extend([(a, b, c), (a, c, d)])

    flip = side < 0.0
    n_seg = len(ring) if periodic else len(ring) - 1
    for i in range(n_seg):
        c0, c1, b0, b1 = ring[i]
        d0, d1, e0, e1 = ring[(i + 1) % len(ring)]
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
    if not periodic:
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


def max_planar_contact_deviation(
    eval_fn: Callable[[float], Sequence[float]],
    us: Sequence[float],
) -> float:
    """Independent audit of maximum perpendicular contact-face deviation against analytic q(u)."""
    worst = 0.0
    for u0, u1 in zip(us[:-1], us[1:]):
        p0, p1 = _eval_curve_6(eval_fn, u0), _eval_curve_6(eval_fn, u1)
        sx, sy = p1[0] - p0[0], p1[1] - p0[1]
        L = math.hypot(sx, sy) or 1.0
        for frac in (0.2, 0.4, 0.5, 0.6, 0.8):
            pm = _eval_curve_6(eval_fn, u0 + frac * (u1 - u0))
            perp = abs((pm[0] - p0[0]) * (-sy / L) + (pm[1] - p0[1]) * (sx / L))
            worst = max(worst, perp)
    return worst


# ---------------------------------------------------------------------------
# 2. 3-D Parametric Surface Shells (Open & Seamless Periodic-in-u Rings)
# ---------------------------------------------------------------------------

def thicken_parametric_surface(
    eval_surf: Callable[[float, float], tuple[Vec3, Vec3, Vec3]],
    u_vals: Sequence[float],
    v_vals: Sequence[float],
    *,
    side: float = 1.0,
    thickness: float = 0.03,
    periodic_u: bool = False,
) -> list[Tri]:
    """Build a closed watertight 3-D shell from S(u, v) thickened by `thickness` along -side*n.

    When periodic_u=True, u_vals should span [uMin, uMax] with u_vals[-1] congruent to u_vals[0];
    the seam is stitched seamlessly with no internal end wall.
    """
    sample_u = u_vals[:-1] if periodic_u else u_vals
    nu, nv = len(sample_u), len(v_vals)
    top: list[list[Vec3]] = []
    bot: list[list[Vec3]] = []
    for u in sample_u:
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
    flip = side < 0.0

    def quad(a: Vec3, b: Vec3, c: Vec3, d: Vec3):
        if not flip:
            tris.extend([(a, b, c), (a, c, d)])
        else:
            tris.extend([(a, c, b), (a, d, c)])

    u_seg = nu if periodic_u else nu - 1
    for i in range(u_seg):
        ni = (i + 1) % nu
        for j in range(nv - 1):
            quad(top[i][j], top[ni][j], top[ni][j + 1], top[i][j + 1])
            quad(bot[i][j], bot[i][j + 1], bot[ni][j + 1], bot[ni][j])
    # Perimeter walls along v = vMin and v = vMax
    for i in range(u_seg):
        ni = (i + 1) % nu
        quad(top[i][0], bot[i][0], bot[ni][0], top[ni][0])
        quad(top[i][nv - 1], top[ni][nv - 1], bot[ni][nv - 1], bot[i][nv - 1])
    # Perimeter walls along u = uMin and u = uMax (open surfaces only)
    if not periodic_u:
        for j in range(nv - 1):
            quad(top[0][j], top[0][j + 1], bot[0][j + 1], bot[0][j])
            quad(top[nu - 1][j], bot[nu - 1][j], bot[nu - 1][j + 1], top[nu - 1][j + 1])
    return tris


def build_unit_paraboloid_bowl(
    n_theta: int = 96,
    n_r: int = 28,
    thickness: float = 0.04,
) -> list[Tri]:
    """Canonical watertight unit paraboloid bowl Z = X^2 + Y^2 on X^2 + Y^2 <= 1, thickened downward in -Z.

    Affine scaling (length = sqrt(H/a), width = sqrt(H/b), height = H) maps this single canonical mesh
    EXACTLY onto z = a*x^2 + b*y^2 up to rim height H for ANY (a > 0, b > 0, H > 0) with zero rebuild!
    Thickening along -Z (uniform vertical offset) stays affine-exact and self-intersection-free at the apex.
    """
    # Derivative-bounded radial spacing (denser near apex where curvature is highest)
    rs = [((j / n_r) ** 1.15) for j in range(n_r + 1)]
    thetas = [2.0 * math.pi * i / n_theta for i in range(n_theta)]

    apex_top: Vec3 = (0.0, 0.0, 0.0)
    apex_bot: Vec3 = (0.0, 0.0, -thickness)
    rings_t: list[list[Vec3]] = []
    rings_b: list[list[Vec3]] = []
    for r in rs[1:]:
        z = r * r
        rt, rb = [], []
        for th in thetas:
            x, y = r * math.cos(th), r * math.sin(th)
            rt.append((x, y, z))
            rb.append((x, y, z - thickness))
        rings_t.append(rt)
        rings_b.append(rb)

    tris: list[Tri] = []
    # Apex fans: top normal +Z (CCW from +Z -> apex, p_i, p_{i+1}), bottom normal -Z (CW -> apex, p_{i+1}, p_i)
    for i in range(n_theta):
        ni = (i + 1) % n_theta
        tris.append((apex_top, rings_t[0][i], rings_t[0][ni]))
        tris.append((apex_bot, rings_b[0][ni], rings_b[0][i]))

    def quad(a: Vec3, b: Vec3, c: Vec3, d: Vec3):
        tris.extend([(a, b, c), (a, c, d)])

    for j in range(len(rings_t) - 1):
        for i in range(n_theta):
            ni = (i + 1) % n_theta
            # Top face (+Z inward/upward normal)
            quad(rings_t[j][i], rings_t[j + 1][i], rings_t[j + 1][ni], rings_t[j][ni])
            # Bottom face (-Z outward/downward normal)
            quad(rings_b[j][i], rings_b[j][ni], rings_b[j + 1][ni], rings_b[j + 1][i])

    # Outer cylindrical rim wall at r = 1 (normal +e_r)
    outer_t, outer_b = rings_t[-1], rings_b[-1]
    for i in range(n_theta):
        ni = (i + 1) % n_theta
        quad(outer_b[i], outer_b[ni], outer_t[ni], outer_t[i])
    return tris


def build_circular_arc_flank_mesh(
    *,
    Rc: float,
    radial_sign: float,
    alpha: float,
    u_min: float = -math.pi,
    u_max: float = math.pi,
    v_min: float = 0.0,
    v_max: float = 0.35,
    side: float = -1.0,
    periodic_u: bool = True,
    thickness: float = 0.025,
    max_angle_deg: float = 2.0,
) -> list[Tri]:
    """Exact watertight mesh matching Sollab.Mechanics.Geometry.CircularArcFlank3D.Spec."""
    ca, sa = math.cos(alpha), math.sin(alpha)
    span_u = u_max - u_min
    nu = max(16, math.ceil(math.degrees(span_u) / max_angle_deg))
    u_vals = [u_min + span_u * i / nu for i in range(nu + 1)]
    # Ruled generator in v is straight -> 2 samples suffice for exactness, 4 for clean aspect ratio
    v_vals = [v_min + (v_max - v_min) * j / 4 for j in range(5)]

    def eval_surf(u: float, v: float) -> tuple[Vec3, Vec3, Vec3]:
        cu, su = math.cos(u), math.sin(u)
        rho = Rc + radial_sign * v * ca
        S = (rho * cu, rho * su, v * sa)
        Su = (-rho * su, rho * cu, 0.0)
        Sv = (radial_sign * ca * cu, radial_sign * ca * su, sa)
        return (S, Su, Sv)

    return thicken_parametric_surface(
        eval_surf, u_vals, v_vals, side=side, thickness=thickness, periodic_u=periodic_u
    )


def build_circular_vgroove_ring_mesh(
    *,
    Rc: float,
    alpha: float,
    u_min: float = -math.pi,
    u_max: float = math.pi,
    v_max: float = 0.25,
    periodic_u: bool = True,
    thickness: float = 0.03,
    max_angle_deg: float = 2.0,
) -> list[Tri]:
    """Single watertight solid V-groove ring matching CircularVGroovePort3D (outer + inner flanks joined cleanly at v = 0)."""
    ca, sa = math.cos(alpha), math.sin(alpha)
    span_u = u_max - u_min
    nu = max(16, math.ceil(math.degrees(span_u) / max_angle_deg))
    u_vals = [u_min + span_u * i / nu for i in range(nu + 1)]
    sample_u = u_vals[:-1] if periodic_u else u_vals
    n_u = len(sample_u)

    # Cross-section profile in (rho, z) around the V-groove, ordered CCW in (rho, z) plane so
    # revolving by +u produces outward-facing normals (e_theta x tangent_profile = outward).
    # Top (contact) profile: inner rim -> groove bottom (Rc, 0) -> outer rim
    # Bottom (backing) profile: offset vertically down by thickness (always self-intersection-free at the V-trough!)
    r_in = Rc - v_max * ca
    r_out = Rc + v_max * ca
    z_rim = v_max * sa
    # Ordered so (profile_k -> profile_{k+1}) cross (+e_theta) points OUTWARD from the solid!
    # Check at bottom (Rc, -thickness) going +rho: (+e_r) x (+e_theta) = +e_z (inward!), so going -rho gives -e_z (outward!).
    # Wait: in quad(p[i][k], p[ni][k], p[ni][k+1], p[i][k+1]):
    # edge1 = +e_theta, edge2 = profile_{k+1} - profile_k -> normal = e_theta x (d_rho e_r + d_z e_z) = d_z e_r - d_rho e_z!
    # Check:
    # - Outer flank contact face (going from (Rc, 0) to (r_out, z_rim): d_rho = +ca, d_z = +sa):
    #   Want normal = -sa e_r + ca e_z (inward & upward!). That requires going BACKWARDS (outer rim -> bottom: d_rho=-ca, d_z=-sa -> -sa e_r + ca e_z)!
    # - Inner flank contact face (going from bottom (Rc, 0) to inner rim (r_in, z_rim): d_rho = -ca, d_z = +sa):
    #   Want normal = +sa e_r + ca e_z (outward & upward!): d_z e_r - d_rho e_z = +sa e_r + ca e_z! EXACT!
    profile = [
        (r_out, z_rim),              # 0: outer top lip
        (Rc, 0.0),                   # 1: V-trough apex
        (r_in, z_rim),               # 2: inner top lip
        (r_in, z_rim - thickness),   # 3: inner bottom lip
        (Rc, -thickness),            # 4: trough underside
        (r_out, z_rim - thickness),  # 5: outer bottom lip
    ]
    n_p = len(profile)

    rings: list[list[Vec3]] = []
    for u in sample_u:
        cu, su = math.cos(u), math.sin(u)
        rings.append([(rho * cu, rho * su, z) for (rho, z) in profile])

    tris: list[Tri] = []

    def quad(a: Vec3, b: Vec3, c: Vec3, d: Vec3):
        tris.extend([(a, b, c), (a, c, d)])

    u_seg = n_u if periodic_u else n_u - 1
    for i in range(u_seg):
        ni = (i + 1) % n_u
        for k in range(n_p):
            nk = (k + 1) % n_p
            quad(rings[i][k], rings[ni][k], rings[ni][nk], rings[i][nk])

    if not periodic_u:
        # Cap start (u_min, normal -e_theta) and end (u_max, normal +e_theta) by splitting V into left & right quads
        # Left half: (1, 2, 3, 4), Right half: (0, 1, 4, 5)
        r0 = rings[0]
        quad(r0[1], r0[2], r0[3], r0[4])
        quad(r0[0], r0[1], r0[4], r0[5])
        r1 = rings[-1]
        quad(r1[4], r1[3], r1[2], r1[1])
        quad(r1[5], r1[4], r1[1], r1[0])

    return tris


def asset_key(tag: str, params: dict) -> str:
    payload = tag + ":" + ",".join(
        f"{k}={params[k]:.12g}" if isinstance(params[k], float) else f"{k}={params[k]}"
        for k in sorted(params)
    )
    return f"{tag}_{hashlib.sha256(payload.encode('utf-8')).hexdigest()[:12]}.stl"


def build_unit_vgroove_ring(
    n_u: int = 96,
    half_width_ratio: float = 0.25,
    thickness: float = 0.035,
) -> list[Tri]:
    """Canonical watertight unit circular V-groove ring: Rc = 1, Z = |R - 1| on R in [1 - w, 1 + w].

    Affine scaling (length = Rc, width = Rc, height = Rc*tan(alpha)) maps this single canonical mesh
    EXACTLY onto z = |rho - Rc|*tan(alpha) for ANY centreline radius Rc > 0 and ANY flank angle
    alpha in (0, pi/2) with zero rebuild! Matching flank generator length is vMax = w*Rc/cos(alpha).
    """
    return build_circular_vgroove_ring_mesh(
        Rc=1.0,
        alpha=0.25 * math.pi,  # tan(pi/4) = 1.0 -> Z = |R - 1|
        u_min=-math.pi,
        u_max=math.pi,
        v_max=half_width_ratio * math.sqrt(2.0),  # v_max * cos(pi/4) = half_width_ratio
        periodic_u=True,
        thickness=thickness,
        max_angle_deg=360.0 / n_u,
    )


def build_unit_paraboloid_rect(
    n_xy: int = 44,
    thickness: float = 0.04,
) -> list[Tri]:
    """Canonical watertight rectangular-domain unit paraboloid Z = X^2 + Y^2 on [-1, 1]^2, thickened downward in -Z.

    Affine scaling (length = sqrt(H/a), width = sqrt(H/b), height = H) maps [-1, 1]^2 EXACTLY onto
    Paraboloid3D's rectangular chart [-sqrt(H/a), sqrt(H/a)] x [-sqrt(H/b), sqrt(H/b)] (axis-edge midpoints
    at z = H, four corners at z = 2*H). Eliminates ghost corners while preserving live warm -override.
    """
    coords = [-1.0 + 2.0 * i / n_xy for i in range(n_xy + 1)]
    top = [[(x, y, x * x + y * y) for y in coords] for x in coords]
    bot = [[(x, y, x * x + y * y - thickness) for y in coords] for x in coords]
    n = len(coords)
    tris: list[Tri] = []

    def quad(a: Vec3, b: Vec3, c: Vec3, d: Vec3):
        tris.extend([(a, b, c), (a, c, d)])

    for i in range(n - 1):
        for j in range(n - 1):
            quad(top[i][j], top[i + 1][j], top[i + 1][j + 1], top[i][j + 1])  # top (+Z)
            quad(bot[i][j], bot[i][j + 1], bot[i + 1][j + 1], bot[i + 1][j])  # bottom (-Z)
    # 4 rectangular perimeter walls
    for i in range(n - 1):
        quad(top[i][0], bot[i][0], bot[i + 1][0], top[i + 1][0])                      # y = -1 (-Y)
        quad(top[i][n - 1], top[i + 1][n - 1], bot[i + 1][n - 1], bot[i][n - 1])      # y = +1 (+Y)
    for j in range(n - 1):
        quad(top[0][j], top[0][j + 1], bot[0][j + 1], bot[0][j])                      # x = -1 (-X)
        quad(top[n - 1][j], bot[n - 1][j], bot[n - 1][j + 1], top[n - 1][j + 1])      # x = +1 (+X)
    return tris


def max_surface_facet_deviation(
    tris: Sequence[Tri],
    eval_z: Callable[[float, float], float],
    scale: Vec3 = (1.0, 1.0, 1.0),
    top_tol: float = 1e-3,
) -> tuple[float, float]:
    """Audit both vertex and interior/edge-midpoint vertical deviation |z_facet - eval_z(x, y)| on top contact facets.

    Returns (max_vertex_err, max_midfacet_err). Distinguishes exact vertex mapping from finite-facet sagitta.
    """
    sx, sy, sz = scale
    max_v = 0.0
    max_m = 0.0
    for a, b, c in tris:
        sa = (sx * a[0], sy * a[1], sz * a[2])
        sb = (sx * b[0], sy * b[1], sz * b[2])
        sc = (sx * c[0], sy * c[1], sz * c[2])
        va = abs(sa[2] - eval_z(sa[0], sa[1]))
        vb = abs(sb[2] - eval_z(sb[0], sb[1]))
        vc = abs(sc[2] - eval_z(sc[0], sc[1]))
        if max(va, vb, vc) <= top_tol * max(1.0, sz):
            max_v = max(max_v, va, vb, vc)
            for p in (
                (0.5 * (sa[0] + sb[0]), 0.5 * (sa[1] + sb[1]), 0.5 * (sa[2] + sb[2])),
                (0.5 * (sb[0] + sc[0]), 0.5 * (sb[1] + sc[1]), 0.5 * (sb[2] + sc[2])),
                (0.5 * (sc[0] + sa[0]), 0.5 * (sc[1] + sa[1]), 0.5 * (sc[2] + sa[2])),
                ((sa[0] + sb[0] + sc[0]) / 3.0, (sa[1] + sb[1] + sc[1]) / 3.0, (sa[2] + sb[2] + sc[2]) / 3.0),
            ):
                max_m = max(max_m, abs(p[2] - eval_z(p[0], p[1])))
    return max_v, max_m


def generate_shipped_meshes() -> list[tuple[Path, dict]]:
    """Generate all canonical shipped track/surface STL assets in Sollab/Resources/Meshes/tracks/."""
    SHIPPED_DIR.mkdir(parents=True, exist_ok=True)
    built: list[tuple[Path, dict]] = []

    # 1. Canonical rectangular-domain unit elliptic paraboloid: Z = X^2 + Y^2 on [-1, 1]^2
    p_tris = build_unit_paraboloid_rect(n_xy=44, thickness=0.04)
    p_audit = verify_watertight(p_tris)
    assert p_audit["watertight"], f"unit_paraboloid_rect failed watertight audit: {p_audit}"
    p_path = write_stl(
        SHIPPED_DIR / "unit_paraboloid_rect.stl",
        p_tris,
        header="Sollab rectangular unit paraboloid Z=X^2+Y^2 on [-1,1]^2 (tools/track_meshes.py)",
    )
    built.append((p_path, p_audit))

    # 2. Canonical unit circular V-groove ring: Rc = 1, Z = |R - 1| on R in [0.75, 1.25]
    v_tris = build_unit_vgroove_ring(n_u=96, half_width_ratio=0.25, thickness=0.035)
    v_audit = verify_watertight(v_tris)
    assert v_audit["watertight"], f"unit_vgroove_ring failed watertight audit: {v_audit}"
    v_path = write_stl(
        SHIPPED_DIR / "unit_vgroove_ring.stl",
        v_tris,
        header="Sollab unit V-groove ring Z=|R-1| w=0.25 (tools/track_meshes.py)",
    )
    built.append((v_path, v_audit))
    return built


def main() -> None:
    parser = argparse.ArgumentParser(description="Sollab derivative-bounded watertight STL mesh generator")
    parser.add_argument("--ship", action="store_true", help="Regenerate canonical shipped meshes in Sollab/Resources/Meshes/tracks/")
    args = parser.parse_args()
    if args.ship:
        for path, audit in generate_shipped_meshes():
            print(
                f"Wrote {path.relative_to(REPO)} ({path.stat().st_size / 1e3:.1f} kB): "
                f"tris={audit['n_tris']}, unmatched={audit['unmatched_half_edges']}, "
                f"vol={audit['signed_volume']:.4f}, watertight={audit['watertight']}"
            )
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
