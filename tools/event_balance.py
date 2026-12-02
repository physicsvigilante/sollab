"""Explicit instantaneous balances in SI units, independent of the event law."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Body:
    """CM state. Scalar or one-element coordinates lie along the x axis."""

    mass: float
    position: object
    velocity: object
    inertia: float = 0.0
    spin: float = 0.0


def _vector(value):
    vector = np.atleast_1d(np.asarray(value, dtype=float))
    if vector.shape not in ((1,), (2,)) or not np.isfinite(vector).all():
        raise ValueError("Expected finite 1-D or planar coordinates")
    return np.pad(vector, (0, 2 - vector.size))


def _cross(a, b):
    return a[0]*b[1] - a[1]*b[0]


def _totals(bodies, reference):
    mass = angular = energy = 0.0
    linear = np.zeros(2)
    for body in bodies:
        m, I, w = body.mass, body.inertia, body.spin
        if not np.isfinite([m, I, w]).all() or m <= 0 or I < 0:
            raise ValueError("Expected finite positive body mass and nonnegative inertia")
        r, v = _vector(body.position), _vector(body.velocity)
        p = m*v
        mass += m
        linear += p
        angular += _cross(r-reference, p) + I*w
        energy += (p @ v + I*w*w)/2
    return dict(mass=mass, linear=linear, angular=angular, kinetic=energy)


def composite_body(bodies):
    """Aggregate mass, CM state, CM inertia and free-merge spin from declared bodies.

    Uses I_CM = sum_i [I_i + m_i * ||r_i - r_CM||^2] so intrinsic inertias are never
    omitted. The returned spin is L_CM / I_CM when I_CM > 0 (exact for a free
    impulse-free rigid merge) and 0.0 otherwise; for a pivoted merge, take mass,
    position and inertia here and solve spin from the pivot balance.
    """
    bodies = tuple(bodies)
    if not bodies:
        raise ValueError("Expected at least one body")
    totals = _totals(bodies, np.zeros(2))
    mass = totals["mass"]
    cm = sum(body.mass * _vector(body.position) for body in bodies) / mass
    velocity = totals["linear"] / mass
    inertia = sum(
        body.inertia + body.mass * float(np.sum((_vector(body.position) - cm) ** 2))
        for body in bodies
    )
    cm_totals = _totals(bodies, cm)
    spin = float(cm_totals["angular"] / inertia) if inertia > 0 else 0.0
    return Body(float(mass), tuple(map(float, cm)), tuple(map(float, velocity)), float(inertia), spin)


def check_event_balance(before, after, *, tolerances, mass_transfer=None, impulses=None,
                        reference=None, couple_impulse=None, energy_transfers=None):
    """Return residuals (post minus pre minus external terms), or raise ValueError.

    Keys in tolerances select balances: mass [kg], linear [N s], angular
    [N m s], kinetic [J]. Linear uses the Euclidean norm. Unchecked keys
    return None. Declare mass_transfer signed into the system, impulses as
    (world point, impulse vector) pairs, and signed couple_impulse about z.
    Angular momentum uses the same world reference point on both sides.
    Energy transfers map labels to signed joules into kinetic energy.
    Use explicit zeros, () or {} when there are no respective transfers.
    """
    requirements = dict(mass=(mass_transfer,), linear=(impulses,),
                        angular=(impulses, reference, couple_impulse), kinetic=(energy_transfers,))
    for name, tolerance in tolerances.items():
        if name not in requirements:
            raise ValueError(f"Unknown event balance {name!r}")
        if any(term is None for term in requirements[name]):
            raise ValueError(f"{name} balance is missing a declared term")
        if not np.isfinite(tolerance) or tolerance < 0:
            raise ValueError(f"{name} balance requires a finite nonnegative tolerance")

    origin = _vector(reference) if "angular" in tolerances else np.zeros(2)
    pre, post = _totals(before, origin), _totals(after, origin)
    external = {}
    if "mass" in tolerances:
        external["mass"] = float(mass_transfer)
    if "linear" in tolerances or "angular" in tolerances:
        linear, angular = np.zeros(2), 0.0
        for point, impulse in impulses:
            j = _vector(impulse)
            linear += j
            angular += _cross(_vector(point)-origin, j)
        external["linear"] = linear
        if "angular" in tolerances:
            external["angular"] = angular + float(couple_impulse)
    if "kinetic" in tolerances:
        external["kinetic"] = sum(float(value) for value in energy_transfers.values())

    residuals = dict.fromkeys(requirements)
    failures = []
    for name, tolerance in tolerances.items():
        residual = post[name] - pre[name] - external[name]
        residuals[name] = tuple(map(float, residual)) if name == "linear" else float(residual)
        error = np.hypot(*residual) if name == "linear" else abs(residual)
        if not np.isfinite(error) or error > tolerance:
            failures.append(f"{name} residual {residuals[name]} exceeds tolerance {tolerance}")
    if failures:
        raise ValueError("; ".join(failures))
    return residuals
