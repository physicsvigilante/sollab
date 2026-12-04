"""Independent Newton-Euler oracle for the CompositeBody pendulum."""
import numpy as np


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def perp(a):
    return np.array([-a[1], a[0]])


def rotate(a, angle):
    return np.cos(angle) * a + np.sin(angle) * perp(a)


def predict(s):
    def vector(name):
        return np.array([s[f"{name}[1]"], s[f"{name}[2]"]])

    theta, w = s["pivot.phi"], s["pivot.w"]
    theta_d = theta + s["hinge.phi"]
    w_d = w + s["hinge.w"]
    g, applied = vector("g"), vector("applied")
    p = vector("rP")
    offsets = [p, p + vector("rB"), p]
    masses = [s[f"{name}.m"] for name in "ABC"]
    mass = sum(masses)
    cm_zero = sum(m * r for m, r in zip(masses, offsets)) / mass
    io = sum(s[f"{name}.I"] + m * (r @ r)
             for name, m, r in zip("ABC", masses, offsets))
    gravity_moment = sum(cross(rotate(r, theta), m * g)
                         for m, r in zip(masses, offsets))
    push_moment = cross(rotate(p + vector("rLoad"), theta), applied)
    h = rotate(p + vector("rHinge"), theta)
    d = rotate(vector("rD"), theta_d)
    md = s["D.m"]
    # F on D from hinge = md*(alpha*J*h + beta*J*d - w^2*h - wd^2*d - g).
    # Substitute it into the cluster moment about the pivot and D moment about its COM.
    bias = -w**2 * h - w_d**2 * d - g
    coupling = md * (h @ d)
    alpha, beta = np.linalg.solve(
        [[io + md * (h @ h), coupling], [coupling, s["D.I"] + md * (d @ d)]],
        [gravity_moment + push_moment - cross(h, md * bias),
         cross(d, md * (g + w**2 * h))],
    )
    hinge_on_cluster = -md * (alpha * perp(h) + beta * perp(d) + bias)
    # Evaluate the cluster moment equation explicitly with the predicted hinge load.
    angular_acceleration = (gravity_moment + push_moment + cross(h, hinge_on_cluster)) / io
    cm = rotate(cm_zero, theta)
    a_cm = angular_acceleration * perp(cm) - w**2 * cm
    pivot = mass * a_cm - applied - hinge_on_cluster - mass * g
    return dict(mass=mass, cm=cm, inertia=io, alpha=angular_acceleration,
                pivot=pivot, hinge=hinge_on_cluster, push=applied)
