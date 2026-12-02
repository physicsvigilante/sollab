
"""Independent native checks for the circular-track and corner-contact recipes."""
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp

from verify_b import G, START, body, close, observation, restart, row, run

R, r, M = 2, .3, 1.5
I = M*r*r/2
L = R-r
A, B, BOX_M = .3, .55, 3
BOX_I = BOX_M*(A*A+B*B)/3


def flight(root, start, time, m, inertia):
    keys = body("freeBody")
    data = restart(root, "CurvedTrack.Flight", keys, time,
                   dict(zip(START, zip(keys, start), strict=True)), m=m, I=inertia)
    t = data["time"]
    x, y, vx, vy, phi, w = start
    close(observation(data, keys), np.column_stack(
        [x+vx*t, y+vy*t-.5*G*t*t, np.full_like(t, vx), vy-G*t, phi+w*t, np.full_like(t, w)]))
    return data


def sliding(root):
    keys = ["orbit.phi", "orbit.w", "N", "traction", "brake.lossPower"]
    d = run(root, "CurvedTrack.SlidingBead", keys, .45, step=.0002)
    q, w, normal, force, power = observation(d, keys).T
    mu = .15
    t = d["time"]

    def rhs(_, state):
        angle, speed = state
        normal_per_mass = R*speed**2+G*np.cos(angle)
        return speed, -(G*np.sin(angle)+mu*normal_per_mass)/R

    oracle = solve_ivp(rhs, (0, t[-1]), (-.7,.6), t_eval=np.unique(t), rtol=1e-11, atol=1e-12,
                       dense_output=True)
    close([q, w], oracle.sol(t))
    assert min(w) > 0 and min(normal) > 0
    close(normal, M*(R*w*w+G*np.cos(q)))
    close(force, -mu*normal)
    close(power, -force*R*w)
    E = .5*M*(R*w)**2-M*G*R*np.cos(q)
    heat = cumulative_trapezoid(power,t,initial=0)
    close(E+heat, E[0], 5e-6)
    print(f"circular sliding: N {min(normal):.6f} to {max(normal):.6f} N, heat {heat[-1]:.8f} J")


def slip_roll(root):
    keys = ["orbit.phi", "orbit.w", "disk.w", "N", "traction", "slip", "brake.w", "brake.locked",
            "brake.lossPower"]
    d = run(root, "CurvedTrack.SlipToRoll", keys, .7, step=.0001)
    q, w, omega, normal, force, slip, brake_rate, locked, power = observation(d, keys).T
    t = d["time"]
    muK, muS = .22, .45
    i = np.flatnonzero(locked)[0]
    assert min(normal) > 0 and i > 0 and locked[i:].all()
    close(normal, M*(L*w*w+G*np.cos(q)))
    close(slip, L*w+r*omega)
    close(slip, -R*brake_rate)
    assert min(slip[:i]) >= -2e-7 and slip[0] > 1
    close(force[:i], -muK*normal[:i])
    close(slip[i:], 0)
    close(force[i:], G*np.sin(q[i:])/(1/M+r*r/I))
    assert np.all(muS*normal[i:] > abs(force[i:]))
    close(power, -force*slip)
    energy = .5*(M*(L*w)**2+I*omega**2)-M*G*L*np.cos(q)
    heat = cumulative_trapezoid(power, t, initial=0)
    close(energy+heat, energy[0], 8e-6)

    def rhs(_, state):
        angle, rate, spin = state
        N = M*(L*rate**2+G*np.cos(angle))
        F = -muK*N
        return (rate, (-G*np.sin(angle)+F/M)/L, r*F/I)

    def lock(_, state):
        return L*state[1]+r*state[2]

    lock.terminal = True
    lock.direction = -1
    oracle = solve_ivp(rhs, (0, .7), (-.4,0,4), events=lock, rtol=2e-12, atol=1e-13)
    close([t[i], q[i], w[i], omega[i]], [oracle.t[-1], *oracle.y[:,-1]])
    print(f"curved slip-to-roll: locks at {t[i]:.8f} s, heat {heat[-1]:.8f} J")


def bowl(root):
    keys = body("disk")
    d = run(root, "CurvedTrack.BowlRim", [*keys, "orbit.phi", "orbit.w", "slip", "N", "traction", "reserve"],
            1, "bowl rim exit")
    q, w, slip, normal, force, reserve = observation(d, ["orbit.phi", "orbit.w", "slip", "N",
                                                       "traction", "reserve"]).T
    assert min(normal) > 0 and min(reserve) > 0
    close(q[-1], np.pi/2)
    close(slip, 0)
    close(normal, M*(L*w*w+G*np.cos(q)))
    close(force, G*np.sin(q)/(1/M+r*r/I))
    effective = M+I/r**2
    close((L*w)**2, (5*L)**2-2*M*G*L*(1-np.cos(q))/effective)
    at_rim = row(d, keys)
    close(at_rim[:4], [L, 0, 0, np.sqrt((5*L)**2-2*M*G*L/effective)])
    close(at_rim[-1], -at_rim[3]/r)
    free = flight(root, at_rim, .25, M, I)
    x, y = observation(free, body("freeBody")[:2]).T
    # The bowl lies on or below y=0; the nearest point while rising is the right rim.
    assert np.all(y[1:] > 0)
    assert np.all(np.hypot(x[1:]-R, y[1:]) > r)
    print(f"hemisphere rim: release at {d['time'][-1]:.8f} s, speed {at_rim[3]:.8f} m/s")


def margins(root):
    keys = ["N", "Ft", "pressureCenter", "tipMargin", "slipMargin"]
    for mu, push in [(.5,12), (.25,9)]:
        data = run(root, "CurvedTrack.SupportMargin", keys, .02, tag=str(mu), mu=mu, push=push)
        normal = BOX_M*G
        pressure = push*.8/normal
        close(observation(data, keys), np.broadcast_to(
            [normal, -push, pressure, A-abs(pressure), mu*normal-push], (len(data["time"]),len(keys))))
        F_tip, F_slip = A*normal/.8, mu*normal
        assert min(F_tip,F_slip) < push < max(F_tip,F_slip)
        print(f"support margin: mu={mu:g}, tip at {F_tip:.6f} N, slip at {F_slip:.6f} N")


def corner_geometry(angle):
    return -A*np.cos(angle)-B*np.sin(angle), -A*np.sin(angle)+B*np.cos(angle)


def corner(root):
    base = ["hinge.phi", "hinge.w", "N", "Ft", "reserve"]
    pivot = run(root, "CurvedTrack.CornerPivot", base, .5, "corner static margin exhausted")
    q, w, N, F, margin = observation(pivot, base).T
    x, y = corner_geometry(q)
    J = BOX_I + BOX_M*(A*A+B*B)
    alpha = -BOX_M*G*x/J
    close(N, BOX_M*(G+alpha*x-w*w*y))
    close(F, BOX_M*(-alpha*y-w*w*x))
    close(.5*J*w*w+BOX_M*G*y, .5*J*w[0]**2+BOX_M*G*y[0])
    assert min(N) > 0 and margin[0] > 0 and q[-1] < q[0]
    close(margin[-1], 0)

    keys = body("box")
    names = [*base, "corner.s", "corner.v", "normalReserve", *keys]
    slide = run(root, "CurvedTrack.CornerSlide", names, .1, "sliding corner detached", step=.0001)
    angle, spin, normal, force = observation(slide, base[:4]).T
    dx, dy = corner_geometry(angle)
    u = slide["corner.v"]
    mu = .15
    sign = np.sign(u)
    D = BOX_I+BOX_M*dx*(dx+mu*dy*sign)
    close(slide["normalReserve"], D)
    assert max(u) < 0 and min(D) > 0 and normal[0] > 0
    alpha = -BOX_M*(dx+mu*dy*sign)*(G-spin*spin*dy)/D
    close(normal, BOX_M*(G+alpha*dx-spin*spin*dy))
    close(force, -mu*normal*sign)
    close([normal[-1], force[-1], alpha[-1]], 0)
    assert min(normal) >= -2e-7
    energy = .5*(BOX_M*((u-spin*dy)**2+(spin*dx)**2)+BOX_I*spin**2)+BOX_M*G*dy
    heat = cumulative_trapezoid(-force*u, slide["time"], initial=0)
    close(energy+heat, energy[0], 5e-6)
    released = row(slide, keys)
    free = flight(root, released, .07, BOX_M, BOX_I)
    fy, phi = observation(free, [body("freeBody")[1], body("freeBody")[4]]).T
    heights = np.array([fy + cx*np.sin(phi)+cy*np.cos(phi)
                        for cx in (-A,A) for cy in (-B,B)])
    close(np.min(heights[:,0]), 0)
    assert np.all(heights[:,1:] >= -2e-8) and np.min(heights[:,-1]) > 1e-4
    print(f"corner pivot: static limit at {pivot['time'][-1]:.8f} s")
    print(f"sliding corner: detaches at {slide['time'][-1]:.8f} s, flight minimum clearance {min(heights[:,-1]):.8f} m")


if __name__ == "__main__":
    cases = dict(sliding=sliding, slip_roll=slip_roll, bowl=bowl, margins=margins, corner=corner)
    with TemporaryDirectory(prefix="tc-") as path:
        for name in sys.argv[1:] or cases:
            cases[name](Path(path))
