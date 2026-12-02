"""Uniform 1 m, 2 kg rod. Compare both admissible branches against energy."""
import numpy as np
from build import HERE, OUT
from sollab_analysis import open_model, operating_point, spectrum


def investigate(model, mass, sign):
    radius = 0.25
    q = sign * np.arccos(mass * radius)  # M L/2 = 1 kg m
    span = np.sqrt(1-radius**2)
    wrap = np.pi/2 + np.arcsin(radius) - q
    y = span + radius*wrap - 4
    op = operating_point(model, dict(mass=mass, seed=sign*1.1),
                         ["hinge.phi","slide.s","cable.L_total","cable.T","pivot.frame.fx",
                          "pivot.frame.fy","sheave.frame.fx","sheave.frame.fy","cable.wrap[1]"],
                         ["hinge.w","hinge.z","slide.v","slide.a"])
    row = op.row
    tension = mass*9.81
    angle = q + np.pi - np.arcsin(radius)
    force = tension*np.array([np.cos(angle), np.sin(angle)])
    np.testing.assert_allclose([row["hinge.phi"],row["slide.s"],row["cable.L_total"],
                                row["cable.T"],row["cable.wrap[1]"]],
                               [q,y,4,tension,wrap], atol=2e-7)
    np.testing.assert_allclose([row["pivot.frame.fx"],row["pivot.frame.fy"],
                                row["sheave.frame.fx"],row["sheave.frame.fy"]],
                               [force[0],force[1]-19.62,-force[0],-force[1]-tension], atol=2e-7)
    lam = np.sqrt(complex(9.81*np.sin(q)/(2/3+mass*radius**2)))
    modes = spectrum(op)
    assert len(modes.values) == 3
    for expected in (0, lam, -lam):
        np.testing.assert_allclose(min(abs(modes.values-expected)), 0, atol=2e-7)
    print(mass, q, y, tension, modes.values, op.margins)


if __name__ == "__main__":
    with open_model("HingedRod", [HERE/"HingedRod.mo"], OUT/"batch3") as model:
        for mass in (1,2,3):
            for sign in (-1,1):
                investigate(model, mass, sign)
