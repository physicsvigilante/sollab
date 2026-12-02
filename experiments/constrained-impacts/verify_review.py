"""Run the promoted controls against the symbolic builds, using SI units."""
from pathlib import Path
import runpy
import sys

import numpy as np

from verify import check, run


def vector(row, names):
    return np.array([row[k] for k in names.split()])


def coverage(rows):
    check([rows[0]["time"], rows[-1]["time"]], [0, .001])
    assert np.max(np.diff([r["time"] for r in rows])) <= .000101


def rail_disk(root):
    dest = root / "RailDisk"
    pre = run(dest, "incoming", {}, linear=True)[0]
    _, _, _, _, _, _, B, C, D, _, inputs, outputs = runpy.run_path(
        str(dest / "linearized_model.py"))["linearized_model"]()
    rates = [outputs.index(k) for k in ("vn", "vt")]
    efforts = [inputs.index(k) for k in ("fn", "ft")]
    check(np.asarray(D)[np.ix_(rates, efforts)], 0)
    mobility = np.asarray(C)[rates] @ np.asarray(B)[:, efforts]
    check(mobility, [[.18, .24], [.24, 1.32]])
    names = "an at rail.a pin.z supportX"
    response = np.column_stack([vector(run(dest, probe, {probe: 1})[0], names) - vector(pre, names)
                                for probe in ("normalProbe", "tangentProbe")])
    check(response[:2], mobility)
    check(response[2:], [[.3, .4], [0, -2], [-.8, .6]])
    incoming = vector(pre, "vn vt")
    check(incoming, [-.6, 1.2])
    target = np.array([-.5 * incoming[0], 0])
    arrest = np.linalg.solve(mobility, target - incoming)
    threshold = abs(arrest[1]) / arrest[0]
    check(threshold, 12/41)
    for mu, expected, rail in [(.4, [8.2, -2.4], -8), (.1, [75/13, -15/26], -129/26),
                               (threshold, [8.2, -2.4], -8)]:
        direction = np.array([1, -mu])
        slide = direction * (target[0]-incoming[0]) / (mobility[0] @ direction)
        impulse = arrest if mu >= threshold else slide
        if mu == threshold:
            check(slide, arrest)
        check(impulse, expected)
        check(response[-1] @ impulse, rail)
        velocity = vector(pre, "rail.v pin.w") + response[2:4] @ impulse
        rows = run(dest, f"restart-{mu:.5f}", dict(zip(("vy0", "omega0"), velocity)))
        coverage(rows)
        post = rows[0]
        check(vector(post, "rail.s pin.phi"), vector(pre, "rail.s pin.phi"))
        check(vector(post, "rail.v pin.w"), velocity)
        check(vector(post, "vn vt"), incoming + mobility @ impulse)
        check(post["vt"], 237/130 if mu < threshold else 0)
        check(post["vn"], .3)
        check(post["disk.v[1]"], 0)
        delta_k = (vector(post, "rail.v pin.w")**2 - vector(pre, "rail.v pin.w")**2) @ [1, .125]
        check(delta_k, .5 * (incoming + vector(post, "vn vt")) @ impulse)
        check(delta_k, -1.7374260355 if mu < threshold else -2.67)
        passive(delta_k)
        for row in rows[1:]:
            gap = .8*(row["point.frame_b.x"]-post["point.frame_b.x"]) + .6*(row["point.frame_b.y"]-post["point.frame_b.y"])
            assert gap > 0
        print(f"RailDisk mu={mu:.6g}, impulse={impulse}, rail={rail:.8g}, dK={delta_k:.8g}")


    # Diagnostic restart only. This candidate must fail passive mode admission.
    bad = run(dest, "paradox-in", dict(vy0=-5/3, omega0=-2/3))[0]
    u = vector(bad, "vn vt")
    check(u, [-1, -1])
    j = np.linalg.solve(mobility, [-1.9*u[0], -u[1]])
    check(j, [63/5, -23/15])
    assert abs(j[1]) < .2*j[0]
    v0 = vector(bad, "rail.v pin.w")
    v1 = v0 + response[2:4] @ j
    test = run(dest, "paradox-candidate", dict(vy0=v1[0], omega0=v1[1]))[0]
    out = vector(test, "vn vt")
    check(out, [.9, 0])
    k0 = v0**2 @ [1, .125]
    k1 = vector(test, "rail.v pin.w")**2 @ [1, .125]
    gain = k1-k0
    check([k0, k1, gain, .5*(u+out) @ j], [17/6, 2.97, 41/300, 41/300])
    try:
        passive(gain)
    except ValueError as exc:
        if "kinematic restitution inadmissible" not in str(exc):
            raise
        print(exc)
    else:
        raise AssertionError("energy-gaining RailDisk candidate was accepted")


def passive(delta_k):
    if not np.isfinite(delta_k) or delta_k > 1e-10:
        raise ValueError(f"kinematic restitution inadmissible for passive impact: dK={delta_k:.9g} J")


def project(rows, velocity):
    # Unit mass in Cartesian coordinates. Rows point towards increasing constraint length.
    multipliers = np.linalg.solve(rows @ rows.T, rows @ velocity)
    return velocity - rows.T @ multipliers, multipliers


def counterexample():
    rows = np.array([[1., 0.], [1., 1.]])
    velocity = np.array([0., 1.])
    wrong, _ = project(rows[1:], velocity)
    check(wrong, [-.5, .5])
    check(rows @ wrong, [-.5, 0])
    right, _ = project(rows, velocity)
    check(right, [0, 0])
    print("Counterexample: new row alone gives", wrong, "both rows give", right)


def capture(root):
    approach = run(root / "BeforeCapture", "approach", {})
    coverage(approach)
    pre = approach[-1]
    position = vector(pre, "mass.r[1] mass.r[2]")
    velocity = vector(pre, "mass.v[1] mass.v[2]")
    check(position, [0, 1])
    check(velocity, [0, 1])
    for row in (r for r in approach if r["time"] < approach[-1]["time"]):
        assert np.linalg.norm(vector(row, "mass.r[1] mass.r[2]") - [-1, 0]) < np.sqrt(2)
    radial = position - np.array([-1., 0.])
    rows = np.array([[1., 0.], radial/np.linalg.norm(radial)])
    after, impulse = project(rows, velocity)
    check(impulse, [-1, np.sqrt(2)])
    successor = run(root / "RetainedCapture", "taut", {})
    coverage(successor)
    for row in successor:
        check(vector(row, "mass.r[1] mass.r[2]"), position)
        native = vector(row, "mass.v[1] mass.v[2]")
        check(native, after)
        check(rows @ native, [0, 0])
        check(row["guide.frame_a.fx"], 1)
        check(vector(row, "mass.w rope.L_rate rope.L_total rope.T"), [0, 0, np.sqrt(2), np.sqrt(2)])
    first = vector(successor[0], "mass.v[1] mass.v[2]")
    check(.5*(first @ first - velocity @ velocity), -.5)
    print("Retained capture: J=sqrt(2) N s, dK=-0.5 J, T=sqrt(2) N")


if __name__ == "__main__":
    root = Path(sys.argv[1]).resolve() / "symbolic"
    counterexample()
    rail_disk(root)
    capture(root)
