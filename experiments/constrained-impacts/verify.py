"""Check each native restart against the closed-form rigid jump in SI units."""
import math
import runpy
import subprocess
import sys
from pathlib import Path

import numpy as np
from build import HERE, environment
from native_toolchain import load_mat, require_effective_overrides, require_overrides_applied
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "m3-native-analysis"))
from trajectory_checks import require_logged_coverage
from sollab_analysis import open_model, operating_point

E = 0.55


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=8e-8, rtol=1e-8)


def run(dest, tag, params, linear=False):
    name = dest.name
    mat = dest / (tag + ".mat")
    mat.unlink(missing_ok=True)
    args = [dest / (name + ".exe"), "-r=" + mat.name, "-outputFormat=mat", "-tolerance=1e-11"]
    if params:
        args.append("-override=" + ",".join(f"{k}={v:.17g}" for k, v in params.items()))
    if linear:
        args.append("-l=0")
        (dest / "linearized_model.py").unlink(missing_ok=True)
    proc = subprocess.run(args, cwd=dest, env=environment(), capture_output=True, text=True, timeout=30)
    log = proc.stdout + proc.stderr
    (dest / (tag+".log")).write_text(log)
    require_overrides_applied(log)
    proc.check_returncode()
    if "simulation finished successfully" not in log or "ignored" in log.lower():
        raise RuntimeError(log)
    require_effective_overrides(mat, params)
    rows = load_mat(mat)
    time = np.array([row["time"] for row in rows])
    if linear:  # -l=0 requests a snapshot and exits at initialization.
        assert time.size and np.all(time == 0), f"{tag}: expected a t=0 linearization"
    else:
        require_logged_coverage(time, .001, .0001, tag, log)
    return rows


def trial(root, mode, case, tag, params):
    dest = root / mode / case
    rod = case == "HingedRod"
    vel = "hinge.w" if rod else "a.v"
    pos = "hinge.phi" if rod else "a.s"
    point = run(dest, tag+"-pre", params, mode == "numeric")[0]
    if mode == "symbolic":
        with open_model(case, [HERE / (case + ".mo")], root / "op") as model:
            op = operating_point(model, params, ["rate", "push"])
        check(op.x0, [point[name] for name in op.states])
        check([op.row["rate"], op.row["push"]], [point["rate"], 0])
        B, C, D, inputs, outputs = op.B, op.C, op.D, op.inputs, op.outputs
        jv = op.states.index(vel)
    else:
        matrix = dest / "linearized_model.py"
        (dest / (tag+"-matrix.txt")).write_bytes(matrix.read_bytes())
        _, _, _, x, u, _, B, C, D, states, inputs, outputs = runpy.run_path(str(matrix))["linearized_model"]()
        labels = {key.translate(str.maketrans(".[]", "_()")): key for key in [pos, vel, "rope.wrap[1]"]}
        check(x, [point[labels[s]] for s in states])
        check(u, [0])
        jv = states.index(vel.replace(".", "_"))
    assert inputs == ["push"] and "rate" in outputs
    column = np.asarray(B)[:, inputs.index("push")]
    check(np.delete(column, jv), 0)
    W = float((np.asarray(C) @ column)[outputs.index("rate")])
    check(D[outputs.index("rate")], [0])
    if "der_rate" in outputs:
        check(D[outputs.index("der_rate")], [W])
    q, v, speed = (point[key] for key in (pos, vel, "rate"))
    h = params.get("arm", 1.05) * math.cos(q) if rod else -1
    inertia = 0.36 + 3*0.6**2 if rod else 2+3
    check([speed, column[jv], W], [h*v, h/inertia, h*h/inertia])
    assert speed < 0 and W > 0
    probe = run(dest, tag+"-unit", dict(params, probeForce=1))[0]
    accel = "der("+vel+")"
    probe_column = probe[accel]-point[accel]
    probe_W = probe["portAcceleration"]-point["portAcceleration"]
    check([probe_column, probe_W], [h/inertia, h*h/inertia])
    for source, b, gain in [("linear", column[jv], W), ("probe", probe_column, probe_W)]:
        impulse = -(1+E)*speed/gain
        after = v+b*impulse
        check([impulse, after], [-(1+E)*v*inertia/h, -E*v])
        assert impulse > 0
        rows = run(dest, tag+"-"+source, dict(params, q0=q, w0=after))
        check([rows[0]["time"], rows[-1]["time"]], [0, .001])
        assert np.max(np.diff([r["time"] for r in rows])) <= .000101
        post = rows[0]
        check([post[pos], post[vel], post["rate"]], [q, -E*v, -E*speed])
        gap_coord = "strike.frame_b.y" if rod else "a.s"
        direction = 1 if rod else -1
        check(post[gap_coord], point[gap_coord])
        assert all(direction*(r[gap_coord]-post[gap_coord]) > 0 for r in rows if r["time"] > 0)
        if rod:
            tangent = np.array([-math.sin(q), math.cos(q)])
            check([post["rod.v[1]"], post["rod.v[2]"]], .6*after*tangent)
            reaction = 3*.6*(after-v)*tangent - np.array([0., impulse])
            # Support-on-rod response from the differential native support force.
            native = [(probe[k]-point[k])*impulse for k in ("hinge.frame_a.fx","hinge.frame_a.fy")]
            check(native, reaction)
            if tag == "percussion":
                check(reaction, 0)
        else:
            check([post["b.v"], post["b.s"], post["rope.wrap[1]"]], [-after, 2-q, math.pi])
            transmitted = (probe["rope.T"]-point["rope.T"])*impulse
            check(transmitted, 3*(v-after))
            assert transmitted > 0
            for r in rows:
                check([r["rope.L_rate"],r["a.v"]+r["b.v"]], [0,0])
                assert r["rope.T"] > 0
        print(mode, tag, source, f"K={gain:.12g} J={impulse:.12g} post={after:.12g}")


def verify_split(mobility, closing):
    assert np.linalg.matrix_rank(mobility, tol=8e-8) == 1
    check(mobility @ [1, -1], [0, 0])
    total = -(1+E)*closing[0]/mobility[0, 0]
    post = -E*closing
    upper = 3*(post[1]-closing[1])
    check([total, upper], [13.175, 7.905])
    for right in (0, upper/2, upper, total):
        rates = closing + mobility @ [total-right, right]
        check([-rates[0], rates[1]], [-.935, .935])
        tensile = 3*(rates[1]-closing[1])-right
        check(tensile, upper-right)
        assert (tensile > 1e-8) == (right < upper)
    print(f"Unique velocities (-0.935, +0.935), right strike interval [0, {upper:g}) N s")


if __name__ == "__main__":
    for mode in ("symbolic", "numeric"):
        for case, tag, params in [("HingedRod","tilted",{}), ("HingedRod","percussion",dict(q0=0,arm=0.8)),
                                  ("TautPair","pair",{})]:
            trial(Path(sys.argv[1]).resolve(), mode, case, tag, params)

        dest = Path(sys.argv[1]).resolve() / mode / "TwoPorts"
        pre = run(dest, "two-pre", {}, True)[0]
        _, _, _, _, _, _, B, C, D, states, inputs, outputs = runpy.run_path(
            str(dest / "linearized_model.py"))["linearized_model"]()
        rates = [outputs.index(n) for n in ("rate", "rise")]
        ports = [inputs.index(n) for n in ("push", "lift")]
        mobility = np.asarray(C)[rates] @ np.asarray(B)[:, ports]
        check(mobility, np.full((2,2), 0.2))
        check(np.asarray(D)[np.ix_(rates, ports)], 0)
        closing = np.array([pre["rate"], pre["rise"]])
        check(closing, [-1.7, -1.7])
        verify_split(mobility, closing)
