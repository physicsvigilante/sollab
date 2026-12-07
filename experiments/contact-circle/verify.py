"""CircleCirclePort qualification (proportionate: three apparatus).

1. RecessRoll (inside): a cylinder released at the rim of a semicircular recess in a block that slides on a
   smooth floor. Ideal rolling (large mu) against the momentum + energy closed form at the bottom (velocities,
   spin, floor load); the same release with a realistic mu = 0.5, where the zero normal load at the vertical
   rim forces initial slip; and a fast run that leaves over the arc end into free flight.
2. AxleSpinUp (outside, both circles spinning): friction drags a smaller cylinder on a force-loaded sliding
   axle up to rolling; compared with the closed form and with a 1-D MSL model (Inertia, IdealRollingWheel,
   Brake) run alongside.
3. DiscImpact (outside and inside, one binary): rough oblique impacts of free spinning disks (Stronge,
   frictionInImpact): momentum, angular momentum, passivity and energy closure.
4. BallsInHoop: three free balls in a free hoop, every pair able to collide (closed contact loops, which OMC's
   default backend rejected as structurally singular before the ports wrote their coordinate differences out):
   builds, both wall and pair impacts occur, momentum, angular momentum and energy (e = 1) are conserved.

Usage: python experiments/contact-circle/verify.py [out_dir]
"""
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models  # noqa: E402

MO = HERE / "ContactCircle.mo"
G = 9.81


def close(label, got, want, atol):
    err = float(np.max(np.abs(np.asarray(got, float) - np.asarray(want, float))))
    assert err <= atol, f"{label}: got {got}, want {want}, err {err:.3g} > {atol:.0e}"
    print(f"  {label}: err {err:.2e} (<= {atol:.0e})")


def at_crossing(r, key, names):
    """Linearly interpolate observables where `key` first crosses zero upwards."""
    x = r.data[key]
    i = int(np.nonzero((x[:-1] < 0) & (x[1:] >= 0))[0][0])
    w = -x[i] / (x[i + 1] - x[i])
    return {n: float(r.data[n][i] + w * (r.data[n][i + 1] - r.data[n][i])) for n in names}


def recess(out):
    M, m, Ra, Rb = 2.0, 1.0, 0.5, 0.1
    h, k = Ra - Rb, 0.5
    v1 = math.sqrt(2 * m * G * h / (m + k * m * (1 + m / M) ** 2 + m * m / M))
    v2 = m * v1 / M
    vr = v1 + v2
    want = {"cyl.v[1]": v1, "carrier.v[1]": -v2, "cyl.w": -vr / Rb, "floorLoad": (M + m) * G + m * vr * vr / h}
    nb = build_models(["ContactCircle.RecessRoll"], [MO], out=out / "recess", stop=0.8, intervals=8000, tol=1e-10, visxml=True)
    import re
    xml = (out / "recess" / "ContactCircle.RecessRoll_visual.xml").read_text()
    idents = set(re.findall(r"<ident>([^<]+)</ident>", xml))
    assert {"recess.wheel", "recess.spoke", "recess.surface.first", "recess.surface.second"} <= idents, sorted(idents)
    meshes = set(re.findall(r"<type>file://([^<]+\.stl)</type>", xml))  # the arc: two copies of one shipped mesh
    assert len(meshes) == 1 and all(Path(m).exists() for m in meshes), meshes
    obs = ("xRel", "yRel", "heat", "E", "px", "law.mode", "cyl.v[1]", "cyl.v[2]", "carrier.v[1]", "cyl.w", "cyl.a[1]",
           "cyl.a[2]", "floorLoad", "law.gap")
    print("\n1. RecessRoll (inside, recoiling carrier)")
    pe = m * G * h
    for mu in (1e4, 0.5):
        r = nb.run(f"recess_mu{mu:g}", params=dict(muRoll=mu), observables=obs)
        b = at_crossing(r, "xRel", list(want) + ["heat"])
        close(f"mu={mu:g}: horizontal momentum", np.max(np.abs(r.data["px"])), 0.0, 1e-9)
        close(f"mu={mu:g}: energy + slip heat", r.data["E"] + r.data["heat"] - r.data["E"][0], 0.0, 1e-6)
        close(f"mu={mu:g}: penetration", min(0.0, float(np.min(r.data["law.gap"]))), 0.0, 1e-8)
        if mu > 1:
            print(f"  slip heat at the bottom: {b['heat'] / pe:.2e} of the potential-energy drop")
            assert b["heat"] < 1e-4 * pe
            for n, v in want.items():
                close(f"bottom {n} (ideal rolling closed form)", b[n], v, 2e-4 * max(1.0, abs(v)))
        else:
            frac = b["heat"] / pe
            print(f"  slip heat at the bottom: {frac:.1%} of the potential-energy drop; "
                  f"cylinder speed {b['cyl.v[1]']:.4f} vs ideal rolling {v1:.4f} m/s")
            assert frac > 0.01, "a realistic mu should slip at the zero-load rim start"
    # Leaving over the arc end into free flight (fast rolling start)
    r = nb.run("recess_exit", params=dict(muRoll=1e4, v0=3.0), observables=obs)
    mode = r.data["law.mode"]
    i_rel = int(np.nonzero((mode[:-1] != 0) & (mode[1:] == 0))[0][0]) + 1
    vy = r.data["cyl.v[2]"]
    i_peak = i_rel + int(np.nonzero(vy[i_rel:] <= 0)[0][0])
    sl = slice(i_rel + 2, i_peak - 2)
    print(f"  released at t = {r.time[i_rel]:.4f} s, relative position ({r.data['xRel'][i_rel]:.4f}, {r.data['yRel'][i_rel]:.5f}) m")
    close("release at the arc end (x)", r.data["xRel"][i_rel], Ra - Rb, 1e-3)
    close("release at the arc end (y, 1 mrad lip)", r.data["yRel"][i_rel], (Ra - Rb) * math.sin(1e-3), 2e-3)
    close("free flight: cylinder acceleration", np.c_[r.data["cyl.a[1]"][sl], r.data["cyl.a[2]"][sl] + G], 0.0, 1e-6)
    close("free flight: spin and block speed constant",
          np.r_[r.data["cyl.w"][sl] - r.data["cyl.w"][sl][0], r.data["carrier.v[1]"][sl] - r.data["carrier.v[1]"][sl][0]], 0.0, 1e-9)
    close("free flight: no further slip heat", r.data["heat"][sl] - r.data["heat"][sl][0], 0.0, 1e-12)


def spinup(out):
    Ra, Rb, IA, IB, w0, Fp, mu = 0.4, 0.2, 0.16, 0.01, 10.0, 20.0, 0.3
    wA = w0 / (1 + IB * Ra ** 2 / (IA * Rb ** 2))
    wB = -Ra * wA / Rb
    t_lock = IA * (w0 - wA) / (Ra * mu * Fp)
    nb = build_models(["ContactCircle.AxleSpinUp"], [MO], out=out / "spin", stop=1.0, intervals=1000, tol=1e-10)
    print("\n2. AxleSpinUp (outside, both circles spinning, force-loaded axle)")
    r = nb.run("spinup", observables=("bodyA.w", "bodyB.w", "JA.w", "JB.w", "heat", "heat1D", "law.N", "guide.s", "brake.locked"))
    close("planar vs 1-D MSL: spins over the whole run",
          np.r_[r.data["bodyA.w"] - r.data["JA.w"], r.data["bodyB.w"] - r.data["JB.w"]], 0.0, 1e-6)
    close("planar vs 1-D MSL: slip heat", r.data["heat"][-1], r.data["heat1D"][-1], 1e-6)
    close("final spins (closed form)", [r.data["bodyA.w"][-1], r.data["bodyB.w"][-1]], [wA, wB], 1e-6)
    close("slip heat (closed form)", r.data["heat"][-1], 0.5 * IA * (w0 ** 2 - wA ** 2) - 0.5 * IB * wB ** 2, 1e-6)
    i_lock = int(np.nonzero(r.data["brake.locked"] > 0.5)[0][0])
    close("time slip stops", r.time[i_lock], t_lock, 2e-3)
    close("normal load equals the axle force; axle does not move",
          np.r_[r.data["law.N"] - Fp, r.data["guide.s"]], 0.0, 1e-6)


def impacts(out):
    nb = build_models(["ContactCircle.DiscImpact"], [MO], out=out / "impact", stop=0.6, intervals=6000, tol=1e-10)
    print("\n3. DiscImpact (rough Stronge impacts, frictionInImpact; outside and inside on one binary)")
    cases = {
        "outside: two free spinning disks": dict(inside=False),
        "inside: disk striking a free hoop": dict(inside=True, Ra=1.0, Rb=0.2, mA=2.0, IA=2.0, xB0=0.1, yB0=0.05,
                                                  vxB0=2.0, vyB0=1.0, wA0=1.0, wB0=-6.0),
    }
    for name, params in cases.items():
        r = nb.run(name.split(":")[0], params=params,
                   observables=("K", "P[1]", "P[2]", "Lz", "heat", "law.work", "law.nImpacts", "law.gap"))
        n = int(r.data["law.nImpacts"][-1])
        print(f"  {name}: {n} impact(s), slip heat {r.data['heat'][-1]:.4g} J, normal loss {-r.data['law.work'][-1]:.4g} J")
        assert n >= 1 and r.data["heat"][-1] > 1e-3, "expected a rough impact with slip"
        close("  linear momentum", np.r_[r.data["P[1]"] - r.data["P[1]"][0], r.data["P[2]"] - r.data["P[2]"][0]], 0.0, 1e-9)
        close("  angular momentum", r.data["Lz"] - r.data["Lz"][0], 0.0, 1e-9)
        close("  energy closure (K + heat - normal work)",
              r.data["K"] - r.data["K"][0] + r.data["heat"] - r.data["law.work"], 0.0, 1e-6)
        assert r.data["K"][-1] < r.data["K"][0], "impact must be passive"


def drawing(out):
    import re
    print("\n4. Drawing: full circles export as one native ring each (an if-expression shapeType would be dropped)")
    build_models(["ContactCircle.Drawing"], [MO], out=out / "draw", stop=0.1, intervals=10, visxml=True)
    xml = (out / "draw" / "ContactCircle.Drawing_visual.xml").read_text()
    idents = set(re.findall(r"<ident>([^<]+)</ident>", xml))
    want = {"hoop.ring", "hoop.wheel", "hoop.spoke", "dome.disc"}
    assert want <= idents and not any(i.startswith("hoop.surface") for i in idents), sorted(idents)
    print(f"  present in the visual export: {sorted(want)}")


def loops(out):
    nb = build_models(["ContactCircle.BallsInHoop"], [MO], out=out / "loops", stop=8, intervals=8000, tol=1e-10)
    print("\n5. BallsInHoop (closed contact loops: 3 hoop contacts + 3 pair contacts, elastic)")
    r = nb.run("loops", observables=("K", "P[1]", "P[2]", "Lz", "wallHits", "pairHits"))
    walls, pairs = int(r.data["wallHits"][-1]), int(r.data["pairHits"][-1])
    print(f"  {walls} hoop impacts, {pairs} ball-ball impacts")
    assert walls >= 5 and pairs >= 1, "both hoop and ball-ball impacts must occur"
    close("linear momentum", np.r_[r.data["P[1]"] - r.data["P[1]"][0], r.data["P[2]"] - r.data["P[2]"][0]], 0.0, 1e-9)
    close("angular momentum", r.data["Lz"] - r.data["Lz"][0], 0.0, 1e-9)
    close("kinetic energy after the impacts (e = 1)", r.data["K"][-1], r.data["K"][0], 1e-6)


def main(out):
    drawing(out)
    recess(out)
    spinup(out)
    impacts(out)
    loops(out)
    print("\nALL CIRCLE-CIRCLE CONTACT BENCHMARKS PASSED.")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="sollab-circle-")))
