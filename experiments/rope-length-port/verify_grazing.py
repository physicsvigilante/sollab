"""Grazing control: just-sufficient vertical circle on an elastic string port.

Rule: a launch is "slack" if the sampled slack exceeds EPS = 1e-6 m, "taut"
if the sampled tension never falls below T_RES = 1e-3 m g, and "unresolved"
otherwise. Amendment (2026-12-05, after the first dual-runtime run): the
preregistered "taut if slack <= 0 throughout" flipped between runtimes on
solver noise at the 1e-11..1e-9 m level for the just-below launch (1.27.1:
-1.2e-11, taut; 1.28-dev: +4.1e-9, unresolved). A taut verdict now needs a
resolution band too, on tension. The tension band also covers the elastic
string's radial ringing near the top (Neon's review): about +-2.8 mN at
c = 1e7 and tolerance 1e-10, mostly integration error (+-0.5 mN at 1e-12);
about +-1.5 mN is physical at c = 1e6. EPS and T_RES are qualified at
c = 1e7, tolerance 1e-10, not for other stiffnesses.
Rigid predictions (L = g = 1 units, launch v^2 = 5 - delta): release at
cos(theta) = -1 + delta/3, outgoing speed u with u^2 = (1 - delta/3)(2 delta/3 - delta^2/9),
maximum clearance 3.375 u^4 L and opening duration 4u sqrt(L/g).

Usage: python verify_grazing.py [out_dir]   (SOLLAB_OMHOME selects the runtime)
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from native_run import build_models  # noqa: E402

HERE = Path(__file__).resolve().parent
MO = HERE / "RopePort.mo"
G, L, EPS = 9.81, 1.0, 1e-6
T_RES = 1e-3 * 1.0 * G


def rigid(delta):
    if delta <= 0:
        return 0.0, 0.0
    u2 = (1 - delta / 3) * (2 * delta / 3 - delta**2 / 9)
    u = np.sqrt(u2)
    return 3.375 * u2**2 * L, 4 * u * np.sqrt(L / G)


def classify(slack, tension):
    if np.max(slack) > EPS:
        return "slack"
    return "taut" if np.min(tension) >= T_RES else "unresolved"


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="rope-port-grazing-"))
    out.mkdir(parents=True, exist_ok=True)
    nb = build_models("RopePort.GrazingCompliant", [MO], out=out, stop=1.2, intervals=24000)
    expected = {1e-6: "unresolved", 0.05: "slack", -0.05: "taut"}
    for delta, want in expected.items():
        v0 = np.sqrt((5 - delta) * G * L)
        stretch = (G + v0**2 / L) / 1e7          # start at the static stretch m (g + v^2/L) / c: no large initial radial transient (small ringing remains)
        run = nb.run(f"delta{delta:+g}", params=dict(vx0=v0, y0=-(L + stretch)), observables=("rope.slack", "railY.s", "rope.T"))
        slack = run.data["rope.slack"]
        verdict = classify(slack, run.data["rope.T"])
        clearance, duration = rigid(delta)
        # First contiguous opening only: the undamped string re-engages elastically and the bob bounces out again.
        idx = np.nonzero(slack > EPS)[0]
        if idx.size:
            stop = idx[np.nonzero(np.diff(idx) > 1)[0][0]] if np.any(np.diff(idx) > 1) else idx[-1]
            span = float(run.time[stop] - run.time[idx[0]])
        else:
            span = 0.0
        print(f"  v^2 = (5 {-delta:+g}) g L: max slack {np.max(slack):.3e} m, min T {np.min(run.data['rope.T']):.3e} N, "
              f"opening {span:.4f} s -> {verdict} "
              f"(rigid clearance {clearance:.3e} m, duration {duration:.4f} s)")
        assert verdict == want, f"delta={delta}: expected {want}, got {verdict}"
        print(f"    ratios: clearance {np.max(slack)/clearance if clearance else 0:.4f}, duration {span/duration if duration else 0:.4f}")
        if want == "slack":
            assert abs(np.max(slack) / clearance - 1) < 0.05 and abs(span / duration - 1) < 0.05, \
                "resolved opening disagrees with the rigid prediction"
    print("Grazing control PASS")


if __name__ == "__main__":
    main()
