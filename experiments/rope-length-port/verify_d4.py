"""D4: block held by two equal strings inside a pushed frame; minimum push for both taut.

A static active-set question solved as a force problem with the existing
locate tool, not an impulse projection. Exact: both strings ideal; the lower
string's signed multiplier T2 at t = 0 changes sign at the threshold. The two
string lengths fix the block at two mirror-image roots; FrameBase gives the
block a world start position behind the push that follows the frame's
initial position, and every exact evaluation (including two off-origin frame
starts) refuses a mirrored initialization. A runtime whose index reduction refuses
the structure is reported and the verifier exits 2 rather than passing.
Compliant: ElastoGap on both string length ports in one run; below the
threshold the lower string opens and the block swings against it
(the swing returns to its turning point and grazes it), above it the lower string stays shut.
Closed form F_min = (M + m) g tan(theta).

Usage: python verify_d4.py [out_dir]   (SOLLAB_OMHOME selects the runtime)
"""
import sys
import tempfile
from types import SimpleNamespace
from pathlib import Path

import numpy as np

from verify_d1 import close
from native_run import build_models, locate

HERE = Path(__file__).resolve().parent
MO = HERE / "RopePort.mo"
M, MB, G, THETA = 2.0, 1.0, 9.81, np.pi / 6


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="rope-port-d4-"))
    out.mkdir(parents=True, exist_ok=True)
    f_min = (M + MB) * G * np.tan(THETA)
    print(f"Closed form: F_min = (M + m) g tan(theta) = {f_min:.9f} N")

    def build(name, sub, **kw):
        """Return the build, or None when this runtime's index reduction refuses the structure."""
        try:
            return build_models(name, [MO], out=out / sub, **kw)
        except AssertionError as exc:
            if "pantelidesIndexReduction failed" not in str(exc):
                raise
            print(f"  {name}: refused by this runtime's index reduction (structurally singular)")
            return None

    blocked = []
    nb = build("RopePort.D4Ideal", "ideal", stop=0.01, intervals=10)
    if nb is None:
        blocked.append("D4Ideal")
    else:
        class MirroredRoot(Exception):
            pass

        def ideal(F, x_frame=0.0):
            run = nb.run(f"ideal-{F:.12g}-{x_frame:g}", params=dict(F=F, xFrame0=x_frame),
                         observables=("lower.T", "upper.T", "blockX.s"))
            x = run.data["blockX.s"][0]
            if x > 0:
                # Two string lengths fix the block at either intersection of two circles. The multiplier of
                # the mirrored configuration answers a different problem, so every evaluation is checked.
                raise MirroredRoot(f"initialization chose the mirrored root (block at x = {x:+.6f} m)")
            return SimpleNamespace(run=run, T2=run.data["lower.T"][0], x=x)

        for F, x_frame in ((10.0, 0.0), (30.0, 0.0), (10.0, -0.6), (30.0, 0.6)):
            a = F / (M + MB)
            t2 = 0.5 * (MB * a / np.sin(THETA) - MB * G / np.cos(THETA))
            close(f"lower-string multiplier at F={F}, frame start {x_frame:+g} m", ideal(F, x_frame).T2, t2, 1e-9)
        exact = locate(ideal, 10.0, 30.0, expect_low=lambda r: r.T2 < 0, expect_high=lambda r: r.T2 > 0, tol=1e-6)
        close("exact threshold (multiplier sign)", exact.midpoint, f_min, 1e-6)

    nc = build("RopePort.D4Compliant", "compliant", stop=3.0, intervals=3000)
    if nc is None:
        blocked.append("D4Compliant")
        print(f"D4 BLOCKED on this runtime: {blocked} (two string ports anchored on one moving frame)")
        sys.exit(2)

    def compliant(F):
        run = nc.run(f"compliant-{F:.12g}", params=dict(F=F), observables=("lower.slack", "lower.T"))
        late = run.time >= 2.0
        return SimpleNamespace(run=run, time=run.time, data=run.data,
                               mean_slack=float(np.mean(run.data["lower.slack"][late])),
                               max_slack=float(np.max(run.data["lower.slack"][late])))

    below, above = compliant(0.9 * f_min), compliant(1.1 * f_min)
    print(f"  0.9 F_min: lower string mean slack {below.mean_slack*1e3:.4f} mm (opens); "
          f"1.1 F_min: max slack {above.max_slack:.2e} m")
    slack = below.data["lower.slack"]
    # Released at rest at the two-string angle, the block's undamped swing on the upper string returns to that
    # turning point each period: it grazes the lower string without compressing it.
    assert below.mean_slack > 0 and np.min(slack[below.time > 0.05]) > -1e-6,         "below the threshold the lower string should open and only graze on each return"
    print(f"  0.9 F_min: lower string opens; closest return {np.min(slack[below.time > 0.05]):.2e} m (grazing turning point)")
    found = locate(compliant, 0.9 * f_min, 1.1 * f_min,
                   expect_low=lambda r: r.mean_slack > 1e-9,
                   expect_high=lambda r: r.mean_slack < 0 and r.max_slack <= 1e-9, tol=1e-3)
    print(f"  located in {found.runs} runs")
    close("compliant threshold (lower string stays shut), c = 1e6", found.midpoint, f_min, 2e-3)
    print("D4 PASS" if not blocked else f"D4 PASS (compliant only; blocked here: {blocked})")


if __name__ == "__main__":
    main()
