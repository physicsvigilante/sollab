"""D4: block held by two equal strings inside a pushed frame; minimum push for both taut.

A static active-set question solved as a force problem with the existing
locate tool, not an impulse projection. Two ideal strings pin the block
(zero relative freedom), which OMC's index reduction refuses: a recorded
negative control, so the reference is the closed form.
Compliant: ElastoGap on both string length ports in one run; below the
threshold the lower string opens and the block swings against it
(repeated slack and re-engagement), above it the lower string stays shut.
Closed form F_min = (M + m) g tan(theta).

Usage: python verify_d4.py [out_dir]   (SOLLAB_OMHOME selects the runtime)
"""
import sys
import tempfile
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

    # Negative control: two ideal strings pin the block (zero relative freedom). OMC's Pantelides index
    # reduction refuses this structure, so the exact value here is the closed form and the native
    # threshold comes from the compliant ports. Fail loudly if a runtime starts accepting it.
    try:
        build_models("RopePort.D4Ideal", [MO], out=out / "ideal", stop=0.01, intervals=10)
    except AssertionError as exc:
        assert "pantelidesIndexReduction failed" in str(exc), exc
        print("  ideal two-string pin: refused by OMC index reduction (structurally singular), as recorded")
    else:
        raise AssertionError("D4Ideal now builds: replace the closed-form reference with its multiplier sign")

    nc = build_models("RopePort.D4Compliant", [MO], out=out / "compliant", stop=3.0, intervals=3000)

    def compliant(F):
        run = nc.run(f"compliant-{F:.12g}", params=dict(F=F), observables=("lower.slack", "lower.T"))
        late = run.time >= 2.0
        run.mean_slack = float(np.mean(run.data["lower.slack"][late]))
        run.max_slack = float(np.max(run.data["lower.slack"][late]))
        return run

    below, above = compliant(0.9 * f_min), compliant(1.1 * f_min)
    print(f"  0.9 F_min: lower string mean slack {below.mean_slack*1e3:.4f} mm (opens and re-engages); "
          f"1.1 F_min: max slack {above.max_slack:.2e} m")
    assert below.mean_slack > 0 and np.min(below.data["lower.slack"][below.time >= 2.0]) <= 0, \
        "below the threshold the block should swing against the lower string"
    found = locate(compliant, 0.9 * f_min, 1.1 * f_min,
                   expect_low=lambda r: r.mean_slack > 1e-9,
                   expect_high=lambda r: r.mean_slack < 0 and r.max_slack <= 1e-9, tol=1e-3)
    print(f"  located in {found.runs} runs")
    close("compliant threshold (lower string stays shut), c = 1e6", found.midpoint, f_min, 2e-3)
    print("D4 PASS")


if __name__ == "__main__":
    main()
