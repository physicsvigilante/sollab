"""Confirm where a default and a stopAtDomainBoundary PlanarRope stop as the tension reaches zero.

Usage: python experiments/rope-regimes/probe.py
Independent oracle (parameters only): the body cannot move while the rope is taut, so the
rope tension equals the outward pull, T(t) = F0 - ramp*t, which reaches zero at t* = F0/ramp.
"""
import re
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_run import build_models  # noqa: E402

F0, RAMP = 4.0, 2.0
T_STAR = F0 / RAMP


def main():
    out = Path(tempfile.mkdtemp(prefix="slack-"))
    native = build_models([("SlackProbe.Tether", "Tether"), ("SlackProbe.TetherStop", "TetherStop")],
                          [HERE / "SlackProbe.mo"], out=out, stop=4.0, intervals=400)
    default = native.run("default", model="Tether", observables=("rope.T",), allow_fail=True)
    message = re.search(r"PlanarRope: [^\n]*", default.log)
    print(f"default (stopAtDomainBoundary=false): exit {default.returncode}; {message[0] if message else default.log[-300:]}")
    assert default.returncode != 0 and message and "non-positive" in message[0]

    stop = native.run("stop", model="TetherStop", observables=("rope.T",), event="rope tension reached zero")
    oracle = F0 - RAMP * stop.time
    error = float(np.max(np.abs(stop.data["rope.T"] - oracle)))
    print(f"stopAtDomainBoundary=true: terminated at {stop.time[-1]:.9f} s (t* = {T_STAR} s), "
          f"T at stop {stop.data['rope.T'][-1]:.3e} N, max |T - (F0 - ramp t)| {error:.3e} N")
    assert abs(stop.time[-1] - T_STAR) < 1e-6 and error < 1e-9


if __name__ == "__main__":
    main()
