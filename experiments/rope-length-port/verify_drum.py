"""Payout sign and work control: a string fixed to the rim of a free disc.

The disc's payout r*phi reaches the length port through IdealGearR2T on
datum, and the true gap is slackPort.s against a stationary reference. The
control checks, for both winding senses:
  * capture mobility W = 1/m + r^2/I from a native probe (miswiring the
    effort across datum and slackPort cancels the payout and gives 1/m);
  * the post-capture spin sign follows the winding sense;
  * on the taut winding, particle and disc powers cancel per attachment and
    the disc's moment has the unwinding sign, with acceleration g*m/(m + I/r^2).

Usage: python verify_drum.py [out_dir]   (SOLLAB_OMHOME selects the runtime)
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

from verify_d1 import close
from native_run import build_models
from sollab_analysis import open_model, operating_point
from unilateral_impact import mobility, plastic_projection

HERE = Path(__file__).resolve().parent
MO = HERE / "RopePort.mo"
M, R, I, G, DROP = 1.0, 0.5, 0.25, 9.81, 4.0


def main():
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="rope-port-drum-"))
    out.mkdir(parents=True, exist_ok=True)
    v = -np.sqrt(2 * G * DROP)
    w_ref = 1 / M + R**2 / I
    j_ref = -v / w_ref
    print(f"Closed form: W = 1/m + r^2/I = {w_ref}, J = {j_ref:.9f} N s, "
          f"spin after capture = windSign * {R * j_ref / I:.9f} rad/s (textbook form 2*sqrt(g/r) = {2*np.sqrt(G/R):.9f})")
    start = dict(y0=-DROP, v0=v, w0=0.0)
    for sign in (1.0, -1.0):
        with open_model("RopePort.DrumProbe", [MO], out / f"probe{sign:+.0f}") as model:
            op = operating_point(model, dict(start, windSign=sign), observables=("gRope",), tension_free=("rope",))
        W, u = mobility(op, ["fRope"], ["gRope"], feedthrough_tol=1e-12)
        close(f"windSign {sign:+.0f}: capture mobility", W, [[w_ref]], 1e-9)
        close(f"windSign {sign:+.0f}: incoming gap rate", u, [v], 1e-9)
        proj = plastic_projection(W, u, velocity_tol=1e-9, impulse_tol=1e-9, labels=["string"])
        close(f"windSign {sign:+.0f}: impulse", proj.J, [j_ref], 1e-9)
        x = op.x0 + op.B[:, op.inputs.index("fRope")] * proj.J[0]
        close(f"windSign {sign:+.0f}: particle and disc after capture",
              [x[op.states.index("rail.v")], x[op.states.index("disc.w")]],
              [v + j_ref / M, sign * R * j_ref / I], 1e-9)

    with open_model("RopePort.DrumProbeMiswired", [MO], out / "miswired") as model:
        op = operating_point(model, start, observables=("gRope",), tension_free=("rope",))
    W_bad, _ = mobility(op, ["fRope"], ["gRope"], feedthrough_tol=1e-12)
    close("miswired effort across datum and slackPort: payout cancelled", W_bad, [[1 / M]], 1e-9)
    assert abs(W_bad[0, 0] - w_ref) > 0.5, "miswiring was not detectable"

    nb = build_models("RopePort.DrumTaut", [MO], out=out / "taut", stop=0.5, intervals=500)
    a_ref = -G * M / (M + I / R**2)
    for sign in (1.0, -1.0):
        run = nb.run(f"taut{sign:+.0f}", params=dict(windSign=sign, v0=v + j_ref / M),
                     observables=("rail.v", "disc.w", "rope.T", "P_particle", "P_disc", "disc.flange_b.tau"))
        t, d = run.time, run.data
        dt = np.diff(t)
        close(f"windSign {sign:+.0f}: particle acceleration", (np.diff(d["rail.v"]) / np.where(dt > 0, dt, 1))[dt > 0],
              a_ref, 1e-6)
        close(f"windSign {sign:+.0f}: disc spin follows the winding", d["disc.w"], -sign * d["rail.v"] / R, 1e-9)
        close(f"windSign {sign:+.0f}: string tension", d["rope.T"], M * (G + a_ref), 1e-9)
        close(f"windSign {sign:+.0f}: per-attachment powers cancel", d["P_particle"] + d["P_disc"], 0, 1e-9)
        moment = d["disc.flange_b.tau"]  # MSL Inertia: J*a = flange_a.tau + flange_b.tau (moment on the disc)
        close(f"windSign {sign:+.0f}: disc moment has the unwinding sign", moment, sign * R * d["rope.T"], 1e-9)
    print("Payout control PASS")


if __name__ == "__main__":
    main()
