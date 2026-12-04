"""Independent instant-snapshot cross-check with mech_sb (reference clone, nothing copied): normal force, A acceleration and line tension
at positions along the native trajectory, plus refusal beyond the lift-off point. Positions chosen so the spring length is rational (Pythagorean)."""
import json, sys, math
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]
sys.path.insert(0, str(REPO.parent / ".assessment-refs" / "mech_sb" / "src")); sys.path.insert(0, str(REPO / "tools"))
from physics_sandbox.planar_snapshot_authoring import solve_planar_snapshot_document
from native_run import build_models

def q(x): x = Fr(x); return f"({x.numerator}/{x.denominator})" if x.denominator != 1 else str(x.numerator)
def doc(x, mA="2/5", mB="7/20", k="45", L=Fr(9, 20), g="981/100", Rp=Fr(3, 50), xp=Fr(6, 5), drop=Fr(4, 5)):
    return {
     "schema": "planar-snapshot/0.1", "units": "SI", "gravity": {"magnitude": "g"},
     "parameters": {"mA": mA, "mB": mB, "k": k, "L": q(L), "g": g},
     "bodies": [{"id": "A", "kind": "particle", "mass": "mA"}, {"id": "B", "kind": "particle", "mass": "mB"}],
     "surfaces": [{"id": "table", "parent": "world", "local_point": [0, 0], "local_direction": [1, 0]}],
     "attachments": [{"id": "ceil", "parent": "world", "local_position": [0, q(L)]}, {"id": "pinA", "parent": "A", "local_position": [0, 0]}, {"id": "pinB", "parent": "B", "local_position": [0, 0]}],
     "pulleys": [{"id": "wheel", "parent": "world", "center": [q(xp), q(-Rp)], "radius": q(Rp)}],
     "contacts": [{"id": "floor", "kind": "smooth_point", "body": "A", "surface": "table"}],
     "springs": [{"id": "spring", "endpoint_a": "ceil", "endpoint_b": "pinA", "spring_constant": "k", "natural_length": "L"}],
     "strings": [{"id": "line", "route": [{"type": "attachment", "ref": "pinA"}, {"type": "pulley", "ref": "wheel", "wrap_orientation": "clockwise"}, {"type": "attachment", "ref": "pinB"}]}],
     "state": {"rest": True, "bodies": {"A": {"position": [q(x), 0]}, "B": {"position": [q(xp + Rp), q(-drop - x)]}}},
     "questions": [{"id": "N", "kind": "contact_normal", "contact": "floor"}, {"id": "aAx", "kind": "acceleration", "body": "A", "component": "x"}, {"id": "T", "kind": "tension", "string": "line"}]}

if __name__ == "__main__":
    b = build_models("SpringPulleyLiftoff", [HERE / "SpringPulleyLiftoff.mo"], out=HERE / ".build", stop=2.0, intervals=2000)
    r = b.run("ms", observables=["x", "N_table", "T_line"], event="lifted off")
    x, N, T = r.data["x"], r.data["N_table"], r.data["T_line"]
    worst = 0
    # Positions L*(7/24, 5/12, 8/15) keep the spring length rational (Pythagorean triples); all lie before x*.
    for xs in (Fr(0), Fr(9, 20) * Fr(7, 24), Fr(9, 20) * Fr(5, 12), Fr(9, 20) * Fr(8, 15)):
        out = solve_planar_snapshot_document(doc(xs))
        if out["status"] != "solved":
            raise SystemExit(f"unexpected refusal at x={xs}: {out['status']}")
        a = {z["id"]: float(z["value"]) for z in out["result"]["answers"]}
        Nn = float(np.interp(float(xs), x, N)); Tn = float(np.interp(float(xs), x, T))
        e = max(abs(a["N"] - Nn), abs(a["T"] - Tn)); worst = max(worst, e)
        print(f"x={float(xs):.5f}  mech_sb N={a['N']:.9f} T={a['T']:.9f} aA={a['aAx']:.6f} | native N={Nn:.9f} T={Tn:.9f} | diff {e:.1e} (native sampled at 1 ms, linear interpolation)")
    beyond = solve_planar_snapshot_document(doc(Fr(9, 20) * Fr(4, 3)))
    print("x=0.6000 (> x*):", beyond["status"], (beyond.get("refusal") or {}).get("native_code"))
    assert worst < 2e-5 and beyond["status"] != "solved", (worst, beyond["status"])
    print("PASS mech_sb cross-check")
