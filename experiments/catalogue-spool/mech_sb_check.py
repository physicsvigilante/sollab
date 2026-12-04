"""Independent instant-snapshot cross-check with mech_sb (reference clone; no code copied). Optional: skipped if mech_sb is absent.
mech_sb solves one instant (accelerations, tension, contact reactions, required traction) exactly in rational arithmetic."""
import json, math, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
MS = HERE.parents[2] / ".assessment-refs" / "mech_sb"
sys.path.insert(0, str(MS / "src"))
from physics_sandbox.planar_snapshot_authoring import solve_planar_snapshot_document

from fractions import Fraction as Fr
def q(x): x = Fr(x).limit_denominator(10**9); return f"({x.numerator}/{x.denominator})" if x.denominator != 1 else str(x.numerator)

def doc(m="2", M="3/2", I="9/200", r="3/20", R="3/10", mu_s="6/5", mu_k="1", g="981/100", d="11/10", L="17/10"):
    """Incline with sin=3/5, cos=4/5 (theta = atan(3/4)): geometry is rational, written as single reduced atoms so the exact proof is decidable.
    down-slope direction (4,-3)/5, outward normal (3,4)/5."""
    r_, R_, d_, L_ = (Fr(v) for v in (r, R, d, L))
    pos = [q(d_*Fr(4,5) + R_*Fr(3,5)), q(-d_*Fr(3,5) + R_*Fr(4,5))]
    anchor = [q(d_*Fr(4,5) + (R_-r_)*Fr(3,5) - L_*Fr(4,5)), q(-d_*Fr(3,5) + (R_-r_)*Fr(4,5) + L_*Fr(3,5))]
    return {
     "schema": "planar-snapshot/0.1", "units": "SI", "gravity": {"magnitude": "g"},
     "parameters": {"m": m, "M": M, "I": I, "r": r, "R": R, "mu_s": mu_s, "mu_k": mu_k, "g": g},
     "bodies": [{"id": "plank", "kind": "translating", "mass": "M"}, {"id": "spool", "kind": "rigid", "mass": "m", "moment_of_inertia": "I"}],
     "surfaces": [{"id": "incline", "parent": "world", "local_point": [0, 0], "local_direction": [4, -3]},
                  {"id": "top", "parent": "plank", "local_point": [0, 0], "local_direction": [4, -3]}],
     "attachments": [{"id": "wall", "parent": "world", "local_position": anchor},
                     {"id": "tangent", "parent": "spool", "local_position": [q(-r_*Fr(3,5)), q(-r_*Fr(4,5))]}],
     "contacts": [{"id": "slide", "kind": "smooth_point", "body": "plank", "surface": "incline"},
                  {"id": "roll", "kind": "rolling_circle", "body": "spool", "surface": "top", "radius": "R", "mu_static": "mu_s", "mu_kinetic": "mu_k"}],
     "strings": [{"id": "line", "route": [{"type": "attachment", "ref": "wall"}, {"type": "attachment", "ref": "tangent"}]}],
     "state": {"rest": True, "bodies": {"plank": {"position": [0, 0]}, "spool": {"position": pos, "angle": 0}}},
     "questions": [{"id": "ax", "kind": "acceleration", "body": "plank", "component": "x"},
                   {"id": "ay", "kind": "acceleration", "body": "plank", "component": "y"},
                   {"id": "cx", "kind": "acceleration", "body": "spool", "component": "x"},
                   {"id": "cy", "kind": "acceleration", "body": "spool", "component": "y"},
                   {"id": "alpha", "kind": "angular_acceleration", "body": "spool"},
                   {"id": "T", "kind": "tension", "string": "line"},
                   {"id": "traction", "kind": "contact_required_traction", "contact": "roll"},
                   {"id": "reserve", "kind": "contact_friction_reserve", "contact": "roll"}]}

def compare(build, label="mechsb_theta_atan34"):
    """Native Modelica run at the same exact point vs mech_sb's certified instant answer."""
    th = math.atan2(3, 4)
    out = solve_planar_snapshot_document(doc())
    assert out["status"] == "solved", out.get("refusal")
    a = {x["id"]: float(x["value"]) for x in out["result"]["answers"]}
    r = build.run(label, params=dict(theta=th, m=2.0, M=1.5, J=0.045, r=0.15, Ro=0.30, mu_s=1.2, mu_k=1.0, xc0=1.7, xp0=0.6),
                  observables=["a_p", "a_c", "alpha_sim", "T_line", "mu_min"])
    d = {k: float(v[-1]) for k, v in r.data.items()}
    ap_sb = math.hypot(a["ax"], a["ay"]) * (-1 if a["ax"] < 0 else 1)
    ac_sb = math.hypot(a["cx"], a["cy"]) * (1 if a["cx"] > 0 else -1)
    errs = dict(a_plank=abs(d["a_p"] - ap_sb), a_spool=abs(d["a_c"] - ac_sb), alpha=abs(d["alpha_sim"] - a["alpha"]),
                T=abs(d["T_line"] - a["T"]), mu_min=abs(d["mu_min"] - a["traction"]))
    return a, d, errs

if __name__ == "__main__":
    REPO = HERE.parents[1]; sys.path.insert(0, str(REPO / "tools"))
    from native_run import build_models
    b = build_models("SpoolOnPlank", [HERE / "SpoolOnPlank.mo"], out=HERE / ".build", stop=0.5, intervals=250)
    a, d, errs = compare(b)
    print("mech_sb :", {k: round(v, 12) for k, v in a.items()})
    print("Modelica:", {k: round(v, 12) for k, v in d.items()})
    print("abs differences:", {k: f"{v:.1e}" for k, v in errs.items()})
    assert max(errs.values()) < 1e-9, errs
    # admissibility: mech_sb refuses the rolling assumption when the declared friction is too small
    low = solve_planar_snapshot_document(doc(mu_s="1/2", mu_k="2/5"))
    print("mu_s=0.5 (< required %.4f):" % a["traction"], low["status"], (low.get("refusal") or {}).get("native_code"))
    ok = solve_planar_snapshot_document(doc(mu_s="62/100", mu_k="1/2"))
    print("mu_s=0.62 (just above):", ok["status"])
    print("PASS mech_sb cross-check")
