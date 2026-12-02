"""Positive and negative energy_ledger verification for OpenMass1D, ConicOrbitView, and MultiBody PointGravity.

Run from the worktree with a scratch directory argument:
  python experiments/m3-native-analysis/ledger_openmass_orbit.py <scratch_dir>
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.io import loadmat, savemat

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))

from sollab_analysis import _audit_items, energy_ledger, export_energy_instance, open_model

from trajectory_checks import read_trajectory, require_coverage

# Reviewed component inputs, connections, event diagnostics and guards.
EXPECTED_AUDITS = json.loads((HERE / "expected_audits.json").read_bytes())

out = Path(sys.argv[1]).resolve()
out.mkdir(parents=True, exist_ok=True)


def flip_channel_sign(src_mat: Path, dst_mat: Path, var_name: str):
    """Negate a single channel in a v4 MAT file by flipping its dataInfo row sign."""
    raw = loadmat(src_mat, chars_as_strings=False)
    names = ["".join(chars).strip() for chars in raw["name"].T]
    idx = names.index(var_name)
    m = loadmat(src_mat, chars_as_strings=True)
    m["dataInfo"][1, idx] = -m["dataInfo"][1, idx]
    savemat(dst_mat, {k: v for k, v in m.items() if not k.startswith("__")}, format="4")


def run_and_audit(model_name, files, *, stop_time, step_size, audited_equations, tol=1e-10, energy_tol=1e-5):
    with open_model(model_name, files, out / "builds") as m:
        inst = export_energy_instance(m, model_name, out / f"{model_name}.json")
        mat = out / f"{model_name}.mat"
        m.setSimulationOptions(stopTime=stop_time, stepSize=step_size, tolerance=tol)
        m.simulate(resultfile=mat)
        time, _ = read_trajectory(mat)
        require_coverage(time, stop_time, step_size, model_name)
        led = energy_ledger(mat, inst, energy_tol=energy_tol, rope_power_tol=1e-8,
                            audited_equations=audited_equations)
        return mat, inst, audited_equations, led


print("=== 1. Positive Closure: AccretingCartSpringDamper1D (animate=true & animate=false) ===")
for anim in (True, False):
    nm = f"AccreteLedger_{'on' if anim else 'off'}"
    p = out / f"{nm}.mo"
    p.write_text(
        f"model {nm}\n  extends Sollab.Examples.AccretingCartSpringDamper1D(animate={'true' if anim else 'false'});\nend {nm};\n",
        encoding="utf8",
    )
    _, _, req, led = run_and_audit(
        nm, [p], stop_time=1.5, step_size=0.001, tol=1e-11, energy_tol=1e-4,
        audited_equations=EXPECTED_AUDITS["AccretingCartSpringDamper1D"],
    )
    print(f"  [PASS] {nm}: max|res|={np.max(np.abs(led.residual)):.3e} J, conv={led.convected[-1]:.4f} J, int={led.internal_flux[-1]:.4f} J, heat={led.heat[-1]:.4f} J, elastic={led.elastic[-1]:.4f} J, n_audit={len(req)}")
    assert not any("track" in s or "cartBody" in s or "springVis" in s for s in req), f"Visualizer leaked into audit: {req}"

print("\n=== 2. Positive Closure: VerticalRocketBurn1D (burn + coast across when event) ===")
p_rk = out / "RocketLedger.mo"
p_rk.write_text(
    "model RocketLedger\n  extends Sollab.Examples.VerticalRocketBurn1D(m0=50.0, m_dry=20.0, m_dot_burn=3.0, v_rel=200.0, animate=true);\nend RocketLedger;\n",
    encoding="utf8",
)
mat_rk, _, req_rk, led_rk = run_and_audit(
    "RocketLedger", [p_rk], stop_time=25.0, step_size=0.005, tol=1e-11, energy_tol=5e-2,
    audited_equations=EXPECTED_AUDITS["RocketLedger"],
)
time_rk, rocket = read_trajectory(mat_rk)
assert rocket("burnedOut")[-1] == 1.0, "RocketLedger: missing burnout latch"
t_burnout = (50.0 - 20.0) / 3.0
np.testing.assert_allclose(rocket("t_burnout")[-1], t_burnout, rtol=0, atol=1e-6,
                           err_msg="RocketLedger: incorrect burnout time")
np.testing.assert_allclose(time_rk[np.flatnonzero(rocket("burnedOut") == 1.0)[0]], t_burnout,
                           rtol=0, atol=1e-6, err_msg="RocketLedger: burnout latch at wrong time")
np.testing.assert_allclose(rocket("vehicle.q")[time_rk > t_burnout + 0.005], 0.0, rtol=0, atol=1e-12,
                           err_msg="RocketLedger: mass flow persisted after burnout")
print(f"  [PASS] RocketLedger: max|res|={np.max(np.abs(led_rk.residual)):.3e} J (scale E_int={led_rk.internal_flux[-1]:.1f} J, rel={np.max(np.abs(led_rk.residual))/abs(led_rk.internal_flux[-1]):.2e}), n_audit={len(req_rk)}")
assert not any("launchPad" in s or "rocketBody" in s or "exhaustPlume" in s for s in req_rk)

print("\n=== 3. Positive Closure: OpenMass1D + Spring + Damper + Force (ejection & accretion) ===")
for tag, q_val in (("OpenMassAllFlanges_eject", -0.5), ("OpenMassAllFlanges_accrete", 0.5)):
    p_af = out / f"{tag}.mo"
    p_af.write_text(f"""model {tag}
  import Trans = Modelica.Mechanics.Translational;
  Sollab.Mechanics.OpenMass1D body(m0=4.0, m_min=0.5, g_axis=-2.0, s0=0.25, v0=1.5);
  Trans.Components.Fixed wall(s0=0.0);
  Trans.Components.Spring spring(c=6.0, s_rel0=0.0);
  Trans.Components.Damper damper(d=0.8);
  Trans.Sources.Force push;
equation
  connect(wall.flange, spring.flange_a);
  connect(spring.flange_b, body.flange_a);
  connect(wall.flange, damper.flange_a);
  connect(damper.flange_b, body.flange_a);
  connect(push.flange, body.flange_b);
  push.f = 5.0 + 3.0 * sin(2.0 * time);
  body.q = {q_val};
  body.v_stream = {'body.v - 10.0' if q_val < 0 else '0.0'};
end {tag};
""", encoding="utf8")
    mat_af, inst_af, req_af, led_af = run_and_audit(
        tag, [p_af], stop_time=3.0, step_size=0.001, tol=1e-11, energy_tol=1e-4,
        audited_equations=EXPECTED_AUDITS[tag],
    )
    print(f"  [PASS] {tag}: max|res|={np.max(np.abs(led_af.residual)):.3e} J, work={led_af.work[-1]:.4f} J, conv={led_af.convected[-1]:.4f} J, int={led_af.internal_flux[-1]:.4f} J")
    if tag == "OpenMassAllFlanges_eject":
        mat_for_tamper, inst_for_tamper, req_for_tamper = mat_af, inst_af, req_af

print("\n=== 4. Positive Closure: MultiBody PointGravity + ConicOrbitView (ZERO audit items) ===")
for label, v0_y in (("ellipse", 3.2), ("parabola", 4.0), ("hyperbola", 5.0)):
    nm = f"MBOrbitCoast_{label}"
    p_mb = out / f"{nm}.mo"
    p_mb.write_text(f"""model {nm}
  import MB = Modelica.Mechanics.MultiBody;
  inner MB.World world(gravityType=MB.Types.GravityTypes.PointGravity, mu=20.0, enableAnimation=true, animateWorld=false, animateGravity=false);
  MB.Parts.PointMass sat(m=1.5, stateSelect=StateSelect.always, animation=true, r_0(start={{2.5,0.0,0.0}}, each fixed=true), v_0(start={{0.0,{v0_y},0.0}}, each fixed=true));
  Sollab.Visualizers.ConicOrbitView ov(mu=20.0, nSeg=64, center={{0.0,0.0}}, r_xy={{sat.r_0[1],sat.r_0[2]}}, v_xy={{sat.v_0[1],sat.v_0[2]}});
end {nm};
""", encoding="utf8")
    _, _, _, led_mb = run_and_audit(nm, [p_mb], stop_time=4.0, step_size=0.005, tol=1e-11, energy_tol=1e-6, audited_equations=())
    print(f"  [PASS] {nm}: max|res|={np.max(np.abs(led_mb.residual)):.3e} J, audited=()")

print("\n=== 5. Negative Controls (OpenMass1D + MultiBody PointGravity) ===")

# 5a. Mis-signed stream: flip sign of body.E_int
tampered_eint = out / "tampered_missigned_eint.mat"
flip_channel_sign(mat_for_tamper, tampered_eint, "body.E_int")
try:
    energy_ledger(tampered_eint, inst_for_tamper, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_for_tamper)
    raise AssertionError("Mis-signed E_int was accepted!")
except ValueError as err:
    assert "internal/mixing energy flux mismatch" in str(err), str(err)
    print(f"  [PASS] neg_missigned_E_int: {err}")

# 5b. Mis-signed stream: flip sign of body.q
tampered_q = out / "tampered_missigned_q.mat"
flip_channel_sign(mat_for_tamper, tampered_q, "body.q")
try:
    energy_ledger(tampered_q, inst_for_tamper, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_for_tamper)
    raise AssertionError("Mis-signed q was accepted!")
except ValueError as err:
    assert "flux mismatch" in str(err) or "Energy closure exceeds tolerance" in str(err), str(err)
    print(f"  [PASS] neg_missigned_q: {err}")

# 5c. Mis-signed stream: flip sign of body.v_stream
tampered_vs = out / "tampered_missigned_vstream.mat"
flip_channel_sign(mat_for_tamper, tampered_vs, "body.v_stream")
try:
    energy_ledger(tampered_vs, inst_for_tamper, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_for_tamper)
    raise AssertionError("Mis-signed v_stream was accepted!")
except ValueError as err:
    assert "flux mismatch" in str(err) or "Energy closure exceeds tolerance" in str(err), str(err)
    print(f"  [PASS] neg_missigned_v_stream: {err}")

# 5d. Unaccounted external impulse via reinit on OpenMass1D (refused by audit AND fails closure)
p_uw = out / "UnaccountedImpulseWork.mo"
p_uw.write_text("""model UnaccountedImpulseWork
  Sollab.Mechanics.OpenMass1D body(m0=5.0, m_min=1.0, g_axis=0.0, s0=0.0, v0=2.0);
  discrete Boolean kicked(start=false, fixed=true);
protected
  Real p_new;
equation
  body.q = -0.2;
  body.v_stream = body.v - 10.0;
  p_new = body.p + 15.0;
  when time >= 0.5 and not pre(kicked) then
    kicked = true;
    reinit(body.p, p_new);
  end when;
end UnaccountedImpulseWork;
""", encoding="utf8")
with open_model("UnaccountedImpulseWork", [p_uw], out / "builds") as m:
    inst_uw = export_energy_instance(m, "UnaccountedImpulseWork", out / "UnaccountedImpulseWork.json")
    mat_uw = out / "UnaccountedImpulseWork.mat"
    m.setSimulationOptions(stopTime=2.0, stepSize=0.002, tolerance=1e-10)
    m.simulate(resultfile=mat_uw)
    require_coverage(read_trajectory(mat_uw)[0], 2.0, 0.002, p_uw.stem)
    # Bypass the audit in this negative control to exercise the closure rejection.
    req_uw = tuple(_audit_items(json.loads(inst_uw.read_text(encoding="utf8"))))
    try:
        energy_ledger(mat_uw, inst_uw, energy_tol=1e-4, rope_power_tol=1e-8)
        raise AssertionError("Unaudited external impulse accepted!")
    except ValueError as err:
        assert "Equation audit mismatch" in str(err)
        print("  [PASS] neg_unaccounted_impulse_unaudited: refused by audit")
    try:
        energy_ledger(mat_uw, inst_uw, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_uw)
        raise AssertionError("Audited unaccounted impulse closed!")
    except ValueError as err:
        assert "Energy closure exceeds tolerance" in str(err)
        print(f"  [PASS] neg_unaccounted_impulse_closure: {err}")

# 5e. Unlisted ConstantForce component attached to OpenMass1D
p_cf = out / "UnlistedConstantForce.mo"
p_cf.write_text("""model UnlistedConstantForce
  Sollab.Mechanics.OpenMass1D body(m0=5.0, m_min=1.0, g_axis=0.0, s0=0.0, v0=2.0);
  Modelica.Mechanics.Translational.Sources.ConstantForce push(f_constant=5.0);
equation
  connect(push.flange, body.flange_a);
  body.q = -0.2;
  body.v_stream = body.v - 10.0;
end UnlistedConstantForce;
""", encoding="utf8")
with open_model("UnlistedConstantForce", [p_cf], out / "builds") as m:
    inst_cf = export_energy_instance(m, "UnlistedConstantForce", out / "UnlistedConstantForce.json")
    mat_cf = out / "UnlistedConstantForce.mat"
    m.setSimulationOptions(stopTime=2.0, stepSize=0.002, tolerance=1e-10)
    m.simulate(resultfile=mat_cf)
    require_coverage(read_trajectory(mat_cf)[0], 2.0, 0.002, p_cf.stem)
    # Bypass the audit in this negative control to exercise the unsupported source rejection.
    req_cf = tuple(_audit_items(json.loads(inst_cf.read_text(encoding="utf8"))))
    try:
        energy_ledger(mat_cf, inst_cf, energy_tol=1e-4, rope_power_tol=1e-8, audited_equations=req_cf)
        raise AssertionError("Unlisted ConstantForce accepted!")
    except ValueError as err:
        assert "Unsupported component push" in str(err)
        print(f"  [PASS] neg_unlisted_ConstantForce: {err}")

# 5f. MultiBody PointGravity impulsive burn (reinit) fails closure even when audited
p_kb = out / "KeplerBurnLedgerNeg.mo"
p_kb.write_text("model KeplerBurnLedgerNeg\n  extends Sollab.Examples.KeplerianBurnOrbit(animate=true);\nend KeplerBurnLedgerNeg;\n", encoding="utf8")
with open_model("KeplerBurnLedgerNeg", [p_kb], out / "builds") as m:
    inst_kb = export_energy_instance(m, "KeplerBurnLedgerNeg", out / "KeplerBurnLedgerNeg.json")
    mat_kb = out / "KeplerBurnLedgerNeg.mat"
    m.setSimulationOptions(stopTime=3.0, stepSize=0.005, tolerance=1e-10)
    m.simulate(resultfile=mat_kb)
    require_coverage(read_trajectory(mat_kb)[0], 3.0, 0.005, p_kb.stem)
    # Bypass the audit in this negative control to exercise the closure rejection.
    req_kb = tuple(_audit_items(json.loads(inst_kb.read_text(encoding="utf8"))))
    try:
        energy_ledger(mat_kb, inst_kb, energy_tol=1e-5, rope_power_tol=1e-8)
        raise AssertionError("Unaudited KeplerBurnLedgerNeg accepted!")
    except ValueError as err:
        assert "Equation audit mismatch" in str(err)
        print("  [PASS] neg_mb_burn_unaudited: refused by audit")
    try:
        energy_ledger(mat_kb, inst_kb, energy_tol=1e-5, rope_power_tol=1e-8, audited_equations=req_kb)
        raise AssertionError("Audited impulsive burn closed!")
    except ValueError as err:
        assert "Energy closure exceeds tolerance" in str(err)
        print(f"  [PASS] neg_mb_burn_closure: {err}")

print("\nALL OPENMASS & POINTGRAVITY LEDGER POSITIVE & NEGATIVE CONTROLS PASSED!")
