"""Multi-domain regression suite and role-based energy_ledger positive/negative controls.

Run from the repo root (optional scratch dir argument):
  python experiments/multidomain/verify.py [scratch_dir]
"""
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.io import loadmat, savemat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_run import bracket, build_models, is_stable, spectral_point
from sollab_analysis import energy_ledger, export_energy_instance, open_model, operating_point, spectrum


def _tamper_mat(src: Path, dst: Path, var_name: str, *, mode: str):
    """Copy a v4 MAT file with one time-varying channel zeroed or sign-flipped."""
    raw = loadmat(src, chars_as_strings=False)
    names = ["".join(c).strip() for c in raw["name"].T]
    idx = names.index(var_name)
    tbl = int(raw["dataInfo"][0, idx])
    assert tbl == 2, f"Expected time-varying channel for {var_name}, got table {tbl}"
    m = loadmat(src, chars_as_strings=True)
    if mode == "flip":
        m["dataInfo"][1, idx] = -m["dataInfo"][1, idx]
    elif mode == "zero":
        zero_row = np.zeros((1, m["data_2"].shape[1]), dtype=m["data_2"].dtype)
        m["data_2"] = np.vstack([m["data_2"], zero_row])
        m["dataInfo"][1, idx] = m["data_2"].shape[0]
    else:
        raise ValueError(mode)
    savemat(dst, {k: m[k] for k in ("Aclass", "name", "dataInfo", "data_1", "data_2")}, format="4")


def _expect_value_error(fn, substr, label):
    try:
        fn()
    except ValueError as err:
        assert substr in str(err), f"{label}: unexpected message {err!r}"
        print(f"  [PASS] {label}: {err}")
    else:
        raise AssertionError(f"{label}: unexpectedly passed")


def _export_and_op(name, mo_path, out, op_params=None, observables=(), must_be_zero=()):
    with open_model(name, [mo_path], out / "omc") as model:
        inst = export_energy_instance(model, name, out / f"{name}.instance.json")
        op = operating_point(model, op_params or {}, observables=observables, must_be_zero=must_be_zero)
        return inst, op, spectrum(op)


def check_rod_resistor(out):
    print("\n=== 1. RodResistor (Translational <-> Electrical <-> Thermal) ===")
    inst, _, spec = _export_and_op("RodResistor", HERE / "RodResistor.mo", out, {"v0": 0.0})
    nz = [z for z in spec.values if abs(z) > 1e-8]
    assert_allclose(nz, [-(1.2 * 0.5) ** 2 / (0.5 * 2.0)], atol=1e-9)

    sim = build_models("RodResistor", [HERE / "RodResistor.mo"], out=out / "rod_r", stop=20.0, intervals=2000, tol=1e-11)
    base = sim.run("base")
    led = energy_ledger(base.mat, inst, energy_tol=1e-7, rope_power_tol=0)
    k = 1.2 * 0.5
    tau = 0.5 * 2.0 / k**2
    assert_allclose(base.read("rod.v"), 4.0 * np.exp(-base.time / tau), rtol=0, atol=1e-8)
    assert_allclose(led.thermal[-1], 4.0 * (1.0 - np.exp(-40.0 / tau)), rtol=0, atol=1e-7)
    assert float(np.max(np.abs(led.heat))) == 0.0

    sw = sim.run("sweep", params={"R": 0.8, "B": 1.5, "v0": 6.0})
    led_sw = energy_ledger(sw.mat, inst, energy_tol=1e-7, rope_power_tol=0)
    tau_sw = 0.5 * 0.8 / (1.5 * 0.5) ** 2
    assert_allclose(sw.read("rod.v"), 6.0 * np.exp(-sw.time / tau_sw), rtol=0, atol=1e-8)
    print(f"  [PASS] RodResistor: base res={np.max(np.abs(led.residual)):.2e} J, sweep res={np.max(np.abs(led_sw.residual)):.2e} J")
    return base.mat, inst


def check_rod_capacitor(out):
    print("\n=== 2. RodCapacitor & RodCapacitorNoR (R -> 0 singular limit) ===")
    inst, _, spec = _export_and_op("RodCapacitor", HERE / "RodCapacitor.mo", out, {"v0": 0.0, "vc0": 0.0})
    k, m, C = 1.2 * 0.5, 0.5, 1.0
    denom = m + k**2 * C
    assert_allclose([z.real for z in spec.values if abs(z) > 1e-8], [-denom / (0.5 * m * C)], atol=1e-9)

    for R_val, stop in ((0.5, 10.0), (0.05, 1.0), (5e-3, 0.1), (5e-4, 0.01)):
        sim = build_models("RodCapacitor", [HERE / "RodCapacitor.mo"], out=out / f"rod_c_{R_val:g}",
                           stop=stop, intervals=2000, tol=1e-11)
        res = sim.run("run", params={"R": R_val})
        led = energy_ledger(res.mat, inst, energy_tol=1e-6, rope_power_tol=0)
        v_f, tau = m * 4.0 / denom, R_val * m * C / denom
        assert_allclose(res.read("rod.v"), v_f + (4.0 - v_f) * np.exp(-res.time / tau), rtol=0, atol=1e-7)
        assert_allclose(m * res.read("rod.v") + k * C * res.read("cap.v"), m * 4.0, rtol=0, atol=1e-9)
        print(f"  [PASS] R={R_val:g}: v_end={res.read('rod.v')[-1]:.6f}, Ec={led.electrical[-1]:.6f} J, Q={led.thermal[-1]:.6f} J, res={np.max(np.abs(led.residual)):.2e} J")

    # Literal R=0 warm override fails (division by zero); resistor-free model refuses inconsistent init
    sim0 = build_models("RodCapacitor", [HERE / "RodCapacitor.mo"], out=out / "rod_c_r0", stop=1.0, intervals=100, tol=1e-11)
    fail_r0 = sim0.run("r0", params={"R": 0.0}, allow_fail=True)
    assert fail_r0.returncode != 0 and "division by zero" in fail_r0.log.lower() and "r_actual" in fail_r0.log.lower(), fail_r0.log

    sim_nor = build_models("RodCapacitorNoR", [HERE / "RodCapacitorNoR.mo"], out=out / "rod_nor", stop=1.0, intervals=100, tol=1e-11)
    bad = sim_nor.run("inconsistent", allow_fail=True)
    assert bad.returncode != 0 and "inconsistent" in bad.log.lower(), bad.log
    ok = sim_nor.run("consistent", params={"v0": 0.0, "vc0": 0.0})
    assert_allclose(ok.read("rod.v"), 0.0, atol=1e-12)
    print("  [PASS] R=0 warm override failed with division-by-zero diagnostic; RodCapacitorNoR refused inconsistent init and accepted v0=vc0=0")


def check_switched_rl(out):
    print("\n=== 3. SwitchedRL (IdealTwoWaySwitch event topology change) ===")
    inst, _, spec = _export_and_op("SwitchedRL", HERE / "SwitchedRL.mo", out, {"Vs": 0.0, "i0": 0.0})
    assert_allclose([z.real for z in spec.values if abs(z) > 1e-8], [-2.0 / 0.4], atol=1e-9)

    sim = build_models("SwitchedRL", [HERE / "SwitchedRL.mo"], out=out / "sw_rl", stop=4.0, intervals=2000, tol=1e-11)
    ideal = sim.run("ideal")
    led = energy_ledger(ideal.mat, inst, energy_tol=1e-4, rope_power_tol=0)
    t, iL, vL = ideal.time, ideal.read("ind.i"), ideal.read("ind.v")
    idx = np.flatnonzero(np.isclose(t, 0.3, atol=1e-12, rtol=0))
    assert idx.size >= 2
    I1 = (12.0 / 2.0) * (1.0 - np.exp(-0.3 / 0.2))
    assert_allclose([iL[idx[0]], iL[idx[-1]]], [I1, I1], rtol=0, atol=1e-9)
    assert_allclose([vL[idx[0]], vL[idx[-1]]], [12.0 - 2.0 * I1, -0.8 * I1], rtol=0, atol=1e-7)
    assert float(np.max(np.abs(ideal.read("calSw.T") - 300.0))) < 1e-15

    # MSL default parasitics (Ron=Goff=1e-5) dissipate real switch energy yet still close in the ledger
    dft = sim.run("default_sw", params={"swRon": 1e-5, "swGoff": 1e-5})
    led_dft = energy_ledger(dft.mat, inst, energy_tol=1e-4, rope_power_tol=0)
    q_sw = float(dft.read("calSw.T")[-1] - 300.0)
    assert q_sw > 1e-5
    print(f"  [PASS] SwitchedRL: ideal res={np.max(np.abs(led.residual)):.2e} J (Q_sw=0); default Ron/Goff Q_sw={q_sw:.3e} J, res={np.max(np.abs(led_dft.residual)):.2e} J")


def check_composite_wall(out):
    print("\n=== 4. CompositeWall (Thermal conduction chain & reservoirs) ===")
    inst, _, spec = _export_and_op("CompositeWall", HERE / "CompositeWall.mo", out, {"T0": 340.0})
    assert_allclose(spec.values.real, [-(4.0 + 1.0) / 500.0], atol=1e-10)

    sim = build_models("CompositeWall", [HERE / "CompositeWall.mo"], out=out / "wall", stop=2000.0, intervals=40000, tol=1e-12)
    fine = sim.run("fine")
    led = energy_ledger(fine.mat, inst, energy_tol=1e-3, rope_power_tol=0)
    T_ana = 340.0 - 40.0 * np.exp(-fine.time / 100.0)
    assert_allclose(fine.read("core.T"), T_ana, rtol=0, atol=1e-7)
    assert_allclose([fine.read("qHot.Q_flow")[-1], fine.read("qCold.Q_flow")[-1]], [40.0, 40.0], rtol=0, atol=1e-6)
    assert_allclose(led.thermal[-1], 20000.0 * (1.0 - np.exp(-20.0)), rtol=0, atol=1e-3)
    print(f"  [PASS] CompositeWall: T_end={fine.read('core.T')[-1]:.6f} K, Q_ss={fine.read('qHot.Q_flow')[-1]:.6f} W, ledger res={np.max(np.abs(led.residual)):.2e} J")
    return fine.mat, inst


def check_coupled_oscillator(out):
    print("\n=== 5. CoupledEMOscillator (Normal modes, beating, 4-store ledger) ===")
    m, k_s, ell, L_c, C = 1.0, 16.0, 1.0, 0.25, 0.25
    with open_model("CoupledEMOscillator", [HERE / "CoupledEMOscillator.mo"], out / "omc") as model:
        inst = export_energy_instance(model, "CoupledEMOscillator", out / "CoupledEMOscillator.instance.json")
        for B_val in (0.0, 0.25, 0.5, 1.0, 2.0):
            op = operating_point(model, {"B": B_val, "R": 0.0, "x0": 0.0, "v0": 0.0, "vc0": 0.0, "i0": 0.0})
            omegas = sorted(z.imag for z in spectrum(op).values if z.imag > 1e-8)
            oc = B_val * ell / np.sqrt(m * L_c)
            assert_allclose(omegas[1] - omegas[0], oc, rtol=0, atol=1e-8)
            assert_allclose(omegas[0] * omegas[1], 16.0, rtol=0, atol=1e-8)
        for C_val in (0.25, 1.0 / (0.25 * 36.0)):
            op = operating_point(model, {"B": 0.5, "R": 0.2, "x0": 0.0, "v0": 0.0, "vc0": 0.0, "i0": 0.0, "C": C_val})
            pos = [z for z in spectrum(op).values if z.imag > 1e-8]
            assert_allclose(-(pos[0].real + pos[1].real), 0.2 / (2 * L_c), rtol=0, atol=1e-8)

    T_beat = 2.0 * np.pi / (0.25 / np.sqrt(m * L_c))
    sim_b = build_models("CoupledEMOscillator", [HERE / "CoupledEMOscillator.mo"], out=out / "osc_b",
                         stop=2.0 * T_beat, intervals=5026, tol=1e-11)
    beat = sim_b.run("beat", params={"B": 0.25, "R": 0.0, "x0": 1.0})
    led_b = energy_ledger(beat.mat, inst, energy_tol=1e-6, rope_power_tol=0)
    assert float(np.max(led_b.electrical)) / 8.0 > 0.99

    sim_d = build_models("CoupledEMOscillator", [HERE / "CoupledEMOscillator.mo"], out=out / "osc_d",
                         stop=30.0, intervals=3000, tol=1e-11)
    damp = sim_d.run("damp", params={"B": 0.5, "R": 0.2, "x0": 1.0})
    led_d = energy_ledger(damp.mat, inst, energy_tol=1e-6, rope_power_tol=0)
    print(f"  [PASS] CoupledEMOscillator: beat res={np.max(np.abs(led_b.residual)):.2e} J, damped Q={led_d.thermal[-1]:.6f} J, res={np.max(np.abs(led_d.residual)):.2e} J")


def check_dc_motor_hoist(out):
    print("\n=== 6. DCMotorInclineHoist (4-domain hoist, bracket, 4-domain ledger) ===")
    Va, Ra, La, ke, J_rot, G_tot, g = 24.0, 1.2, 0.02, 0.4, 0.005, 50.0, 9.81
    i_stall = Va / Ra
    m_stall = (ke * i_stall * G_tot) / (g * 0.5)
    inst, _, spec = _export_and_op(
        "DCMotorInclineHoist", HERE / "DCMotorInclineHoist.mo", out,
        {"m_load": m_stall, "v0": 0.0, "i0": i_stall},
        observables=("rail.v", "rail.a", "la.i"), must_be_zero=("rail.v", "rail.a"),
    )
    J_eff = J_rot + m_stall / G_tot**2
    eigs_ana = np.sort_complex(np.roots([La * J_eff, Ra * J_eff, ke**2]))
    eigs_num = np.sort_complex([z for z in spec.values if abs(z) > 1e-8])
    assert_allclose(eigs_num, eigs_ana, rtol=0, atol=1e-8)

    # Stability classification at stall requires declaring the cyclic position (rail.s) and warming calorimeter (cal.T)
    with open_model("DCMotorInclineHoist", [HERE / "DCMotorInclineHoist.mo"], out / "omc_hoist_sp") as hmod:
        stall_p = {"m_load": m_stall, "v0": 0.0, "i0": i_stall}
        pt_decl = spectral_point(hmod, stall_p, neutral=("rail.s", "cal.T"), neutral_count=2)
        assert not pt_decl.indeterminate and is_stable()(pt_decl)
        pt_undecl = spectral_point(hmod, stall_p)
        assert pt_undecl.indeterminate
        _expect_value_error(lambda: is_stable()(pt_undecl), "Indeterminate", "neg_hoist_undeclared_neutral")

    sim = build_models("DCMotorInclineHoist", [HERE / "DCMotorInclineHoist.mo"], out=out / "hoist_ss",
                       stop=6.0, intervals=600, tol=1e-11)
    for idx, m_val in enumerate((10.0, 0.5 * m_stall, 60.0, m_stall, 90.0)):
        r = sim.run(f"load_{idx}", params={"m_load": m_val})
        i_ana = m_val * g * 0.5 / (G_tot * ke)
        v_ana = (Va - Ra * i_ana) / (ke * G_tot)
        assert_allclose([r.read("rail.v")[-1], r.read("la.i")[-1]], [v_ana, i_ana], rtol=0, atol=1e-7)

    lo, hi, width = bracket(
        lambda m_val: sim.run(f"br_{m_val:.5f}", params={"m_load": m_val}),
        m_stall - 1e-3, m_stall + 1e-3,
        expect_low=lambda r: r.read("rail.v")[-1] > 0,
        expect_high=lambda r: r.read("rail.v")[-1] < 0,
    )
    assert_allclose(width, 2e-3, rtol=0, atol=1e-12)

    sim_e = build_models("DCMotorInclineHoist", [HERE / "DCMotorInclineHoist.mo"], out=out / "hoist_e",
                         stop=3.0, intervals=15000, tol=1e-11)
    fine = sim_e.run("fine", params={"m_load": 40.0})
    led = energy_ledger(fine.mat, inst, energy_tol=5e-4, rope_power_tol=0)
    print(f"  [PASS] DCMotorInclineHoist: m_stall={m_stall:.6f} kg bracketed ({width:.1e} kg), 4-domain res={np.max(np.abs(led.residual)):.2e} J (W_elec={led.work[-1]:.2f} J)")
    return fine.mat, inst


def check_ledger_controls(out, rod_mat, rod_inst, wall_mat, wall_inst, hoist_mat, hoist_inst):
    print("\n=== 7. Role-Based Ledger Negative & Positive Controls ===")
    # Positive control: useHeatPort=false counts LossPower into led.heat with zero HeatCapacitor
    no_cal_mo = out / "RodResistorAmbient.mo"
    no_cal_mo.write_text("""model RodResistorAmbient
  Modelica.Mechanics.Translational.Components.Mass rod(m=0.5, s(start=0, fixed=true), v(start=4, fixed=true));
  Modelica.Electrical.Analog.Basic.TranslationalEMF emf(k=0.6);
  Modelica.Electrical.Analog.Basic.Resistor res(R=2.0, useHeatPort=false);
  Modelica.Electrical.Analog.Basic.Ground gnd;
equation
  connect(rod.flange_b, emf.flange); connect(emf.p, res.p); connect(emf.n, res.n); connect(emf.n, gnd.p);
end RodResistorAmbient;
""", encoding="utf8")
    with open_model("RodResistorAmbient", [no_cal_mo], out / "omc") as model:
        inst_amb = export_energy_instance(model, "RodResistorAmbient", out / "RodResistorAmbient.json")
    sim_amb = build_models("RodResistorAmbient", [no_cal_mo], out=out / "amb", stop=20.0, intervals=4000, tol=1e-11)
    res_amb = sim_amb.run("amb")
    led_amb = energy_ledger(res_amb.mat, inst_amb, energy_tol=1e-4, rope_power_tol=0)
    assert float(np.max(np.abs(led_amb.thermal))) == 0.0 and abs(led_amb.heat[-1] - 4.0) < 1e-4
    print(f"  [PASS] pos_ambient_dissipator: heat={led_amb.heat[-1]:.6f} J, thermal=0, res={np.max(np.abs(led_amb.residual)):.2e} J")

    # Neg 1a & 1b: missing secondary store (rotor kinetic energy; inductor magnetic energy)
    for tag, var in (("neg_missing_rotor_store", "rotor.w"), ("neg_missing_inductor_store", "la.i")):
        tampered = out / f"{tag}.mat"
        _tamper_mat(hoist_mat, tampered, var, mode="zero")
        _expect_value_error(lambda p=tampered: energy_ledger(p, hoist_inst, energy_tol=5e-4, rope_power_tol=0),
                            "Energy closure exceeds tolerance", tag)

    # Neg 2a & 2b: source sign flipped (electrical ConstantVoltage; thermal FixedTemperature)
    for tag, src_mat, src_inst, var, tol in (
        ("neg_elec_source_sign_flipped", hoist_mat, hoist_inst, "vs.i", 5e-4),
        ("neg_therm_source_sign_flipped", wall_mat, wall_inst, "hot.port.Q_flow", 1e-3),
    ):
        tampered = out / f"{tag}.mat"
        _tamper_mat(src_mat, tampered, var, mode="flip")
        _expect_value_error(lambda p=tampered, i=src_inst, t=tol: energy_ledger(p, i, energy_tol=t, rope_power_tol=0),
                            "Energy closure exceeds tolerance", tag)

    # Neg 3a: double-counted heat port (res marked useHeatPort=false while HeatCapacitor cal still present -> +4 J error)
    inst_data = json.loads(rod_inst.read_text(encoding="utf8"))
    def _flip_use_heat_port(node):
        n = 0
        for sub in node.get("elements", []):
            if sub.get("$kind") == "extends":
                n += _flip_use_heat_port(sub["baseClass"])
            elif sub.get("name") == "useHeatPort":
                sub["value"]["binding"] = False
                n += 1
        return n
    flipped = sum(_flip_use_heat_port(el["type"]) for el in inst_data["elements"] if el.get("name") == "res")
    assert flipped == 1, f"Expected to flip 1 useHeatPort binding, flipped {flipped}"
    dbl_inst = out / "RodResistor_double_heat.json"
    dbl_inst.write_text(json.dumps(inst_data), encoding="utf8")
    _expect_value_error(lambda: energy_ledger(rod_mat, dbl_inst, energy_tol=1e-4, rope_power_tol=0),
                        "Energy closure exceeds tolerance", "neg_double_counted_heat_port")

    # Neg 3b: unconnected heatPort on useHeatPort=true dissipator
    inst_unconn = json.loads(rod_inst.read_text(encoding="utf8"))
    inst_unconn["connections"] = [c for c in inst_unconn["connections"]
                                  if not any(p["name"] == "heatPort" for side in ("lhs", "rhs") for p in c[side]["parts"])]
    unconn_inst = out / "RodResistor_unconnected_hp.json"
    unconn_inst.write_text(json.dumps(inst_unconn), encoding="utf8")
    _expect_value_error(lambda: energy_ledger(rod_mat, unconn_inst, energy_tol=1e-4, rope_power_tol=0),
                        "Unconnected heatPort on res", "neg_unconnected_heat_port")

    # Neg 4: unlisted electrical class (Modelica.Electrical.Analog.Basic.Conductor)
    unlisted_mo = out / "UnlistedConductor.mo"
    unlisted_mo.write_text("""model UnlistedConductor
  Modelica.Electrical.Analog.Sources.ConstantVoltage vs(V=5.0);
  Modelica.Electrical.Analog.Basic.Conductor cond(G=0.5);
  Modelica.Electrical.Analog.Basic.Ground gnd;
equation
  connect(vs.p, cond.p); connect(cond.n, vs.n); connect(vs.n, gnd.p);
end UnlistedConductor;
""", encoding="utf8")
    with open_model("UnlistedConductor", [unlisted_mo], out / "omc") as model:
        inst_u = export_energy_instance(model, "UnlistedConductor", out / "UnlistedConductor.json")
        mat_u = out / "UnlistedConductor.mat"
        model.simulate(resultfile=mat_u)
    _expect_value_error(lambda: energy_ledger(mat_u, inst_u, energy_tol=1e-4, rope_power_tol=0),
                        "Unsupported component cond", "neg_unlisted_electrical_class")


if __name__ == "__main__":
    scratch = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="multidomain-"))
    scratch.mkdir(parents=True, exist_ok=True)
    rod_mat, rod_inst = check_rod_resistor(scratch)
    check_rod_capacitor(scratch)
    check_switched_rl(scratch)
    wall_mat, wall_inst = check_composite_wall(scratch)
    check_coupled_oscillator(scratch)
    hoist_mat, hoist_inst = check_dc_motor_hoist(scratch)
    check_ledger_controls(scratch, rod_mat, rod_inst, wall_mat, wall_inst, hoist_mat, hoist_inst)
    print("\nALL MULTI-DOMAIN FIXTURES AND LEDGER CONTROLS PASSED!")
