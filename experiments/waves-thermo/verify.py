"""Waves & Thermodynamics regression suite:
  1. Sollab.Thermo.IdealGasCylinder (4 boundary-driven processes, monatomic/diatomic gamma,
     first law, ambient-work U + p_amb*V ledger role + negative control omitting p_amb*V);
  2. Sollab.Thermo.PhaseChangeBody (single melting plateau + f_liq saturation, coupled two-bath
     wall verified against sim_heat/docs/JEE_PHASE_WALL.md oracle + enthalpy ledger H);
  3. Array-aware energy_ledger (positive Mass/Spring & Resistor/HeatCapacitor arrays, negative
     unlisted-class array & missing-element store);
  4. Lumped 1-D continuum (FixedFixed, FixedFree half-mass, MatchedTermination Z0 = sqrt(T*mu),
     O(1/N^2) convergence, and TwoSegmentString cross-checked against external sim_waves SymPy engine).

Run from the repo root (optional scratch dir argument):
  python experiments/waves-thermo/verify.py [scratch_dir]
"""
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.io import loadmat, savemat

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models
from sollab_analysis import energy_ledger, export_energy_instance, mode_shape, open_model, operating_point, spectrum

R_GAS = 8.314462618
# Optional external oracle: a local clone of physicsvigilante/sim_waves beside this repository,
# or SOLLAB_SIM_WAVES_ENGINE pointing at its engine/ folder. Without it, the closed form is used.
SIM_WAVES_DEFAULT = REPO.parent / "sim_waves" / "engine"


def _zero_param_in_mat(src: Path, dst: Path, var_name: str):
    """Zero a parameter (table 1) or time-varying (table 2) channel in a copied v4 MAT file."""
    raw = loadmat(src, chars_as_strings=False)
    names = ["".join(c).strip() for c in raw["name"].T]
    idx = names.index(var_name)
    tbl = int(raw["dataInfo"][0, idx])
    m = loadmat(src, chars_as_strings=True)
    key = f"data_{tbl}"
    zero_row = np.zeros((1, m[key].shape[1]), dtype=m[key].dtype)
    m[key] = np.vstack([m[key], zero_row])
    m["dataInfo"][1, idx] = m[key].shape[0]
    savemat(dst, {k: m[k] for k in ("Aclass", "name", "dataInfo", "data_1", "data_2")}, format="4")


def _export_instance(model_name, files, out, tag=None):
    with open_model(model_name, files, out / "omc") as m:
        return export_energy_instance(m, model_name, out / f"{tag or model_name}.instance.json")


def check_gas_processes(out):
    print("\n=== 1. Sollab.Thermo.IdealGasCylinder (4 processes, gamma = 5/3 & 7/5, U + p_amb*V ledger) ===")
    mo = HERE / "GasProcesses.mo"

    # (a) Isochoric (monatomic & diatomic): dU = n*C_v*dT = Q_in*t, p/T = p0/T0
    inst_v = _export_instance("GasProcesses.Isochoric", [mo], out, "Isochoric")
    sim_v = build_models([("GasProcesses.Isochoric", "Isochoric")], [mo], out=out / "gas_v", stop=2.0, intervals=400, tol=1e-11)
    for label, gamma in (("monatomic", 5.0 / 3.0), ("diatomic", 7.0 / 5.0)):
        r = sim_v.run(f"iso_v_{label}", params={"gamma": gamma})
        cv = R_GAS / (gamma - 1.0)
        T_ana = 300.0 + 500.0 * r.time / cv
        assert_allclose(r.read("gas.T"), T_ana, rtol=0, atol=1e-8)
        assert_allclose(r.read("gas.p") / r.read("gas.T"), r.read("gas.p")[0] / 300.0, rtol=0, atol=1e-9)
        led = energy_ledger(r.mat, inst_v, energy_tol=1e-5, rope_power_tol=0)
        print(f"  [PASS] Isochoric ({label}, gamma={gamma:.4f}): dT={r.read('gas.T')[-1]-300:.3f} K, res={np.max(np.abs(led.residual)):.2e} J")

    # (b) Isobaric (monatomic & diatomic): dT = Q_in*t/(n*C_p), V/T = V0/T0, ledger U + p_amb*V + negative control
    inst_p = _export_instance("GasProcesses.Isobaric", [mo], out, "Isobaric")
    sim_p = build_models([("GasProcesses.Isobaric", "Isobaric")], [mo], out=out / "gas_p", stop=2.0, intervals=2000, tol=1e-11)
    audit_p = ("GasProcesses.Isobaric Equation: load.f = -F_load;",)
    isobaric_mat = None
    for label, gamma in (("monatomic", 5.0 / 3.0), ("diatomic", 7.0 / 5.0)):
        r = sim_p.run(f"iso_p_{label}", params={"gamma": gamma})
        cp = R_GAS * gamma / (gamma - 1.0)
        T_ana = 300.0 + 200.0 * r.time / cp
        assert_allclose(r.read("gas.T"), T_ana, rtol=0, atol=1e-7)
        assert_allclose(r.read("gas.V") / r.read("gas.T"), r.read("gas.V")[0] / 300.0, rtol=0, atol=1e-9)
        led = energy_ledger(r.mat, inst_p, energy_tol=1e-3, rope_power_tol=0, audited_equations=audit_p)
        dV = float(r.read("gas.V")[-1] - r.read("gas.V")[0])
        if label == "monatomic":
            isobaric_mat = (r.mat, 101325.0 * dV)
        print(f"  [PASS] Isobaric ({label}): dT={r.read('gas.T')[-1]-300:.3f} K, p_amb*dV={101325.0*dV:.3f} J, res={np.max(np.abs(led.residual)):.2e} J")

    # Negative control: omit p_amb*V term (zero gas.p_amb in MAT copy) -> fails by exact p_amb*dV (~107.1 J)
    mat_nopamb = out / "Isobaric_no_pamb.mat"
    _zero_param_in_mat(isobaric_mat[0], mat_nopamb, "gas.p_amb")
    try:
        energy_ledger(mat_nopamb, inst_p, energy_tol=1e-3, rope_power_tol=0, audited_equations=audit_p)
        raise AssertionError("Omitting p_amb*V unexpectedly closed!")
    except ValueError as err:
        assert "Energy closure exceeds tolerance" in str(err), str(err)
        print(f"  [PASS] neg_omit_p_amb_V: {err} (analytic p_amb*dV={isobaric_mat[1]:.3f} J)")

    # (c) Adiabatic (monatomic & diatomic): p*V^gamma = const, T*V^(gamma-1) = const, ledger closure
    inst_a = _export_instance("GasProcesses.Adiabatic", [mo], out, "Adiabatic")
    sim_a = build_models([("GasProcesses.Adiabatic", "Adiabatic")], [mo], out=out / "gas_a", stop=0.5, intervals=2000, tol=1e-11)
    audit_a = ("GasProcesses.Adiabatic Equation: drive.f = -F_drive;",)
    for label, gamma in (("monatomic", 5.0 / 3.0), ("diatomic", 7.0 / 5.0)):
        r = sim_a.run(f"adia_{label}", params={"gamma": gamma})
        p, V, T = r.read("gas.p"), r.read("gas.V"), r.read("gas.T")
        assert_allclose(p * V**gamma, p[0] * V[0]**gamma, rtol=1e-8, atol=0)
        assert_allclose(T * V**(gamma - 1.0), T[0] * V[0]**(gamma - 1.0), rtol=1e-8, atol=0)
        led = energy_ledger(r.mat, inst_a, energy_tol=5e-3, rope_power_tol=0, audited_equations=audit_a)
        print(f"  [PASS] Adiabatic ({label}): V_min/V0={np.min(V)/V[0]:.4f}, T_max={np.max(T):.2f} K, res={np.max(np.abs(led.residual)):.2e} J")

    # (d) Isothermal: p*V = n*R*T0, dU = 0, Q_in = W_gas = n*R*T0*ln(V/V0), ledger closure
    inst_t = _export_instance("GasProcesses.Isothermal", [mo], out, "Isothermal")
    sim_t = build_models([("GasProcesses.Isothermal", "Isothermal")], [mo], out=out / "gas_t", stop=0.5, intervals=10000, tol=1e-11)
    audit_t = ("GasProcesses.Isothermal Equation: drive.f = -F_drive;",)
    r = sim_t.run("iso_t")
    p, V, T = r.read("gas.p"), r.read("gas.V"), r.read("gas.T")
    assert_allclose(T, 300.0, rtol=0, atol=1e-12)
    assert_allclose(p * V, R_GAS * 300.0, rtol=1e-9, atol=0)
    led = energy_ledger(r.mat, inst_t, energy_tol=5e-3, rope_power_tol=0, audited_equations=audit_t)
    print(f"  [PASS] Isothermal: V_min/V0={np.min(V)/V[0]:.4f}, max|pV-nRT|={np.max(np.abs(p*V-R_GAS*300)):.2e}, res={np.max(np.abs(led.residual)):.2e} J")


def check_phase_change(out):
    print("\n=== 2. Sollab.Thermo.PhaseChangeBody (plateau, f_liq saturation, sim_heat oracle) ===")
    mo = HERE / "PhaseChangeWall.mo"

    # (a) Single body heated from solid (263.15 K) across plateau (273.15 K, 167 kJ) into liquid
    inst_s = _export_instance("PhaseChangeWall.SingleMelt", [mo], out, "SingleMelt")
    sim_s = build_models([("PhaseChangeWall.SingleMelt", "SingleMelt")], [mo], out=out / "pcm_single",
                         stop=200.0, intervals=4000, tol=1e-11)
    rs = sim_s.run("melt")
    assert "violating min/max" not in rs.log.lower(), f"Spurious f_liq bound log:\n{rs.log}"
    t, T, f_liq, H = rs.time, rs.read("body.T"), rs.read("body.f_liq"), rs.read("body.H")
    t_melt_start = 0.5 * 2100.0 * 10.0 / 1000.0       # 10.5 s
    t_melt_end = t_melt_start + 0.5 * 334000.0 / 1000.0  # 177.5 s
    T_end_ana = 273.15 + (200.0 - t_melt_end) * 1000.0 / (0.5 * 4200.0)
    plateau = (t > t_melt_start + 0.05) & (t < t_melt_end - 0.05)
    assert_allclose(T[plateau], 273.15, rtol=0, atol=1e-9)
    assert_allclose(T[-1], T_end_ana, rtol=0, atol=1e-7)
    assert np.all((f_liq >= 0.0) & (f_liq <= 1.0)) and f_liq[0] == 0.0 and f_liq[-1] == 1.0
    led_s = energy_ledger(rs.mat, inst_s, energy_tol=1e-4, rope_power_tol=0)
    print(f"  [PASS] SingleMelt: plateau [{t_melt_start:.1f}, {t_melt_end:.1f}] s at 273.15 K, T_end={T[-1]:.6f} K, res={np.max(np.abs(led_s.residual)):.2e} J")

    # (b) Coupled two-bath wall vs sim_heat/docs/JEE_PHASE_WALL.md analytical walkthrough
    inst_w = _export_instance("PhaseChangeWall.CoupledPhaseWall", [mo], out, "CoupledPhaseWall")
    sim_w = build_models([("PhaseChangeWall.CoupledPhaseWall", "CoupledPhaseWall")], [mo], out=out / "pcm_wall",
                         stop=1000.0, intervals=4000, tol=1e-11)

    # Regime 1 (nominal: 0.50 kg initial ice -> hot freezes first at 750 s)
    r1 = sim_w.run("nominal")
    assert "violating min/max" not in r1.log.lower(), r1.log
    led_w1 = energy_ledger(r1.mat, inst_w, energy_tol=1e-5, rope_power_tol=0)
    dT_1000 = 60.0 * np.exp(-250.0 / 550.0)
    Q_1000 = 90000.0 + 1100.0 * (60.0 - dT_1000)
    m_liq_cold_1000 = 0.10 + Q_1000 / 334000.0
    q_insert_1000 = -0.75 * 2.0 * dT_1000
    assert_allclose(r1.read("qFacing.Q_flow")[r1.time < 749.5], 120.0, rtol=0, atol=1e-7)
    assert_allclose(r1.read("hot.T")[-1], 273.15 + dT_1000, rtol=0, atol=1e-5)
    assert_allclose(r1.read("cold.T")[-1], 273.15, rtol=0, atol=1e-9)
    assert_allclose(r1.read("cold.f_liq")[-1] * 0.60, m_liq_cold_1000, rtol=0, atol=1e-5)
    assert_allclose(r1.read("qInsert.Q_flow")[-1], q_insert_1000, rtol=0, atol=1e-4)
    print(f"  [PASS] CoupledPhaseWall (nominal vs sim_heat): Q(1000s)={Q_1000/1e3:.3f} kJ, cold_liq={r1.read('cold.f_liq')[-1]*0.60:.5f} kg, qInsert={r1.read('qInsert.Q_flow')[-1]:.3f} W, res={np.max(np.abs(led_w1.residual)):.2e} J")

    # Regime 2 (perturbed: 0.20 kg initial ice -> cold ice exhausts first at 556.67 s)
    r2 = sim_w.run("perturbed_ice", params={"m_cold_solid": 0.20})
    assert "violating min/max" not in r2.log.lower(), r2.log
    led_w2 = energy_ledger(r2.mat, inst_w, energy_tol=1e-5, rope_power_tol=0)
    # sim_heat analytical walkthrough values: T_hot = 321.718 K, T_cold = 301.543 K, Q = 102.575 kJ
    assert_allclose(r2.read("hot.T")[-1], 321.718, rtol=0, atol=1e-3)
    assert_allclose(r2.read("cold.T")[-1], 301.543, rtol=0, atol=1e-3)
    Q_transfer = float(r2.read("cold.H")[-1] - r2.read("cold.H")[0])
    assert_allclose(Q_transfer, 102575.0, rtol=0, atol=10.0)
    print(f"  [PASS] CoupledPhaseWall (perturbed vs sim_heat): T_hot={r2.read('hot.T')[-1]:.3f} K, T_cold={r2.read('cold.T')[-1]:.3f} K, Q={Q_transfer/1e3:.3f} kJ, res={np.max(np.abs(led_w2.residual)):.2e} J")


def check_lumped_waves_and_arrays(out):
    print("\n=== 3. Lumped 1-D Continuum, Array-Aware Ledger, and External sim_waves Oracle ===")
    mo = HERE / "LumpedString.mo"
    L, mu, T = 1.0, 0.01, 100.0
    c_wave = np.sqrt(T / mu)

    # (a) FixedFixed & FixedFree harmonics, mode shapes, and O(1/N^2) convergence
    for bc, cls in (("FixedFixed", "LumpedString.FixedFixed"), ("FixedFree", "LumpedString.FixedFree")):
        errs_f1 = []
        for n_val in (8, 16, 32):
            short = f"{bc}_N{n_val}"
            wrap = out / f"{short}.mo"
            wrap.write_text(f"model {short}\n  extends {cls}(N = {n_val});\nend {short};\n", encoding="utf8")
            with open_model(short, [mo, wrap], out / "omc") as m:
                op = operating_point(m, {})
                spec = spectrum(op)
                omegas = np.array(sorted(z.imag for z in spec.values if z.imag > 1e-6))
                freqs = omegas / (2.0 * np.pi)
                k = np.arange(1, n_val + 1)
                if bc == "FixedFixed":
                    w_disc = (2.0 * c_wave * (n_val + 1) / L) * np.sin(k * np.pi / (2.0 * (n_val + 1)))
                    f1_cont = c_wave / (2.0 * L)
                else:
                    w_disc = (2.0 * c_wave * n_val / L) * np.sin((2 * k - 1) * np.pi / (4.0 * n_val))
                    f1_cont = c_wave / (4.0 * L)
                assert_allclose(omegas, w_disc, rtol=0, atol=1e-7)
                errs_f1.append(abs(f1_cont - freqs[0]) / f1_cont)
                if n_val == 16:
                    coords = [f"masses[{j}].s" for j in range(1, n_val + 1)]
                    pairs = sorted([(z.imag, vec) for z, vec in zip(spec.values, spec.vectors.T) if z.imag > 1e-6],
                                   key=lambda x: x[0])
                    shape = mode_shape(op, pairs[0][1], coords, coords[0]).real
                    j_arr = np.arange(1, n_val + 1)
                    ref = np.sin(np.pi * j_arr / (n_val + 1)) if bc == "FixedFixed" else np.sin(np.pi * j_arr / (2.0 * n_val))
                    assert_allclose(shape, ref / ref[0], rtol=0, atol=1e-8)
        # Verify O(1/N^2) convergence: error drops by ~4x per doubling
        ratio = errs_f1[1] / errs_f1[2]
        assert 3.5 < ratio < 4.5, f"{bc}: expected ~4x O(1/N^2) drop, got {ratio:.2f}"
        print(f"  [PASS] {bc}: discrete modes exact (<1e-7), f1 rel errs N=8,16,32 = {[round(100*e,4) for e in errs_f1]}% (ratio {ratio:.2f}x)")

    # (b) Positive array-aware energy_ledger on FixedFixed (u1_start=0.05) + negative missing-element store
    inst_ff = _export_instance("LumpedString.FixedFixed", [mo], out, "FixedFixed")
    sim_ff = build_models([("LumpedString.FixedFixed", "FixedFixed")], [mo], out=out / "ff_sim",
                          stop=0.05, intervals=500, tol=1e-11)
    r_ff = sim_ff.run("pluck", params={"u1_start": 0.05})
    led_ff = energy_ledger(r_ff.mat, inst_ff, energy_tol=1e-7, rope_power_tol=0)
    assert float(led_ff.elastic[0]) > 1.0
    print(f"  [PASS] pos_array_FixedFixed_ledger: E0={led_ff.elastic[0]:.4f} J, res={np.max(np.abs(led_ff.residual)):.2e} J (0 audited eqs)")

    mat_miss = out / "FixedFixed_miss_m1.mat"
    _zero_param_in_mat(r_ff.mat, mat_miss, "masses[1].v")
    try:
        energy_ledger(mat_miss, inst_ff, energy_tol=1e-5, rope_power_tol=0)
        raise AssertionError("Missing array element masses[1].v unexpectedly closed!")
    except ValueError as err:
        assert "Energy closure exceeds tolerance" in str(err)
        print(f"  [PASS] neg_array_missing_element_store: {err}")

    # (c) Positive array of useHeatPort=true dissipators + Negative unlisted-class array
    res_arr_mo = out / "ResArrayPos.mo"
    res_arr_mo.write_text("""model ResArrayPos
  Modelica.Electrical.Analog.Sources.ConstantVoltage vs(V=6.0);
  Modelica.Electrical.Analog.Basic.Resistor r[2](each R=2.0, each useHeatPort=true);
  Modelica.Electrical.Analog.Basic.Ground gnd;
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor cal[2](each C=1.0, each T(start=300.0, fixed=true));
equation
  connect(vs.p, r[1].p); connect(r[1].n, r[2].p); connect(r[2].n, vs.n); connect(vs.n, gnd.p);
  for i in 1:2 loop
    connect(r[i].heatPort, cal[i].port);
  end for;
end ResArrayPos;
""", encoding="utf8")
    inst_ra = _export_instance("ResArrayPos", [res_arr_mo], out, "ResArrayPos")
    sim_ra = build_models("ResArrayPos", [res_arr_mo], out=out / "ra_sim", stop=1.0, intervals=200, tol=1e-11)
    r_ra = sim_ra.run("run")
    led_ra = energy_ledger(r_ra.mat, inst_ra, energy_tol=1e-6, rope_power_tol=0)
    assert_allclose(led_ra.thermal[-1], 9.0, rtol=0, atol=1e-6)
    print(f"  [PASS] pos_array_dissipator_heatPort: Q_th={led_ra.thermal[-1]:.6f} J (exact 9.0 J), res={np.max(np.abs(led_ra.residual)):.2e} J")

    # Partial-range for-loop negative control (connect only r[1].heatPort, leaving r[2].heatPort unconnected)
    ra_partial = json.loads(inst_ra.read_bytes())
    ra_partial["connectEquations"] = [eq.replace("for i in 1:2 loop", "for i in 1:1 loop") for eq in ra_partial["connectEquations"]]
    inst_ra_partial = out / "ResArrayPartial.instance.json"
    inst_ra_partial.write_text(json.dumps(ra_partial), encoding="utf8")
    try:
        energy_ledger(r_ra.mat, inst_ra_partial, energy_tol=1e-6, rope_power_tol=0)
        raise AssertionError("Partial-range heatPort loop unexpectedly accepted!")
    except ValueError as err:
        assert "Unconnected heatPort on r[2]" in str(err), str(err)
        print(f"  [PASS] neg_partial_range_loop_connect: {err}")

    # Unresolved loop-bound negative control (must refuse rather than assuming full array)
    ra_unres = json.loads(inst_ra.read_bytes())
    ra_unres["connectEquations"] = [eq.replace("for i in 1:2 loop", "for i in 1:unknownBound loop") for eq in ra_unres["connectEquations"]]
    inst_ra_unres = out / "ResArrayUnresolved.instance.json"
    inst_ra_unres.write_text(json.dumps(ra_unres), encoding="utf8")
    try:
        energy_ledger(r_ra.mat, inst_ra_unres, energy_tol=1e-6, rope_power_tol=0)
        raise AssertionError("Unresolved loop bound unexpectedly accepted!")
    except ValueError as err:
        assert "Unresolved connection loop range" in str(err), str(err)
        print(f"  [PASS] neg_unresolved_loop_range: {err}")

    bad_arr_mo = out / "UnlistedArray.mo"
    bad_arr_mo.write_text("""model UnlistedArray
  Modelica.Electrical.Analog.Sources.ConstantVoltage vs(V=6.0);
  Modelica.Electrical.Analog.Basic.Conductor c[2](each G=0.5);
  Modelica.Electrical.Analog.Basic.Ground gnd;
equation
  connect(vs.p, c[1].p); connect(c[1].n, c[2].p); connect(c[2].n, vs.n); connect(vs.n, gnd.p);
end UnlistedArray;
""", encoding="utf8")
    inst_ba = _export_instance("UnlistedArray", [bad_arr_mo], out, "UnlistedArray")
    sim_ba = build_models("UnlistedArray", [bad_arr_mo], out=out / "ba_sim", stop=0.5, intervals=50, tol=1e-9)
    r_ba = sim_ba.run("run")
    try:
        energy_ledger(r_ba.mat, inst_ba, energy_tol=1e-4, rope_power_tol=0)
        raise AssertionError("Unlisted component array unexpectedly accepted!")
    except ValueError as err:
        assert "Unsupported component c[1]" in str(err)
        print(f"  [PASS] neg_unlisted_component_array: {err}")

    # (d) Matched damper Z0 = sqrt(T*mu) = 1.0 N*s/m absorbs pulse (>99% absorbed vs fixed end) + array ledger
    inst_mt = _export_instance("LumpedString.MatchedTermination", [mo], out, "MatchedTermination")
    sim_mt = build_models([("LumpedString.MatchedTermination", "MatchedTermination")], [mo], out=out / "mt_sim",
                          stop=0.025, intervals=2500, tol=1e-11)
    audit_mt = ("LumpedString.MatchedTermination Equation: drive.f = if time < t_pulse then F_amp*sin(Modelica.Constants.pi*time/t_pulse)^2 else 0.0;",)
    r_mt = sim_mt.run("matched", params={"d_end": np.sqrt(T * mu)})
    # Represented-length, total-mass, static-compliance, and transit-time controls (catches dx=L/N shortening bug)
    N_mt = 32
    dx_mt = float(r_mt.read("dx")[0])
    total_mass = sum(float(r_mt.read(f"masses[{i}].m")[0]) for i in range(1, N_mt + 1))
    total_compliance = sum(1.0 / float(r_mt.read(f"springs[{i}].c")[0]) for i in range(1, N_mt))
    assert_allclose((N_mt - 1) * dx_mt, L, rtol=0, atol=1e-12)
    assert_allclose(total_mass, mu * L, rtol=0, atol=1e-12)
    assert_allclose(total_compliance, L / T, rtol=0, atol=1e-12)
    t_in_peak = float(r_mt.time[int(np.argmax(r_mt.read("masses[1].v")))])
    t_out_peak = float(r_mt.time[int(np.argmax(r_mt.read(f"masses[{N_mt}].v")))])
    t_transit = t_out_peak - t_in_peak
    assert 0.995 * (L / c_wave) <= t_transit <= 1.05 * (L / c_wave), f"Unexpected pulse transit {t_transit} s (L/c={L/c_wave} s)"
    led_mt = energy_ledger(r_mt.mat, inst_mt, energy_tol=1e-6, rope_power_tol=0, audited_equations=audit_mt)
    absorbed_frac = float(led_mt.thermal[-1] / led_mt.work[-1])
    assert absorbed_frac > 0.99, f"Expected >99% pulse absorption at matched Z0, got {100*absorbed_frac:.2f}%"
    r_open = sim_mt.run("mismatched_open", params={"d_end": 0.0})
    led_open = energy_ledger(r_open.mat, inst_mt, energy_tol=1e-6, rope_power_tol=0, audited_equations=audit_mt)
    assert float(led_open.thermal[-1]) < 1e-12
    print(f"  [PASS] MatchedTermination (Z0=1.0): L_rep={(N_mt-1)*dx_mt:.4f} m, M={total_mass:.4f} kg, "
          f"C_stat={total_compliance:.4f} m/N, t_transit={t_transit:.5f} s (L/c={L/c_wave:.5f} s), "
          f"absorbed={100*absorbed_frac:.3f}%, res={np.max(np.abs(led_mt.residual)):.2e} J")

    # (e) TwoSegmentString cross-checked against external sim_waves SymPy engine (from clone, not vendored)
    # Junction-node modes: each segment alone is fixed-fixed, f = n*c/(2L) with c = sqrt(T/mu).
    f_node_closed = 1 * np.sqrt(100.0 / 0.01) / (2 * 0.5)  # also 2 * sqrt(100 / 0.04) / (2 * 0.5); 100 Hz
    sim_waves_path = Path(os.environ.get("SOLLAB_SIM_WAVES_ENGINE", str(SIM_WAVES_DEFAULT)))
    if not sim_waves_path.is_dir():
        print(f"  [SKIP] external sim_waves oracle not found at {sim_waves_path}; using closed form "
              f"{f_node_closed:.1f} Hz (set SOLLAB_SIM_WAVES_ENGINE to enable)")
        f_node1_sw = f_node_closed
    else:
        f_node1_sw = _sim_waves_node_frequency(sim_waves_path)
        assert f_node1_sw == f_node_closed

    # Exact closed-form lowest moving-junction continuum mode: cot(theta) + 2*cot(2*theta) = 0 => tan(theta) = sqrt(2)
    f1_moving_cont = (100.0 / np.pi) * np.arctan(np.sqrt(2.0))  # 30.408672 Hz
    errs_node = []
    for n_seg in (16, 32):
        short = f"TwoSeg_N{n_seg}"
        wrap = out / f"{short}.mo"
        wrap.write_text(f"model {short}\n  extends LumpedString.TwoSegmentString(N1 = {n_seg}, N2 = {2 * n_seg});\nend {short};\n", encoding="utf8")
        with open_model(short, [mo, wrap], out / "omc") as m:
            op = operating_point(m, {})
            spec = spectrum(op)
            pairs = sorted([(z.imag / (2 * np.pi), vec) for z, vec in zip(spec.values, spec.vectors.T) if z.imag > 1e-6],
                           key=lambda x: x[0])
            # Lowest mode moves the junction (~30.41 Hz); the 100 Hz mode has a node at the junction.
            f_mode1 = pairs[0][0]
            f_mode_node, vec_node = min(pairs, key=lambda p: abs(p[0] - f_node1_sw))
            j_idx = op.states.index("junction.s")
            disp_idx = [i for i, name in enumerate(op.states) if name.endswith(".s")]
            j_rel = abs(vec_node[j_idx]) / float(np.max(np.abs(vec_node[disp_idx])))
            assert j_rel < 1e-10, f"Expected node at junction for 100 Hz mode, got rel={j_rel}"
            assert abs(f_mode1 - f1_moving_cont) / f1_moving_cont < 2e-3
            errs_node.append(abs(f_mode_node - f_node1_sw) / f_node1_sw)
            print(f"  [PASS] TwoSegmentString (N1={n_seg}, N2={2*n_seg}): f1={f_mode1:.4f} Hz (cont {f1_moving_cont:.4f}), "
                  f"f_node={f_mode_node:.4f} Hz (oracle {f_node1_sw:.1f} Hz, err={100*errs_node[-1]:.4f}%, |u_J|/max={j_rel:.1e})")
    assert 3.8 < errs_node[0] / errs_node[1] < 4.2, f"Expected 4x O(1/N^2) convergence on junction-node mode"


def _sim_waves_node_frequency(sim_waves_path):
    """Evaluate the junction-node frequencies with the external sim_waves SymPy engine (not vendored)."""
    sys.path.insert(0, str(sim_waves_path))
    from simwaves.run import evaluate as sw_evaluate
    from simwaves.scene import Scene as SwScene

    sw_scene = SwScene({
        "id": "two_segment_oracle",
        "media": {
            "s1": {"type": "string", "mu": "0.01 kg/m", "tension": "100 N"},
            "s2": {"type": "string", "mu": "0.04 kg/m", "tension": "100 N"},
        },
        "resonators": {
            "r1": {"type": "string", "on": "s1", "length": "0.5 m", "ends": ["fixed", "fixed"]},
            "r2": {"type": "string", "on": "s2", "length": "0.5 m", "ends": ["fixed", "fixed"]},
        },
        "observe": {
            "f_node1_s1": "frequency(r1, harmonic=1) [Hz]",
            "f_node1_s2": "frequency(r2, harmonic=2) [Hz]",
            "f_node2_s1": "frequency(r1, harmonic=2) [Hz]",
            "f_node2_s2": "frequency(r2, harmonic=4) [Hz]",
        },
    })
    _, sw_obs = sw_evaluate(sw_scene)
    f_node1_sw = float(sw_obs["f_node1_s1"])
    assert f_node1_sw == float(sw_obs["f_node1_s2"]) == 100.0
    assert float(sw_obs["f_node2_s1"]) == float(sw_obs["f_node2_s2"]) == 200.0
    return f_node1_sw


if __name__ == "__main__":
    scratch = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="waves-thermo-"))
    scratch.mkdir(parents=True, exist_ok=True)
    check_gas_processes(scratch)
    check_phase_change(scratch)
    check_lumped_waves_and_arrays(scratch)
    print("\nALL WAVES & THERMODYNAMICS FIXTURES, ARRAY CONTROLS AND ORACLE CHECKS PASSED")
