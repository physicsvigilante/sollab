"""Fast/Standard verification suite for Orbits and OpenMass native investigations."""
from __future__ import annotations

import math
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.io import loadmat

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))

from OMPython import ModelicaSystemOMC, OMCSessionLocal
from native_toolchain import OM, PM, PROFILE, environment, require_effective_overrides, require_overrides_applied
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "m3-native-analysis"))
from trajectory_checks import require_logged_coverage
from sollab_analysis import energy_ledger, export_energy_instance

EXP_DIR = Path(__file__).resolve().parent
ORBITS_MO = EXP_DIR / "Orbits.mo"
OPENMASS_MO = EXP_DIR / "OpenMass.mo"


def load_mat_vars(mat_path: Path, names: list[str]) -> dict[str, np.ndarray]:
    mat = loadmat(mat_path, chars_as_strings=False)
    all_names = ["".join(chars).strip() for chars in mat["name"].T]
    index = dict(zip(all_names, mat["dataInfo"][:2].T, strict=True))
    time = mat["data_2"][0].astype(float)
    out = {"time": time}
    for name in names:
        if name not in index:
            raise KeyError(f"Missing variable {name!r} in {mat_path}")
        table, row = index[name]
        vals = mat[f"data_{table}"][abs(row) - 1].astype(float) * np.sign(row)
        out[name] = np.full_like(time, vals[0]) if table == 1 else vals
    return out


def setup_env() -> dict[str, str | None]:
    prior = {k: os.environ.get(k) for k in ("APPDATA", "PATH", "OPENMODELICALIBRARY")}
    env = environment()
    os.environ.update({k: env[k] for k in prior})
    os.environ["OPENMODELICALIBRARY"] = str(PROFILE / ".openmodelica/libraries")
    return prior


def restore_env(prior: dict[str, str | None]) -> None:
    for k, v in prior.items():
        if v is None:
            os.environ.pop(k, None)
        else:
            os.environ[k] = v


def open_session() -> OMCSessionLocal:
    session = OMCSessionLocal(omhome=str(OM))
    for expr in [
        'loadModel(Modelica, {"4.1.0"})',
        f'loadFile("{PM.resolve().as_posix()}")',
        f'loadFile("{(REPO / "Sollab/package.mo").resolve().as_posix()}")',
        f'loadFile("{ORBITS_MO.resolve().as_posix()}")',
        f'loadFile("{OPENMASS_MO.resolve().as_posix()}")',
    ]:
        if not session.sendExpression(expr):
            raise RuntimeError(f"{expr} failed: {session.sendExpression('getErrorString()')}")
    return session


def sim_model(
    session: OMCSessionLocal,
    class_name: str,
    workdir: Path,
    *,
    stop_time: float,
    step_size: float,
    tolerance: float = 1e-10,
    overrides: dict[str, float | int | str] | None = None,
    cflags: str = "",
    event: str | None = None,
) -> tuple[Path, str]:
    workdir.mkdir(parents=True, exist_ok=True)
    session.sendExpression(f'cd("{workdir.resolve().as_posix()}")')
    if cflags:
        session.sendExpression(f'setCommandLineOptions("{cflags}")')
    else:
        session.sendExpression('setCommandLineOptions("")')
    simflags = ""
    if overrides:
        ov = ",".join(f"{k}={v}" for k, v in overrides.items())
        simflags = f'-override={ov}'
    n_intervals = max(10, int(round(stop_time / step_size)))
    expr = (
        f'simulate({class_name}, startTime=0, stopTime={stop_time}, '
        f'numberOfIntervals={n_intervals}, tolerance={tolerance}, '
        f'method="dassl", outputFormat="mat", simflags="{simflags}")'
    )
    res = session.sendExpression(expr)
    err = session.sendExpression("getErrorString()")
    mat_file = workdir / f"{class_name}_res.mat"
    msgs = res.get("messages", "") if isinstance(res, dict) else str(res)
    log = f"{msgs}\n{err}"
    require_overrides_applied(log)
    if (not mat_file.exists()) or ("The simulation finished successfully." not in msgs):
        raise RuntimeError(f"Simulation of {class_name} failed.\nres={res}\nerr={err}")
    require_effective_overrides(mat_file, overrides)
    require_logged_coverage(load_mat_vars(mat_file, [])["time"], stop_time, stop_time/n_intervals,
                            class_name, log, event=event)
    return mat_file, log


def radial_fall_time(mu: float, r_start: float, r_end: float, v_end_inward: float) -> tuple[float, float]:
    """Exact radial infall initial speed v_start (<0) and flight time from r_start to r_end."""
    # Specific energy E = 0.5*v^2 - mu/r is constant along radial fall
    eps = 0.5 * v_end_inward**2 - mu / r_end
    v_start_sq = 2.0 * (eps + mu / r_start)
    assert v_start_sq > 0.0, "Infeasible r_start for given v_end_inward"
    v_start = -math.sqrt(v_start_sq)
    # Integrate dt = dr / sqrt(2*(eps + mu/r)) via high-order Gauss-Legendre quadrature
    from scipy.integrate import quad

    t_flight, _ = quad(lambda r: 1.0 / math.sqrt(2.0 * (eps + mu / r)), r_end, r_start, epsabs=1e-13, epsrel=1e-13)
    return v_start, t_flight


def verify_all() -> None:
    prior = setup_env()
    scratch = Path(tempfile.mkdtemp(prefix="orbits-massflow-verify-"))
    print(f"Working scratch: {scratch}")
    try:
        session = open_session()
        try:
            # 1. checkModel on all classes
            print("\n=== 1. checkModel ===")
            classes = [
                "Orbits.TangentialBurnMultiBody",
                "Orbits.TangentialBurnPlanar",
                "Orbits.InelasticCaptureMultiBody",
                "Orbits.InelasticCapturePhase1",
                "Orbits.InelasticCapturePhase2",
                "OpenMass.VerticalBurn1D",
                "OpenMass.VerticalBurnWithDrag1D",
                "OpenMass.SweptAccretion1D",
            ]
            for cls in classes:
                out = session.sendExpression(f"checkModel({cls})")
                err = session.sendExpression("getErrorString()")
                if "completed successfully" not in str(out):
                    raise RuntimeError(f"checkModel({cls}) failed:\n{out}\n{err}")
                print(f"  OK  {cls}")
                if err.strip():
                    print(f"      note: {err.strip().splitlines()[0]}")

            # 2. Orbits: Tangential Burn Route A (MultiBody) vs Route B (PlanarMechanics)
            print("\n=== 2. Tangential Burn: MultiBody (Route A) vs PlanarMechanics (Route B) ===")
            mu, r0, kappa = 16.0, 2.0, 1.25
            v_c = math.sqrt(mu / r0)
            T0 = 2.0 * math.pi * math.sqrt(r0**3 / mu)
            t_burn = 0.5 * T0
            eps_pre = -mu / (2.0 * r0)
            h_pre = r0 * v_c
            v_p = kappa * v_c
            eps_post = 0.5 * v_p**2 - mu / r0
            h_post = r0 * v_p
            a_post = -mu / (2.0 * eps_post)
            e_post = kappa**2 - 1.0
            r_p_exp = r0
            r_a_exp = 2.0 * a_post - r_p_exp
            v_a_exp = h_post / r_a_exp
            T_post = 2.0 * math.pi * math.sqrt(a_post**3 / mu)

            stop_t = t_burn + 3.2 * T_post
            mat_a, _ = sim_model(
                session, "Orbits.TangentialBurnMultiBody", scratch / "tb_mb",
                stop_time=stop_t, step_size=0.02, tolerance=1e-10,
            )
            da = load_mat_vars(mat_a, [
                "r", "speed", "eps", "h_z", "ecc", "sat.r_0[1]", "sat.r_0[2]", "sat.r_0[3]",
                "burned", "n_apo", "n_peri", "r_apo_last", "r_peri_last", "v_apo_last",
                "T_apo_meas", "T_peri_meas", "impacted",
            ])
            t = da["time"]
            pre = t < t_burn - 1e-4
            post = t > t_burn + 1e-4
            err_r_pre = np.max(np.abs(da["r"][pre] - r0))
            err_eps_pre = np.max(np.abs(da["eps"][pre] - eps_pre))
            err_h_pre = np.max(np.abs(da["h_z"][pre] - h_pre))
            err_eps_post = np.max(np.abs(da["eps"][post] - eps_post))
            err_h_post = np.max(np.abs(da["h_z"][post] - h_post))
            err_ecc_post = np.max(np.abs(da["ecc"][post] - e_post))
            err_z = np.max(np.abs(da["sat.r_0[3]"]))
            r_a_num = float(da["r_apo_last"][-1])
            r_p_num = float(da["r_peri_last"][-1])
            v_a_num = float(da["v_apo_last"][-1])
            T_apo_num = float(da["T_apo_meas"][-1])
            T_peri_num = float(da["T_peri_meas"][-1])
            n_apo = int(round(da["n_apo"][-1]))
            n_peri = int(round(da["n_peri"][-1]))

            # Track apsis values across successive apoapses to check secular drift
            apo_mask = np.diff(da["n_apo"], prepend=0) > 0.5
            apo_radii = da["r_apo_last"][apo_mask]
            apo_drift = float(np.max(np.abs(apo_radii - r_a_exp)))

            print(f"  Analytic: a+={a_post:.6f} m, r_p={r_p_exp:.6f} m, r_a={r_a_exp:.6f} m, e+={e_post:.6f}, T+={T_post:.6f} s")
            print(f"  MultiBody: n_apo={n_apo}, n_peri={n_peri}, r_a={r_a_num:.8f} (err={abs(r_a_num-r_a_exp):.2e}), "
                  f"r_p={r_p_num:.8f} (err={abs(r_p_num-r_p_exp):.2e}), v_a={v_a_num:.8f} (err={abs(v_a_num-v_a_exp):.2e})")
            print(f"  Periods: T_apo={T_apo_num:.8f} (err={abs(T_apo_num-T_post):.2e}), T_peri={T_peri_num:.8f} (err={abs(T_peri_num-T_post):.2e})")
            print(f"  Invariants: pre|r-r0|={err_r_pre:.2e}, pre|eps|={err_eps_pre:.2e}, post|eps|={err_eps_post:.2e}, "
                  f"post|h|={err_h_post:.2e}, post|ecc|={err_ecc_post:.2e}, max|z|={err_z:.2e}, max_apo_drift={apo_drift:.2e}")
            assert n_apo >= 3 and n_peri >= 3
            assert err_r_pre < 1e-7 and err_eps_pre < 1e-7 and err_h_pre < 1e-7
            assert err_eps_post < 1e-6 and err_h_post < 1e-6 and err_ecc_post < 1e-6
            assert abs(r_a_num - r_a_exp) < 1e-6 and abs(r_p_num - r_p_exp) < 1e-6
            assert abs(T_apo_num - T_post) < 1e-5 and err_z < 1e-12

            # Route B: PlanarMechanics + WorldForce
            mat_b, _ = sim_model(
                session, "Orbits.TangentialBurnPlanar", scratch / "tb_pm",
                stop_time=stop_t, step_size=0.02, tolerance=1e-10,
            )
            db = load_mat_vars(mat_b, [
                "r", "speed", "eps", "h_z", "ecc", "sat.r[1]", "sat.r[2]",
                "r_apo_last", "r_peri_last", "T_apo_meas",
            ])
            # Interpolate Route B onto Route A non-event interior points (away from t_burn)
            # Better: compare on common regular sample grid
            t_grid = np.linspace(0.1, stop_t - 0.1, 2000)
            t_grid = t_grid[np.abs(t_grid - t_burn) > 0.05]
            # Deduplicate timestamps for interp
            ua = np.r_[True, np.diff(da["time"]) > 1e-12]
            ub = np.r_[True, np.diff(db["time"]) > 1e-12]
            xa = np.interp(t_grid, da["time"][ua], da["sat.r_0[1]"][ua])
            ya = np.interp(t_grid, da["time"][ua], da["sat.r_0[2]"][ua])
            xb = np.interp(t_grid, db["time"][ub], db["sat.r[1]"][ub])
            yb = np.interp(t_grid, db["time"][ub], db["sat.r[2]"][ub])
            ab_pos_diff = float(np.max(np.hypot(xa - xb, ya - yb)))
            print(f"  Route A vs Route B: max |r_A - r_B| = {ab_pos_diff:.2e} m, "
                  f"r_a_B={db['r_apo_last'][-1]:.8f}, T_apo_B={db['T_apo_meas'][-1]:.8f}")
            assert ab_pos_diff < 1e-5

            # Retrograde burn + surface impact guard check
            mat_imp, _ = sim_model(
                session, "Orbits.TangentialBurnMultiBody", scratch / "tb_impact",
                stop_time=15.0, step_size=0.02, tolerance=1e-10,
                overrides={"speedFactor": 0.55},
                event="Orbiter intersected central body surface",
            )
            dimp = load_mat_vars(mat_imp, ["r", "impacted", "t_impact"])
            print(f"  Surface-impact guard (kappa=0.55): impacted={bool(dimp['impacted'][-1])}, "
                  f"t_impact={dimp['t_impact'][-1]:.6f} s, r_end={dimp['r'][-1]:.6f} m")
            assert dimp["impacted"][-1] > 0.5 and abs(dimp["r"][-1] - 1.0) < 1e-4

            # 3. Orbits: Inelastic Capture (Single-run when/reinit vs Two-Phase Chaining)
            print("\n=== 3. Inelastic Orbital Capture: when/reinit vs Two-Phase Chaining ===")
            mu2, R2, r02, m1, m2, v_in = 25.0, 0.5, 4.0, 2.0, 1.0, 3.0
            v_c2 = math.sqrt(mu2 / r02)
            M_f = m1 + m2
            v_th_post = (m1 * v_c2) / M_f
            v_r_post = -(m2 * v_in) / M_f
            v_post_sq = v_th_post**2 + v_r_post**2
            eps2_exp = 0.5 * v_post_sq - mu2 / r02
            h2_exp = r02 * v_th_post
            a2_exp = -mu2 / (2.0 * eps2_exp)
            p2_exp = h2_exp**2 / mu2
            e2_exp = math.sqrt(1.0 - p2_exp / a2_exp)
            rp2_exp = a2_exp * (1.0 - e2_exp)
            ra2_exp = a2_exp * (1.0 + e2_exp)
            T2_exp = 2.0 * math.pi * math.sqrt(a2_exp**3 / mu2)
            dK_exp = 0.5 * (m1 * m2 / M_f) * (v_c2**2 + v_in**2)

            mat_cap, _ = sim_model(
                session, "Orbits.InelasticCaptureMultiBody", scratch / "cap_mb",
                stop_time=22.0, step_size=0.01, tolerance=1e-10,
            )
            dc = load_mat_vars(mat_cap, [
                "r", "eps", "h_z", "ecc", "m_active", "E_dissipated",
                "n_peri", "n_apo", "r_peri_last", "r_apo_last", "T_peri_meas", "impacted",
            ])
            post_c = dc["time"] > 2.0 + 1e-4
            print(f"  Analytic: eps+={eps2_exp:.6f} J/kg, h+={h2_exp:.6f} m2/s, a+={a2_exp:.6f} m, "
                  f"e+={e2_exp:.6f}, r_p={rp2_exp:.6f} m, r_a={ra2_exp:.6f} m, T+={T2_exp:.6f} s, dK_loss={dK_exp:.6f} J")
            print(f"  Single-run: r_p={dc['r_peri_last'][-1]:.8f} (err={abs(dc['r_peri_last'][-1]-rp2_exp):.2e}), "
                  f"r_a={dc['r_apo_last'][-1]:.8f} (err={abs(dc['r_apo_last'][-1]-ra2_exp):.2e}), "
                  f"T_peri={dc['T_peri_meas'][-1]:.8f} (err={abs(dc['T_peri_meas'][-1]-T2_exp):.2e}), "
                  f"dK_loss={dc['E_dissipated'][-1]:.8f} (err={abs(dc['E_dissipated'][-1]-dK_exp):.2e})")
            assert abs(dc["r_peri_last"][-1] - rp2_exp) < 1e-6
            assert abs(dc["r_apo_last"][-1] - ra2_exp) < 1e-6
            assert abs(dc["T_peri_meas"][-1] - T2_exp) < 1e-5
            assert abs(dc["E_dissipated"][-1] - dK_exp) < 1e-7
            assert np.max(np.abs(dc["eps"][post_c] - eps2_exp)) < 1e-6
            assert np.max(np.abs(dc["h_z"][post_c] - h2_exp)) < 1e-6

            # Two-phase chaining: compute exact r2_init=6.0 -> v2_init, t_flight, theta1_init
            v2_start, t_flight = radial_fall_time(mu2, 6.0, r02, v_in)
            omega_c = v_c2 / r02
            theta1_init = -omega_c * t_flight
            mat_p1, _ = sim_model(
                session, "Orbits.InelasticCapturePhase1", scratch / "cap_p1",
                stop_time=5.0, step_size=0.005, tolerance=1e-11,
                event="Phase 1 reached encounter radius r0.",
                overrides={
                    "r2_init[1]": 6.0, "r2_init[2]": 0.0,
                    "v2_init[1]": v2_start, "v2_init[2]": 0.0,
                    "theta1_init": theta1_init,
                },
            )
            dp1 = load_mat_vars(mat_p1, [
                "sat1.r_0[1]", "sat1.r_0[2]", "imp2.r_0[1]", "imp2.r_0[2]",
                "separation", "v_merged_x", "v_merged_y", "E_total",
            ])
            sep_end = float(dp1["separation"][-1])
            r_hand = [float(dp1["sat1.r_0[1]"][-1]), float(dp1["sat1.r_0[2]"][-1])]
            v_hand = [float(dp1["v_merged_x"][-1]), float(dp1["v_merged_y"][-1])]
            E_p1_end = float(dp1["E_total"][-1])

            mat_p2, _ = sim_model(
                session, "Orbits.InelasticCapturePhase2", scratch / "cap_p2",
                stop_time=20.0, step_size=0.01, tolerance=1e-10,
                overrides={
                    "r_init[1]": r_hand[0], "r_init[2]": r_hand[1],
                    "v_init[1]": v_hand[0], "v_init[2]": v_hand[1],
                },
            )
            dp2 = load_mat_vars(mat_p2, ["r_peri_last", "r_apo_last", "T_peri_meas", "E_total", "eps", "h_z"])
            dE_chain = E_p1_end - float(dp2["E_total"][0])
            print(f"  Two-phase: t_flight={dp1['time'][-1]:.6f} s (analytic {t_flight:.6f} s), "
                  f"sep_at_hit={sep_end:.2e} m")
            print(f"  Phase 2: r_p={dp2['r_peri_last'][-1]:.8f} (err={abs(dp2['r_peri_last'][-1]-rp2_exp):.2e}), "
                  f"r_a={dp2['r_apo_last'][-1]:.8f}, T={dp2['T_peri_meas'][-1]:.8f}, dE_chain={dE_chain:.8f} J")
            assert sep_end < 1e-6
            assert abs(dp2["r_peri_last"][-1] - rp2_exp) < 1e-5
            assert abs(dE_chain - dK_exp) < 1e-5

            # Surface truncation guard when R_central > r_p
            mat_trunc, _ = sim_model(
                session, "Orbits.InelasticCapturePhase2", scratch / "cap_trunc",
                stop_time=10.0, step_size=0.01, tolerance=1e-10,
                overrides={"R_central": 1.2},
                event="Merged body intersected central body surface",
            )
            dtr = load_mat_vars(mat_trunc, ["r", "impacted", "t_impact", "n_peri"])
            print(f"  Capture surface truncation (R_central=1.2 > r_p): impacted={bool(dtr['impacted'][-1])}, "
                  f"t_impact={dtr['t_impact'][-1]:.6f} s, n_peri={int(round(dtr['n_peri'][-1]))}")
            assert dtr["impacted"][-1] > 0.5 and int(round(dtr["n_peri"][-1])) == 0

            # 4. OpenMass: VerticalBurn1D, VerticalBurnWithDrag1D, SweptAccretion1D
            print("\n=== 4. Open-System Mass Flow: VerticalBurn1D, Drag Composability, SweptAccretion1D ===")
            m0_r, m_dry, mdot, v_rel, g = 600.0, 200.0, 8.0, 1600.0, 9.81
            t_b_exp = (m0_r - m_dry) / mdot
            v_b_exp = v_rel * math.log(m0_r / m_dry) - g * t_b_exp
            y_b_exp = -0.5 * g * t_b_exp**2 + v_rel * (t_b_exp - (m_dry / mdot) * math.log(m0_r / m_dry))
            t_ap_exp = t_b_exp + v_b_exp / g
            y_ap_exp = y_b_exp + v_b_exp**2 / (2.0 * g)

            mat_r, _ = sim_model(
                session, "OpenMass.VerticalBurn1D", scratch / "rocket",
                stop_time=190.0, step_size=0.05, tolerance=1e-10,
            )
            dr = load_mat_vars(mat_r, [
                "vehicle.m", "vehicle.s", "vehicle.v", "vehicle.momentumResidual",
                "vehicle.energyResidual", "vehicle.E_int", "vehicle.E_conv", "vehicle.E_sys",
                "burnedOut", "t_burnout", "v_burnout", "y_burnout", "m_burnout",
                "apogeeReached", "t_apogee", "y_apogee",
            ])
            mom_res_r = float(np.max(np.abs(dr["vehicle.momentumResidual"])))
            ene_res_r = float(np.max(np.abs(dr["vehicle.energyResidual"])))
            e_prop_exp = 0.5 * (m0_r - m_dry) * v_rel**2
            e_prop_num = float(dr["vehicle.E_int"][-1])
            print(f"  VerticalBurn1D: t_b={dr['t_burnout'][-1]:.6f} (exp {t_b_exp:.6f}), "
                  f"m_b={dr['m_burnout'][-1]:.6f} (exp {m_dry:.6f})")
            print(f"    v_b={dr['v_burnout'][-1]:.6f} (exp {v_b_exp:.6f}, err={abs(dr['v_burnout'][-1]-v_b_exp):.2e}), "
                  f"y_b={dr['y_burnout'][-1]:.4f} (exp {y_b_exp:.4f}, err={abs(dr['y_burnout'][-1]-y_b_exp):.2e})")
            print(f"    t_ap={dr['t_apogee'][-1]:.6f} (exp {t_ap_exp:.6f}, err={abs(dr['t_apogee'][-1]-t_ap_exp):.2e}), "
                  f"y_ap={dr['y_apogee'][-1]:.4f} (exp {y_ap_exp:.4f}, err={abs(dr['y_apogee'][-1]-y_ap_exp):.2e})")
            rel_ene_r = ene_res_r / e_prop_exp
            print(f"    E_prop={e_prop_num:.4e} (exp {e_prop_exp:.4e}, rel_err={abs(e_prop_num-e_prop_exp)/e_prop_exp:.2e}), "
                  f"max|momRes|={mom_res_r:.2e}, max|eneRes|={ene_res_r:.2e} J (rel={rel_ene_r:.2e})")
            assert abs(dr["m_burnout"][-1] - m_dry) < 1e-6
            assert abs(dr["v_burnout"][-1] - v_b_exp) < 1e-4
            assert abs(dr["y_burnout"][-1] - y_b_exp) < 1e-3
            assert abs(dr["y_apogee"][-1] - y_ap_exp) < 1e-2
            assert mom_res_r < 1e-5 and rel_ene_r < 1e-8

            # Drag composability check
            mat_rd, _ = sim_model(
                session, "OpenMass.VerticalBurnWithDrag1D", scratch / "rocket_drag",
                stop_time=80.0, step_size=0.05, tolerance=1e-10,
            )
            drd = load_mat_vars(mat_rd, [
                "vehicle.energyResidual", "vehicle.momentumResidual", "dragWorkResidual", "Q_drag", "vehicle.E_int",
            ])
            rel_ene_rd = float(np.max(np.abs(drd["vehicle.energyResidual"]))) / float(drd["vehicle.E_int"][-1])
            rel_drag_rd = float(np.max(np.abs(drd["dragWorkResidual"]))) / float(drd["Q_drag"][-1])
            print(f"  VerticalBurnWithDrag1D: Q_drag={drd['Q_drag'][-1]:.4e} J, "
                  f"max|W_flange+Q_drag|={np.max(np.abs(drd['dragWorkResidual'])):.2e} J (rel={rel_drag_rd:.2e}), "
                  f"max|eneRes|={np.max(np.abs(drd['vehicle.energyResidual'])):.2e} J (rel={rel_ene_rd:.2e})")
            assert rel_drag_rd < 1e-7
            assert rel_ene_rd < 1e-8

            # Sub-TWR liftoff refusal check
            try:
                sim_model(
                    session, "OpenMass.VerticalBurn1D", scratch / "rocket_subtwr",
                    stop_time=10.0, step_size=0.05, tolerance=1e-10,
                    overrides={"m_dot_burn": 2.0},
                )
            except RuntimeError as exc:
                assert "Thrust T_nom is below initial weight m0*g (no free liftoff)." in str(exc), str(exc)
                assert "The initialization finished successfully" not in str(exc), str(exc)
                print("  Sub-TWR liftoff refusal (m_dot_burn=2.0, TWR=0.54): REFUSED cleanly at init")
            else:
                raise AssertionError("Sub-TWR run unexpectedly succeeded")

            # SweptAccretion1D (stationary medium)
            m0_a, A_a, rho_a, v0_a = 2.0, 0.05, 0.4, 20.0
            lam = rho_a * A_a
            mat_ac, _ = sim_model(
                session, "OpenMass.SweptAccretion1D", scratch / "accretion",
                stop_time=30.0, step_size=0.02, tolerance=1e-10,
            )
            dac = load_mat_vars(mat_ac, [
                "collector.s", "collector.m", "collector.v", "collector.p",
                "collector.K", "Q_dissipated", "collector.momentumResidual", "collector.energyResidual",
            ])
            ta = dac["time"]
            x_exp = (-m0_a + np.sqrt(m0_a**2 + 2.0 * lam * m0_a * v0_a * ta)) / lam
            m_exp = m0_a + lam * x_exp
            v_exp = (m0_a * v0_a) / m_exp
            Q_exp = 0.5 * m0_a * v0_a**2 * (1.0 - m0_a / m_exp)
            err_x = float(np.max(np.abs(dac["collector.s"] - x_exp)))
            err_m = float(np.max(np.abs(dac["collector.m"] - m_exp)))
            err_v = float(np.max(np.abs(dac["collector.v"] - v_exp)))
            err_p = float(np.max(np.abs(dac["collector.p"] - m0_a * v0_a)))
            err_Q = float(np.max(np.abs(dac["Q_dissipated"] - Q_exp)))
            err_e = float(np.max(np.abs(dac["collector.energyResidual"])))
            print(f"  SweptAccretion1D (v_med=0): max|x-x_ex|={err_x:.2e} m, max|m-m_ex|={err_m:.2e} kg, "
                  f"max|v-v_ex|={err_v:.2e} m/s, max|p-p0|={err_p:.2e}, max|Q-Q_ex|={err_Q:.2e} J, max|eneRes|={err_e:.2e} J")
            assert err_x < 1e-6 and err_m < 1e-8 and err_v < 1e-7 and err_p < 1e-8 and err_Q < 1e-5 and err_e < 1e-5

            # SweptAccretion1D (moving medium v_medium = 5.0 m/s -> relative u = v - v_med obeys m*u = m0*u0)
            v_med = 5.0
            u0 = v0_a - v_med
            mat_acm, _ = sim_model(
                session, "OpenMass.SweptAccretion1D", scratch / "accretion_mov",
                stop_time=20.0, step_size=0.02, tolerance=1e-10,
                overrides={"v_medium": v_med},
            )
            dacm = load_mat_vars(mat_acm, ["collector.s", "collector.m", "collector.v", "collector.energyResidual", "collector.momentumResidual"])
            tm = dacm["time"]
            s_rel_exp = (-m0_a + np.sqrt(m0_a**2 + 2.0 * lam * m0_a * u0 * tm)) / lam
            s_mov_exp = v_med * tm + s_rel_exp
            m_mov_exp = m0_a + lam * s_rel_exp
            err_sm = float(np.max(np.abs(dacm["collector.s"] - s_mov_exp)))
            err_mm = float(np.max(np.abs(dacm["collector.m"] - m_mov_exp)))
            err_em = float(np.max(np.abs(dacm["collector.energyResidual"])))
            print(f"  SweptAccretion1D (v_med=5): max|x-x_ex|={err_sm:.2e} m, max|m-m_ex|={err_mm:.2e} kg, max|eneRes|={err_em:.2e} J")
            assert err_sm < 1e-6 and err_mm < 1e-8 and err_em < 1e-6

            # 5. Visualization & animate=false invariance & visxml export
            print("\n=== 5. Visualization: animate=false Invariance & visxml Export ===")
            # Build 3 structural variants of TangentialBurnMultiBody via inline subclasses
            probe_mo = scratch / "VisProbes.mo"
            probe_mo.write_text(
                """package VisProbes
  model Off extends Orbits.TangentialBurnMultiBody(animate=false, showOsculatingOrbit=false, showSampledTrail=false); end Off;
  model PlanarOff extends Orbits.TangentialBurnPlanar(animate=false); end PlanarOff;
  model OscOn extends Orbits.TangentialBurnMultiBody(animate=true, showOsculatingOrbit=true, showSampledTrail=false); end OscOn;
  model TrailOn extends Orbits.TangentialBurnMultiBody(animate=true, showOsculatingOrbit=false, showSampledTrail=true); end TrailOn;
end VisProbes;
""",
                encoding="utf8",
            )
            assert session.sendExpression(f'loadFile("{probe_mo.resolve().as_posix()}")')
            mat_off, _ = sim_model(session, "VisProbes.Off", scratch / "vis_off", stop_time=30.0, step_size=0.05, tolerance=1e-10)
            mat_poff, _ = sim_model(session, "VisProbes.PlanarOff", scratch / "vis_poff", stop_time=30.0, step_size=0.05, tolerance=1e-10)
            mat_osc, _ = sim_model(session, "VisProbes.OscOn", scratch / "vis_osc", stop_time=30.0, step_size=0.05, tolerance=1e-10, cflags="-d=visxml")
            mat_trl, _ = sim_model(session, "VisProbes.TrailOn", scratch / "vis_trl", stop_time=30.0, step_size=0.05, tolerance=1e-10)

            doff = load_mat_vars(mat_off, ["sat.r_0[1]", "sat.r_0[2]", "eps"])
            dosc = load_mat_vars(mat_osc, ["sat.r_0[1]", "sat.r_0[2]", "eps"])
            dtrl = load_mat_vars(mat_trl, ["sat.r_0[1]", "sat.r_0[2]", "eps"])

            t_cmp = np.linspace(0.1, 29.9, 500)
            t_cmp = t_cmp[np.abs(t_cmp - t_burn) > 0.1]
            def interp_pos(d):
                u = np.r_[True, np.diff(d["time"]) > 1e-12]
                return np.interp(t_cmp, d["time"][u], d["sat.r_0[1]"][u]), np.interp(t_cmp, d["time"][u], d["sat.r_0[2]"][u])
            xo, yo = interp_pos(doff)
            xs, ys = interp_pos(dosc)
            xt, yt = interp_pos(dtrl)
            osc_diff = float(np.max(np.hypot(xo - xs, yo - ys)))
            trl_diff = float(np.max(np.hypot(xo - xt, yo - yt)))
            visxml_path = scratch / "vis_osc" / "VisProbes.OscOn_visual.xml"
            visxml_text = visxml_path.read_text(encoding="utf8") if visxml_path.exists() else ""
            n_shapes = visxml_text.count("<shape>")
            n_vectors = visxml_text.count("<vector>")
            print(f"  animate=false vs OsculatingOrbitView: max|dr|={osc_diff:.2e} m (samples {len(doff['time'])} vs {len(dosc['time'])})")
            print(f"  animate=false vs SampledTrailView:    max|dr|={trl_diff:.2e} m (samples {len(doff['time'])} vs {len(dtrl['time'])})")
            print(f"  visxml export (OscOn): exists={visxml_path.exists()}, shapes={n_shapes}, vectors={n_vectors}")

            # Check Earth-scale SI run (r0 = 7e6 m, mu = 3.986004418e14 m3/s2) to test numerical scaling
            mu_e = 3.986004418e14
            R_e = 6.371e6
            r0_e = 7.0e6
            T0_e = 2.0 * math.pi * math.sqrt(r0_e**3 / mu_e)
            t_burn_e = 0.25 * T0_e
            a_e = r0_e / (2.0 - 1.25**2)
            ra_e = 2.0 * a_e - r0_e
            T_e = 2.0 * math.pi * math.sqrt(a_e**3 / mu_e)
            # t_burn has a parameter-dependent binding. Set the quarter-period
            # rule before compilation, then sweep only the independent parameters.
            loaded = session.sendExpression(
                'loadString("model EarthQuarterBurn extends Orbits.TangentialBurnMultiBody('
                't_burn=Modelica.Constants.pi/2*sqrt(r0^3/mu)); end EarthQuarterBurn;")'
            )
            assert loaded
            stop_e = t_burn_e + 1.2 * T_e
            mat_earth, _ = sim_model(
                session, "EarthQuarterBurn", scratch / "tb_earth",
                stop_time=stop_e, step_size=50.0, tolerance=1e-10,
                overrides={"mu": mu_e, "R_central": R_e, "r0": r0_e},
            )
            de = load_mat_vars(mat_earth, ["burned", "impacted", "n_apo", "r_apo_last",
                                           "sat.r_0[1]", "sat.r_0[2]"])
            burn = np.flatnonzero(de["burned"] > 0)
            assert burn.size and burn[0] > 0 and not np.any(de["impacted"])
            burn_idx = burn[0]
            np.testing.assert_allclose(de["time"][[burn_idx, -1]], [t_burn_e, stop_e], atol=1e-5, rtol=0)
            np.testing.assert_allclose([de["sat.r_0[1]"][burn_idx], de["sat.r_0[2]"][burn_idx]],
                                       [0, r0_e], atol=0.1, rtol=0)
            rel_ra_e = abs(float(de["r_apo_last"][-1]) - ra_e) / ra_e
            print(f"  Earth-scale SI test: burn at {de['time'][burn_idx]:.6f} s "
                  f"(quarter period {t_burn_e:.6f} s), r_a={de['r_apo_last'][-1]:.2f} m "
                  f"(exp {ra_e:.2f} m, rel_err={rel_ra_e:.2e})")
            assert de["n_apo"][-1] >= 1 and rel_ra_e < 1e-6

            # 6. Energy Ledger Refusal Diagnostic (sollab_analysis.energy_ledger)
            print("\n=== 6. sollab_analysis.energy_ledger Compatibility Probes ===")
            import json
            from sollab_analysis import _audit_items

            for cls, mat_path, expected in [
                ("VisProbes.Off", mat_off, "Energy closure exceeds tolerance"),
                ("VisProbes.PlanarOff", mat_poff, "Unsupported component centralGravity"),
                ("Orbits.TangentialBurnMultiBody", mat_a, "Unsupported component array or conditional orbitView"),
                ("OpenMass.VerticalBurnWithDrag1D", mat_rd, "Unsupported component vehicle (OpenMass.OpenMass1D)"),
            ]:
                inst_path = scratch / f"{cls}.instance.json"
                export_energy_instance(session, cls, inst_path)
                try:
                    energy_ledger(mat_path, inst_path, energy_tol=1e-6, rope_power_tol=1e-8)
                except ValueError as exc:
                    assert str(exc).startswith("Equation audit mismatch."), str(exc)
                    print(f"  {cls}: REFUSED by equation audit")
                else:
                    raise AssertionError(f"{cls}: unaudited assembly unexpectedly accepted")
                # Bypass the audit to test the specific downstream refusal.
                req = tuple(_audit_items(json.loads(inst_path.read_bytes())))
                try:
                    energy_ledger(mat_path, inst_path, energy_tol=1e-6, rope_power_tol=1e-8, audited_equations=req)
                except ValueError as exc:
                    assert str(exc).startswith(expected), str(exc)
                    print(f"  {cls} [post-audit]: REFUSED -> {exc}")
                else:
                    raise AssertionError(f"{cls}: expected {expected}")

            print("\nALL VERIFICATIONS PASSED.")
        finally:
            session.sendExpression("quit()")
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
        restore_env(prior)


if __name__ == "__main__":
    verify_all()
