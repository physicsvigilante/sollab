"""Strict verification for B0: PlanarRope opt-in zero-tension capture mode."""
from __future__ import annotations

import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.io import loadmat

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))

from native_toolchain import environment, require_effective_overrides, require_overrides_applied
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "m3-native-analysis"))
from trajectory_checks import require_logged_coverage
from sollab_analysis import energy_ledger, export_energy_instance, open_model, operating_point

MO = Path(__file__).resolve().parent / "RopeCaptureB0.mo"


def load_mat_vars(mat_path: Path, names: list[str]) -> dict[str, np.ndarray]:
    mat = loadmat(mat_path, chars_as_strings=False)
    all_names = ["".join(chars).strip() for chars in mat["name"].T]
    index = dict(zip(all_names, mat["dataInfo"][:2].T, strict=True))
    time = mat["data_2"][0].astype(float)
    out = {"time": time}
    for name in names:
        table, row = index[name]
        vals = mat[f"data_{table}"][abs(row) - 1].astype(float) * np.sign(row)
        out[name] = np.full_like(time, vals[0]) if table == 1 else vals
    return out


def simulate(model, model_name: str, mat_path: Path, *, stop_time: float, step_size: float,
             tolerance: float = 1e-10, params: dict | None = None,
             expect_message: str | None = None, expect_fail: str | None = None) -> tuple[Path, str]:
    wd = Path(model.getWorkDirectory())
    exe = wd / f"{model_name}.exe"
    mat_path.unlink(missing_ok=True)
    args = [
        str(exe),
        f"-r={mat_path.as_posix()}",
        f"-stopTime={stop_time:.17g}",
        f"-stepSize={step_size:.17g}",
        f"-tolerance={tolerance:.17g}",
    ]
    if params:
        ov = ",".join(
            f"{k}={'true' if v is True else 'false' if v is False else f'{v:.17g}'}"
            for k, v in params.items()
        )
        args.append(f"-override={ov}")
    proc = subprocess.run(args, cwd=wd, env=environment(), capture_output=True, text=True, timeout=120)
    log_text = proc.stdout + "\n" + proc.stderr
    mat_path.with_suffix(".log").write_text(log_text, encoding="utf8")
    require_overrides_applied(log_text)
    if expect_fail:
        if proc.returncode == 0 and "simulation finished successfully" in log_text:
            raise AssertionError(f"Expected refusal {expect_fail!r} but simulation succeeded:\n{log_text}")
        assert proc.returncode != 0, f"Expected non-zero exit code for refusal {expect_fail!r}:\n{log_text}"
        assert expect_fail in log_text, f"Expected {expect_fail!r} in failure output, got:\n{log_text}"
        return mat_path, log_text
    if proc.returncode != 0 or not mat_path.exists():
        raise RuntimeError(f"Simulation failed unexpectedly (rc={proc.returncode}):\n{log_text}")
    assert "simulation finished successfully" in log_text, log_text
    time = load_mat_vars(mat_path, [])["time"]
    require_logged_coverage(time, stop_time, step_size, model_name, log_text, event=expect_message)
    require_effective_overrides(mat_path, params)
    return mat_path, log_text


def main() -> None:
    scratch = Path(tempfile.mkdtemp(prefix="b0-capture-"))
    print(f"B0 scratch: {scratch}")
    try:
        # 1. mech_sb#1 capture case: SlackApproach -> symbolic mobility -> plastic jump -> JoinedCapture
        print("\n=== 1. mech_sb#1 Slack -> Plastic Capture -> Zero-Tension Coast ===")
        with open_model("RopeCaptureB0.SlackApproach", [MO], scratch / "slack") as m_slack:
            mat_p1, _ = simulate(
                m_slack, "RopeCaptureB0.SlackApproach", scratch / "slack_p1.mat",
                stop_time=5.0, step_size=0.005, tolerance=1e-11,
                expect_message="full extension",
            )
            d1 = load_mat_vars(mat_p1, ["a.s", "b.s", "a.v", "b.v", "separation", "rate", "K", "momentum"])
            t_hit = float(d1["time"][-1])
            xA_hit, xB_hit = float(d1["a.s"][-1]), float(d1["b.s"][-1])
            vA_pre, vB_pre = float(d1["a.v"][-1]), float(d1["b.v"][-1])
            K_pre, p_pre = float(d1["K"][-1]), float(d1["momentum"][-1])
            np.testing.assert_allclose([t_hit, xA_hit, xB_hit, vA_pre, vB_pre],
                                       [2.0, -3.0, 3.0, -0.5, 0.5], atol=1e-9)

            # Linearize at frozen capture pose (detect=false)
            op = operating_point(
                m_slack,
                {"xA0": xA_hit, "xB0": xB_hit, "vA0": vA_pre, "vB0": vB_pre, "detect": False},
                observables=["rate", "pull"],
            )
            i_pull = op.inputs.index("pull")
            i_rate = op.outputs.index("rate")
            W_col = op.B[:, i_pull]
            mobility = float(op.C[i_rate] @ W_col)
            incoming = float(op.row["rate"])
            assert incoming < 0 and mobility > 0 and abs(op.D[i_rate, i_pull]) < 1e-12
            J = -incoming / mobility  # plastic arrest (e = 0)
            x_after = op.x0 + W_col * J
            vA_post = float(x_after[op.states.index("a.v")])
            vB_post = float(x_after[op.states.index("b.v")])
            K_post = 0.5 * 1.0 * vA_post**2 + 0.5 * 3.0 * vB_post**2
            dK = K_post - K_pre
            p_post = 1.0 * vA_post + 3.0 * vB_post
            np.testing.assert_allclose([mobility, J, vA_post, vB_post, dK, p_post - p_pre],
                                       [4.0 / 3.0, 0.75, 0.25, 0.25, -0.375, 0.0], atol=1e-12)
            print(f"  Phase 1 hit: t={t_hit:.12f} s, x=({xA_hit:.6f}, {xB_hit:.6f}) m")
            print(f"  Symbolic mobility: W={mobility:.12f} 1/kg, J={J:.12f} N.s, "
                  f"v+=({vA_post:.12f}, {vB_post:.12f}) m/s, dK={dK:.12f} J")

        with open_model("RopeCaptureB0.JoinedCapture", [MO], scratch / "joined") as m_join:
            inst_join = export_energy_instance(m_join, "RopeCaptureB0.JoinedCapture",
                                               scratch / "joined.instance.json")
            mat_p2, _ = simulate(
                m_join, "RopeCaptureB0.JoinedCapture", scratch / "joined_p2.mat",
                stop_time=3.0, step_size=0.01, tolerance=1e-11,
                params={"xA0": xA_hit, "vA0": vA_post},
            )
            d2 = load_mat_vars(mat_p2, ["a.s", "b.s", "a.v", "b.v", "rope.T", "rope.L_total", "rope.L_rate", "rope.totalPower"])
            t2 = d2["time"]
            np.testing.assert_allclose(d2["a.s"], xA_hit + 0.25 * t2, atol=1e-10)
            np.testing.assert_allclose(d2["b.s"], xB_hit + 0.25 * t2, atol=1e-10)
            np.testing.assert_allclose(d2["a.v"], 0.25, atol=1e-11)
            np.testing.assert_allclose(d2["b.v"], 0.25, atol=1e-11)
            np.testing.assert_allclose(d2["rope.T"], 0.0, atol=1e-12)
            np.testing.assert_allclose(d2["rope.L_total"], 6.0, atol=1e-12)
            np.testing.assert_allclose(d2["rope.L_rate"], 0.0, atol=1e-12)
            ledger = energy_ledger(mat_p2, inst_join, energy_tol=1e-10, rope_power_tol=1e-12)
            print(f"  Phase 2 JoinedCapture (allowZeroTension=true): 3 s coast PASSED! "
                  f"max|T|={np.max(np.abs(d2['rope.T'])):.2e} N, max|L_rate|={np.max(np.abs(d2['rope.L_rate'])):.2e} m/s, "
                  f"ledger={np.max(np.abs(ledger.residual)):.2e} J")

        # 2. Default control (allowZeroTension=false): MUST REFUSE T=0 at init
        print("\n=== 2. Default checkTaut=true, allowZeroTension=false Refusal Control ===")
        with open_model("RopeCaptureB0.JoinedDefault", [MO], scratch / "joined_def") as m_def:
            simulate(
                m_def, "RopeCaptureB0.JoinedDefault", scratch / "joined_def.mat",
                stop_time=1.0, step_size=0.01,
                expect_fail="initial rope tension is non-positive",
            )
            print("  JoinedDefault (default mode): REFUSED T=0 at initialization as required.")

        # 3. Admissible T(0)=0 rising to T(t)>0
        print("\n=== 3. Admissible T(0)=0 -> T(t)>0 (Increasing Tension) ===")
        with open_model("RopeCaptureB0.AdmissibleZeroToPositive", [MO], scratch / "zero_pos") as m_zp:
            mat_zp, _ = simulate(m_zp, "RopeCaptureB0.AdmissibleZeroToPositive", scratch / "zero_pos.mat", stop_time=1.0, step_size=0.005, tolerance=1e-11)
            dzp = load_mat_vars(mat_zp, ["rope.T", "a.v", "b.v", "rope.L_rate"])
            # F_B = 4*t, mA = 1, mB = 3 => a = F_B / 4 = t, T = mA * a = t
            np.testing.assert_allclose(dzp["rope.T"], dzp["time"], atol=1e-9)
            np.testing.assert_allclose(dzp["a.v"], 0.5 * dzp["time"]**2, atol=1e-9)
            print(f"  AdmissibleZeroToPositive: PASSED (T(0)={dzp['rope.T'][0]:.2e}, T(1)={dzp['rope.T'][-1]:.6f} N)")

        # 4. Negative control: genuine slackening starting from T(0) = 0
        print("\n=== 4. Negative Control: Genuine Slackening From T(0)=0 ===")
        with open_model("RopeCaptureB0.SlackeningFromZero", [MO], scratch / "slack_zero") as m_sz:
            simulate(
                m_sz, "RopeCaptureB0.SlackeningFromZero", scratch / "slack_zero.mat",
                stop_time=1.0, step_size=0.005, tolerance=1e-11,
                expect_fail="rope slackened / compressive tension",
            )
            print("  SlackeningFromZero (T(0)=0, dT/dt<0): REFUSED as required.")

        # 5. Negative control: vertical pendulum genuine dynamic slackening (refuse & terminate)
        print("\n=== 5. Negative Control: Vertical Pendulum Dynamic Slackening ===")
        with open_model("RopeCaptureB0.VerticalPendulumSlackRefuse", [MO], scratch / "pend_ref") as m_pr:
            simulate(
                m_pr, "RopeCaptureB0.VerticalPendulumSlackRefuse", scratch / "pend_ref.mat",
                stop_time=2.0, step_size=0.002, tolerance=1e-11,
                expect_fail="rope slackened / compressive tension",
            )
            print("  VerticalPendulumSlackRefuse (allowZeroTension=true, stop=false): REFUSED cleanly.")

        with open_model("RopeCaptureB0.VerticalPendulumSlackStop", [MO], scratch / "pend_stop") as m_ps:
            mat_ps, _ = simulate(
                m_ps, "RopeCaptureB0.VerticalPendulumSlackStop", scratch / "pend_stop.mat",
                stop_time=2.0, step_size=0.002, tolerance=1e-11,
                expect_message="rope slackened / compressive tension",
            )
            dps = load_mat_vars(mat_ps, ["bob.r[1]", "bob.r[2]", "rope.T"])
            # Exact slack height: v0^2 = 3*g*L -> at height y above pivot, v^2 = v0^2 - 2*g*(L+y) = g*(L-2y),
            # T = m*v^2/L - m*g*y/L = m*g*(1 - 3*y/L) = 0 => y = +L/3!
            y_end = float(dps["bob.r[2]"][-1])
            T_end = float(dps["rope.T"][-1])
            np.testing.assert_allclose(y_end, 1.0 / 3.0, atol=1e-6)
            assert abs(T_end) <= 1e-6
            print(f"  VerticalPendulumSlackStop (stop=true): terminated at y={y_end:.8f} m (exact 1/3), T={T_end:.3e} N")

        # 6. Negative controls: compressive force at t = 0 (macroscopic & small 1e-5 N) + invalid tol
        print("\n=== 6. Negative Controls: Compressive Force & Invalid Tolerance ===")
        with open_model("RopeCaptureB0.CompressiveInitial", [MO], scratch / "comp_init") as m_ci:
            simulate(
                m_ci, "RopeCaptureB0.CompressiveInitial", scratch / "comp_macro.mat",
                stop_time=1.0, step_size=0.01,
                params={"inwardForce": 2.0},
                expect_fail="initial rope tension is compressive",
            )
            print("  CompressiveInitial (F_in=2 N, T=-0.5 N): REFUSED at initialization.")
            simulate(
                m_ci, "RopeCaptureB0.CompressiveInitial", scratch / "comp_small.mat",
                stop_time=1.0, step_size=0.01,
                params={"inwardForce": 4e-5},
                expect_fail="initial rope tension is compressive",
            )
            print("  CompressiveInitial (F_in=4e-5 N, T=-1e-5 N): REFUSED at initialization.")
            simulate(
                m_ci, "RopeCaptureB0.CompressiveInitial", scratch / "comp_badtol.mat",
                stop_time=1.0, step_size=0.01,
                params={"inwardForce": 0.0, "rope.zeroTensionTol": 0.05},
                expect_fail="zeroTensionTol must lie in [0, 1e-3] N",
            )
            print("  CompressiveInitial (zeroTensionTol=0.05 > 1e-3): REFUSED at initialization.")

        print("\nALL B0 VERIFICATIONS PASSED.")
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


if __name__ == "__main__":
    main()
