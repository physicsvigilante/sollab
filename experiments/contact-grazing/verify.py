"""Grazing-return capture qualification for Sollab.Mechanics.UnilateralStop1D.

Verifies the scale-free local frozen-acceleration flight-time criterion inside `if arrive then`:
    eEff = if 2*eCand*(-gapRate) < -gapAcc*tau then 0 else eCand;

Covers all dedicated checks in assessments/rim-reentry-2026-12-07/NEON-GRAZING.md §4:
1. Catalogue 09 free bowl bottom-start (v0 = 7.5, tau = 1e-4, CVODE and DASSL):
   1 plastic capture (no chatter), zero blockedEntries, sustained contact within 1.1*tau,
   CVODE/DASSL agreement <= 1e-4 relative on heat@2s, cyl.w@1.65s, slip@1.65s, and energy+heat conservation.
2. Gravity bouncing-ball sequences (e = 0.5 and 0.9, tau = 1e-5/1e-4/1e-3, vRest = 1e-3 and 1e-5, h0 = 1 and 1e-4):
   preserves every resolved bounce with t_fl/tau > 1, captures strictly at t_fl/tau < 1 (or vRest),
   and explicitly asserts the single analytically expected submerged rebound on e05_t1e4 (1 < t_fl/tau <= 2*(1-e)/e).
3. Zero-gravity slow elastic and partially-elastic rebounds (e = 0.5 and 0.9, vy0 = -2e-3 m/s):
   never falsely captured when gapAcc_free = 0.
4. Concave arc (inside = true, g = 0 and 9.81, e = 1.0/0.9/0.5) and convex cylinder (inside = false):
   tracks the exact t_fl/tau = 1 boundary on concave arcs (rebounds at 1.10-1.22 tau, captures <= 0.61 tau)
   and never falsely captures shallow convex impacts (gapAcc_free > 0).

Usage: python experiments/contact-grazing/verify.py [out_dir]
"""
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import _check_grid, build_models, read_trajectory  # noqa: E402
from native_toolchain import require_effective_overrides, require_overrides_applied  # noqa: E402

MO = HERE / "ContactGrazing.mo"


def close(label, got, want, atol, rtol=0.0):
    err = float(np.max(np.abs(np.asarray(got, float) - np.asarray(want, float))))
    lim = atol + rtol * float(np.max(np.abs(np.asarray(want, float))))
    assert err <= lim, f"{label}: got {got}, want {want}, err {err:.3g} > {lim:.3g}"
    print(f"  {label}: err {err:.2e} (<= {lim:.2e})")


def run_solver(nb, label, *, model, solver="dassl", params=None, stop=None, step=None, observables=()):
    mat = nb.out / f"{label}.mat"
    log_path = mat.with_suffix(".log")
    mat.unlink(missing_ok=True)
    log_path.unlink(missing_ok=True)
    end = nb.stop if stop is None else float(stop)
    dt = nb.step if step is None else float(step)
    args = [nb.out / f"{model}.exe", f"-r={mat}", f"-s={solver}", "-lv=LOG_SUCCESS,LOG_SOLVER"]
    if stop is not None:
        args.append(f"-stopTime={end:.17g}")
    if step is not None:
        args.append(f"-stepSize={dt:.17g}")
    ov = dict(params or {})
    if ov:
        args.append("-override=" + ",".join(
            f"{k}={'true' if v is True else 'false' if v is False else f'{v:.17g}'}" for k, v in ov.items()))
    proc = subprocess.run(args, cwd=nb.out, env=nb.env, capture_output=True, text=True, timeout=120)
    log = proc.stdout + proc.stderr
    log_path.write_text(log, encoding="utf8")
    require_overrides_applied(log)
    assert proc.returncode == 0 and "simulation finished successfully" in log, log[-1000:]
    # Independently verify the requested integration method from OMC's structured LOG_SOLVER identity record
    found_solvers = [m.lower() for m in re.findall(r"LOG_SOLVER\s*\|[^\r\n]*recognized solver:\s*([A-Za-z0-9_+-]+)", log)]
    assert found_solvers and set(found_solvers) == {solver.lower()}, (
        f"{label}: expected solver {solver!r}, LOG_SOLVER reported {found_solvers!r}"
    )
    if params:
        require_effective_overrides(mat, params)
    time, read = read_trajectory(mat)
    _check_grid(time, end, dt, label)
    data = {k: read(k) for k in observables}
    assert all(np.isfinite(v).all() for v in data.values()), f"{label}: nonfinite observable"
    return time, data


def interp_at(t, y, target):
    t0_all, t1_all = float(t[0]), float(t[-1])
    assert t0_all <= target <= t1_all, f"unbracketed query t={target} outside [{t0_all}, {t1_all}]"
    k = int(np.searchsorted(t, target))
    if k <= 0:
        return float(y[0])
    if k >= t.size:
        return float(y[-1])
    t0, t1 = float(t[k - 1]), float(t[k])
    if t1 <= t0:
        return float(y[k])
    w = (target - t0) / (t1 - t0)
    return float((1.0 - w) * y[k - 1] + w * y[k])


def suite_bowl(out):
    print("1. Catalogue 09 free bowl bottom-start (v0 = 7.5, tau = 1e-4, CVODE + DASSL)")
    nb = build_models(["ContactGrazing.FreeBowlBottom"], [MO], out=out / "bowl", stop=8.0, intervals=80000, tol=1e-10)
    obs = ("law.mode", "law.nImpacts", "law.blockedEntries", "E", "heat", "cyl.w", "slip")
    results = {}
    for solver in ("cvode", "dassl"):
        t, d = run_solver(nb, f"bowl_{solver}", model="ContactGrazing.FreeBowlBottom", solver=solver, observables=obs)
        n_imp = int(d["law.nImpacts"][-1])
        blk = int(d["law.blockedEntries"][-1])
        assert n_imp == 1, f"{solver}: expected 1 impact, got {n_imp}"
        assert blk == 0, f"{solver}: expected 0 blockedEntries, got {blk}"
        arr = np.nonzero((d["law.mode"][1:] == 2) & (d["law.mode"][:-1] == 0))[0] + 1
        assert arr.size == 1, f"{solver}: expected 1 arrival, got {arr.size}"
        t_arr = float(t[arr[0]])
        sust = np.nonzero((d["law.mode"][1:] == 1) & (d["law.mode"][:-1] == 2))[0] + 1
        assert sust.size == 1, f"{solver}: expected 1 plastic capture to mode 1, got {sust.size}"
        t_sust = float(t[sust[0]])
        assert 0.0 < (t_sust - t_arr) <= 1.1e-4, f"{solver}: capture duration {t_sust - t_arr:.3e} > 1.1e-4"
        ledger = d["E"] + d["heat"]
        drift = float(np.max(np.abs(ledger - ledger[0])))
        assert drift <= 5e-6, f"{solver}: E+heat drift {drift:.3e} > 5e-6"
        heat_2 = interp_at(t, d["heat"], 2.0)
        w_165 = interp_at(t, d["cyl.w"], 1.65)
        slip_165 = interp_at(t, d["slip"], 1.65)
        results[solver] = (t_arr, t_sust, heat_2, w_165, slip_165, drift)
        print(f"  {solver}: nImp={n_imp}, blk={blk}, t_arr={t_arr:.6f}s, t_sust={t_sust:.6f}s, "
              f"heat@2s={heat_2:.5f}J, w@1.65s={w_165:.4f}, slip@1.65s={slip_165:.4f}, drift={drift:.2e}J")
    close("CVODE vs DASSL heat@2s", results["cvode"][2], results["dassl"][2], 0.0, rtol=1e-4)
    close("CVODE vs DASSL cyl.w@1.65s", results["cvode"][3], results["dassl"][3], 0.0, rtol=1e-4)
    close("CVODE vs DASSL slip@1.65s", results["cvode"][4], results["dassl"][4], 0.0, rtol=1e-4)
    assert results["cvode"][3] > 14.0, "sustained friction must spin the cylinder forward (w > 14 rad/s at 1.65 s)"


def count_bounces(t, d):
    mode = d["law.mode"]
    gap = d["law.gap"]
    rate = d["law.gapRate"]
    starts = np.nonzero((mode[1:] == 2) & (mode[:-1] == 0))[0] + 1
    ends_free = np.nonzero((mode[1:] == 0) & (mode[:-1] == 2))[0] + 1
    n_clr = 0
    n_sub = 0
    for idx in ends_free:
        after = np.nonzero(mode[idx:] != 0)[0]
        end_i = idx + int(after[0]) if after.size else mode.size - 1
        if float(np.max(gap[idx:end_i])) > 0.0:
            n_clr += 1
        else:
            n_sub += 1
    cap_idx = np.nonzero((mode[1:] == 1) & (mode[:-1] == 2))[0] + 1
    cap_v = None
    if cap_idx.size:
        prev_starts = starts[starts < cap_idx[0]]
        if prev_starts.size:
            cap_v = float(-rate[prev_starts[-1] - 1])
    return int(d["law.nImpacts"][-1]), n_clr, n_sub, cap_v


def suite_bounce_and_zerog(out):
    print("\n2. Gravity bouncing-ball sequences & zero-g slow rebounds")
    nb = build_models(["ContactGrazing.BounceBall"], [MO], out=out / "bounce", stop=10.0, intervals=50000, tol=1e-10)
    obs = ("law.mode", "law.gap", "law.gapRate", "law.nImpacts", "law.work", "E", "ball.v[2]")

    # (label, params, stop, step, expect_nImp, expect_nClr, expect_nSub, check_tfl_lt_tau)
    cases = [
        ("e05_t1e5", dict(e=0.5, tau=1e-5, vRest=1e-3, h0=1.0, g=9.81), 2.0, 1e-4, 13, 12, 0, False),
        # At e=0.5, pulse exit offset -(1-e)*u*tau/2 exceeds rise (e*u)^2/(2*a) in the band 1 < t_fl/tau <= 2*(1-e)/e = 2
        # (here t_fl/tau = 1.07 > 1, so the single submerged rebound is expected and asserted explicitly).
        ("e05_t1e4", dict(e=0.5, tau=1e-4, vRest=1e-3, h0=1.0, g=9.81), 2.0, 1e-4, 12, 11, 1, False),
        ("e05_t1e3", dict(e=0.5, tau=1e-3, vRest=1e-3, h0=1.0, g=9.81), 2.0, 1e-4, 9, 8, 0, True),
        ("e09_t1e5", dict(e=0.9, tau=1e-5, vRest=1e-3, h0=1.0, g=9.81), 9.5, 2e-4, 81, 80, 0, False),
        ("e09_t1e4", dict(e=0.9, tau=1e-4, vRest=1e-3, h0=1.0, g=9.81), 9.5, 2e-4, 77, 76, 0, False),
        ("e09_t1e3", dict(e=0.9, tau=1e-3, vRest=1e-3, h0=1.0, g=9.81), 9.5, 2e-4, 58, 57, 0, True),
        ("e09_t1e4_vr1e5", dict(e=0.9, tau=1e-4, vRest=1e-5, h0=1.0, g=9.81), 9.5, 2e-4, 80, 79, 0, True),
        ("e09_h1e4", dict(e=0.9, tau=1e-4, vRest=1e-3, h0=1e-4, g=9.81), 0.12, 5e-5, 33, 32, 0, False),
    ]
    for label, params, stop, step, exp_imp, exp_clr, exp_sub, check_tfl in cases:
        t, d = run_solver(nb, label, model="ContactGrazing.BounceBall", solver="cvode",
                          params=params, stop=stop, step=step, observables=obs)
        n_imp, n_clr, n_sub, cap_v = count_bounces(t, d)
        drift = float(np.max(np.abs((d["E"] - d["law.work"]) - (d["E"][0] - d["law.work"][0]))))
        assert n_imp == exp_imp, f"{label}: nImp={n_imp} != {exp_imp}"
        assert n_clr == exp_clr, f"{label}: nClr={n_clr} != {exp_clr}"
        assert n_sub == exp_sub, f"{label}: nSub={n_sub} != {exp_sub}"
        assert drift <= 1e-6, f"{label}: energy-work drift {drift:.2e}"
        if check_tfl:
            assert cap_v is not None
            t_fl_ratio = 2.0 * params["e"] * cap_v / (params["g"] * params["tau"])
            assert t_fl_ratio < 1.0, f"{label}: captured bounce had t_fl/tau={t_fl_ratio:.3f} >= 1"
            print(f"  {label}: nImp={n_imp}, nClr={n_clr}, nSub={n_sub}, cap t_fl/tau={t_fl_ratio:.2f}, drift={drift:.2e}")
        else:
            print(f"  {label}: nImp={n_imp}, nClr={n_clr}, nSub={n_sub}, drift={drift:.2e}")

    print("\n3. Zero-gravity slow rebounds (must never falsely capture)")
    for e in (0.5, 0.9):
        t, d = run_solver(nb, f"zerog_e{int(e*10)}", model="ContactGrazing.BounceBall", solver="cvode",
                          params=dict(g=0.0, h0=1e-3, vy0=-2e-3, e=e, tau=1e-4, vRest=1e-3),
                          stop=1.0, step=1e-3, observables=obs)
        assert int(d["law.mode"][-1]) == 0, f"zero-g e={e}: must end free"
        assert int(d["law.nImpacts"][-1]) == 1
        close(f"zero-g e={e} rebound speed", d["ball.v[2]"][-1], 2e-3 * e, 2e-6)


def suite_curved(out):
    print("\n4. Concave arc & convex cylinder shallow impacts")
    nb = build_models(["ContactGrazing.CurvedImpact", "ContactGrazing.ConvexImpact"], [MO],
                      out=out / "curved", stop=0.05, intervals=1000, tol=1e-10)
    obs = ("law.mode", "law.gapRate", "law.gapAcc", "law.nImpacts")

    # Concave arc: Reff = 0.6, speed = 6.86 -> a_cent = 78.43 m/s^2, a*tau = 7.843e-3 m/s
    concave_cases = [
        ("conc_g0_e10_a004", dict(g=0.0, e=1.0, alphaDeg=0.04), True),   # t_fl = 1.22 tau -> rebound
        ("conc_g0_e10_a002", dict(g=0.0, e=1.0, alphaDeg=0.02), False),  # t_fl = 0.61 tau -> capture
        ("conc_g0_e09_a004", dict(g=0.0, e=0.9, alphaDeg=0.04), True),   # t_fl = 1.10 tau -> rebound
        ("conc_g0_e09_a002", dict(g=0.0, e=0.9, alphaDeg=0.02), False),  # t_fl = 0.55 tau -> capture
        ("conc_g0_e05_a008", dict(g=0.0, e=0.5, alphaDeg=0.08), True),   # t_fl = 1.22 tau -> rebound
        ("conc_g0_e05_a004", dict(g=0.0, e=0.5, alphaDeg=0.04), False),  # t_fl = 0.61 tau -> capture
        ("conc_g981_e09_a004", dict(g=9.81, e=0.9, alphaDeg=0.04), True),
    ]
    for label, params, expect_rebound in concave_cases:
        t, d = run_solver(nb, label, model="ContactGrazing.CurvedImpact", solver="cvode",
                          params=params, observables=obs)
        mode = d["law.mode"]
        rate = d["law.gapRate"]
        acc = d["law.gapAcc"]
        arr = np.nonzero((mode[1:] == 2) & (mode[:-1] == 0))[0] + 1
        assert arr.size >= 1
        k0 = int(arr[0])
        # Event-paired pre-impact closing speed & free acceleration witness
        v_in = float(-rate[k0 - 1])
        a_in = float(-acc[k0 - 1])
        assert v_in > 1e-3 and a_in > 50.0, f"{label}: unexpected arrival state v_in={v_in}, a_in={a_in}"
        t_fl_ratio = 2.0 * params["e"] * v_in / (a_in * 1e-4)
        after = np.nonzero(mode[k0:] != 2)[0]
        assert after.size >= 1
        k1 = k0 + int(after[0])
        if expect_rebound:
            assert t_fl_ratio > 1.0, f"{label}: rebound case had t_fl/tau={t_fl_ratio:.3f} <= 1"
            assert int(mode[k1]) == 0, f"{label}: expected elastic rebound, got mode {mode[k1]}"
            ratio = float(-rate[k1] / rate[k0 - 1])
            close(f"{label} rebound ratio (t_fl/tau={t_fl_ratio:.2f})", ratio, params["e"], 5e-3)
        else:
            assert t_fl_ratio < 1.0, f"{label}: capture case had t_fl/tau={t_fl_ratio:.3f} >= 1"
            assert int(mode[k1]) == 1, f"{label}: expected plastic capture, got mode {mode[k1]}"
            assert int(d["law.nImpacts"][-1]) == 1, f"{label}: expected single plastic capture, got {d['law.nImpacts'][-1]}"
            print(f"  {label}: captured plastically in 1 impact (v_in={v_in:.4e}, a_in={a_in:.2f}, t_fl/tau={t_fl_ratio:.2f})")

    # Convex cylinder: gapAcc_free > 0 -> never falsely captured, completed impact witnessed
    for g in (0.0, 9.81):
        for alpha in (1.0, 0.05):
            label = f"conv_g{int(g)}_a{str(alpha).replace('.', '')}"
            t, d = run_solver(nb, label, model="ContactGrazing.ConvexImpact", solver="cvode",
                              params=dict(g=g, alphaDeg=alpha), observables=obs)
            mode = d["law.mode"]
            rate = d["law.gapRate"]
            acc = d["law.gapAcc"]
            arr = np.nonzero((mode[1:] == 2) & (mode[:-1] == 0))[0] + 1
            assert arr.size == 1
            k0 = int(arr[0])
            assert float(acc[k0 - 1]) > 0.0, f"{label}: convex pre-impact gapAcc_free must be > 0, got {acc[k0 - 1]}"
            k1 = k0 + int(np.nonzero(mode[k0:] != 2)[0][0])
            assert int(mode[k1]) == 0, f"{label}: convex impact must rebound"
            assert int(d["law.nImpacts"][-1]) == 1, f"{label}: expected 1 completed impact, got {d['law.nImpacts'][-1]}"
            ratio = float(-rate[k1] / rate[k0 - 1])
            close(f"{label} convex rebound ratio (a_free={acc[k0 - 1]:+.1f})", ratio, 0.9, 2e-3)


def main(out):
    suite_bowl(out)
    suite_bounce_and_zerog(out)
    suite_curved(out)
    print("\nALL GRAZING-CAPTURE QUALIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        main(Path(sys.argv[1]))
    else:
        with tempfile.TemporaryDirectory(prefix="sollab-grazing-") as tmp:
            main(Path(tmp))
