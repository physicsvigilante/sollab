"""Stage 1 contact benchmarks for UnilateralStop1D, PointCirclePort, PointLinePort, and PlanarRope.

Verifies all nine frictionless models in ContactStage1.mo against analytical closed forms
and mech_sb#1 reference oracles, including one tau vs tau/10 convergence check and the
fail-closed negative-start refusal.

Usage: python experiments/contact-stage1/verify.py [out_dir]
"""
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models  # noqa: E402

MO = HERE / "ContactStage1.mo"


def close(label, got, want, atol):
    got_a, want_a = np.asarray(got, float), np.asarray(want, float)
    err = float(np.max(np.abs(got_a - want_a)))
    assert err <= atol, f"{label}: got {np.ravel(got_a)[:4]}, want {np.ravel(want_a)[:4]}, err {err:.3g} > {atol:.3g}"
    print(f"  {label}: err {err:.2e} (<= {atol:.0e})")
    return err


def main(out):
    print("Building ContactStage1 models...")
    nb_long = build_models(
        [
            "ContactStage1.SlideOff",
            "ContactStage1.LoopTrack",
            "ContactStage1.Bounce",
            "ContactStage1.PendulumPeg",
            "ContactStage1.D1Atwood",
        ],
        [MO], out=out / "long", stop=2.0, intervals=2000, tol=1e-10,
    )
    nb_short = build_models(
        [
            "ContactStage1.ZeroGCapture",
            "ContactStage1.SolCoupledPlastic",
            "ContactStage1.NegativeStart",
            "ContactStage1.QuinticRelease",
            "ContactStage1.CartBobCatch",
            "ContactStage1.StartCheck1D",
            "ContactStage1.Creep1D",
        ],
        [MO], out=out / "short", stop=1.4, intervals=2800, tol=1e-10,
    )

    # 1. Slide-off release (3 warm parameter sets on one binary)
    print("\n1. SlideOff (PointCirclePort outside, 3 warm parameter sets)")
    for tag, params in (
        ("top_eps", dict(R=1.0, phi0=0.05, v0=0.0)),
        ("tilted_push", dict(R=1.5, phi0=0.30, v0=1.2)),
        ("fast_smallR", dict(R=0.6, phi0=0.10, v0=1.5)),
    ):
        r = nb_long.run(f"slide_{tag}", model="ContactStage1.SlideOff", params=params,
                        observables=("law.mode", "cosPhi", "port.gap", "E"))
        idx = int(np.nonzero(r.data["law.mode"] == 0)[0][0])
        want = (2.0 / 3.0) * math.cos(params["phi0"]) + params["v0"] ** 2 / (3.0 * 9.81 * params["R"])
        close(f"{tag} cos(phi_rel) at t={r.time[idx]:.6f}s", r.data["cosPhi"][idx], want, 1e-7)
        close(f"{tag} max|gap| on contact", r.data["port.gap"][:idx], 0.0, 1e-8)
        close(f"{tag} energy drift", r.data["E"] - r.data["E"][0], 0.0, 1e-6)

    # 2. Inside loop track
    print("\n2. LoopTrack (PointCirclePort inside = true)")
    r = nb_long.run("loop", model="ContactStage1.LoopTrack", params=dict(R=1.0, v0=5.4),
                    observables=("law.mode", "cosTheta", "port.gap", "E", "law.work"))
    idx = int(np.nonzero(r.data["law.mode"] == 0)[0][0])
    want = (2.0 * 9.81 * 1.0 - 5.4 ** 2) / (3.0 * 9.81 * 1.0)
    close(f"cos(theta_rel) at t={r.time[idx]:.6f}s", r.data["cosTheta"][idx], want, 1e-7)
    close("max|gap| on contact", r.data["port.gap"][:idx], 0.0, 1e-8)
    close("energy drift before re-impact", r.data["E"][:idx + 1] - r.data["E"][0], 0.0, 1e-6)
    close("E - law.work across plastic re-impact", (r.data["E"] - r.data["law.work"]) - r.data["E"][0], 0.0, 1e-3)

    # 3. Bounce-to-rest (e = 0.6) + tau vs tau/10 check (e = 0.9)
    print("\n3. Bounce (PointLinePort + UnilateralStop1D: bounce-to-rest and tau vs tau/10)")
    rb = nb_long.run("bounce_06", model="ContactStage1.Bounce", params=dict(h=1.0, e=0.6, tau=1e-5),
                     observables=("law.mode", "law.nImpacts", "law.work", "port.gap", "E"))
    n_imp = int(rb.data["law.nImpacts"][-1])
    assert 10 <= n_imp <= 40, f"expected finite settled bounces, got nImp={n_imp}"
    assert int(rb.data["law.mode"][-1]) == 1, "ball did not settle into sustained rest"
    dE_total = float(rb.data["E"][-1] - rb.data["E"][0])
    close(f"e=0.6 settled in {n_imp} impacts: law.work vs dE", rb.data["law.work"][-1], dE_total, 1e-4)
    i_rest = int(np.nonzero(rb.data["law.mode"] == 1)[0][0])
    assert np.all(rb.data["law.mode"][i_rest:] == 1) and int(rb.data["law.nImpacts"][i_rest]) == n_imp, "new impact after capture"
    assert float(np.min(rb.data["port.gap"][i_rest:])) >= -1e-4, "resting gap exceeded the O(tau) offset budget"
    print(f"  at rest from t={rb.time[i_rest]:.3f}s: no further impacts, resting gap {float(rb.data['port.gap'][-1]):+.2e} m (signed)")

    gap_exits, dE_errs = [], []
    v_hit = math.sqrt(2.0 * 9.81 * 1.0)
    for tau in (1e-4, 1e-5):
        rt = nb_long.run(f"bounce_tau_{tau:.0e}", model="ContactStage1.Bounce", params=dict(h=1.0, e=0.9, tau=tau),
                         observables=("law.mode", "law.gapRate", "port.gap", "E", "law.work"))
        m = rt.data["law.mode"]
        m2 = np.nonzero(m == 2)[0]
        i0 = int(m2[0])
        i1 = int(np.nonzero((np.arange(len(m)) > i0) & (m == 0))[0][0])
        ratio = -float(rt.data["law.gapRate"][i1]) / float(rt.data["law.gapRate"][i0 - 1])
        close(f"e=0.9 tau={tau:.0e} restitution ratio", ratio, 0.9, 1e-5)
        g_exit = abs(float(rt.data["port.gap"][i1]))
        want_g = 0.5 * (1.0 - 0.9) * v_hit * tau
        close(f"e=0.9 tau={tau:.0e} exit gap vs (1-e)/2*v*tau", g_exit, want_g, 0.15 * want_g + 1e-7)
        dE_err = abs(float(rt.data["E"][i1] - rt.data["E"][0]) - (0.9 ** 2 - 1.0) * 9.81)
        gap_exits.append(g_exit)
        dE_errs.append(dE_err)
    close("tau vs tau/10 exit-gap scaling factor", gap_exits[0] / gap_exits[1], 10.0, 0.2)
    close("tau vs tau/10 energy-defect scaling factor", dE_errs[0] / dE_errs[1], 10.0, 0.2)

    # 4. Pendulum striking circular peg through Revolute
    print("\n4. PendulumPeg (PointCirclePort through Revolute)")
    for e_val in (0.5, 0.8, 0.0):
        rp = nb_long.run(f"peg_e{e_val}", model="ContactStage1.PendulumPeg", params=dict(e=e_val),
                         observables=("law.mode", "rev.w"))
        m = rp.data["law.mode"]
        i_in = int(np.nonzero(m == 2)[0][0])
        after = np.nonzero((np.arange(len(m)) > i_in) & (m != 2))[0]
        i_out = int(after[0])
        w_in, w_out = float(rp.data["rev.w"][i_in - 1]), float(rp.data["rev.w"][i_out])
        close(f"e={e_val} -w_out/w_in", -w_out / w_in, e_val, 1e-5)

    # 5. Zero-gravity plastic capture (no Baumgarte self-ejection past t_cap + 1/w0)
    print("\n5. ZeroGCapture (no Baumgarte self-ejection at t_cap + 1/w0)")
    rz = nb_short.run("zerog", model="ContactStage1.ZeroGCapture",
                      observables=("cL.mode", "cR.mode", "cL.N", "cL.gapRate", "pL.gap"))
    # Captures at t ~ 0.0051 s; 1/w0 = 0.02 s -> self-ejection bug would appear at t ~ 0.0251 s!
    mask_after = rz.time > 0.01
    assert np.all(rz.data["cL.mode"][mask_after] == 1) and np.all(rz.data["cR.mode"][mask_after] == 1), \
        "spurious Baumgarte self-ejection in zero gravity!"
    close("post-capture velocity stays 0", rz.data["cL.gapRate"][mask_after], 0.0, 1e-7)
    close("post-capture normal stays 0", rz.data["cL.N"][mask_after], 0.0, 1e-7)

    # 6. Sol's 2x2 coupled-plastic counterexample
    print("\n6. SolCoupledPlastic (W=[[1,0.8],[0.8,1]])")
    rs1 = nb_short.run("sol_sep", model="ContactStage1.SolCoupledPlastic",
                       params=dict(y0=5.5e-5, phi0=-4.5e-5, vy0=-0.55, w0=0.45),
                       observables=("c1.mode", "c2.mode", "c1.gapRate", "c2.gapRate", "J1", "J2", "c1.nImpacts", "c2.nImpacts"))
    ip1 = int(np.searchsorted(rs1.time, 0.001))
    close("u-=(-1,-0.1): J = (1, 0)", [rs1.data["J1"][ip1], rs1.data["J2"][ip1]], [1.0, 0.0], 2e-3)
    close("u-=(-1,-0.1): u+ = (0, +0.7)", [rs1.data["c1.gapRate"][ip1], rs1.data["c2.gapRate"][ip1]], [0.0, 0.7], 2e-3)
    assert int(rs1.data["c2.mode"][-1]) == 0 and int(rs1.data["c2.nImpacts"][-1]) == 0, "dropped contact c2 must end free with no completed impact"
    assert int(rs1.data["c1.nImpacts"][-1]) == 1, "c1 must complete exactly one impact"
    print("  dropped contact c2 ends free with 0 completed impacts; c1 completes 1")

    rs2 = nb_short.run("sol_both", model="ContactStage1.SolCoupledPlastic",
                       params=dict(y0=9.5e-5, phi0=-0.5e-5, vy0=-0.95, w0=0.05),
                       observables=("c1.gapRate", "c2.gapRate", "J1", "J2"))
    ip2 = int(np.searchsorted(rs2.time, 0.001))
    close("u-=(-1,-0.9): J = (7/9, 5/18)", [rs2.data["J1"][ip2], rs2.data["J2"][ip2]], [7.0 / 9.0, 5.0 / 18.0], 2e-3)
    close("u-=(-1,-0.9): u+ = (0, 0)", [rs2.data["c1.gapRate"][ip2], rs2.data["c2.gapRate"][ip2]], [0.0, 0.0], 2e-3)

    # 7. Negative start must fail loudly
    print("\n7. NegativeStart (contactStart = true under tension must fail loudly)")
    rn = nb_short.run("neg_start", model="ContactStage1.NegativeStart", params=dict(Fy=20.0),
                      observables=("law.N", "law.mode"), allow_fail=True)
    assert rn.returncode != 0 and "starts in contact under tension" in rn.log, (
        f"expected tension refusal, got rc={rn.returncode}, N0={rn.data.get('law.N', [float('nan')])[0]:.4f}"
    )
    print(f"  refused loudly as expected (rc={rn.returncode})")
    for tag, params in (("open_gap", dict(s0=1e-3, v0=0.0)), ("opening_rate", dict(s0=0.0, v0=0.1))):
        rc = nb_short.run(f"start_{tag}", model="ContactStage1.StartCheck1D", params=params,
                          observables=("law.mode",), allow_fail=True)
        assert rc.returncode != 0 and "contactStart needs a closed" in rc.log, f"{tag}: inadmissible contact start was accepted"
        print(f"  {tag}: inadmissible contact start refused (rc={rc.returncode})")
    rcp = nb_short.run("creep", model="ContactStage1.Creep1D", observables=("law.mode", "law.gap", "law.N"))
    assert int(rcp.data["law.mode"][-1]) == 1, "gently loaded contact never closed"
    assert float(np.min(rcp.data["law.gap"])) >= -2e-9, f"creep penetration {float(np.min(rcp.data['law.gap'])):.2e} m exceeds gTol"
    close("creep: sustained force equals the 0.5 uN load", rcp.data["law.N"][-1], 0.5e-6, 1e-9)

    # 8. k=3 quintic taut-to-slack release via PlanarRope length port + UnilateralStop1D
    print("\n8. QuinticRelease (k=3 release via PlanarRope length port + UnilateralStop1D)")
    # Default tolerances on both sides: the law's NTol sits inside PlanarRope's zeroTensionTol
    rq = nb_short.run("quintic", model="ContactStage1.QuinticRelease",
                      observables=("law.mode", "rope.slack", "rope.T", "rope.totalPower"))
    t_star = math.pi / 4.0
    i_rel = int(np.nonzero(rq.data["law.mode"] == 0)[0][0])
    close("triple-root release time t* = pi/4", rq.time[i_rel], t_star, 5e-3)
    phi_01 = float(np.interp(t_star + 0.1, rq.time, rq.data["rope.slack"]))
    phi_05 = float(np.interp(t_star + 0.5, rq.time, rq.data["rope.slack"]))
    close("quintic opening Phi(t*+0.1)", phi_01, 2.49405487e-7, 1e-8)
    close("quintic opening Phi(t*+0.5)", phi_05, 7.36140439e-4, 2e-6)
    close("PlanarRope totalPower (port sign check)", rq.data["rope.totalPower"], 0.0, 1e-9)

    # 9. Cart-bob two-layer catch via PlanarRope length port + PointLinePort
    print("\n9. CartBobCatch (two-layer admissibility via PlanarRope + PointLinePort)")
    for tag, ys, want_Jr, want_Jf, want_cart_vx, want_cart_vy, want_fmode in (
        ("above_lifts", +1.0, 1.2, 0.0, 0.24, 0.32, 0),
        ("below_seated", -1.0, 50.0 / 31.0, 40.0 / 31.0, 10.0 / 31.0, 0.0, 1),
    ):
        rcb = nb_short.run(f"cb_{tag}", model="ContactStage1.CartBobCatch", params=dict(ySign=ys, tau=1e-5),
                           observables=("floorLaw.mode", "ropeLaw.mode", "cart.v[1]", "cart.v[2]", "J_rope", "J_floor", "rope.totalPower"))
        rm = rcb.data["ropeLaw.mode"]
        i0 = int(np.nonzero(rm == 2)[0][0])
        ip = int(np.nonzero((np.arange(len(rm)) > i0) & (rm != 2))[0][0])
        assert int(rcb.data["floorLaw.mode"][ip]) == want_fmode, \
            f"{tag}: expected floor mode {want_fmode}, got {int(rcb.data['floorLaw.mode'][ip])}"
        close(f"{tag} rope impulse J_rope", rcb.data["J_rope"][ip], want_Jr, 2e-3)
        close(f"{tag} floor impulse J_floor", rcb.data["J_floor"][ip], want_Jf, 2e-3)
        close(f"{tag} cart post vx", rcb.data["cart.v[1]"][ip], want_cart_vx, 2e-3)
        close(f"{tag} cart post vy", rcb.data["cart.v[2]"][ip], want_cart_vy, 2e-3)
        close(f"{tag} PlanarRope totalPower", rcb.data["rope.totalPower"], 0.0, 1e-7)

    # 10. D1 Atwood rope+floor coupled capture (and tau=1e-4 vs 1e-5)
    print("\n10. D1Atwood (routed PlanarRope + PointLinePort floor, tau = 1e-4 vs 1e-5)")
    errs_d1 = []
    for tau in (1e-4, 1e-5):
        rd1 = nb_long.run(f"d1_tau_{tau:.0e}", model="ContactStage1.D1Atwood", params=dict(tau=tau),
                          observables=("rail2.s", "floorLaw.mode", "ropeLaw.mode", "rope.totalPower"))
        apex = float(np.max(rd1.data["rail2.s"]))
        err = close(f"tau={tau:.0e} m2 apex vs 1/3 m", apex, 1.0 / 3.0, 5e-4 if tau == 1e-4 else 6e-5)
        errs_d1.append(err)
        close(f"tau={tau:.0e} PlanarRope totalPower", rd1.data["rope.totalPower"], 0.0, 1e-6)
    assert errs_d1[1] < 0.2 * errs_d1[0], f"D1 apex did not converge O(tau): {errs_d1}"

    print("\nALL STAGE 1 CONTACT BENCHMARKS PASSED.")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        out_dir = Path(sys.argv[1]).resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        main(out_dir)
    else:
        with tempfile.TemporaryDirectory(prefix="sollab-contact-stage1-") as tmp:
            main(Path(tmp))
