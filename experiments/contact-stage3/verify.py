"""Stage 3 frictional-impact benchmarks for Sollab.Mechanics.UnilateralStop1D
(Stronge energetic restitution + opt-in frictionInImpact) paired with native MSL Brake (peak = 1).

Verifies five apparatus against exact Darboux-Keller / classical closed forms:
  1. KaneRod: oblique rough rod (theta=50 deg, mu=0.7) at e=0.9 & 1.0 (passivity, P_s, Wc, Wr,
     outgoing rates, impulses), vt0=0 admissible-stick seam, and e=0 sustained successor under gravity.
  2. SolReversalLinkage: W=[[1,0.6],[0.6,1]] through retained 45-deg Prismatic + Revolute
     (slip reversal at p=1/9, max compression at p=1.170731707, body/rail momentum closure,
     tau refinement 1e-4 -> 1e-5 -> 1e-6, v_small independence, and vt0=0 inadmissible-stick seam).
  3. RoughDisk: CircleLinePort smooth limit (mu=0), persistent slip (1/12), arrest (1/3),
     reverse slip (1/6), frictionInImpact=false control, plastic e=0 resumed slip->roll,
     and 17-bounce rough disk settling into exact sustained rolling.
  4. RailDisk: constrained Prismatic + Revolute (e=0.9, mu=0.2) passive Stronge bounce
     (where Newton restitution creates +41/300 J).
  5. CoupledRoughRefusal: named scope refusal when a rough impact pulse loses compression (N < -NTol).

Usage: python experiments/contact-stage3/verify.py [out_dir]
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

MO = HERE / "ContactStage3.mo"


def close(label, got, want, atol):
    got_a, want_a = np.asarray(got, float), np.asarray(want, float)
    err = float(np.max(np.abs(got_a - want_a)))
    assert err <= atol, f"{label}: got {np.ravel(got_a)[:4]}, want {np.ravel(want_a)[:4]}, err {err:.3g} > {atol:.3g}"
    print(f"  {label}: err {err:.2e} (<= {atol:.0e})")
    return err


def impact_bounds(r, bkey="brake.mode"):
    m = r.data["law.mode"]
    m2 = np.nonzero(m == 2)[0]
    i0 = int(m2[0])
    i1 = int(np.nonzero((np.arange(len(m)) > i0) & (m != 2))[0][0])
    min_N = float(np.min(r.data["law.N"][i0:i1]))
    assert min_N > 0.0, f"non-compressive N during pulse: minN={min_N}"
    n_bch = int(np.sum(np.diff(r.data[bkey][i0:i1 + 1]) != 0)) if bkey in r.data else -1
    return i0, i1, float(r.time[i1] - r.time[i0]), min_N, n_bch


def dk_kane_rod(theta_deg, mu, vn0, vt0, e):
    th = math.radians(theta_deg)
    s, c = math.sin(th), math.cos(th)
    Wtt, Wtn, Wnn = 1.0 + 3.0 * s * s, -3.0 * s * c, 1.0 + 3.0 * c * c
    at1, an1 = -mu * Wtt + Wtn, -mu * Wtn + Wnn
    P_s = -vt0 / at1
    vn_s = vn0 + an1 * P_s
    an2 = Wnn - Wtn * Wtn / Wtt
    s2 = -Wtn / Wtt
    P_c_rem = -vn_s / an2
    Wc = 0.5 * (vn0 + vn_s) * P_s + 0.5 * vn_s * P_c_rem
    vn_out = math.sqrt(-2.0 * e * e * Wc * an2)
    Pr = vn_out / an2
    P2 = P_c_rem + Pr
    Jn, Jt = P_s + P2, -mu * P_s + s2 * P2
    dK = 0.5 * (vn0 + vn_s) * P_s - mu * 0.5 * vt0 * P_s + 0.5 * (vn_s + vn_out) * P2
    return dict(P_s=P_s, Wc=Wc, Wr=-e * e * Wc, Jn=Jn, Jt=Jt, vn=vn_out, dK=dK)


def main(out):
    print("Building ContactStage3 models...")
    nb_imp = build_models(
        [
            "ContactStage3.KaneRod",
            "ContactStage3.SolReversalLinkage",
            "ContactStage3.RoughDisk",
            "ContactStage3.RailDisk",
            "ContactStage3.CoupledRoughRefusal",
        ],
        [MO], out=out / "imp", stop=0.01, intervals=100, tol=1e-10,
    )
    nb_long = build_models(
        ["ContactStage3.RoughDisk", "ContactStage3.KaneRod"],
        [MO], out=out / "long", stop=2.0, intervals=2000, tol=1e-10,
    )

    # 1. KaneRod (e=0.9, e=1.0, vt0=0 stick seam, e=0 sustained successor)
    print("\n1. KaneRod (PointLinePort + UnilateralStop1D + MSL Brake: Darboux-Keller & passivity)")
    for e_val in (0.9, 1.0):
        ref = dk_kane_rod(50.0, 0.7, -1.0, 0.5, e_val)
        r = nb_imp.run(
            f"kane_e{e_val}", model="ContactStage3.KaneRod",
            params=dict(thetaDeg=50.0, mu=0.7, e=e_val, vn0=-1.0, vt0=0.5, tau=1e-5),
            observables=("law.mode", "law.N", "law.work", "law.Wc", "Jn", "Jt", "vn", "vt", "K", "brake.mode"),
        )
        i0, i1, _, _, n_bch = impact_bounds(r)
        assert n_bch == 1, f"expected single slip->stick change, got {n_bch}"
        bm_p = r.data["brake.mode"][i0:i1 + 1]
        P_s_got = float(r.data["Jn"][i0 + int(np.nonzero(bm_p == 0)[0][0])])
        Wc_got = float(r.data["law.Wc"][i1])
        Wr_got = float(r.data["law.work"][i1] - r.data["law.work"][i0 - 1] - Wc_got)
        dK = float(r.data["K"][i1] - r.data["K"][i0 - 1])
        assert dK <= 0.0, f"Kane e={e_val} violated passivity: dK={dK}"
        close(f"e={e_val} P_s (slip->stick impulse)", P_s_got, ref["P_s"], 1e-5)
        close(f"e={e_val} Wc", Wc_got, ref["Wc"], 1e-5)
        close(f"e={e_val} Wr = -e^2*Wc", Wr_got, ref["Wr"], 1e-5)
        close(f"e={e_val} Jn", r.data["Jn"][i1], ref["Jn"], 2e-5)
        close(f"e={e_val} Jt", r.data["Jt"][i1], ref["Jt"], 2e-5)
        close(f"e={e_val} vn+", r.data["vn"][i1], ref["vn"], 2e-5)
        close(f"e={e_val} vt+ (stuck)", r.data["vt"][i1], 0.0, 1e-7)
        close(f"e={e_val} dK (passive)", dK, ref["dK"], 2e-5)

    # KaneRod vt0=0 admissible-stick seam
    th = math.radians(50.0)
    Wnn, Wtt, Wtn = 1 + 3 * math.cos(th) ** 2, 1 + 3 * math.sin(th) ** 2, -3 * math.sin(th) * math.cos(th)
    Jn_st = 2.0 / (Wnn - Wtn * Wtn / Wtt)
    Jt_st = (-Wtn / Wtt) * Jn_st
    r_kst = nb_imp.run(
        "kane_vt0_zero", model="ContactStage3.KaneRod",
        params=dict(thetaDeg=50.0, mu=0.7, e=1.0, vn0=-1.0, vt0=0.0, tau=1e-5),
        observables=("law.mode", "law.N", "Jn", "Jt", "vn", "vt", "K", "brake.mode"),
    )
    i0, i1, _, _, n_bch = impact_bounds(r_kst)
    assert n_bch == 0, f"expected no mode switch for admissible stick at vt0=0, got {n_bch}"
    close("vt0=0 admissible stick Jn", r_kst.data["Jn"][i1], Jn_st, 2e-4)
    close("vt0=0 admissible stick Jt", r_kst.data["Jt"][i1], Jt_st, 2e-4)
    close("vt0=0 admissible stick vt+", r_kst.data["vt"][i1], 0.0, 1e-7)

    # KaneRod e=0 under gravity -> check admissible sustained successor (mode==1, N>0, locked)
    r_k0 = nb_long.run(
        "kane_e0_sustained", model="ContactStage3.KaneRod",
        params=dict(thetaDeg=50.0, mu=0.7, e=0.0, g=9.81, vn0=-1.0, vt0=0.5, tau=1e-5),
        observables=("law.mode", "law.N", "Ft", "vn", "vt", "brake.locked", "brake.mode"),
    )
    i0, i1, _, _, _ = impact_bounds(r_k0)
    assert int(r_k0.data["law.mode"][i1]) == 1, f"expected sustained contact mode=1, got {r_k0.data['law.mode'][i1]}"
    assert float(r_k0.data["law.N"][i1]) > 5.0 and bool(r_k0.data["brake.locked"][i1]), "inadmissible e=0 sustained successor"
    assert abs(float(r_k0.data["Ft"][i1])) < 0.7 * float(r_k0.data["law.N"][i1])
    close("e=0 sustained successor vn", r_k0.data["vn"][i1], 0.0, 1e-7)
    close("e=0 sustained successor vt", r_k0.data["vt"][i1], 0.0, 1e-7)

    # 2. SolReversalLinkage (exact W=[[1,0.6],[0.6,1]] through 2 retained joints)
    print("\n2. SolReversalLinkage (W=[[1,0.6],[0.6,1]] via 45-deg Prismatic + Revolute)")
    errs_tau = []
    for tau_v in (1e-4, 1e-5, 1e-6):
        r_s = nb_imp.run(
            f"sol_rev_tau_{tau_v:.0e}", model="ContactStage3.SolReversalLinkage",
            params=dict(tau=tau_v),
            observables=("law.mode", "law.N", "law.work", "law.Wc", "law.restitution",
                         "Jn", "Jt", "vn", "vt", "K", "p_rail", "L_pin", "J_rail_perp", "brake.mode"),
        )
        i0, i1, _, _, n_bch = impact_bounds(r_s)
        assert n_bch == 1, f"expected single reversal (-1->+1), got {n_bch}"
        Jn, Jt = float(r_s.data["Jn"][i1]), float(r_s.data["Jt"][i1])
        dK = float(r_s.data["K"][i1] - r_s.data["K"][i0 - 1])
        errs_tau.append(abs(Jn - 2.109167098))
        if tau_v == 1e-5:
            jn_p = r_s.data["Jn"][i0:i1 + 1]
            p_rev = float(jn_p[int(np.nonzero(r_s.data["vt"][i0:i1 + 1] >= 0.0)[0][0])])
            p_comp = float(jn_p[int(np.nonzero(r_s.data["law.restitution"][i0:i1 + 1] > 0.5)[0][0])])
            Wc = float(r_s.data["law.Wc"][i1])
            Wr = float(r_s.data["law.work"][i1] - r_s.data["law.work"][i0 - 1] - Wc)
            close("p_rev = 1/9", p_rev, 1.0 / 9.0, 1e-5)
            close("p_comp = 1.170731707", p_comp, 1.170731707, 1e-5)
            close("Wc = -0.564173442", Wc, -0.564173442, 1e-5)
            close("Wr = -0.64*Wc", Wr, -0.64 * (-0.564173442), 1e-5)
            close("Jn = 2.109167098", Jn, 2.109167098, 1e-5)
            close("Jt = -0.566083463", Jt, -0.566083463, 1e-5)
            close("u+ = (+0.769517020, +0.599416796)", [r_s.data["vn"][i1], r_s.data["vt"][i1]], [0.769517020, 0.599416796], 1e-5)
            close("dK = -0.384419353", dK, -0.384419353, 1e-5)
            # Body momentum & retained 45-deg rail constraint impulse checks
            dp_rail = float(r_s.data["p_rail"][i1] - r_s.data["p_rail"][i0 - 1])
            dL_pin = float(r_s.data["L_pin"][i1] - r_s.data["L_pin"][i0 - 1])
            J_perp = float(r_s.data["J_rail_perp"][i1])
            close("body rail momentum dp_rail == (Jn+Jt)/sqrt2", dp_rail, (Jn + Jt) / math.sqrt(2.0), 1e-12)
            close("retained rail impulse J_perp == (Jn-Jt)/sqrt2", J_perp, (Jn - Jt) / math.sqrt(2.0), 1e-12)
            close("body angular momentum dL_pin == Jt - Jn", dL_pin, Jt - Jn, 1e-4)
    close("tau refinement 1e-4 -> 1e-5 factor", errs_tau[0] / errs_tau[1], 10.0, 0.5)
    close("tau refinement 1e-5 -> 1e-6 factor", errs_tau[1] / errs_tau[2], 10.0, 0.8)

    # v_small independence & vt0=0 inadmissible-stick seam
    r_v1 = nb_imp.run("sol_vs_1e3", model="ContactStage3.SolReversalLinkage", params=dict(v_small=1e-3, tau=1e-5),
                      observables=("law.mode", "law.N", "Jn", "Jt", "brake.mode"))
    r_v2 = nb_imp.run("sol_vs_1e6", model="ContactStage3.SolReversalLinkage", params=dict(v_small=1e-6, tau=1e-5),
                      observables=("law.mode", "law.N", "Jn", "Jt", "brake.mode"))
    _, i1a, _, _, _ = impact_bounds(r_v1)
    _, i1b, _, _, _ = impact_bounds(r_v2)
    close("v_small independence (1e-3 vs 1e-6) Jn", r_v1.data["Jn"][i1a], r_v2.data["Jn"][i1b], 1e-10)
    close("v_small independence (1e-3 vs 1e-6) Jt", r_v1.data["Jt"][i1a], r_v2.data["Jt"][i1b], 1e-10)

    r_z = nb_imp.run("sol_vt0_zero", model="ContactStage3.SolReversalLinkage", params=dict(vt0=0.0),
                     observables=("law.mode", "law.N", "Jn", "Jt", "vn", "vt", "brake.mode"))
    _, i1z, _, _, n_bch_z = impact_bounds(r_z)
    assert n_bch_z == 0, f"expected immediate forward slip at vt0=0 (inadmissible stick), got {n_bch_z}"
    close("vt0=0 inadmissible stick Jn", r_z.data["Jn"][i1z], 1.8 / 0.82, 1e-4)
    close("vt0=0 inadmissible stick Jt", r_z.data["Jt"][i1z], -0.3 * 1.8 / 0.82, 1e-4)
    close("vt0=0 inadmissible stick vt+", r_z.data["vt"][i1z], 0.3 * 1.8 / 0.82, 1e-4)

    # 3. RoughDisk (CircleLinePort: smooth limit, persistent slip, arrest, reverse slip, frictionInImpact=false, e=0, multi-bounce)
    print("\n3. RoughDisk (CircleLinePort: mech_sb closed forms, smooth/off controls, e=0 & multi-bounce)")
    for name, p, want in (
        ("smooth_mu0",     dict(mu=0.0,      vx0=3.0, vy0=-4.0, w0=0.0,  e=0.5), (3.0, 2.0, 0.0, 0.0, 13.0)),
        ("persist_mu1_12", dict(mu=1.0/12.0, vx0=3.0, vy0=-4.0, w0=0.0,  e=0.5), (2.5, 2.0, -1.0, -1.0, 10.75)),
        ("arrest_mu1_3",   dict(mu=1.0/3.0,  vx0=3.0, vy0=-4.0, w0=0.0,  e=0.5), (2.0, 2.0, -2.0, -2.0, 10.0)),
        ("revslip_mu1_6",  dict(mu=1.0/6.0,  vx0=1.0, vy0=-4.0, w0=-3.0, e=0.5), (5.0/3.0, 2.0, -5.0/3.0, 4.0/3.0, 49.0/6.0)),
        ("fricOff_ctrl",   dict(mu=1.0/3.0,  vx0=3.0, vy0=-4.0, w0=0.0,  e=0.5, frictionInImpact=False), (3.0, 2.0, 0.0, 0.0, 13.0)),
    ):
        rd = nb_imp.run(
            f"disk_{name}", model="ContactStage3.RoughDisk", params=p,
            observables=("law.mode", "law.N", "Jn", "Jt", "disk.v[1]", "disk.v[2]", "disk.w", "E", "brake.mode"),
        )
        _, i1, _, _, _ = impact_bounds(rd)
        got = [rd.data["disk.v[1]"][i1], rd.data["disk.v[2]"][i1], rd.data["disk.w"][i1], rd.data["Jt"][i1], rd.data["E"][i1]]
        close(f"{name} (vx, vy, w, Jt, K)", got, list(want), 1e-6)

    # Plastic rough drop (e=0) -> immediate sustained slip -> roll
    r_pl = nb_long.run(
        "disk_plastic_cont", model="ContactStage3.RoughDisk",
        params=dict(mu=0.125, e=0.0, g=10.0, y0=1.75, vx0=3.0, vy0=1.0, w0=0.0, tau=1e-5),
        observables=("law.mode", "law.N", "Jn", "Jt", "disk.v[1]", "disk.w", "Ft", "brake.mode"),
    )
    _, i1, _, _, _ = impact_bounds(r_pl)
    assert int(r_pl.data["law.mode"][i1]) == 1 and int(r_pl.data["brake.mode"][i1]) == 1
    i_roll = i1 + int(np.nonzero(r_pl.data["brake.mode"][i1:] == 0)[0][0])
    close("plastic drop Jn, Jt", [r_pl.data["Jn"][i1], r_pl.data["Jt"][i1]], [8.0, -1.0], 1e-3)
    close("plastic drop resumed (vx, w, Ft)", [r_pl.data["disk.v[1]"][i1], r_pl.data["disk.w"][i1], r_pl.data["Ft"][i1]], [2.5, -1.0, -2.5], 1e-3)
    close("plastic drop sustained roll time & speed", [r_pl.time[i_roll], r_pl.data["disk.v[1]"][-1], r_pl.data["disk.w"][-1]], [0.9, 2.0, -2.0], 1e-3)

    # Multi-bounce rough disk under gravity -> settled rolling (conserves angular momentum about floor line: v_roll = 4/3)
    r_mb = nb_long.run(
        "disk_multibounce", model="ContactStage3.RoughDisk",
        params=dict(mu=0.15, e=0.6, g=9.81, y0=1.5, vx0=2.0, vy0=0.0, w0=0.0, tau=1e-5),
        observables=("law.mode", "law.nImpacts", "brake.mode", "disk.v[1]", "disk.w", "vt", "E"),
    )
    assert int(r_mb.data["law.nImpacts"][-1]) >= 10 and int(r_mb.data["law.mode"][-1]) == 1 and int(r_mb.data["brake.mode"][-1]) == 0
    assert float(r_mb.data["E"][-1]) <= float(r_mb.data["E"][0])
    close("multi-bounce settled roll (vx, w, vt)", [r_mb.data["disk.v[1]"][-1], r_mb.data["disk.w"][-1], r_mb.data["vt"][-1]], [4.0 / 3.0, -4.0 / 3.0, 0.0], 1e-4)

    # 4. RailDisk (constrained Prismatic + Revolute, e=0.9, mu=0.2)
    print("\n4. RailDisk (Prismatic + Revolute, e=0.9, mu=0.2: passive Stronge vs Newton +41/300 J)")
    # Exact Darboux-Keller for RailDisk (W=[[0.18, 0.24],[0.24, 1.32]], vn0=-0.6, vt0=+1.2, mu=0.2, e=0.9):
    # persistent slip throughout (an1=0.132, at1=-0.024 => P_c=0.6/0.132=4.54545, Wc=-1.363636, Pr=0.9*P_c, Jn=8.636364, Jt=-1.727273)
    r_rd = nb_imp.run(
        "raildisk", model="ContactStage3.RailDisk",
        observables=("law.mode", "law.N", "law.work", "law.Wc", "Jn", "Jt_rd", "vn", "vt_rd", "K", "brake.mode"),
    )
    i0, i1, _, _, _ = impact_bounds(r_rd)
    dK_rd = float(r_rd.data["K"][i1] - r_rd.data["K"][i0 - 1])
    assert dK_rd < -2.0, f"RailDisk should be strongly passive, got dK={dK_rd}"
    Wc_rd = float(r_rd.data["law.Wc"][i1])
    Wr_rd = float(r_rd.data["law.work"][i1] - r_rd.data["law.work"][i0 - 1] - Wc_rd)
    close("RailDisk Wr/(-Wc) == e^2 = 0.81", Wr_rd / (-Wc_rd), 0.81, 1e-5)
    close("RailDisk Jn", r_rd.data["Jn"][i1], 8.6363636, 1e-2)
    close("RailDisk Jt = -mu*Jn", r_rd.data["Jt_rd"][i1], -0.2 * float(r_rd.data["Jn"][i1]), 1e-6)

    # 5. Scope refusal: coupled rough pulse losing compression must fail loudly with named reason
    print("\n5. CoupledRoughRefusal (named scope refusal on unresolved rough pulse)")
    r_ref = nb_imp.run(
        "coupled_refusal", model="ContactStage3.CoupledRoughRefusal",
        observables=("c1.mode", "c2.mode"), allow_fail=True,
    )
    assert r_ref.returncode != 0 and "rough impact lost compression" in r_ref.log, (
        f"expected named refusal, got rc={r_ref.returncode}"
    )
    print(f"  refused loudly with named reason (rc={r_ref.returncode})")

    print("\nALL STAGE 3 FRICTIONAL-IMPACT BENCHMARKS PASSED.")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        out_dir = Path(sys.argv[1]).resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        main(out_dir)
    else:
        with tempfile.TemporaryDirectory(prefix="sollab-contact-stage3-") as tmp:
            main(Path(tmp))
