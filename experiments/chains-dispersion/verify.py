"""Verification suite for cross-domain discrete chains, dispersion, band gap, acoustic columns, and LC pulse ledger.

Covers:
1. Exact mechanical (Mass/Spring) <-> electrical (Inductor/Capacitor, m <-> L, 1/k <-> C)
   spectral analogues for fixed-fixed (open-open LC) and fixed-free (open-shorted LC) boundaries.
2. Periodic monatomic ring dispersion omega(q) = 2*sqrt(k/m)*|sin(q*a/2)|, cutoff 2*sqrt(k/m),
   and O(1/N^2) long-wave convergence omega(q1)/q1 -> a*sqrt(k/m).
3. Periodic diatomic ring acoustic/optical branches, forbidden band gap (sqrt(2k/m2), sqrt(2k/m1)),
   and native_run.locate on gap closing as m2/m1 -> 1 (both one-sided threshold caveat and
   signed sublattice-polarized splitting).
4. Lumped acoustic air column recipe: closed-closed, open-open, and closed-open harmonics plus
   temperature scaling c(T) = sqrt(gamma*R*T/M_mol).
5. Time-domain pulse on a 32-cell matched LC ladder (Z0 = sqrt(L/C)) closing energy_ledger across
   electrical arrays.
"""
from pathlib import Path
import sys
import tempfile

import numpy as np
from numpy.testing import assert_allclose

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))

from native_run import bracket, build_models, locate, spectral_point
from sollab_analysis import energy_ledger, export_energy_instance, open_model, spectrum


def positive_omegas(pt, *, zero_tol=1e-6):
    """Extract sorted positive oscillation frequencies [rad/s] from a spectral_point."""
    vals = pt.spectrum.values
    active = vals[np.abs(vals) > zero_tol]
    # Active modes of conservative LC / Mass-Spring chains are purely imaginary;
    # a 2x2 rigid-body Jordan block at lambda=0 can split by O(sqrt(eps_mach)) ~ 3e-8.
    assert np.max(np.abs(active.real)) < 1e-9, f"Unexpected nonzero real part: {np.max(np.abs(active.real))}"
    pos = np.sort(active[active.imag > zero_tol].imag)
    n_zero = int(np.sum(np.abs(vals) <= zero_tol))
    return pos, n_zero


def _sublattice_zone_boundary_splitting(pt, m1_val, m2_val, k_val):
    """Signed zone-boundary splitting omega_sub1 - omega_sub2 using native Jacobian eigenvectors.

    At the Brillouin zone boundary q*a_cell = pi, the two non-degenerate gap-edge modes are
    purely polarized on sublattice 1 (odd masses) and sublattice 2 (even masses). Tagging each
    mode by its odd-vs-even displacement weight lifts the V-shaped unsigned gap |w1 - w2| into
    a smooth sign-changing scalar w1 - w2 that crosses 0 cleanly at m2/m1 = 1.
    """
    eigvals, eigvecs = np.linalg.eig(pt.op.A)
    pos_idx = np.where(eigvals.imag > 1e-7)[0]
    w_est_low = np.sqrt(2.0 * k_val / max(m1_val, m2_val))
    w_est_hi = np.sqrt(2.0 * k_val / min(m1_val, m2_val))
    w_mid = 0.5 * (w_est_low + w_est_hi)
    # Identify odd and even mass displacement indices in state vector
    odd_s = [i for i, name in enumerate(pt.op.states) if name.endswith(".s") and int(name.split("[")[1].split("]")[0]) % 2 == 1]
    even_s = [i for i, name in enumerate(pt.op.states) if name.endswith(".s") and int(name.split("[")[1].split("]")[0]) % 2 == 0]
    assert len(odd_s) == len(even_s) and len(odd_s) > 0
    # Find the two positive-frequency modes closest to the zone-boundary frequencies
    order = pos_idx[np.argsort(np.abs(eigvals[pos_idx].imag - w_mid))]
    cand = order[:2]
    sub1_w, sub2_w = [], []
    for idx in cand:
        vec = eigvecs[:, idx]
        e_odd = float(np.sum(np.abs(vec[odd_s]) ** 2))
        e_even = float(np.sum(np.abs(vec[even_s]) ** 2))
        if e_odd > e_even:
            sub1_w.append(float(eigvals[idx].imag))
        else:
            sub2_w.append(float(eigvals[idx].imag))
    assert len(sub1_w) == 1 and len(sub2_w) == 1, f"Ambiguous sublattice modes: {sub1_w}, {sub2_w}"
    return sub1_w[0] - sub2_w[0]


def main(out: Path) -> None:
    chains_mo = REPO / "experiments" / "chains-dispersion" / "Chains.mo"
    ac_mo = REPO / "experiments" / "chains-dispersion" / "AcousticColumn.mo"

    print("=== 1. Exact Mechanical <-> Electrical Analogues (m <-> L, 1/k <-> C) ===")
    N = 8
    m_val, k_val = 0.25, 25.0
    L_val, C_val = m_val, 1.0 / k_val
    w0 = np.sqrt(k_val / m_val)

    # 1a. Fixed-fixed mechanical <-> open-open LC
    exact_ff = 2.0 * w0 * np.sin(np.arange(1, N + 1) * np.pi / (2.0 * (N + 1)))
    with open_model("Chains.MechFixedFixed", [chains_mo], out / "mff") as m_mod:
        w_mff, z_mff = positive_omegas(spectral_point(m_mod, {"m": m_val, "k": k_val}))
    with open_model("Chains.LCFixedFixed", [chains_mo], out / "lcff") as lc_mod:
        w_lcff, z_lcff = positive_omegas(spectral_point(lc_mod, {"L": L_val, "C": C_val}))
    assert len(w_mff) == N and len(w_lcff) == N
    assert z_mff == 0 and z_lcff == 1  # LC open-open has 1 neutral conserved-charge DC mode
    rel_ff = float(np.max(np.abs(w_mff - w_lcff) / w_mff))
    rel_ff_exact = float(np.max(np.abs(w_lcff - exact_ff) / exact_ff))
    assert rel_ff < 1e-12 and rel_ff_exact < 1e-12
    print(f"  [PASS] Fixed-fixed (mech) <-> Open-open (LC), N={N}: max rel diff={rel_ff:.2e}, vs exact={rel_ff_exact:.2e} (zero modes: mech={z_mff}, LC={z_lcff})")

    # 1b. Fixed-free mechanical <-> open-shorted LC
    exact_fr = 2.0 * w0 * np.sin((2.0 * np.arange(1, N + 1) - 1.0) * np.pi / (2.0 * (2 * N + 1)))
    with open_model("Chains.MechFixedFree", [chains_mo], out / "mfr") as m_mod:
        w_mfr, z_mfr = positive_omegas(spectral_point(m_mod, {"m": m_val, "k": k_val}))
    with open_model("Chains.LCFixedFree", [chains_mo], out / "lcfr") as lc_mod:
        w_lcfr, z_lcfr = positive_omegas(spectral_point(lc_mod, {"L": L_val, "C": C_val}))
    assert len(w_mfr) == N and len(w_lcfr) == N
    assert z_mfr == 0 and z_lcfr == 0
    rel_fr = float(np.max(np.abs(w_mfr - w_lcfr) / w_mfr))
    rel_fr_exact = float(np.max(np.abs(w_lcfr - exact_fr) / exact_fr))
    assert rel_fr < 1e-12 and rel_fr_exact < 1e-12
    print(f"  [PASS] Fixed-free (mech) <-> Open-shorted (LC), N={N}: max rel diff={rel_fr:.2e}, vs exact={rel_fr_exact:.2e} (zero modes: mech={z_mfr}, LC={z_lcfr})")

    print("\n=== 2. Periodic Monatomic Ring: Dispersion omega(q), Cutoff, and Long-Wave Limit ===")
    a = 0.1
    m_r, k_r = 0.5, 50.0
    c_sound = a * np.sqrt(k_r / m_r)
    w_cut = 2.0 * np.sqrt(k_r / m_r)

    c_errs = {}
    for N_r, cls in ((8, "Chains.MonatomicRing8"), (16, "Chains.MonatomicRing"), (32, "Chains.MonatomicRing32")):
        with open_model(cls, [chains_mo], out / f"ring{N_r}") as r_mod:
            w_ring, z_ring = positive_omegas(spectral_point(r_mod, {"m": m_r, "k": k_r}))
        q_allowed = 2.0 * np.pi * np.arange(1, N_r) / (N_r * a)
        w_exact = np.sort(2.0 * np.sqrt(k_r / m_r) * np.abs(np.sin(0.5 * q_allowed * a)))
        assert len(w_ring) == N_r - 1 and z_ring == 2
        rel_disp = float(np.max(np.abs(w_ring - w_exact) / w_exact))
        assert rel_disp < 1e-12
        assert_allclose(w_ring[-1], w_cut, rtol=1e-12, atol=0)
        q1 = 2.0 * np.pi / (N_r * a)
        c_lw = float(w_ring[0] / q1)
        c_err = abs(c_lw - c_sound) / c_sound
        c_errs[N_r] = c_err
        print(f"  [PASS] N={N_r:2d}: max disp rel_err={rel_disp:.2e}, cutoff={w_ring[-1]:.6f} (exact {w_cut:.6f}), w(q1)/q1={c_lw:.6f} m/s (err vs c={c_sound:.3f}: {c_err:.2e})")
    # Verify O(1/N^2) convergence of long-wave phase speed (~4x per doubling of N)
    ratio_1 = c_errs[8] / c_errs[16]
    ratio_2 = c_errs[16] / c_errs[32]
    assert 3.9 < ratio_1 < 4.15 and 3.95 < ratio_2 < 4.05
    print(f"  [PASS] Long-wave O(1/N^2) convergence ratios: N=8->16: {ratio_1:.3f}x, N=16->32: {ratio_2:.3f}x")

    print("\n=== 3. Diatomic Ring: Acoustic/Optical Branches, Band Gap, and locate on Gap Closing ===")
    N_cell = 8
    m1_val, m2_val, k_d = 1.0, 4.0, 50.0
    w_ac_edge = np.sqrt(2.0 * k_d / m2_val)
    w_op_edge = np.sqrt(2.0 * k_d / m1_val)
    w_op_top = np.sqrt(2.0 * k_d * (1.0 / m1_val + 1.0 / m2_val))

    # Build exact sorted nonzero spectrum for N_cell unit cells
    qa = 2.0 * np.pi * np.arange(N_cell) / N_cell
    inv_sum = 1.0 / m1_val + 1.0 / m2_val
    disc = np.sqrt(inv_sum**2 - (4.0 / (m1_val * m2_val)) * np.sin(0.5 * qa) ** 2)
    w_ac_exact = np.sqrt(np.maximum(0.0, k_d * (inv_sum - disc)))
    w_op_exact = np.sqrt(k_d * (inv_sum + disc))
    w_diat_exact = np.sort(np.concatenate([w_ac_exact[w_ac_exact > 1e-12], w_op_exact]))

    with open_model("Chains.DiatomicRing", [chains_mo], out / "diat") as d_mod:
        pt_nom = spectral_point(d_mod, {"m1": m1_val, "m2": m2_val, "k": k_d})
        w_diat, z_diat = positive_omegas(pt_nom)
        assert len(w_diat) == 2 * N_cell - 1 and z_diat == 2
        rel_diat = float(np.max(np.abs(w_diat - w_diat_exact) / w_diat_exact))
        assert rel_diat < 1e-12
        # Verify acoustic top, optical bottom, optical top, and zero modes strictly inside gap
        ac_modes = w_diat[: N_cell - 1]
        op_modes = w_diat[N_cell - 1 :]
        assert_allclose([ac_modes[-1], op_modes[0], op_modes[-1]], [w_ac_edge, w_op_edge, w_op_top], rtol=1e-12, atol=0)
        in_gap = w_diat[(w_diat > w_ac_edge + 1e-9) & (w_diat < w_op_edge - 1e-9)]
        assert len(in_gap) == 0
        print(
            f"  [PASS] DiatomicRing (m1={m1_val}, m2={m2_val}): max rel_err={rel_diat:.2e}, "
            f"acoustic<={ac_modes[-1]:.6f}, optical in [{op_modes[0]:.6f}, {op_modes[-1]:.6f}], modes in gap=0"
        )

        # 3a. One-sided boundary demonstration: unsigned gap is nonnegative on both sides of r=1
        def unsigned_gap(ratio):
            w, _ = positive_omegas(spectral_point(d_mod, {"m1": m1_val, "m2": ratio * m1_val, "k": k_d}))
            return float(w[N_cell - 1] - w[N_cell - 2])

        # Confirm two-sided bracket around r=1 fails with unsigned gap (both flanks have gap > 0)
        refused = False
        try:
            bracket(unsigned_gap, 0.5, 2.0, expect_low=lambda g: g <= 1e-3, expect_high=lambda g: g > 1e-3)
        except AssertionError:
            refused = True
        assert refused, "Expected two-sided unsigned-gap bracket across r=1 to be refused"

        # One-sided threshold location on [1.0, 2.0] for gap <= eps_gap
        eps_gap = 1e-2
        r_eps_exact = (1.0 - eps_gap / np.sqrt(2.0 * k_d / m1_val)) ** (-2)
        loc_1s = locate(
            unsigned_gap, 1.0, 2.0,
            expect_low=lambda g: g <= eps_gap,
            expect_high=lambda g: g > eps_gap,
            tol=1e-6,
        )
        assert loc_1s.low <= r_eps_exact <= loc_1s.high
        print(
            f"  [PASS] One-sided threshold (unsigned gap <= {eps_gap} rad/s on [1, 2]): "
            f"bracket=[{loc_1s.low:.7f}, {loc_1s.high:.7f}] (exact r_eps={r_eps_exact:.7f}, runs={loc_1s.runs})"
        )

        # 3b. Signed sublattice-polarized splitting crosses 0 cleanly at exact r* = 1.0
        def signed_split(ratio):
            pt = spectral_point(d_mod, {"m1": m1_val, "m2": ratio * m1_val, "k": k_d})
            return _sublattice_zone_boundary_splitting(pt, m1_val, ratio * m1_val, k_d)

        loc_r1 = locate(
            signed_split, 0.6, 1.9,
            expect_low=lambda d: d < 0.0,
            expect_high=lambda d: d > 0.0,
            tol=1e-6,
        )
        assert loc_r1.low <= 1.0 <= loc_r1.high and abs(loc_r1.midpoint - 1.0) < 1e-6
        print(
            f"  [PASS] Signed sublattice splitting (locate on [0.6, 1.9]): "
            f"bracket=[{loc_r1.low:.7f}, {loc_r1.high:.7f}] (mid={loc_r1.midpoint:.7f}, exact=1.0, runs={loc_r1.runs})"
        )

    print("\n=== 4. Acoustic Air Columns (Recipe Fixture): Harmonics & Temperature Scaling ===")
    N_ac = 16
    L_ac = 2.0
    gamma_air = 1.4
    M_air = 0.0289647
    R_gas = 8.314462618
    T_ref = 293.15
    c_ref = np.sqrt(gamma_air * R_gas * T_ref / M_air)

    for label, cls, odd_only in (
        ("ClosedClosed", "AcousticColumn.ClosedClosed", False),
        ("OpenOpen", "AcousticColumn.OpenOpen", False),
        ("ClosedOpen", "AcousticColumn.ClosedOpen", True),
    ):
        with open_model(cls, [ac_mo], out / f"ac_{label}") as ac_mod:
            w_ac, _ = positive_omegas(spectral_point(ac_mod, {"L": L_ac, "T": T_ref}, zero_tol=1e-3), zero_tol=1e-3)
            f_meas = w_ac[:3] / (2.0 * np.pi)
            if odd_only:
                n_idx = np.array([1, 3, 5], dtype=float)
                f_cont = n_idx * c_ref / (4.0 * L_ac)
                f_disc = f_cont * np.sin(n_idx * np.pi / (4.0 * N_ac)) / (n_idx * np.pi / (4.0 * N_ac))
            else:
                n_idx = np.array([1, 2, 3], dtype=float)
                f_cont = n_idx * c_ref / (2.0 * L_ac)
                f_disc = f_cont * np.sin(n_idx * np.pi / (2.0 * N_ac)) / (n_idx * np.pi / (2.0 * N_ac))
            assert_allclose(f_meas, f_disc, rtol=1e-12, atol=0)
            rel_f1 = abs(f_meas[0] - f_cont[0]) / f_cont[0]
            assert rel_f1 < 2.0e-3
            print(
                f"  [PASS] {label:12s} (N={N_ac}, L={L_ac} m, T={T_ref} K, c={c_ref:.2f} m/s): "
                f"f1..3={np.round(f_meas, 2).tolist()} Hz (continuum {np.round(f_cont, 2).tolist()} Hz, f1 err={rel_f1:.2e})"
            )
            if label == "ClosedOpen":
                for T_val in (250.0, 350.0, 400.0):
                    w_T, _ = positive_omegas(spectral_point(ac_mod, {"L": L_ac, "T": T_val}, zero_tol=1e-3), zero_tol=1e-3)
                    f1_T = float(w_T[0] / (2.0 * np.pi))
                    c_T = np.sqrt(gamma_air * R_gas * T_val / M_air)
                    assert_allclose(f1_T / f_meas[0], np.sqrt(T_val / T_ref), rtol=1e-12, atol=0)
                    print(f"         T={T_val:6.2f} K: c(T)={c_T:.2f} m/s, f1(T)/f1(T0)={f1_T/f_meas[0]:.9f} (sqrt(T/T0)={np.sqrt(T_val/T_ref):.9f})")

    print("\n=== 5. Time-Domain Pulse in Matched LC Ladder (Z0 = sqrt(L/C)) + Energy Ledger ===")
    expected_audit = (
        "Chains.LCLadderPulse Equation: src.v = if time < t_pulse then V_amp*sin(Modelica.Constants.pi*time/t_pulse)^2 else 0.0;",
    )
    with open_model("Chains.LCLadderPulse", [chains_mo], out / "lcpulse_audit") as p_mod:
        inst = export_energy_instance(p_mod, "Chains.LCLadderPulse", out / "LCLadderPulse.instance.json")

    sim = build_models("Chains.LCLadderPulse", [chains_mo], out=out / "lcpulse_sim", stop=0.080, intervals=8000, tol=1e-11)
    r = sim.run("matched")
    # Represented total inductance and capacitance across N_cells=32 full T-sections
    N_cells = 32
    L_tot = sum(float(r.read(f"ind[{i}].L")[0]) for i in range(1, N_cells + 2))
    C_tot = sum(float(r.read(f"cap[{i}].C")[0]) for i in range(1, N_cells + 1))
    assert_allclose(L_tot, N_cells * 1e-3, rtol=0, atol=1e-15)
    assert_allclose(C_tot, N_cells * 1e-3, rtol=0, atol=1e-15)
    led = energy_ledger(r.mat, inst, energy_tol=1e-6, rope_power_tol=0, audited_equations=expected_audit)
    max_res = float(np.max(np.abs(led.residual)))
    E_in = float(led.work[-1])
    E_abs = float(led.heat[-1])
    E_rem = float(led.electrical[-1])
    abs_frac = E_abs / E_in
    assert E_in > 1e-3 and abs_frac > 0.99 and E_rem / E_in < 0.01

    # Check pulse transit speed across interior capacitors cap[6] -> cap[26] (20 cells; long-wave v0 = 1000 cells/s,
    # slightly slower in-band due to normal discrete-lattice dispersion v_g(q) = v0*cos(q/2) < v0)
    t_peak_6 = float(r.time[int(np.argmax(r.read("cap[6].v")))])
    t_peak_26 = float(r.time[int(np.argmax(r.read("cap[26].v")))])
    v_meas = 20.0 / (t_peak_26 - t_peak_6)
    assert 940.0 < v_meas < 1000.0, f"Unexpected pulse speed {v_meas} cells/s"
    print(
        f"  [PASS] Electrical array energy_ledger: max|res|={max_res:.2e} J, E_in={E_in:.6e} J, "
        f"absorbed={100.0*abs_frac:.2f}% (rem={100.0*E_rem/E_in:.3f}%), v_pulse={v_meas:.1f} cells/s (long-wave v0=1000.0)"
    )


if __name__ == "__main__":
    scratch = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="chains-disp-"))
    scratch.mkdir(parents=True, exist_ok=True)
    main(scratch)
    print("\nALL CROSS-DOMAIN CHAINS, DISPERSION, BAND-GAP, ACOUSTIC, AND LC-LEDGER CHECKS PASSED!")
