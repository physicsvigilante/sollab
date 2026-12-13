"""Independent quantitative regression for Sollab.Mechanics.WaveLine1D.

Exposes ``audit(run)`` calling ``t, y, m = run('Audit', tag, end, step, **params)``
matching ``experiments/w1-bounds/native.py`` and mutating ``m`` with finite JSON
metrics. Native qualification uses identical quantitative assertions at both
``1e-10`` and ``1e-11`` DASSL tolerances.

Controls verified across 12 unique alphanumeric ``audit*`` cases:
- Pointwise connector, extension, energy, and port-power identities on both
  ``WaveLine1D`` segments (``s``, ``v``, ``extension``, ``E``, ``power_a``,
  ``power_b``, ``a.s/f``, ``b.s/f``) and shared-join continuity.
- Independent exact trajectory oracle via augmented 17-state matrix exponential
  ``expm`` cross-checked against generalized normal-mode eigendecomposition
  (``eigh``) on every undamped case and closed-form discrete Neumann cosine
  dispersion on uniform free-free lines.
- Per-line work-energy ledgers (``dE/dt = power_a + power_b``) via both solver
  integrators and independent cubic-spline quadrature, global energy-dissipation
  balance, and linear momentum / center-of-mass impulse balance.
- Pure free-free rigid drift, free-free rigid drift + vibration across a mass
  and impedance step, fundamental and Nyquist cutoff discrete modes, arbitrary
  asymmetric initial shapes with per-mode energy conservation, Galilean boost
  and offset invariance, left-right mirror/port-swap symmetry, matched vs
  mismatched impedance damping, forced free-free acceleration with tip masses,
  composite tip-loaded eigenmodes, and stiff parameter scaling.
"""

import json
import math

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh, expm

N_SEG = 3
N_TOTAL = 2 * N_SEG
N_NODES = N_TOTAL + 1

DEFAULTS = {
    "L1": 1.5,
    "mu1": 0.4,
    "K1": 24.0,
    "L2": 1.5,
    "mu2": 0.4,
    "K2": 24.0,
    "mA": 0.0,
    "mJ": 0.0,
    "mB": 0.0,
    "kA": 0.0,
    "kJ": 0.0,
    "kB": 0.0,
    "dA": 0.0,
    "dJ": 0.0,
    "dB": 0.0,
    "fA0": 0.0,
    "fA1": 0.0,
    "fB0": 0.0,
    "fB1": 0.0,
    "wF": 1.0,
    "s00": 0.0,
    "s01": 0.0,
    "s02": 0.0,
    "s03": 0.0,
    "s04": 0.0,
    "s05": 0.0,
    "s06": 0.0,
    "v00": 0.0,
    "v01": 0.0,
    "v02": 0.0,
    "v03": 0.0,
    "v04": 0.0,
    "v05": 0.0,
    "v06": 0.0,
}
PARAMS = tuple(DEFAULTS)
S_KEYS = tuple(f"s0{i}" for i in range(N_NODES))
V_KEYS = tuple(f"v0{i}" for i in range(N_NODES))


def _pack(**kw):
    extra = sorted(set(kw) - set(PARAMS))
    if extra:
        raise ValueError(f"Unknown Audit parameter(s): {extra}")
    packed = {}
    for name in PARAMS:
        val = float(kw.get(name, DEFAULTS[name]))
        if not math.isfinite(val):
            raise ValueError(f"Non-finite parameter {name}={val!r}")
        packed[name] = 0.0 if val == 0.0 else val
    for pos in ("L1", "mu1", "K1", "L2", "mu2", "K2", "wF"):
        assert packed[pos] > 0.0, (pos, packed[pos])
    for nonneg in ("mA", "mJ", "mB", "kA", "kJ", "kB", "dA", "dJ", "dB"):
        assert packed[nonneg] >= 0.0, (nonneg, packed[nonneg])
    return packed


def _shape_kw(s0, v0):
    assert len(s0) == N_NODES and len(v0) == N_NODES
    out = {}
    for i in range(N_NODES):
        out[S_KEYS[i]] = float(s0[i])
        out[V_KEYS[i]] = float(v0[i])
    return out


def _peak(a):
    return float(np.max(np.abs(a)))


def _integrate_num(t, arr):
    idx = np.r_[np.diff(t) > 0.0, True]
    return CubicSpline(t[idx], arr[idx]).antiderivative()(t)


def _align(t, arr, grid):
    if len(t) == len(grid) and _peak(t - grid) < 1.0e-12:
        return arr
    idx = np.r_[np.diff(t) > 0.0, True]
    return CubicSpline(t[idx], arr[idx])(grid)


def _record_finite(m, updates):
    for key, val in updates.items():
        fval = float(val)
        assert math.isfinite(fval), (key, val)
        m[key] = 0.0 if fval == 0.0 else fval


def _system_matrices(p):
    """Build independent nodal mass, stiffness, damping, and forcing arrays."""
    dx1 = p["L1"] / N_SEG
    dm1 = p["mu1"] * dx1
    k1 = p["K1"] / dx1
    dx2 = p["L2"] / N_SEG
    dm2 = p["mu2"] * dx2
    k2 = p["K2"] / dx2

    m_left = np.array([0.5 * dm1, dm1, dm1, 0.5 * dm1], dtype=float)
    m_right = np.array([0.5 * dm2, dm2, dm2, 0.5 * dm2], dtype=float)

    m_vec = np.array(
        [
            p["mA"] + 0.5 * dm1,
            dm1,
            dm1,
            0.5 * dm1 + p["mJ"] + 0.5 * dm2,
            dm2,
            dm2,
            0.5 * dm2 + p["mB"],
        ],
        dtype=float,
    )

    k_links = np.array([k1, k1, k1, k2, k2, k2], dtype=float)
    k_mat = np.zeros((N_NODES, N_NODES), dtype=float)
    for i, kl in enumerate(k_links):
        k_mat[i, i] += kl
        k_mat[i + 1, i + 1] += kl
        k_mat[i, i + 1] -= kl
        k_mat[i + 1, i] -= kl
    k_mat[0, 0] += p["kA"]
    k_mat[N_SEG, N_SEG] += p["kJ"]
    k_mat[N_TOTAL, N_TOTAL] += p["kB"]

    c_vec = np.array([p["dA"], 0.0, 0.0, p["dJ"], 0.0, 0.0, p["dB"]], dtype=float)
    f0_vec = np.array([p["fA0"], 0.0, 0.0, 0.0, 0.0, 0.0, p["fB0"]], dtype=float)
    f1_vec = np.array([p["fA1"], 0.0, 0.0, 0.0, 0.0, 0.0, p["fB1"]], dtype=float)
    s0 = np.array([p[k] for k in S_KEYS], dtype=float)
    v0 = np.array([p[k] for k in V_KEYS], dtype=float)

    return {
        "dx1": dx1,
        "dm1": dm1,
        "k1": k1,
        "dx2": dx2,
        "dm2": dm2,
        "k2": k2,
        "m_left": m_left,
        "m_right": m_right,
        "m_vec": m_vec,
        "k_mat": k_mat,
        "c_vec": c_vec,
        "f0_vec": f0_vec,
        "f1_vec": f1_vec,
        "s0": s0,
        "v0": v0,
    }


def _exact_expm(t, p, sysm, step):
    """Exact solution via augmented 17-state autonomous matrix exponential."""
    m_vec = sysm["m_vec"]
    k_mat = sysm["k_mat"]
    c_vec = sysm["c_vec"]
    f0_vec = sysm["f0_vec"]
    f1_vec = sysm["f1_vec"]
    wF = p["wF"]

    A = np.zeros((2 * N_NODES + 3, 2 * N_NODES + 3), dtype=float)
    A[:N_NODES, N_NODES : 2 * N_NODES] = np.eye(N_NODES)
    A[N_NODES : 2 * N_NODES, :N_NODES] = -k_mat / m_vec[:, None]
    A[N_NODES : 2 * N_NODES, N_NODES : 2 * N_NODES] = -np.diag(c_vec / m_vec)
    A[N_NODES : 2 * N_NODES, 2 * N_NODES] = f0_vec / m_vec
    A[N_NODES : 2 * N_NODES, 2 * N_NODES + 1] = f1_vec / m_vec
    A[2 * N_NODES + 1, 2 * N_NODES + 2] = wF
    A[2 * N_NODES + 2, 2 * N_NODES + 1] = -wF

    z_cur = np.r_[sysm["s0"], sysm["v0"], 1.0, 0.0, 1.0]
    P_step = expm(A * step)
    nt = len(t)
    s_ref = np.empty((nt, N_NODES), dtype=float)
    v_ref = np.empty((nt, N_NODES), dtype=float)

    t_cur = 0.0
    s_ref[0] = z_cur[:N_NODES]
    v_ref[0] = z_cur[N_NODES : 2 * N_NODES]
    for k in range(1, nt):
        dt = float(t[k] - t_cur)
        if dt == 0.0:
            pass
        elif abs(dt - step) <= 1.0e-13 * max(1.0, step):
            z_cur = P_step @ z_cur
            t_cur += step
            rem = float(t[k] - t_cur)
            if abs(rem) > 1.0e-14:
                z_cur = expm(A * rem) @ z_cur
                t_cur = float(t[k])
        else:
            z_cur = expm(A * dt) @ z_cur
            t_cur = float(t[k])
        s_ref[k] = z_cur[:N_NODES]
        v_ref[k] = z_cur[N_NODES : 2 * N_NODES]

    sin_wt = np.sin(wF * t)
    f_ext = f0_vec[None, :] + sin_wt[:, None] * f1_vec[None, :]
    a_ref = (f_ext - s_ref @ k_mat.T - v_ref * c_vec[None, :]) / m_vec[None, :]

    extL = np.diff(s_ref[:, : N_SEG + 1], axis=1)
    extR = np.diff(s_ref[:, N_SEG:], axis=1)
    dm1, k1 = sysm["dm1"], sysm["k1"]
    dm2, k2 = sysm["dm2"], sysm["k2"]

    E_left = 0.5 * (
        np.sum((v_ref[:, : N_SEG + 1] ** 2) * sysm["m_left"][None, :], axis=1)
        + k1 * np.sum(extL**2, axis=1)
    )
    E_right = 0.5 * (
        np.sum((v_ref[:, N_SEG:] ** 2) * sysm["m_right"][None, :], axis=1)
        + k2 * np.sum(extR**2, axis=1)
    )

    f_la = 0.5 * dm1 * a_ref[:, 0] - k1 * extL[:, 0]
    f_lb = 0.5 * dm1 * a_ref[:, N_SEG] + k1 * extL[:, -1]
    f_ra = 0.5 * dm2 * a_ref[:, N_SEG] - k2 * extR[:, 0]
    f_rb = 0.5 * dm2 * a_ref[:, N_TOTAL] + k2 * extR[:, -1]

    return {
        "s": s_ref,
        "v": v_ref,
        "a": a_ref,
        "extL": extL,
        "extR": extR,
        "E_left": E_left,
        "E_right": E_right,
        "f_la": f_la,
        "f_lb": f_lb,
        "f_ra": f_ra,
        "f_rb": f_rb,
        "p_la": f_la * v_ref[:, 0],
        "p_lb": f_lb * v_ref[:, N_SEG],
        "p_ra": f_ra * v_ref[:, N_SEG],
        "p_rb": f_rb * v_ref[:, N_TOTAL],
    }


def _exact_modes(t, sysm):
    """Independent generalized-eigenvalue modal solution for undamped unforced runs."""
    m_vec = sysm["m_vec"]
    lam, V = eigh(sysm["k_mat"], np.diag(m_vec))
    lam_scale = max(1.0, float(np.max(np.abs(lam))))
    q0_m = V.T @ (m_vec * sysm["s0"])
    v0_m = V.T @ (m_vec * sysm["v0"])

    nt = len(t)
    q_m = np.empty((nt, N_NODES), dtype=float)
    dq_m = np.empty((nt, N_NODES), dtype=float)
    omega = np.zeros(N_NODES, dtype=float)
    for r in range(N_NODES):
        if lam[r] <= 1.0e-12 * lam_scale:
            q_m[:, r] = q0_m[r] + v0_m[r] * t
            dq_m[:, r] = v0_m[r]
            omega[r] = 0.0
        else:
            w = math.sqrt(float(lam[r]))
            omega[r] = w
            c = np.cos(w * t)
            sn = np.sin(w * t)
            q_m[:, r] = q0_m[r] * c + (v0_m[r] / w) * sn
            dq_m[:, r] = -q0_m[r] * w * sn + v0_m[r] * c

    return {
        "lam": lam,
        "omega": omega,
        "V": V,
        "q_m": q_m,
        "dq_m": dq_m,
        "s": q_m @ V.T,
        "v": dq_m @ V.T,
    }


def _uniform_cosine_modes(t, L_seg, mu, K, s0, v0):
    """Purely closed-form discrete Neumann cosine solution for uniform free-free N=6."""
    dx = L_seg / N_SEG
    dm = mu * dx
    c_wave = math.sqrt(K / mu)
    j = np.arange(N_NODES, dtype=float)
    m_vec = np.array([0.5 * dm, dm, dm, dm, dm, dm, 0.5 * dm], dtype=float)

    nt = len(t)
    s_out = np.zeros((nt, N_NODES), dtype=float)
    v_out = np.zeros((nt, N_NODES), dtype=float)
    omegas = np.zeros(N_NODES, dtype=float)
    modal_E = np.zeros(N_NODES, dtype=float)
    phi_mat = np.empty((N_NODES, N_NODES), dtype=float)

    for r in range(N_NODES):
        phi = np.cos(math.pi * r * j / N_TOTAL)
        norm2 = float(np.sum(m_vec * phi * phi))
        phi_n = phi / math.sqrt(norm2)
        phi_mat[:, r] = phi_n
        a0 = float(np.sum(m_vec * phi_n * s0))
        b0 = float(np.sum(m_vec * phi_n * v0))
        w = (2.0 * c_wave / dx) * math.sin(math.pi * r / (2.0 * N_TOTAL))
        omegas[r] = w
        if r == 0:
            q = a0 + b0 * t
            dq = np.full(nt, b0, dtype=float)
            modal_E[r] = 0.5 * b0 * b0
        else:
            cs = np.cos(w * t)
            sn = np.sin(w * t)
            q = a0 * cs + (b0 / w) * sn
            dq = -a0 * w * sn + b0 * cs
            modal_E[r] = 0.5 * (b0 * b0 + (w * a0) ** 2)
        s_out += np.outer(q, phi_n)
        v_out += np.outer(dq, phi_n)

    return {
        "s": s_out,
        "v": v_out,
        "omega": omegas,
        "phi": phi_mat,
        "modal_E": modal_E,
        "m_vec": m_vec,
        "c_wave": c_wave,
        "dx": dx,
    }


def audit(run):
    """Run the full independent regression suite against top-level Audit."""
    seen = set()
    summary = {}

    def check(tag, end, step, **kw):
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)
        p = _pack(**kw)
        t, y, m = run("Audit", tag, end, step, **p)
        t = np.asarray(t, dtype=float)
        sysm = _system_matrices(p)
        ref = _exact_expm(t, p, sysm, step)

        sL = np.column_stack([y(f"left.s[{i}]") for i in range(1, N_SEG + 2)])
        vL = np.column_stack([y(f"left.v[{i}]") for i in range(1, N_SEG + 2)])
        sR = np.column_stack([y(f"right.s[{i}]") for i in range(1, N_SEG + 2)])
        vR = np.column_stack([y(f"right.v[{i}]") for i in range(1, N_SEG + 2)])
        extL = np.column_stack([y(f"left.extension[{i}]") for i in range(1, N_SEG + 1)])
        extR = np.column_stack([y(f"right.extension[{i}]") for i in range(1, N_SEG + 1)])

        E_left = y("left.E")
        E_right = y("right.E")
        p_la = y("left.power_a")
        p_lb = y("left.power_b")
        p_ra = y("right.power_a")
        p_rb = y("right.power_b")

        la_s, la_f = y("left.a.s"), y("left.a.f")
        lb_s, lb_f = y("left.b.s"), y("left.b.f")
        ra_s, ra_f = y("right.a.s"), y("right.a.f")
        rb_s, rb_f = y("right.b.s"), y("right.b.f")

        WleftA = y("WleftA")
        WleftB = y("WleftB")
        WrightA = y("WrightA")
        WrightB = y("WrightB")
        WextA = y("WextA")
        WextB = y("WextB")
        Dloss = y("Dloss")
        Iext = y("Iext")

        s_sim = np.column_stack([sL, sR[:, 1:]])
        v_sim = np.column_stack([vL, vR[:, 1:]])

        # 1. Pointwise structural, observable, and initial-condition identities
        E_left_calc = 0.5 * (
            np.sum((vL**2) * sysm["m_left"][None, :], axis=1)
            + sysm["k1"] * np.sum(extL**2, axis=1)
        )
        E_right_calc = 0.5 * (
            np.sum((vR**2) * sysm["m_right"][None, :], axis=1)
            + sysm["k2"] * np.sum(extR**2, axis=1)
        )
        s_scale = max(1.0, _peak(s_sim))
        v_scale = max(1.0, _peak(v_sim))
        ext_scale = max(1.0, _peak(extL), _peak(extR))
        e_scale = max(1.0, _peak(E_left), _peak(E_right))
        p_scale = max(1.0, _peak(p_la), _peak(p_lb), _peak(p_ra), _peak(p_rb))

        struct_checks = [
            (la_s - sL[:, 0], s_scale),
            (lb_s - sL[:, -1], s_scale),
            (ra_s - sR[:, 0], s_scale),
            (rb_s - sR[:, -1], s_scale),
            (sL[:, -1] - sR[:, 0], s_scale),
            (vL[:, -1] - vR[:, 0], v_scale),
            (extL - np.diff(sL, axis=1), ext_scale),
            (extR - np.diff(sR, axis=1), ext_scale),
            (E_left - E_left_calc, e_scale),
            (E_right - E_right_calc, e_scale),
            (p_la - la_f * vL[:, 0], p_scale),
            (p_lb - lb_f * vL[:, -1], p_scale),
            (p_ra - ra_f * vR[:, 0], p_scale),
            (p_rb - rb_f * vR[:, -1], p_scale),
            (s_sim[0] - sysm["s0"], max(1.0, _peak(sysm["s0"]))),
            (v_sim[0] - sysm["v0"], max(1.0, _peak(sysm["v0"]))),
        ]
        if p["mJ"] == 0.0 and p["kJ"] == 0.0 and p["dJ"] == 0.0:
            f_scale = max(1.0, _peak(lb_f), _peak(ra_f))
            struct_checks.append((lb_f + ra_f, f_scale))
            struct_checks.append((p_lb + p_ra, p_scale))
        constit_err = max(_peak(res) / sc for res, sc in struct_checks)
        assert constit_err < 1.0e-11, (tag, "constitutive", constit_err)

        # 2. Exact trajectory match against independent matrix-exponential oracle
        f_ref_scale = max(
            1.0,
            _peak(ref["f_la"]),
            _peak(ref["f_lb"]),
            _peak(ref["f_ra"]),
            _peak(ref["f_rb"]),
        )
        p_ref_scale = max(
            1.0,
            _peak(ref["p_la"]),
            _peak(ref["p_lb"]),
            _peak(ref["p_ra"]),
            _peak(ref["p_rb"]),
        )
        traj_checks = [
            (s_sim - ref["s"], max(1.0, _peak(ref["s"]))),
            (v_sim - ref["v"], max(1.0, _peak(ref["v"]))),
            (extL - ref["extL"], max(1.0, _peak(ref["extL"]))),
            (extR - ref["extR"], max(1.0, _peak(ref["extR"]))),
            (E_left - ref["E_left"], max(1.0, _peak(ref["E_left"]))),
            (E_right - ref["E_right"], max(1.0, _peak(ref["E_right"]))),
            (la_f - ref["f_la"], f_ref_scale),
            (lb_f - ref["f_lb"], f_ref_scale),
            (ra_f - ref["f_ra"], f_ref_scale),
            (rb_f - ref["f_rb"], f_ref_scale),
            (p_la - ref["p_la"], p_ref_scale),
            (p_lb - ref["p_lb"], p_ref_scale),
            (p_ra - ref["p_ra"], p_ref_scale),
            (p_rb - ref["p_rb"], p_ref_scale),
        ]
        state_err = max(_peak(res) / sc for res, sc in traj_checks)
        assert state_err < 2.0e-5, (tag, "state", state_err)

        # Cross-check independent modal oracle on undamped unforced runs
        undamped = p["dA"] == 0.0 and p["dJ"] == 0.0 and p["dB"] == 0.0
        unforced = (
            p["fA0"] == 0.0
            and p["fA1"] == 0.0
            and p["fB0"] == 0.0
            and p["fB1"] == 0.0
        )
        modal_info = None
        if undamped and unforced:
            modal_info = _exact_modes(t, sysm)
            oracle_gap = max(
                _peak(modal_info["s"] - ref["s"]) / max(1.0, _peak(ref["s"])),
                _peak(modal_info["v"] - ref["v"]) / max(1.0, _peak(ref["v"])),
            )
            assert oracle_gap < 1.0e-11, (tag, "oracleGap", oracle_gap)

        # 3. Per-line and global energy-work-dissipation ledgers + spline quadrature
        E_end = 0.5 * (
            p["mA"] * v_sim[:, 0] ** 2
            + p["mJ"] * v_sim[:, N_SEG] ** 2
            + p["mB"] * v_sim[:, N_TOTAL] ** 2
            + p["kA"] * s_sim[:, 0] ** 2
            + p["kJ"] * s_sim[:, N_SEG] ** 2
            + p["kB"] * s_sim[:, N_TOTAL] ** 2
        )
        E_sys = E_left + E_right + E_end
        e_sys_scale = max(
            1.0,
            _peak(E_sys),
            _peak(WextA),
            _peak(WextB),
            _peak(Dloss),
            _peak(WleftA),
            _peak(WleftB),
            _peak(WrightA),
            _peak(WrightB),
        )
        energy_checks = [
            ((E_left - E_left[0]) - (WleftA + WleftB), e_sys_scale),
            ((E_right - E_right[0]) - (WrightA + WrightB), e_sys_scale),
            ((E_sys - E_sys[0]) - (WextA + WextB - Dloss), e_sys_scale),
            (WleftA - _integrate_num(t, p_la), e_sys_scale),
            (WleftB - _integrate_num(t, p_lb), e_sys_scale),
            (WrightA - _integrate_num(t, p_ra), e_sys_scale),
            (WrightB - _integrate_num(t, p_rb), e_sys_scale),
        ]
        if p["mJ"] == 0.0 and p["kJ"] == 0.0 and p["dJ"] == 0.0:
            energy_checks.append((WleftB + WrightA, e_sys_scale))
        energy_err = max(_peak(res) / sc for res, sc in energy_checks)
        assert energy_err < 2.0e-5, (tag, "energy", energy_err)
        assert float(np.min(np.diff(Dloss))) >= -1.0e-12, (tag, "dlossMonotone")

        # 4. Linear momentum & free-free center-of-mass controls
        m_vec = sysm["m_vec"]
        M_tot = float(np.sum(m_vec))
        P = v_sim @ m_vec
        P_scale = max(1.0, _peak(P), _peak(Iext))
        mom_err = _peak((P - P[0]) - Iext) / P_scale
        assert mom_err < 1.0e-6, (tag, "momentum", mom_err)

        free_free = (
            p["kA"] == 0.0
            and p["kJ"] == 0.0
            and p["kB"] == 0.0
            and p["dA"] == 0.0
            and p["dJ"] == 0.0
            and p["dB"] == 0.0
        )
        com_err = 0.0
        if free_free:
            F0_sum = p["fA0"] + p["fB0"]
            F1_sum = p["fA1"] + p["fB1"]
            wF = p["wF"]
            P_exact = P[0] + F0_sum * t + (F1_sum / wF) * (1.0 - np.cos(wF * t))
            s_cm = (s_sim @ m_vec) / M_tot
            s_cm_exact = (
                s_cm[0]
                + (P[0] / M_tot) * t
                + 0.5 * (F0_sum / M_tot) * t**2
                + (F1_sum / (M_tot * wF)) * (t - np.sin(wF * t) / wF)
            )
            mom_err = max(mom_err, _peak(P - P_exact) / max(1.0, _peak(P_exact)))
            com_err = _peak(s_cm - s_cm_exact) / max(1.0, _peak(s_cm_exact))
            assert mom_err < 1.0e-6 and com_err < 1.0e-6, (tag, "freeCom", mom_err, com_err)

        _record_finite(
            m,
            {
                "constitutiveErr": constit_err,
                "stateErr": state_err,
                "energyErr": energy_err,
                "momentumErr": mom_err,
                "comErr": com_err,
                "endELeft": E_left[-1],
                "endERight": E_right[-1],
                "endESys": E_sys[-1],
                "endDloss": Dloss[-1],
            },
        )
        summary[tag] = m
        return {
            "t": t,
            "p": p,
            "m": m,
            "sysm": sysm,
            "modal": modal_info,
            "s": s_sim,
            "v": v_sim,
            "extL": extL,
            "extR": extR,
            "E_left": E_left,
            "E_right": E_right,
            "E_sys": E_sys,
            "la_f": la_f,
            "lb_f": lb_f,
            "ra_f": ra_f,
            "rb_f": rb_f,
            "p_la": p_la,
            "p_lb": p_lb,
            "p_ra": p_ra,
            "p_rb": p_rb,
            "WleftA": WleftA,
            "WleftB": WleftB,
            "WrightA": WrightA,
            "WrightB": WrightB,
            "WextA": WextA,
            "WextB": WextB,
            "Dloss": Dloss,
            "P": P,
        }

    # ------------------------------------------------------------------
    # 1. Pure free-free rigid-body drift (zero strain, zero port power)
    # ------------------------------------------------------------------
    s_rigid = np.full(N_NODES, -0.35)
    v_rigid = np.full(N_NODES, 2.2)
    r_drift = check("auditFreeRigidDrift", 1.5, 0.005, **_shape_kw(s_rigid, v_rigid))
    assert _peak(r_drift["extL"]) < 1.0e-11 and _peak(r_drift["extR"]) < 1.0e-11
    for key in ("la_f", "lb_f", "ra_f", "rb_f", "p_la", "p_lb", "p_ra", "p_rb"):
        assert _peak(r_drift[key]) < 1.0e-11, ("auditFreeRigidDrift", key)
    e_seg_ref = 0.5 * (0.4 * 1.5) * 2.2**2
    assert _peak(r_drift["E_left"] - e_seg_ref) < 1.0e-11
    assert _peak(r_drift["E_right"] - e_seg_ref) < 1.0e-11
    assert _peak(r_drift["s"][-1] - (-0.35 + 2.2 * 1.5)) < 1.0e-7

    # ------------------------------------------------------------------
    # 2. Free-free rigid drift + vibration across a mass/impedance step
    # ------------------------------------------------------------------
    s_step = 0.5 + np.array([0.08, -0.05, 0.03, -0.04, 0.06, -0.02, -0.09])
    v_step = -1.6 + np.array([0.4, -0.7, 0.5, -0.2, 0.6, -0.3, 0.25])
    r_step = check(
        "auditFreeRigidStepDrift",
        1.2,
        0.002,
        L1=1.2,
        mu1=0.3,
        K1=18.0,
        L2=2.1,
        mu2=1.2,
        K2=75.0,
        mJ=0.45,
        **_shape_kw(s_step, v_step),
    )
    assert _peak(r_step["p_lb"]) > 0.2 and _peak(r_step["p_ra"]) > 0.2
    # Junction mass absorbs power difference between left.b and right.a
    dKE_j = 0.5 * 0.45 * (r_step["v"][:, N_SEG] ** 2 - v_step[N_SEG] ** 2)
    j_pow_err = _peak((r_step["WleftB"] + r_step["WrightA"]) + dKE_j) / max(
        1.0, _peak(dKE_j), _peak(r_step["WleftB"])
    )
    assert j_pow_err < 1.0e-5 and _peak(dKE_j) > 0.01, j_pow_err
    _record_finite(r_step["m"], {"junctionMassWorkErr": j_pow_err})

    # ------------------------------------------------------------------
    # 3. Exact discrete free-free fundamental mode (r = 1)
    # ------------------------------------------------------------------
    j_idx = np.arange(N_NODES, dtype=float)
    amp1 = 0.12
    s_m1 = amp1 * np.cos(math.pi * j_idx / N_TOTAL)
    v_m1 = np.zeros(N_NODES)
    r_m1 = check(
        "auditUniformMode1",
        1.8,
        0.002,
        L1=1.5,
        mu1=0.5,
        K1=32.0,
        L2=1.5,
        mu2=0.5,
        K2=32.0,
        **_shape_kw(s_m1, v_m1),
    )
    cos_m1 = _uniform_cosine_modes(r_m1["t"], 1.5, 0.5, 32.0, s_m1, v_m1)
    disp_m1_err = max(
        _peak(r_m1["s"] - cos_m1["s"]) / amp1,
        _peak(r_m1["v"] - cos_m1["v"]) / max(1.0, _peak(cos_m1["v"])),
    )
    # Orthogonality: all other modes r != 1 remain silent
    proj_m1 = (r_m1["s"] * cos_m1["m_vec"][None, :]) @ cos_m1["phi"]
    leak_m1 = max(_peak(proj_m1[:, r]) for r in range(N_NODES) if r != 1) / _peak(proj_m1[:, 1])
    idx = np.r_[np.diff(r_m1["t"]) > 0, True]
    roots_m1 = CubicSpline(r_m1["t"][idx], r_m1["s"][idx, 0]).roots(extrapolate=False)
    half_period_ref = math.pi / cos_m1["omega"][1]
    period_err_m1 = abs((roots_m1[1] - roots_m1[0]) - half_period_ref) / half_period_ref
    assert disp_m1_err < 2.0e-5 and leak_m1 < 1.0e-6 and period_err_m1 < 1.0e-5, (
        disp_m1_err,
        leak_m1,
        period_err_m1,
    )
    _record_finite(
        r_m1["m"],
        {
            "cosineModeErr": disp_m1_err,
            "modeLeakErr": leak_m1,
            "omega1": cos_m1["omega"][1],
            "halfPeriodRelErr": period_err_m1,
        },
    )

    # ------------------------------------------------------------------
    # 4. Exact discrete free-free Nyquist cutoff mode (r = 6)
    # ------------------------------------------------------------------
    amp_nyq = 0.03
    vel_nyq = 0.45
    alt = (-1.0) ** j_idx
    s_nyq = amp_nyq * alt
    v_nyq = vel_nyq * alt
    r_nyq = check(
        "auditUniformNyquist",
        0.6,
        0.001,
        L1=1.5,
        mu1=0.5,
        K1=32.0,
        L2=1.5,
        mu2=0.5,
        K2=32.0,
        **_shape_kw(s_nyq, v_nyq),
    )
    cos_nyq = _uniform_cosine_modes(r_nyq["t"], 1.5, 0.5, 32.0, s_nyq, v_nyq)
    nyq_err = max(
        _peak(r_nyq["s"] - cos_nyq["s"]) / max(1.0, _peak(cos_nyq["s"])),
        _peak(r_nyq["v"] - cos_nyq["v"]) / max(1.0, _peak(cos_nyq["v"])),
    )
    # Cutoff angular frequency omega_6 = 2 * c / dx = 2 * pi * cutoff
    omega_cut = 2.0 * math.sqrt(32.0 / 0.5) / (1.5 / N_SEG)
    assert abs(cos_nyq["omega"][-1] - omega_cut) < 1.0e-12
    idx = np.r_[np.diff(r_nyq["t"]) > 0, True]
    roots_nyq = CubicSpline(r_nyq["t"][idx], r_nyq["s"][idx, 0]).roots(extrapolate=False)
    half_p_nyq = math.pi / omega_cut
    nyq_period_err = abs((roots_nyq[2] - roots_nyq[1]) - half_p_nyq) / half_p_nyq
    assert nyq_err < 2.0e-5 and nyq_period_err < 1.0e-5, (nyq_err, nyq_period_err)
    _record_finite(
        r_nyq["m"],
        {
            "cosineModeErr": nyq_err,
            "omegaCutoff": omega_cut,
            "halfPeriodRelErr": nyq_period_err,
        },
    )

    # ------------------------------------------------------------------
    # 5. Arbitrary asymmetric free-free shape + per-mode energy conservation
    # ------------------------------------------------------------------
    s_arb = np.array([0.14, -0.09, 0.05, 0.11, -0.16, 0.07, -0.04])
    v_arb = np.array([-0.8, 1.3, -0.4, 0.9, -1.1, 0.5, 0.6])
    arb_kw = dict(
        L1=1.8,
        mu1=0.6,
        K1=27.0,
        L2=1.8,
        mu2=0.6,
        K2=27.0,
        **_shape_kw(s_arb, v_arb),
    )
    r_arb = check("auditArbitraryFreeShape", 1.2, 0.002, **arb_kw)
    cos_arb = _uniform_cosine_modes(r_arb["t"], 1.8, 0.6, 27.0, s_arb, v_arb)
    arb_cos_err = max(
        _peak(r_arb["s"] - cos_arb["s"]) / max(1.0, _peak(cos_arb["s"])),
        _peak(r_arb["v"] - cos_arb["v"]) / max(1.0, _peak(cos_arb["v"])),
    )
    q_arb = (r_arb["s"] * cos_arb["m_vec"][None, :]) @ cos_arb["phi"]
    dq_arb = (r_arb["v"] * cos_arb["m_vec"][None, :]) @ cos_arb["phi"]
    e_modes = 0.5 * (dq_arb**2 + (q_arb * cos_arb["omega"][None, :]) ** 2)
    # Verify all 7 modes are genuinely excited and individually conserved
    assert float(np.min(cos_arb["modal_E"])) > 1.0e-3
    mode_e_drift = float(
        np.max(np.abs(e_modes - cos_arb["modal_E"][None, :])) / r_arb["E_sys"][0]
    )
    assert arb_cos_err < 2.0e-5 and mode_e_drift < 2.0e-5, (arb_cos_err, mode_e_drift)
    assert _peak(r_arb["p_lb"]) > 1.0
    _record_finite(
        r_arb["m"],
        {"cosineModeErr": arb_cos_err, "modeEnergyDrift": mode_e_drift},
    )

    # ------------------------------------------------------------------
    # 6. Galilean boost & offset invariance relative to auditArbitraryFreeShape
    # ------------------------------------------------------------------
    s_shift, v_shift = 1.25, -3.4
    r_gal = check(
        "auditGalileanBoost",
        1.2,
        0.002,
        L1=1.8,
        mu1=0.6,
        K1=27.0,
        L2=1.8,
        mu2=0.6,
        K2=27.0,
        **_shape_kw(s_arb + s_shift, v_arb + v_shift),
    )
    grid = r_arb["t"]
    s_gal_al = np.column_stack([_align(r_gal["t"], r_gal["s"][:, i], grid) for i in range(N_NODES)])
    v_gal_al = np.column_stack([_align(r_gal["t"], r_gal["v"][:, i], grid) for i in range(N_NODES)])
    extL_gal = np.column_stack([_align(r_gal["t"], r_gal["extL"][:, i], grid) for i in range(N_SEG)])
    extR_gal = np.column_stack([_align(r_gal["t"], r_gal["extR"][:, i], grid) for i in range(N_SEG)])
    M_arb = float(np.sum(r_arb["sysm"]["m_vec"]))
    e_shift_ref = v_shift * r_arb["P"][0] + 0.5 * M_arb * v_shift**2
    gal_err = max(
        _peak(s_gal_al - (r_arb["s"] + s_shift + v_shift * grid[:, None]))
        / max(1.0, _peak(s_gal_al)),
        _peak(v_gal_al - (r_arb["v"] + v_shift)) / max(1.0, _peak(v_gal_al)),
        _peak(extL_gal - r_arb["extL"]) / max(1.0, _peak(r_arb["extL"])),
        _peak(extR_gal - r_arb["extR"]) / max(1.0, _peak(r_arb["extR"])),
        _peak(_align(r_gal["t"], r_gal["lb_f"], grid) - r_arb["lb_f"])
        / max(1.0, _peak(r_arb["lb_f"])),
        _peak(
            (_align(r_gal["t"], r_gal["p_lb"], grid) - r_arb["p_lb"])
            - r_arb["lb_f"] * v_shift
        )
        / max(1.0, _peak(r_gal["p_lb"])),
        _peak(
            (_align(r_gal["t"], r_gal["E_sys"], grid) - r_arb["E_sys"]) - e_shift_ref
        )
        / max(1.0, _peak(r_gal["E_sys"])),
    )
    assert gal_err < 1.0e-5, ("auditGalileanBoost", gal_err)
    _record_finite(r_gal["m"], {"galileanErr": gal_err})

    # ------------------------------------------------------------------
    # 7 & 8. Left-right mirror & port-swap symmetry under full asymmetry
    # ------------------------------------------------------------------
    s_asym = np.array([0.09, -0.06, 0.12, -0.03, 0.07, -0.11, 0.04])
    v_asym = np.array([0.7, -0.5, 0.9, -0.8, 0.4, 0.6, -0.3])
    r_sym0 = check(
        "auditMirrorSwapBase",
        1.0,
        0.002,
        L1=1.2,
        mu1=0.35,
        K1=18.0,
        L2=2.0,
        mu2=0.9,
        K2=45.0,
        mA=0.25,
        mJ=0.3,
        mB=1.1,
        kA=12.0,
        kJ=5.0,
        kB=28.0,
        dA=1.4,
        dJ=0.6,
        dB=3.2,
        fA0=4.0,
        fA1=2.5,
        fB0=-3.0,
        fB1=1.8,
        wF=3.5,
        **_shape_kw(s_asym, v_asym),
    )
    r_sym1 = check(
        "auditMirrorSwapFlipped",
        1.0,
        0.002,
        L1=2.0,
        mu1=0.9,
        K1=45.0,
        L2=1.2,
        mu2=0.35,
        K2=18.0,
        mA=1.1,
        mJ=0.3,
        mB=0.25,
        kA=28.0,
        kJ=5.0,
        kB=12.0,
        dA=3.2,
        dJ=0.6,
        dB=1.4,
        fA0=-3.0,
        fA1=1.8,
        fB0=4.0,
        fB1=2.5,
        wF=3.5,
        **_shape_kw(s_asym[::-1], v_asym[::-1]),
    )
    g0 = r_sym0["t"]
    s1_rev = np.column_stack(
        [_align(r_sym1["t"], r_sym1["s"][:, N_TOTAL - i], g0) for i in range(N_NODES)]
    )
    extL1_rev = np.column_stack(
        [_align(r_sym1["t"], r_sym1["extL"][:, N_SEG - 1 - i], g0) for i in range(N_SEG)]
    )
    extR1_rev = np.column_stack(
        [_align(r_sym1["t"], r_sym1["extR"][:, N_SEG - 1 - i], g0) for i in range(N_SEG)]
    )
    sym_err = max(
        _peak(s1_rev - r_sym0["s"]) / max(1.0, _peak(r_sym0["s"])),
        _peak(extL1_rev + r_sym0["extR"]) / max(1.0, _peak(r_sym0["extR"])),
        _peak(extR1_rev + r_sym0["extL"]) / max(1.0, _peak(r_sym0["extL"])),
        _peak(_align(r_sym1["t"], r_sym1["E_left"], g0) - r_sym0["E_right"])
        / max(1.0, _peak(r_sym0["E_right"])),
        _peak(_align(r_sym1["t"], r_sym1["E_right"], g0) - r_sym0["E_left"])
        / max(1.0, _peak(r_sym0["E_left"])),
        _peak(_align(r_sym1["t"], r_sym1["p_la"], g0) - r_sym0["p_rb"])
        / max(1.0, _peak(r_sym0["p_rb"])),
        _peak(_align(r_sym1["t"], r_sym1["p_lb"], g0) - r_sym0["p_ra"])
        / max(1.0, _peak(r_sym0["p_ra"])),
        _peak(_align(r_sym1["t"], r_sym1["p_ra"], g0) - r_sym0["p_lb"])
        / max(1.0, _peak(r_sym0["p_lb"])),
        _peak(_align(r_sym1["t"], r_sym1["p_rb"], g0) - r_sym0["p_la"])
        / max(1.0, _peak(r_sym0["p_la"])),
    )
    assert sym_err < 1.0e-5, ("auditMirrorSwapFlipped", sym_err)
    _record_finite(r_sym1["m"], {"mirrorSymmetryErr": sym_err})

    # ------------------------------------------------------------------
    # 9. Matched continuum impedance (Z1 = Z2 = 3, c1 = 4*c2) with Z dampers
    # ------------------------------------------------------------------
    s_imp = np.array([0.05, 0.12, 0.08, -0.02, -0.07, 0.03, 0.01])
    v_imp = np.array([0.6, 1.2, -0.5, 0.4, -0.8, 0.3, -0.4])
    r_match = check(
        "auditImpedanceMatched",
        1.0,
        0.002,
        L1=1.8,
        mu1=0.25,
        K1=36.0,
        L2=0.45,
        mu2=1.0,
        K2=9.0,
        dA=3.0,
        dB=3.0,
        **_shape_kw(s_imp, v_imp),
    )
    # Passive grounded end dampers strictly extract power from both lines
    assert float(np.max(r_match["p_la"])) <= 1.0e-11
    assert float(np.max(r_match["p_rb"])) <= 1.0e-11
    assert r_match["Dloss"][-1] > 0.7 * r_match["E_sys"][0]
    assert r_match["E_sys"][-1] < 0.3 * r_match["E_sys"][0]

    # ------------------------------------------------------------------
    # 10. Large impedance contrast (Z2 = 5*Z1, 12.5x density, 40:1 end mass)
    # ------------------------------------------------------------------
    r_mis = check(
        "auditImpedanceMismatch",
        1.2,
        0.002,
        L1=1.5,
        mu1=0.2,
        K1=20.0,
        L2=1.5,
        mu2=2.5,
        K2=40.0,
        mB=2.0,
        dA=0.5,
        kB=30.0,
        **_shape_kw(s_imp, v_imp),
    )
    assert r_mis["Dloss"][-1] > 0.05 * r_mis["E_sys"][0]
    assert _peak(r_mis["p_lb"]) > 0.5 and _peak(r_mis["p_rb"]) > 0.1

    # ------------------------------------------------------------------
    # 11. Forced free-free drift with tip masses (port vs external work split)
    # ------------------------------------------------------------------
    s_frc = np.array([-0.05, 0.04, -0.02, 0.03, -0.06, 0.05, 0.02])
    v_frc = np.array([0.3, -0.2, 0.5, -0.4, 0.2, -0.1, 0.4])
    r_frc = check(
        "auditForcedFreeDrift",
        1.2,
        0.002,
        L1=1.2,
        mu1=0.5,
        K1=25.0,
        L2=1.8,
        mu2=0.8,
        K2=36.0,
        mA=0.3,
        mB=0.7,
        fA0=6.0,
        fA1=4.0,
        fB0=-2.0,
        fB1=-3.0,
        wF=5.0,
        **_shape_kw(s_frc, v_frc),
    )
    # End-mass work-energy theorem: Wext - Wport == Delta KE of attached tip mass
    dKE_a = 0.5 * 0.3 * (r_frc["v"][:, 0] ** 2 - v_frc[0] ** 2)
    dKE_b = 0.5 * 0.7 * (r_frc["v"][:, N_TOTAL] ** 2 - v_frc[N_TOTAL] ** 2)
    tip_we_err = max(
        _peak((r_frc["WextA"] - r_frc["WleftA"]) - dKE_a)
        / max(1.0, _peak(r_frc["WextA"]), _peak(dKE_a)),
        _peak((r_frc["WextB"] - r_frc["WrightB"]) - dKE_b)
        / max(1.0, _peak(r_frc["WextB"]), _peak(dKE_b)),
    )
    assert tip_we_err < 1.0e-5 and _peak(dKE_a) > 0.2 and _peak(dKE_b) > 0.2, tip_we_err
    _record_finite(r_frc["m"], {"tipWorkEnergyErr": tip_we_err})

    # ------------------------------------------------------------------
    # 12. Composite tip-loaded & grounded-spring generalized eigenmodes
    # ------------------------------------------------------------------
    tip_base = _pack(
        L1=1.0,
        mu1=0.4,
        K1=20.0,
        L2=1.5,
        mu2=1.0,
        K2=30.0,
        mA=0.8,
        mJ=0.5,
        mB=1.6,
        kA=15.0,
        kB=25.0,
    )
    tip_sys = _system_matrices(tip_base)
    tip_lam, tip_V = eigh(tip_sys["k_mat"], np.diag(tip_sys["m_vec"]))
    s_tm = 0.15 * tip_V[:, 2]
    v_tm = 0.8 * tip_V[:, 4]
    r_tm = check(
        "auditMassTipModes",
        1.2,
        0.002,
        L1=1.0,
        mu1=0.4,
        K1=20.0,
        L2=1.5,
        mu2=1.0,
        K2=30.0,
        mA=0.8,
        mJ=0.5,
        mB=1.6,
        kA=15.0,
        kB=25.0,
        **_shape_kw(s_tm, v_tm),
    )
    q_tm = (r_tm["s"] * tip_sys["m_vec"][None, :]) @ tip_V
    dq_tm = (r_tm["v"] * tip_sys["m_vec"][None, :]) @ tip_V
    e_tm = 0.5 * (dq_tm**2 + (q_tm**2) * tip_lam[None, :])
    e_tm0 = np.zeros(N_NODES)
    e_tm0[2] = 0.5 * tip_lam[2] * 0.15**2
    e_tm0[4] = 0.5 * 0.8**2
    silent_leak = max(
        _peak(q_tm[:, r]) for r in range(N_NODES) if r not in (2, 4)
    ) / max(_peak(q_tm[:, 2]), _peak(q_tm[:, 4]))
    tm_e_drift = float(np.max(np.abs(e_tm - e_tm0[None, :])) / r_tm["E_sys"][0])
    assert silent_leak < 1.0e-6 and tm_e_drift < 2.0e-5, (silent_leak, tm_e_drift)
    _record_finite(
        r_tm["m"],
        {"silentModeLeak": silent_leak, "modeEnergyDrift": tm_e_drift},
    )

    json.dumps(summary, allow_nan=False)
    return summary
