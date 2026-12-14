"""Independent quantitative qualification audit for Sollab.Fluids.sharedLevel.

Exposes ``audit(run)`` calling ``t, y, m = run("Audit", tag, 1, 0.5, **params)``
against top-level ``Audit`` (fixed ``n = 3`` prism arrays with scalar overridable
SI parameters) and mutating ``m`` in place with finite JSON-serializable metrics.

Controls verified across 18 unique alphanumeric ``audit*`` cases:
- Dual independent exact-rational oracles in ``fractions.Fraction``: exact
  piecewise-linear slab inversion cross-checked against 90-step exact bisection
  on the integral volume balance ``A*h - sum(B_i * clip(h - z_i, 0, H_i)) = V``.
- Pointwise volume conservation, draft constitutive clipping, bounds, and
  stationarity across output rows.
- Full regime coverage: empty vessel (``V = 0`` with floor contact), strictly
  dry below all prisms, mixed submerged/partial/dry, simultaneous triple partial
  with unsorted clearances and tops, unbounded high submergence (no rim), and
  strictly nested prism intervals.
- Exact permutation invariance (cyclic and reversal permutations across both
  all-partial and mixed-regime geometries).
- Exact B3 ``Sollab.Fluids.draftAt`` reductions: identical-pose footprint
  splitting, contiguous vertical stacking, and active prism with fully submerged
  and dry spectator prisms.
- Coincident and near-coincident boundaries: exact triple knot hit
  (``z1 + H1 = z2 = z3``), exact shared triple top hit with dual floor bases,
  and micro-separated knots (``1e-9 m``) with ``h`` inside the micro-slab.
- Near-crowding conditioning (``1 - sum(B)/A = 1e-6`` and ``1e-5``): active
  triple-overlap level, paired volume-perturbation conditioning slope
  ``dh/dV = 1 / (A - sum(B))``, and high-contrast exit from a tight neck.
- Combined dimensional area/length scaling and floor-slab vertical shift
  invariance.
"""

from fractions import Fraction
import json
import math

import numpy as np

N_PRISMS = 3
PARAMS = ("A", "V", "B1", "B2", "B3", "H1", "H2", "H3", "z1", "z2", "z3")


def _clean_float(val):
    fval = float(val)
    assert math.isfinite(fval), f"Non-finite value: {val!r}"
    return 0.0 if fval == 0.0 else fval


def _pack(**kw):
    """Validate and normalize all eleven explicit Audit parameters."""
    if set(kw) != set(PARAMS):
        missing = sorted(set(PARAMS) - set(kw))
        extra = sorted(set(kw) - set(PARAMS))
        raise ValueError(f"Audit parameter mismatch: missing={missing}, extra={extra}")
    packed = {name: _clean_float(kw[name]) for name in PARAMS}
    A = Fraction(packed["A"])
    V = Fraction(packed["V"])
    B = [Fraction(packed[f"B{i}"]) for i in (1, 2, 3)]
    H = [Fraction(packed[f"H{i}"]) for i in (1, 2, 3)]
    z = [Fraction(packed[f"z{i}"]) for i in (1, 2, 3)]
    assert A > 0 and V >= 0, (packed["A"], packed["V"])
    assert all(b > 0 for b in B), B
    assert all(hh > 0 for hh in H), H
    assert all(zi >= 0 for zi in z), z
    assert sum(B) < A, (sum(B), A)
    return packed


def _record_finite(m, updates):
    """Mutate ``m`` in place with finite JSON-serializable numeric metrics."""
    for key, val in updates.items():
        if isinstance(val, (list, tuple)):
            m[key] = [_clean_float(v) for v in val]
        else:
            m[key] = _clean_float(val)


def _volume_at_exact(h, A, B, H, z):
    """Exact liquid volume below elevation ``h`` in ``Fraction`` arithmetic."""
    return A * h - sum(
        B[i] * min(H[i], max(Fraction(0), h - z[i])) for i in range(N_PRISMS)
    )


def _exact_slab_oracle(p):
    """Exact rational piecewise-linear slab inversion for sharedLevel."""
    A = Fraction(p["A"])
    V = Fraction(p["V"])
    B = [Fraction(p[f"B{i}"]) for i in (1, 2, 3)]
    H = [Fraction(p[f"H{i}"]) for i in (1, 2, 3)]
    z = [Fraction(p[f"z{i}"]) for i in (1, 2, 3)]
    tops = [z[i] + H[i] for i in range(N_PRISMS)]

    if V == 0:
        h = Fraction(0)
    else:
        knots = sorted({Fraction(0), *z, *tops})
        v_cum = Fraction(0)
        h = None
        for y0, y1 in zip(knots[:-1], knots[1:]):
            a_liq = A - sum(
                B[i] for i in range(N_PRISMS) if z[i] <= y0 and tops[i] >= y1
            )
            assert a_liq > 0
            dv = a_liq * (y1 - y0)
            if v_cum + dv >= V:
                h = y0 + (V - v_cum) / a_liq
                break
            v_cum += dv
        if h is None:
            h = knots[-1] + (V - v_cum) / A

    d = [min(H[i], max(Fraction(0), h - z[i])) for i in range(N_PRISMS)]
    assert A * h - sum(B[i] * d[i] for i in range(N_PRISMS)) == V

    # Exact one-sided liquid cross-sectional areas at h (handles knot hits cleanly).
    a_plus = A - sum(B[i] for i in range(N_PRISMS) if z[i] <= h < tops[i])
    if h == 0:
        a_minus = a_plus
    else:
        a_minus = A - sum(B[i] for i in range(N_PRISMS) if z[i] < h <= tops[i])
    assert a_plus > 0 and a_minus > 0
    a_min = min(a_minus, a_plus)
    kappa = float(A / a_min)
    return h, d, kappa


def _exact_bisect_oracle(p, iters=90):
    """Independent exact-rational bisection on the integral volume balance."""
    A = Fraction(p["A"])
    V = Fraction(p["V"])
    B = [Fraction(p[f"B{i}"]) for i in (1, 2, 3)]
    H = [Fraction(p[f"H{i}"]) for i in (1, 2, 3)]
    z = [Fraction(p[f"z{i}"]) for i in (1, 2, 3)]

    lo = V / A
    hi = (V + sum(B[i] * H[i] for i in range(N_PRISMS))) / A
    assert _volume_at_exact(lo, A, B, H, z) <= V <= _volume_at_exact(hi, A, B, H, z)
    for _ in range(iters):
        mid = (lo + hi) / 2
        if _volume_at_exact(mid, A, B, H, z) < V:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def _b3_draft_at_exact(u, fraction, H, z):
    """Independent B3 ``Sollab.Fluids.draftAt`` formula in exact ``Fraction``."""
    assert u >= 0 and Fraction(0) <= fraction < Fraction(1) and H > 0 and z >= 0
    d = min(H, max(Fraction(0), (u - z) / (Fraction(1) - fraction)))
    h = u + fraction * d
    return h, d


def _permute_params(p, order):
    """Reorder prisms according to 1-based tuple ``order`` (e.g. ``(3, 1, 2)``)."""
    assert sorted(order) == [1, 2, 3]
    out = {"A": p["A"], "V": p["V"]}
    for dst, src in enumerate(order, start=1):
        out[f"B{dst}"] = p[f"B{src}"]
        out[f"H{dst}"] = p[f"H{src}"]
        out[f"z{dst}"] = p[f"z{src}"]
    return _pack(**out)


def audit(run):
    """Run the independent C4 qualification suite against top-level ``Audit``."""
    seen = set()
    summary = {}

    def probe(tag, p):
        assert tag.startswith("audit") and tag.isalnum() and tag not in seen, tag
        seen.add(tag)

        t, y, m = run("Audit", tag, 1, 0.5, **p)
        t = np.asarray(t, dtype=float)
        h_vec = np.asarray(y("h"), dtype=float)
        d_vecs = [np.asarray(y(f"d[{i}]"), dtype=float) for i in (1, 2, 3)]

        assert len(t) >= 2 and h_vec.shape == t.shape, (tag, t.shape, h_vec.shape)
        assert all(dv.shape == t.shape for dv in d_vecs), (tag, [dv.shape for dv in d_vecs])
        assert np.isfinite(h_vec).all() and all(np.isfinite(dv).all() for dv in d_vecs), tag

        h_ex, d_ex, kappa = _exact_slab_oracle(p)
        h_bis = _exact_bisect_oracle(p)
        oracle_gap = abs(float(h_ex - h_bis))
        assert oracle_gap <= 1.0e-20 * max(1.0, float(h_ex)), (tag, oracle_gap)

        h_ref = float(h_ex)
        d_ref = np.array([float(v) for v in d_ex], dtype=float)
        B_arr = np.array([p["B1"], p["B2"], p["B3"]], dtype=float)
        H_arr = np.array([p["H1"], p["H2"], p["H3"]], dtype=float)
        z_arr = np.array([p["z1"], p["z2"], p["z3"]], dtype=float)

        drift = max(float(np.ptp(h_vec)), *(float(np.ptp(dv)) for dv in d_vecs))
        h_err = float(np.max(np.abs(h_vec - h_ref)))
        d_err = max(
            float(np.max(np.abs(d_vecs[i] - d_ref[i]))) for i in range(N_PRISMS)
        )

        # Pointwise physical laws directly on simulator outputs.
        vol_calc = p["A"] * h_vec - sum(B_arr[i] * d_vecs[i] for i in range(N_PRISMS))
        vol_res = float(np.max(np.abs(vol_calc - p["V"])))
        draft_constit_err = max(
            float(np.max(np.abs(d_vecs[i] - np.clip(h_vec - z_arr[i], 0.0, H_arr[i]))))
            for i in range(N_PRISMS)
        )

        tol_h = (
            1.0e-15
            if h_ref == 0.0
            else max(1.0e-15, (1.0e-11 + 1.0e-13 * kappa) * h_ref)
        )
        tol_vol = max(1.0e-15, 1.0e-11 * max(p["V"], p["A"] * h_ref))
        tol_constit = 1.0e-12 * max(1.0, h_ref, float(np.max(H_arr)))

        assert float(np.min(h_vec)) >= -1.0e-15, (tag, float(np.min(h_vec)))
        for i in range(N_PRISMS):
            assert float(np.min(d_vecs[i])) >= -1.0e-15, (tag, i, float(np.min(d_vecs[i])))
            assert float(np.max(d_vecs[i])) <= H_arr[i] + tol_constit, (
                tag,
                i,
                float(np.max(d_vecs[i])),
                H_arr[i],
            )
        assert drift <= max(1.0e-15, tol_h), (tag, "drift", drift, tol_h)
        assert h_err <= tol_h and d_err <= tol_h, (tag, "oracle", h_err, d_err, tol_h)
        assert vol_res <= tol_vol, (tag, "volume", vol_res, tol_vol)
        assert draft_constit_err <= tol_constit, (tag, "constit", draft_constit_err)

        h_val = float(h_vec[-1])
        d_val = np.array([float(d_vecs[i][-1]) for i in range(N_PRISMS)], dtype=float)
        _record_finite(
            m,
            {
                "h": h_val,
                "d": d_val.tolist(),
                "hRef": h_ref,
                "dRef": d_ref.tolist(),
                "hErr": h_err,
                "dErr": d_err,
                "volumeResidual": vol_res,
                "draftConstitErr": draft_constit_err,
                "oracleGap": oracle_gap,
                "drift": drift,
                "kappa": kappa,
            },
        )
        summary[tag] = m
        return {"p": p, "m": m, "h": h_val, "d": d_val, "h_ex": h_ex, "d_ex": d_ex}

    # ------------------------------------------------------------------
    # 1. Empty vessel (V = 0) including a floor-resting prism (z1 = 0)
    # ------------------------------------------------------------------
    p_empty = _pack(
        A=0.8,
        V=0.0,
        B1=0.15,
        B2=0.25,
        B3=0.10,
        H1=0.20,
        H2=0.30,
        H3=0.25,
        z1=0.0,
        z2=0.05,
        z3=0.15,
    )
    r_empty = probe("auditEmptyVessel", p_empty)
    assert abs(r_empty["h"]) <= 1.0e-15 and float(np.max(np.abs(r_empty["d"]))) <= 1.0e-15

    # ------------------------------------------------------------------
    # 2. All prisms strictly dry above a positive free surface (0 < h < min z)
    # ------------------------------------------------------------------
    p_dry = _pack(
        A=0.5,
        V=0.03,
        B1=0.10,
        B2=0.12,
        B3=0.08,
        H1=0.15,
        H2=0.20,
        H3=0.18,
        z1=0.10,
        z2=0.14,
        z3=0.22,
    )
    r_dry = probe("auditAllDryBelow", p_dry)
    assert 0.0 < r_dry["h"] < min(p_dry["z1"], p_dry["z2"], p_dry["z3"])
    assert float(np.max(np.abs(r_dry["d"]))) <= 1.0e-15

    # ------------------------------------------------------------------
    # 3. Mixed regimes: prism 1 submerged, prism 2 partial, prism 3 dry
    # ------------------------------------------------------------------
    p_mixed = _pack(
        A=1.0,
        V=0.20,
        B1=0.20,
        B2=0.25,
        B3=0.15,
        H1=0.10,
        H2=0.25,
        H3=0.20,
        z1=0.02,
        z2=0.10,
        z3=0.40,
    )
    r_mixed = probe("auditMixedRegimes", p_mixed)
    assert abs(r_mixed["d"][0] - p_mixed["H1"]) < 1.0e-12
    assert 0.05 < r_mixed["d"][1] < p_mixed["H2"] - 0.05
    assert abs(r_mixed["d"][2]) <= 1.0e-15

    # ------------------------------------------------------------------
    # 4. Simultaneous triple partial with unsorted clearances and tops
    # ------------------------------------------------------------------
    p_triple = _pack(
        A=1.2,
        V=0.15,
        B1=0.22,
        B2=0.31,
        B3=0.19,
        H1=0.30,
        H2=0.25,
        H3=0.40,
        z1=0.08,
        z2=0.02,
        z3=0.05,
    )
    r_triple = probe("auditTriplePartial", p_triple)
    for i, key in enumerate(("H1", "H2", "H3")):
        assert 0.05 < r_triple["d"][i] < p_triple[key] - 0.02

    # ------------------------------------------------------------------
    # 5. All prisms submerged far below free surface (unbounded, no rim)
    # ------------------------------------------------------------------
    p_high = _pack(
        A=0.6,
        V=1.8,
        B1=0.12,
        B2=0.18,
        B3=0.09,
        H1=0.15,
        H2=0.22,
        H3=0.10,
        z1=0.04,
        z2=0.0,
        z3=0.12,
    )
    r_high = probe("auditAllSubmergedHigh", p_high)
    arch_h = (
        p_high["V"]
        + p_high["B1"] * p_high["H1"]
        + p_high["B2"] * p_high["H2"]
        + p_high["B3"] * p_high["H3"]
    ) / p_high["A"]
    arch_err = abs(r_high["h"] - arch_h)
    assert r_high["h"] > 3.0 and arch_err < 1.0e-12
    for i, key in enumerate(("H1", "H2", "H3")):
        assert abs(r_high["d"][i] - p_high[key]) < 1.0e-12
    _record_finite(r_high["m"], {"archimedesErr": arch_err})

    # ------------------------------------------------------------------
    # 6. Permutation invariance: cyclic shift (3, 1, 2) on triple partial
    # ------------------------------------------------------------------
    p_cyc = _permute_params(p_triple, (3, 1, 2))
    r_cyc = probe("auditPermuteCyclic", p_cyc)
    cyc_err = max(
        abs(r_cyc["h"] - r_triple["h"]),
        float(
            np.max(
                np.abs(
                    r_cyc["d"]
                    - np.array([r_triple["d"][2], r_triple["d"][0], r_triple["d"][1]])
                )
            )
        ),
    )
    assert cyc_err < 1.0e-12, cyc_err
    _record_finite(r_cyc["m"], {"permErr": cyc_err})

    # ------------------------------------------------------------------
    # 7. Permutation invariance: reversal (3, 2, 1) on mixed regimes
    # ------------------------------------------------------------------
    p_swap = _permute_params(p_mixed, (3, 2, 1))
    r_swap = probe("auditPermuteSwapMixed", p_swap)
    swap_err = max(
        abs(r_swap["h"] - r_mixed["h"]),
        float(np.max(np.abs(r_swap["d"] - r_mixed["d"][::-1]))),
    )
    assert swap_err < 1.0e-12, swap_err
    _record_finite(r_swap["m"], {"permErr": swap_err})

    # ------------------------------------------------------------------
    # 8. Strictly nested vertical intervals (z1 < z2 < z2+H2 < z1+H1)
    # ------------------------------------------------------------------
    p_nested = _pack(
        A=1.0,
        V=0.1835,
        B1=0.25,
        B2=0.30,
        B3=0.20,
        H1=0.40,
        H2=0.10,
        H3=0.30,
        z1=0.05,
        z2=0.12,
        z3=0.18,
    )
    r_nested = probe("auditNestedIntervals", p_nested)
    assert 0.1 < r_nested["d"][0] < p_nested["H1"] - 0.1
    assert abs(r_nested["d"][1] - p_nested["H2"]) < 1.0e-12
    assert 0.05 < r_nested["d"][2] < p_nested["H3"] - 0.1

    # ------------------------------------------------------------------
    # 9. B3 reduction: identical-pose footprint splitting (B1 + B2 + B3)
    # ------------------------------------------------------------------
    p_b3_split = _pack(
        A=0.8,
        V=0.16,
        B1=0.07,
        B2=0.19,
        B3=0.14,
        H1=0.30,
        H2=0.30,
        H3=0.30,
        z1=0.06,
        z2=0.06,
        z3=0.06,
    )
    r_b3_split = probe("auditB3IdenticalSplit", p_b3_split)
    A_s = Fraction(p_b3_split["A"])
    b_tot = (
        Fraction(p_b3_split["B1"])
        + Fraction(p_b3_split["B2"])
        + Fraction(p_b3_split["B3"])
    )
    h_b3_s, d_b3_s = _b3_draft_at_exact(
        Fraction(p_b3_split["V"]) / A_s,
        b_tot / A_s,
        Fraction(p_b3_split["H1"]),
        Fraction(p_b3_split["z1"]),
    )
    b3_split_err = max(
        abs(r_b3_split["h"] - float(h_b3_s)),
        float(np.max(np.abs(r_b3_split["d"] - float(d_b3_s)))),
    )
    assert b3_split_err < 1.0e-12, b3_split_err
    _record_finite(r_b3_split["m"], {"b3Err": b3_split_err})

    # ------------------------------------------------------------------
    # 10. B3 reduction: contiguous equal-footprint vertical stack
    # ------------------------------------------------------------------
    p_b3_stack = _pack(
        A=1.0,
        V=0.22,
        B1=0.25,
        B2=0.25,
        B3=0.25,
        H1=0.10,
        H2=0.15,
        H3=0.12,
        z1=0.04,
        z2=0.14,
        z3=0.29,
    )
    r_b3_stack = probe("auditB3VerticalStack", p_b3_stack)
    A_st = Fraction(p_b3_stack["A"])
    H_tot = (
        Fraction(p_b3_stack["H1"])
        + Fraction(p_b3_stack["H2"])
        + Fraction(p_b3_stack["H3"])
    )
    h_b3_st, d_b3_st = _b3_draft_at_exact(
        Fraction(p_b3_stack["V"]) / A_st,
        Fraction(p_b3_stack["B1"]) / A_st,
        H_tot,
        Fraction(p_b3_stack["z1"]),
    )
    b3_stack_err = max(
        abs(r_b3_stack["h"] - float(h_b3_st)),
        abs(float(np.sum(r_b3_stack["d"])) - float(d_b3_st)),
    )
    assert abs(r_b3_stack["d"][0] - p_b3_stack["H1"]) < 1.0e-12
    assert 0.05 < r_b3_stack["d"][1] < p_b3_stack["H2"]
    assert abs(r_b3_stack["d"][2]) <= 1.0e-15
    assert b3_stack_err < 1.0e-12, b3_stack_err
    _record_finite(r_b3_stack["m"], {"b3Err": b3_stack_err})

    # ------------------------------------------------------------------
    # 11. B3 reduction: active prism with submerged and dry spectators
    # ------------------------------------------------------------------
    p_b3_spec = _pack(
        A=0.4,
        V=0.07,
        B1=0.12,
        B2=0.08,
        B3=0.10,
        H1=0.20,
        H2=0.05,
        H3=0.15,
        z1=0.10,
        z2=0.0,
        z3=0.50,
    )
    r_b3_spec = probe("auditB3Spectators", p_b3_spec)
    A_sp = Fraction(p_b3_spec["A"])
    u_eff = (
        Fraction(p_b3_spec["V"])
        + Fraction(p_b3_spec["B2"]) * Fraction(p_b3_spec["H2"])
    ) / A_sp
    h_b3_sp, d_b3_sp = _b3_draft_at_exact(
        u_eff,
        Fraction(p_b3_spec["B1"]) / A_sp,
        Fraction(p_b3_spec["H1"]),
        Fraction(p_b3_spec["z1"]),
    )
    b3_spec_err = max(
        abs(r_b3_spec["h"] - float(h_b3_sp)),
        abs(r_b3_spec["d"][0] - float(d_b3_sp)),
        abs(r_b3_spec["d"][1] - p_b3_spec["H2"]),
        abs(r_b3_spec["d"][2]),
    )
    assert b3_spec_err < 1.0e-12, b3_spec_err
    _record_finite(r_b3_spec["m"], {"b3Err": b3_spec_err})

    # ------------------------------------------------------------------
    # 12. Coincident boundaries: exact hit on triple knot z1+H1 = z2 = z3
    # ------------------------------------------------------------------
    p_knot = _pack(
        A=1.0,
        V=0.17,
        B1=0.20,
        B2=0.30,
        B3=0.25,
        H1=0.15,
        H2=0.20,
        H3=0.10,
        z1=0.05,
        z2=0.20,
        z3=0.20,
    )
    r_knot = probe("auditCoincidentExactKnot", p_knot)
    assert abs(r_knot["h"] - 0.20) < 1.0e-12
    assert abs(r_knot["d"][0] - p_knot["H1"]) < 1.0e-12
    assert abs(r_knot["d"][1]) < 1.0e-12 and abs(r_knot["d"][2]) < 1.0e-12

    # ------------------------------------------------------------------
    # 13. Coincident boundaries: exact hit on triple shared top with dual z=0
    # ------------------------------------------------------------------
    p_top = _pack(
        A=1.0,
        V=0.1025,
        B1=0.20,
        B2=0.30,
        B3=0.15,
        H1=0.25,
        H2=0.25,
        H3=0.15,
        z1=0.0,
        z2=0.0,
        z3=0.10,
    )
    r_top = probe("auditCoincidentSharedTop", p_top)
    assert abs(r_top["h"] - 0.25) < 1.0e-12
    for i, key in enumerate(("H1", "H2", "H3")):
        assert abs(r_top["d"][i] - p_top[key]) < 1.0e-12

    # ------------------------------------------------------------------
    # 14. Near-coincident boundaries separated by 1e-9 m (h inside micro-slab)
    # ------------------------------------------------------------------
    p_micro = _pack(
        A=1.0,
        V=0.10 + 0.975e-9,
        B1=0.25,
        B2=0.30,
        B3=0.20,
        H1=0.20,
        H2=0.20,
        H3=0.20,
        z1=0.10,
        z2=0.10 + 1.0e-9,
        z3=0.10 + 2.0e-9,
    )
    r_micro = probe("auditMicroSplitKnots", p_micro)
    assert p_micro["z2"] < r_micro["h"] < p_micro["z3"]
    assert 1.4e-9 < r_micro["d"][0] < 1.6e-9
    assert 0.4e-9 < r_micro["d"][1] < 0.6e-9
    assert abs(r_micro["d"][2]) <= 1.0e-15

    # ------------------------------------------------------------------
    # 15. Near-crowding conditioning base: 1 - sum(B)/A = 1e-6 (active triple)
    # ------------------------------------------------------------------
    p_crowd0 = _pack(
        A=1.0,
        V=0.03450005,
        B1=0.40,
        B2=0.35,
        B3=0.249999,
        H1=0.25,
        H2=0.25,
        H3=0.25,
        z1=0.02,
        z2=0.04,
        z3=0.05,
    )
    r_crowd0 = probe("auditNearCrowdingBase", p_crowd0)
    assert 0.09 < r_crowd0["h"] < 0.11
    for i, key in enumerate(("H1", "H2", "H3")):
        assert 0.04 < r_crowd0["d"][i] < p_crowd0[key] - 0.1

    # ------------------------------------------------------------------
    # 16. Near-crowding conditioning step: dV = 5e-8 m3 => dh = 0.05 m
    # ------------------------------------------------------------------
    p_crowd1 = _pack(**{**p_crowd0, "V": 0.03450010})
    r_crowd1 = probe("auditNearCrowdingStep", p_crowd1)
    dv_ex = Fraction(p_crowd1["V"]) - Fraction(p_crowd0["V"])
    a_neck_ex = (
        Fraction(p_crowd0["A"])
        - Fraction(p_crowd0["B1"])
        - Fraction(p_crowd0["B2"])
        - Fraction(p_crowd0["B3"])
    )
    slope_ref = float(Fraction(1) / a_neck_ex)
    dh_meas = r_crowd1["h"] - r_crowd0["h"]
    slope_meas = dh_meas / float(dv_ex)
    slope_rel_err = abs(slope_meas - slope_ref) / slope_ref
    dd_err = float(np.max(np.abs((r_crowd1["d"] - r_crowd0["d"]) - dh_meas)))
    assert abs(dh_meas - 0.05) < 1.0e-6, dh_meas
    assert slope_rel_err < 1.0e-5 and dd_err < 1.0e-11, (slope_rel_err, dd_err)
    _record_finite(
        r_crowd1["m"],
        {
            "conditioningSlope": slope_meas,
            "conditioningSlopeRef": slope_ref,
            "conditioningSlopeRelErr": slope_rel_err,
            "draftStepConsistencyErr": dd_err,
        },
    )

    # ------------------------------------------------------------------
    # 17. Near-crowding exit: 30,001x area jump exiting tight neck at h = 0.10
    # ------------------------------------------------------------------
    p_exit = _pack(
        A=1.0,
        V=0.0150015,
        B1=0.30,
        B2=0.40,
        B3=0.29999,
        H1=0.10,
        H2=0.30,
        H3=0.30,
        z1=0.0,
        z2=0.0,
        z3=0.0,
    )
    r_exit = probe("auditNearCrowdingExit", p_exit)
    assert abs(r_exit["h"] - 0.15) < 1.0e-11
    assert abs(r_exit["d"][0] - p_exit["H1"]) < 1.0e-12
    assert abs(r_exit["d"][1] - 0.15) < 1.0e-11 and abs(r_exit["d"][2] - 0.15) < 1.0e-11

    # ------------------------------------------------------------------
    # 18. Combined dimensional scaling + floor-slab vertical shift invariance
    # ------------------------------------------------------------------
    alpha = 250.0
    lam = 0.04
    dz = 0.03
    p_scale = _pack(
        A=alpha * p_triple["A"],
        V=alpha * (lam * p_triple["V"] + p_triple["A"] * dz),
        B1=alpha * p_triple["B1"],
        B2=alpha * p_triple["B2"],
        B3=alpha * p_triple["B3"],
        H1=lam * p_triple["H1"],
        H2=lam * p_triple["H2"],
        H3=lam * p_triple["H3"],
        z1=lam * p_triple["z1"] + dz,
        z2=lam * p_triple["z2"] + dz,
        z3=lam * p_triple["z3"] + dz,
    )
    r_scale = probe("auditScaleAndShift", p_scale)
    scale_err = max(
        abs(r_scale["h"] - (lam * r_triple["h"] + dz)),
        float(np.max(np.abs(r_scale["d"] - lam * r_triple["d"]))),
    )
    assert scale_err < 1.0e-12, scale_err
    _record_finite(r_scale["m"], {"scaleShiftErr": scale_err})

    json.dumps(summary, allow_nan=False)
    return summary
