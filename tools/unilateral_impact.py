"""Frictionless plastic impact projection over a few unilateral ports.

Scope (2026-12-05 milestone): at a localized event, the candidate unilateral
rows (rope length ports, floor or table gaps) are removed from a probe model,
the genuine bilateral constraints stay, and every candidate row is oriented
toward opening (gap rate u > 0 separates, impulse J >= 0 pushes open).

With W = C B (gap-rate response to unit port impulses at the frozen pose) the
plastic outgoing state solves the linear complementarity problem

    0 <= J  _|_  u_minus + W J >= 0,

the KKT system of  min 1/2 J'WJ + u_minus'J  over J >= 0.  For symmetric
positive semidefinite W the outgoing gap rates u_plus are unique; impulses
are unique only when the rows carrying impulse are independent.

The routine enumerates supports with nonsingular W_SS (an optimal impulse
with independent support always exists), merges solutions with identical
u_plus, checks non-penetration on all rows and reports rows whose impulse
and outgoing rate both vanish as undecided: the successor's right-hand
feasibility (free normal acceleration, or a guarded interval) decides them.

Restitution, friction, tangential impulses and driven brakes are outside
this projection. The port energy change 1/2 (u_minus + u_plus).J equals the
kinetic energy change only for stationary references or closed body sets;
with a moving or driven datum the caller must add source impulse work.
"""
from itertools import combinations
from types import SimpleNamespace

import numpy as np

MAX_ROWS = 3


def mobility(op, efforts, rates, *, feedthrough_tol):
    """Return (W, u_minus) from a sollab_analysis.operating_point probe.

    efforts: top-level input names (port impulses as forces, opening sign).
    rates: matching top-level output names (gap rates, opening sign).
    """
    if len(efforts) != len(rates):
        raise ValueError("Expected one gap-rate output per port effort")
    try:
        ei = [op.inputs.index(name) for name in efforts]
        ri = [op.outputs.index(name) for name in rates]
    except ValueError as exc:
        raise ValueError(f"Probe lacks a declared port: {exc}") from exc
    feed = op.D[np.ix_(ri, ei)]
    if not np.all(np.isfinite(feed)) or np.max(np.abs(feed), initial=0) > feedthrough_tol:
        raise ValueError(f"Port rates depend directly on port efforts (D={feed.tolist()})")
    W = op.C[ri] @ op.B[:, ei]
    u_minus = np.array([op.row[name] for name in rates], dtype=float)
    return W, u_minus


def plastic_projection(W, u_minus, *, velocity_tol, impulse_tol, rank_rtol=1e-9,
                       labels=None, restitution=None, stationary_references=True):
    """Solve the frictionless plastic projection, or raise ValueError.

    Returns a namespace with u_plus, J (None when not identifiable), the
    labels of active, released and undecided rows, delta_k (None for moving
    references) and the number of merged supports.
    """
    if restitution is not None and np.any(np.asarray(restitution, dtype=float) != 0):
        raise ValueError("Only plastic projection is qualified: restitution laws for simultaneous "
                         "rows need their own induced-impact and energy rules")
    W = np.asarray(W, dtype=float)
    u_minus = np.asarray(u_minus, dtype=float)
    n = u_minus.size
    labels = list(labels) if labels is not None else [f"row{i}" for i in range(n)]
    if W.shape != (n, n) or len(labels) != n:
        raise ValueError("W, u_minus and labels disagree in size")
    if not 1 <= n <= MAX_ROWS:
        raise ValueError(f"Projection is limited to 1..{MAX_ROWS} unilateral rows (got {n})")
    for name, value in (("velocity_tol", velocity_tol), ("impulse_tol", impulse_tol), ("rank_rtol", rank_rtol)):
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")
    if not (np.all(np.isfinite(W)) and np.all(np.isfinite(u_minus))):
        raise ValueError("Nonfinite mobility or incoming rates")
    scale = max(np.max(np.abs(W)), np.finfo(float).tiny)
    if np.max(np.abs(W - W.T)) > 1e3 * np.finfo(float).eps * scale + rank_rtol * scale:
        raise ValueError(f"Mobility is not symmetric: check port conjugacy (W={W.tolist()})")
    W = 0.5 * (W + W.T)
    eig = np.linalg.eigvalsh(W)
    if eig[0] < -rank_rtol * scale:
        raise ValueError(f"Mobility is not positive semidefinite (eigenvalues {eig.tolist()})")

    candidates = []
    for size in range(n + 1):
        for support in combinations(range(n), size):
            S = list(support)
            J = np.zeros(n)
            if S:
                Wss = W[np.ix_(S, S)]
                sv = np.linalg.svd(Wss, compute_uv=False)
                if sv[-1] <= rank_rtol * scale:
                    continue
                J[S] = np.linalg.solve(Wss, -u_minus[S])
            u_plus = u_minus + W @ J
            if np.any(J < -impulse_tol) or np.any(u_plus < -velocity_tol):
                continue
            candidates.append((S, J, u_plus))
    if not candidates:
        raise ValueError("No admissible plastic successor (check orientation and the probe's retained rows)")

    distinct = []
    for S, J, u_plus in candidates:
        for group in distinct:
            if np.max(np.abs(group["u_plus"] - u_plus)) <= velocity_tol:
                group["members"].append((S, J))
                break
        else:
            distinct.append(dict(u_plus=u_plus, members=[(S, J)]))
    if len(distinct) > 1:
        raise ValueError("Distinct plastic successors: "
                         + "; ".join(str(g["u_plus"].tolist()) for g in distinct))
    group = distinct[0]
    u_plus = group["u_plus"]
    impulses = [J for _, J in group["members"]]
    loaded = sorted({i for J in impulses for i in range(n) if J[i] > impulse_tol})
    undecided = [i for i in range(n)
                 if all(abs(J[i]) <= impulse_tol for J in impulses) and abs(u_plus[i]) <= velocity_tol]
    carrying = sorted(set(loaded) | set(undecided))
    identifiable = True
    if carrying:
        sv = np.linalg.svd(W[np.ix_(carrying, carrying)], compute_uv=False)
        identifiable = sv[-1] > rank_rtol * scale
    spread = max(np.max(np.abs(a - b)) for a in impulses for b in impulses)
    identifiable = identifiable and spread <= impulse_tol
    J = impulses[0] if identifiable else None
    released = [i for i in range(n) if u_plus[i] > velocity_tol]
    delta_k = None
    if stationary_references and J is not None:
        delta_k = 0.5 * float((u_minus + u_plus) @ J)
        if delta_k > impulse_tol * velocity_tol * n:
            raise ValueError(f"Projection gained port energy ({delta_k} J): implementation error")
    return SimpleNamespace(
        u_plus=u_plus, J=J, identifiable=identifiable,
        active=[labels[i] for i in loaded], released=[labels[i] for i in released],
        undecided=[labels[i] for i in undecided], delta_k=delta_k,
        supports=[[labels[i] for i in S] for S, _ in group["members"]],
    )
