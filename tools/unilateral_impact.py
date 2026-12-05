"""Frictionless plastic impact projection over a few unilateral ports.

Scope (2026-12-05 milestone): at a localized event, the candidate unilateral
rows (rope length ports, floor or table gaps) are removed from a probe model,
the genuine bilateral constraints stay, and every candidate row is oriented
toward opening (gap rate u > 0 separates, impulse J >= 0 pushes open).

With W = C B (gap-rate response to unit port impulses at the frozen pose) the
plastic outgoing state solves the linear complementarity problem

    0 <= J  _|_  u_minus + W J >= 0,

the KKT system of  min 1/2 J'WJ + u_minus'J  over J >= 0.  For symmetric
positive semidefinite W the outgoing gap rates u_plus are unique, and so is
the port energy change 1/2 u_minus.J = -1/2 J'WJ; impulses are unique only
when no impulse redistribution along ker(W) keeps J >= 0.

The routine enumerates supports with nonsingular (diagonally equilibrated)
W_SS; an optimal impulse with independent support always exists. A support
is admitted only if its impulses are nonnegative up to roundoff, so a
negative impulse is never clamped into a spurious second successor. Supports
with the same u_plus are merged, non-penetration is checked on all rows,
and rows whose impulse and outgoing rate both vanish are reported as
undecided: the successor's right-hand feasibility (free normal acceleration,
or a guarded interval) decides them.

Restitution, friction, tangential impulses and driven brakes are outside
this projection. The port energy change equals the kinetic energy change
only for stationary references or closed body sets; with a moving or driven
datum the caller must add source impulse work.
"""
from itertools import combinations
from types import SimpleNamespace

import numpy as np

MAX_ROWS = 3
EPS = np.finfo(float).eps


def mobility(op, efforts, rates, *, feedthrough_tol):
    """Return (W, u_minus) from a sollab_analysis.operating_point probe.

    efforts: top-level input names (port impulses as forces, opening sign).
    rates: matching top-level output names (gap rates, opening sign), also
    requested as operating_point observables so their values are available.
    """
    if len(efforts) != len(rates):
        raise ValueError("Expected one gap-rate output per port effort")
    try:
        ei = [op.inputs.index(name) for name in efforts]
        ri = [op.outputs.index(name) for name in rates]
    except ValueError as exc:
        raise ValueError(f"Probe lacks a declared port: {exc}") from exc
    missing = [name for name in rates if name not in op.row]
    if missing:
        raise ValueError(f"Gap rates {missing} were not requested as operating_point observables")
    feed = op.D[np.ix_(ri, ei)]
    if not np.all(np.isfinite(feed)) or np.max(np.abs(feed), initial=0) > feedthrough_tol:
        raise ValueError(f"Port rates depend directly on port efforts (D={feed.tolist()})")
    W = op.C[ri] @ op.B[:, ei]
    u_minus = np.array([op.row[name] for name in rates], dtype=float)
    return W, u_minus


def _solve_support(W, u_minus, S, zero, rank_rtol):
    """Impulses on support S, or None when W_SS is singular or an impulse is negative beyond roundoff."""
    Wss = W[np.ix_(S, S)]
    d = np.diag(Wss)
    if np.any(d <= zero):
        return None                       # a zero-mobility row cannot carry a determinate impulse
    r = 1.0 / np.sqrt(d)
    Ws = Wss * np.outer(r, r)             # unit diagonal: the rank test is scale-free across rows
    sv = np.linalg.svd(Ws, compute_uv=False)
    if sv[-1] <= rank_rtol:
        return None
    J = r * np.linalg.solve(Ws, -r * u_minus[S])
    roundoff = 64 * EPS * (sv[0] / sv[-1]) * np.max(np.abs(J), initial=0)
    if np.any(J < -roundoff):
        return None                       # genuinely negative: a smaller support carries this case
    return np.maximum(J, 0.0)


def _equilibrated(Wsub, zero):
    """Split rows into zero-mobility rows (W_ii <= zero) and the rest, scaled to a unit diagonal."""
    d = np.diag(Wsub)
    live = np.nonzero(d > zero)[0]
    r = 1.0 / np.sqrt(d[live])
    return live, r, Wsub[np.ix_(live, live)] * np.outer(r, r)


def _kernel(Wsub, zero, rank_rtol):
    """Orthonormal basis of ker(Wsub) at the declared resolution, decided on the equilibrated matrix.

    A zero-mobility row of a PSD matrix has a zero row and column, so its unit vector is in the kernel;
    on the remaining rows, Ws v_s = 0 with Ws = r W r gives W (r v_s) = 0.
    """
    m = Wsub.shape[0]
    live, r, Ws = _equilibrated(Wsub, zero)
    cols = [np.eye(m)[:, i] for i in range(m) if i not in set(live)]
    if live.size:
        w, V = np.linalg.eigh(Ws)
        for v_s in V[:, w <= rank_rtol].T:
            v = np.zeros(m)
            v[live] = r * v_s
            cols.append(v)
    if not cols:
        return np.zeros((m, 0))
    return np.linalg.qr(np.column_stack(cols))[0]


def _impulse_unique(W, carrying, undecided, zero, rank_rtol):
    """True when no nonzero v in ker(W_CC) keeps J + t v >= 0 (v >= 0 on the zero-impulse rows)."""
    if not carrying:
        return True
    N = _kernel(W[np.ix_(carrying, carrying)], zero, rank_rtol)
    k = N.shape[1]
    if k == 0:
        return True
    A = N[[carrying.index(i) for i in undecided]]
    if np.linalg.matrix_rank(A, tol=1e-9) < k:
        return False                      # a kernel direction leaves every zero-impulse row unchanged
    # The cone {x : A x >= 0} is pointed; it is nontrivial iff one of its extreme rays is feasible.
    for rows in combinations(range(A.shape[0]), k - 1):
        sub = A[list(rows)].reshape(len(rows), k)
        if np.linalg.matrix_rank(sub, tol=1e-9) != k - 1:
            continue
        x = np.linalg.svd(sub)[2][-1] if rows else np.ones(k)
        for sign in (1.0, -1.0):
            if np.all(A @ (sign * x) >= -1e-9):
                return False
    return True


def plastic_projection(W, u_minus, *, velocity_tol, impulse_tol, rank_rtol=1e-9, sym_rtol=1e-9,
                       labels=None, restitution=None, stationary_references=True):
    """Solve the frictionless plastic projection, or raise ValueError.

    Returns a namespace with u_plus, J (None when not identifiable), the
    labels of active, released and undecided rows, delta_k (None for moving
    references) and the merged supports. Rows with mobility W_ii below
    rank_rtol * max|W| are zero-mobility at the declared resolution.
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
    for name, value in (("velocity_tol", velocity_tol), ("impulse_tol", impulse_tol),
                        ("rank_rtol", rank_rtol), ("sym_rtol", sym_rtol)):
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")
    if not (np.all(np.isfinite(W)) and np.all(np.isfinite(u_minus))):
        raise ValueError("Nonfinite mobility or incoming rates")
    if velocity_tol < 1e3 * EPS * np.max(np.abs(u_minus)):
        raise ValueError(f"velocity_tol={velocity_tol} is below the roundoff of incoming rates of size "
                         f"{np.max(np.abs(u_minus))}: the projection cannot resolve it")
    scale = max(np.max(np.abs(W)), np.finfo(float).tiny)
    if np.max(np.abs(W - W.T)) > 1e3 * EPS * scale + sym_rtol * scale:
        raise ValueError(f"Mobility is not symmetric: check port conjugacy (W={W.tolist()})")
    W = 0.5 * (W + W.T)
    zero = rank_rtol * scale
    live, _, Ws = _equilibrated(W, zero)
    if np.min(np.diag(W)) < -zero or (live.size and np.linalg.eigvalsh(Ws)[0] < -rank_rtol):
        raise ValueError(f"Mobility is not positive semidefinite (eigenvalues {np.linalg.eigvalsh(W).tolist()})")
    if stationary_references:
        # u_minus = G v lies in range(G) = range(W); a component in ker(W) needs a moving reference
        # or a miswired rate output.
        K = _kernel(W, zero, rank_rtol)
        leak = K @ (K.T @ u_minus)
        if K.size and np.max(np.abs(leak)) > velocity_tol:
            raise ValueError(f"Incoming rates have a component {leak.tolist()} outside range(W): "
                             "a moving reference (set stationary_references=False) or a miswired rate")

    candidates = []
    for size in range(n + 1):
        for support in combinations(range(n), size):
            S = list(support)
            J = np.zeros(n)
            if S:
                J_S = _solve_support(W, u_minus, S, zero, rank_rtol)
                if J_S is None:
                    continue
                J[S] = J_S
            u_plus = u_minus + W @ J
            # Supported rows must close: clamping a roundoff-negative impulse may not reopen its row.
            if np.any(u_plus < -velocity_tol) or (S and np.any(np.abs(u_plus[S]) > velocity_tol)):
                continue
            candidates.append((S, J, u_plus))
    if not candidates:
        raise ValueError("No admissible plastic successor (check orientation, the probe's retained rows, "
                         "and rows whose mobility is below rank_rtol * max|W|)")

    distinct = []
    for S, J, u_plus in candidates:
        for group in distinct:
            if np.max(np.abs(group["u_plus"] - u_plus)) <= velocity_tol:
                group["members"].append((S, J, u_plus))
                break
        else:
            distinct.append(dict(u_plus=u_plus, members=[(S, J, u_plus)]))
    if len(distinct) > 1:
        raise ValueError("Distinct plastic successors: "
                         + "; ".join(str(g["u_plus"].tolist()) for g in distinct))
    members = distinct[0]["members"]
    # Representative: the member with the least penetration.
    _, J_rep, u_plus = min(members, key=lambda m: max(0.0, -float(np.min(m[2]))))
    impulses = [J for _, J, _ in members]
    loaded = sorted({i for J in impulses for i in range(n) if J[i] > impulse_tol})
    undecided = [i for i in range(n) if i not in loaded and abs(u_plus[i]) <= velocity_tol]
    carrying = sorted(set(loaded) | set(undecided))
    spread = max(np.max(np.abs(a - b)) for a in impulses for b in impulses)
    identifiable = spread <= impulse_tol and _impulse_unique(W, carrying, undecided, zero, rank_rtol)
    released = [i for i in range(n) if u_plus[i] > velocity_tol]
    delta_k = None
    if stationary_references:
        # 1/2 (u_minus + u_plus).J is the same for every optimal J (complementarity and unique W J).
        delta_k = 0.5 * float((u_minus + u_plus) @ J_rep)
        if delta_k > impulse_tol * velocity_tol * n:
            raise ValueError(f"Projection gained port energy ({delta_k} J): implementation error")
    return SimpleNamespace(
        u_plus=u_plus, J=J_rep if identifiable else None, identifiable=identifiable,
        active=[labels[i] for i in loaded], released=[labels[i] for i in released],
        undecided=[labels[i] for i in undecided], delta_k=delta_k,
        supports=[[labels[i] for i in S] for S, _, _ in members],
    )
