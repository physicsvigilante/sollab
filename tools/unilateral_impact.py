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


def check_active_set_rank(W, *, rank_rtol=1e-9, sym_rtol=1e-9, diag_tol=0.0, labels=None):
    """Audit symmetry, PSD property, scale-free equilibrated singular values, rank, and kernel of W.

    Positive-diagonal rows are equilibrated first (Ws = diag(1/sqrt(W_ii)) W diag(1/sqrt(W_ii)))
    so symmetry, PSD, rank, kernel, and conditioning tests are genuinely dimensionally invariant
    across mixed translational [m/N] and rotational [rad/(N.m)] rows. Any zero-diagonal row
    (W_ii <= diag_tol) must have vanishing off-diagonal couplings; otherwise W is strictly
    indefinite (by Cauchy-Schwarz) and raises ValueError.
    """
    W = np.asarray(W, dtype=float)
    if W.ndim != 2 or W.shape[0] != W.shape[1] or W.shape[0] < 1:
        raise ValueError(f"Expected non-empty square mobility matrix W (got shape {W.shape})")
    n = W.shape[0]
    labels = list(labels) if labels is not None else [f"row{i}" for i in range(n)]
    if len(labels) != n:
        raise ValueError("W and labels disagree in size")
    for name, value in (("rank_rtol", rank_rtol), ("sym_rtol", sym_rtol)):
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")
    if not np.isfinite(diag_tol) or diag_tol < 0:
        raise ValueError("diag_tol must be finite and nonnegative")
    if not np.all(np.isfinite(W)):
        raise ValueError("Nonfinite mobility matrix W")

    diag = np.diag(W)
    if np.min(diag) < -diag_tol:
        raise ValueError(f"Mobility is not positive semidefinite: negative diagonal entries {diag.tolist()}")

    # Preserve already-equal entries (including diagonals and subnormals) while avoiding W + W.T overflow.
    Ws_sym = np.where(W == W.T, W, 0.5 * W + 0.5 * W.T)
    if not np.all(np.isfinite(Ws_sym)):
        raise ValueError("Symmetrized mobility contains nonfinite entries")

    # 1. Check symmetry & PSD across the FULL coupled matrix BEFORE discarding diag_tol rows for rank reporting.
    #    (a) Any row with diag <= 0 must have strictly zero off-diagonal couplings (otherwise indefinite).
    nonpos = [i for i in range(n) if diag[i] <= 0.0]
    for i in nonpos:
        for j in range(n):
            if j == i:
                continue
            if float(W[i, j]) != 0.0 or float(W[j, i]) != 0.0:
                raise ValueError(
                    f"Mobility is not positive semidefinite: non-positive diagonal row {labels[i]!r} has nonzero "
                    f"off-diagonal coupling with {labels[j]!r} (W[{i},{j}]={W[i,j]}, W[{j},{i}]={W[j,i]})"
                )
    #    (b) All strictly positive-diagonal rows must be equilibrated-symmetric and globally PSD.
    pos = np.nonzero(diag > 0.0)[0]
    if pos.size:
        r_pos = 1.0 / np.sqrt(diag[pos])
        if not np.all(np.isfinite(r_pos)):
            raise ValueError("Equilibration scaling overflowed/underflowed to nonfinite values")
        W_pos = W[np.ix_(pos, pos)]
        W_pos_eq = (W_pos * r_pos[:, None]) * r_pos[None, :]
        if not np.all(np.isfinite(W_pos_eq)):
            raise ValueError("Equilibrated mobility contains nonfinite entries")
        if np.max(np.abs(W_pos_eq - W_pos_eq.T)) > 1e3 * EPS + sym_rtol:
            raise ValueError(f"Equilibrated mobility is not symmetric: check port conjugacy (Ws={W_pos_eq.tolist()})")
        Ws_pos = np.where(W_pos_eq == W_pos_eq.T, W_pos_eq, 0.5 * W_pos_eq + 0.5 * W_pos_eq.T)
        ev_pos = np.linalg.eigvalsh(Ws_pos)
        if not np.all(np.isfinite(ev_pos)):
            raise ValueError("Equilibrated eigendecomposition produced nonfinite values")
        if ev_pos[0] < -rank_rtol:
            raise ValueError(
                f"Mobility is not positive semidefinite (min equilibrated eigenvalue {float(ev_pos[0]):.3e} < -{rank_rtol})"
            )

    # 2. Partition live (diag > diag_tol) vs zero-mobility (diag <= diag_tol) rows for rank/kernel reporting.
    live = np.nonzero(diag > diag_tol)[0]
    zero_idx = [i for i in range(n) if i not in set(live.tolist())]
    # Overflow/underflow-safe pairwise Cauchy-Schwarz check (sqrt(a)*sqrt(b), excluding diagonal j == i)
    sqrt_dt = float(np.sqrt(diag_tol)) if diag_tol > 0.0 else 0.0
    for i in zero_idx:
        for j in range(n):
            if j == i:
                continue
            local_bound = sqrt_dt * float(np.sqrt(max(float(diag[j]), diag_tol))) if diag_tol > 0.0 else 0.0
            for entry in (abs(float(W[i, j])), abs(float(W[j, i]))):
                if entry > local_bound and (entry - local_bound) > 4.0 * EPS * local_bound:
                    raise ValueError(
                        f"Mobility is not positive semidefinite: zero-diagonal row {labels[i]!r} has nonzero "
                        f"off-diagonal coupling with {labels[j]!r} (W[{i},{j}]={W[i,j]}, W[{j},{i}]={W[j,i]})"
                    )

    Ws = np.zeros((0, 0), dtype=float)
    r = np.zeros(0, dtype=float)
    eigvals = np.zeros(0, dtype=float)
    eigvecs = np.zeros((0, 0), dtype=float)
    if live.size:
        r = 1.0 / np.sqrt(diag[live])
        W_live = W[np.ix_(live, live)]
        W_live_eq = (W_live * r[:, None]) * r[None, :]
        Ws = np.where(W_live_eq == W_live_eq.T, W_live_eq, 0.5 * W_live_eq + 0.5 * W_live_eq.T)
        eigvals, eigvecs = np.linalg.eigh(Ws)
        if not (np.all(np.isfinite(eigvals)) and np.all(np.isfinite(eigvecs))):
            raise ValueError("Equilibrated eigendecomposition produced nonfinite values")
        if eigvals[0] < -rank_rtol:
            raise ValueError(
                f"Mobility is not positive semidefinite (min equilibrated eigenvalue {float(eigvals[0]):.3e} < -{rank_rtol})"
            )
    sv = np.sort(np.maximum(eigvals, 0.0))[::-1] if live.size else np.zeros(0, dtype=float)
    zero_rows = [labels[i] for i in zero_idx]
    rank = int(np.sum(eigvals > rank_rtol)) if live.size else 0
    full_rank = (rank == n) and (len(zero_rows) == 0)
    cond = float(sv[0] / sv[-1]) if (full_rank and sv.size and sv[-1] > 0.0) else float("inf")

    # Build orthonormal kernel basis using the EXACT same spectral cutoff (eigvals <= rank_rtol).
    k_cols = [np.eye(n)[:, i] for i in zero_idx]
    if live.size:
        for v_s in eigvecs[:, eigvals <= rank_rtol].T:
            v = np.zeros(n, dtype=float)
            v[live] = r * v_s
            k_cols.append(v)
    K = np.linalg.qr(np.column_stack(k_cols))[0] if k_cols else np.zeros((n, 0), dtype=float)

    return SimpleNamespace(
        W_sym=Ws_sym,
        equilibrated=Ws,
        singular_values=sv,
        rank=rank,
        expected_rank=n,
        full_rank=full_rank,
        condition_number=cond,
        zero_mobility_rows=zero_rows,
        kernel=K,
        labels=labels,
        _live=live,
        _r=r,
        _eigvals=eigvals,
        _eigvecs=eigvecs,
    )


def bilateral_activation(W, u_minus, *, velocity_tol=1e-9, rank_rtol=1e-9, sym_rtol=1e-9,
                         diag_tol=0.0, labels=None, stationary_references=True,
                         allow_rank_deficient=False, B=None):
    """Solve signed bilateral plastic constraint activation W Lambda = -u_minus.

    Supports arbitrary full-rank sets of simultaneously activated bilateral rows (pins, welds,
    1-DOF axis locks, or coupled multi-body captures) where reaction impulses may be positive
    or negative. Fails closed by default when the equilibrated mobility matrix is rank-deficient
    (statically indeterminate reaction split).

    When allow_rank_deficient=True and u_minus lies in range(W), returns identifiable=False,
    J=None, and u_plus=0 (never silently returning an arbitrary reaction split), using the exact
    same equilibrated spectral cutoff as check_active_set_rank.
    If B (state response matrix from operating_point) is provided and identifiable=True,
    also returns state_jump = B @ J.
    """
    u_minus = np.asarray(u_minus, dtype=float)
    if u_minus.ndim != 1 or u_minus.size < 1:
        raise ValueError("u_minus must be a non-empty 1-D array")
    n = u_minus.size
    if not np.all(np.isfinite(u_minus)):
        raise ValueError("Nonfinite incoming rates u_minus")
    if not np.isfinite(velocity_tol) or velocity_tol <= 0:
        raise ValueError("velocity_tol must be finite and positive")
    if velocity_tol < 1e3 * EPS * float(np.max(np.abs(u_minus))):
        raise ValueError(f"velocity_tol={velocity_tol} is below roundoff of incoming rates")

    audit = check_active_set_rank(W, rank_rtol=rank_rtol, sym_rtol=sym_rtol, diag_tol=diag_tol, labels=labels)
    if audit.expected_rank != n:
        raise ValueError("W and u_minus disagree in size")
    W_sym = audit.W_sym
    K = audit.kernel

    if K.size:
        leak = K @ (K.T @ u_minus)
        if np.max(np.abs(leak)) > velocity_tol:
            raise ValueError(
                f"Incoming relative rates have a component {leak.tolist()} outside range(W): "
                "kinematically inconsistent bilateral rows or miswired rate output"
            )

    live, r, eigvals, eigvecs = audit._live, audit._r, audit._eigvals, audit._eigvecs

    if not audit.full_rank:
        if not allow_rank_deficient:
            raise ValueError(
                f"Rank-deficient bilateral active set (rank {audit.rank}/{n}, "
                f"zero_mobility={audit.zero_mobility_rows}, sv={audit.singular_values.tolist()}): "
                "reaction impulses are statically indeterminate"
            )
        # Consistent spectral pseudoinverse using the exact same cutoff (eigvals > rank_rtol); impulses withheld!
        J_pinv = np.zeros(n, dtype=float)
        if live.size:
            keep = eigvals > rank_rtol
            if np.any(keep):
                V_k = eigvecs[:, keep]
                inv_e = 1.0 / eigvals[keep]
                J_pinv[live] = r * (V_k @ (inv_e * (V_k.T @ (-r * u_minus[live]))))
        u_plus = u_minus + W_sym @ J_pinv
        if not (np.all(np.isfinite(J_pinv)) and np.all(np.isfinite(u_plus))):
            raise ValueError("Rank-deficient activation produced nonfinite impulses or rates")
        if np.max(np.abs(u_plus)) > velocity_tol:
            raise ValueError(f"Rank-deficient activation failed to close rates (max |u_plus|={np.max(np.abs(u_plus))})")
        delta_k = None
        if stationary_references:
            delta_k = 0.5 * float(u_minus @ J_pinv)
            if not np.isfinite(delta_k):
                raise ValueError("Rank-deficient activation produced nonfinite port energy")
            if delta_k > velocity_tol * max(1.0, float(np.linalg.norm(J_pinv))):
                raise ValueError(f"Rank-deficient activation gained port energy ({delta_k} J): check port conjugacy")
        return SimpleNamespace(
            u_plus=u_plus,
            J=None,
            identifiable=False,
            state_jump=None,
            delta_k=delta_k,
            rank_audit=audit,
            labels=audit.labels,
        )

    J = r * (eigvecs @ ((1.0 / eigvals) * (eigvecs.T @ (-r * u_minus))))
    u_plus = u_minus + W_sym @ J
    if not (np.all(np.isfinite(J)) and np.all(np.isfinite(u_plus))):
        raise ValueError("Bilateral activation produced nonfinite impulses or rates")
    if np.max(np.abs(u_plus)) > velocity_tol:
        raise ValueError(f"Bilateral solve failed residual check (max |u_plus|={np.max(np.abs(u_plus))})")
    delta_k = None
    if stationary_references:
        delta_k = 0.5 * float(u_minus @ J)
        if not np.isfinite(delta_k):
            raise ValueError("Bilateral activation produced nonfinite port energy")
        if delta_k > velocity_tol * max(1.0, float(np.linalg.norm(J))):
            raise ValueError(f"Bilateral activation gained port energy ({delta_k} J): check port conjugacy")
    state_jump = None
    if B is not None:
        B_arr = np.asarray(B, dtype=float)
        if B_arr.ndim != 2 or B_arr.shape[1] != n:
            raise ValueError(f"B has shape {B_arr.shape}, expected (*, {n})")
        state_jump = B_arr @ J
        if not np.all(np.isfinite(state_jump)):
            raise ValueError("Bilateral activation produced nonfinite state_jump")
    return SimpleNamespace(
        u_plus=u_plus,
        J=J,
        identifiable=True,
        state_jump=state_jump,
        delta_k=delta_k,
        rank_audit=audit,
        labels=audit.labels,
    )
