import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from unilateral_impact import plastic_projection  # noqa: E402

TOL = dict(velocity_tol=1e-10, impulse_tol=1e-10)


def test_routed_atwood_capture_releases_the_floor():
    # Rows (rope slack, floor gap) with y up: slack rate = v1 + v2, floor rate = v2.
    m1, m2, v = 1.0, 2.0, np.sqrt(2 * 9.81)
    W = np.array([[1/m1 + 1/m2, 1/m2], [1/m2, 1/m2]])
    out = plastic_projection(W, [-v, 0.0], labels=["rope", "floor"], **TOL)
    assert out.active == ["rope"] and out.released == ["floor"] and out.undecided == []
    np.testing.assert_allclose(out.J, [v / (1/m1 + 1/m2), 0], atol=1e-12)
    np.testing.assert_allclose(out.u_plus, [0, v / 3], atol=1e-12)
    np.testing.assert_allclose(out.delta_k, -0.5 * v**2 / (1/m1 + 1/m2), rtol=1e-12)


def test_duplicate_supports_are_one_jump_with_an_undecided_row():
    out = plastic_projection(np.eye(2), [-1.0, 0.0], **TOL)
    assert sorted(map(tuple, out.supports)) == [("row0",), ("row0", "row1")]
    assert out.active == ["row0"] and out.undecided == ["row1"] and out.identifiable
    np.testing.assert_allclose(out.u_plus, [0, 0])


def test_dependent_rows_give_unique_rates_and_energy_but_no_impulse_split():
    out = plastic_projection(np.ones((2, 2)), [-1.0, -1.0], **TOL)
    np.testing.assert_allclose(out.u_plus, [0, 0], atol=1e-12)
    assert out.J is None and not out.identifiable
    # 1/2 u_minus.J = -1/2 J'WJ is the same for every optimal split.
    np.testing.assert_allclose(out.delta_k, -0.5, rtol=1e-12)


def test_restitution_is_refused_and_its_opening_row_counterexample_penetrates():
    W = np.array([[1, -0.5], [-0.5, 1]])
    u = np.array([-1.0, 0.1])
    # The withdrawn test (restitution target on S, non-penetration only off S) admits S = {1, 2}:
    J = np.linalg.solve(W, -(np.eye(2) + np.diag([0, 1])) @ u)
    np.testing.assert_allclose(J, [1.2, 0.4])
    assert (u + W @ J)[1] < 0
    with pytest.raises(ValueError, match="Only plastic projection"):
        plastic_projection(W, u, restitution=[0, 1], **TOL)
    # Plastically, the first impulse closes the initially opening second gap, so both rows carry impulse.
    out = plastic_projection(W, u, **TOL)
    assert out.active == ["row0", "row1"]
    np.testing.assert_allclose(out.J, [19/15, 8/15], atol=1e-12)
    np.testing.assert_allclose(out.u_plus, [0, 0], atol=1e-12)


def test_moving_reference_withholds_the_energy_interpretation():
    # Plastic capture of a resting particle by a wall driven at 1 m/s: the drive supplies the work.
    out = plastic_projection([[1.0]], [-1.0], stationary_references=False, **TOL)
    assert out.delta_k is None
    np.testing.assert_allclose(out.J, [1.0])


@pytest.mark.parametrize("W, u, message", [
    ([[1.0, 0.2], [0.0, 1.0]], [-1, -1], "not symmetric"),
    ([[1.0, 0.0], [0.0, -1.0]], [-1, -1], "positive semidefinite"),
    (np.eye(4), [-1] * 4, "limited to"),
    ([[0.0]], [-1.0], "outside range"),
    ([[1.0, 1.0], [1.0, 1.0]], [-1.0, -2.0], "outside range"),
])
def test_refusals(W, u, message):
    with pytest.raises(ValueError, match=message):
        plastic_projection(W, u, **TOL)


def test_zero_mobility_row_with_moving_reference_has_no_successor():
    with pytest.raises(ValueError, match="No admissible"):
        plastic_projection([[0.0]], [-1.0], stationary_references=False, **TOL)


def test_small_negative_impulse_does_not_spawn_a_second_successor():
    # Review F1: well-conditioned SPD W with ||W|| impulse_tol > velocity_tol. The two-row support
    # solves to J_1 = -6.7e-11; admitting it unclamped gave a spurious successor and a false refusal.
    W = np.array([[100.0, 50.0], [50.0, 100.0]])
    out = plastic_projection(W, [-1.0, -0.5 + 5e-9], **TOL)
    assert out.active == ["row0"] and out.released == ["row1"] and out.identifiable
    np.testing.assert_allclose(out.J, [0.01, 0], atol=1e-15)
    np.testing.assert_allclose(out.u_plus, [0, 5e-9], atol=1e-15)


@pytest.mark.parametrize("W, u, J", [
    (np.block([[np.ones((2, 2)), np.zeros((2, 1))], [np.zeros((1, 2)), np.ones((1, 1))]]), [0, 0, -1], [0, 0, 1]),
    (np.ones((2, 2)), [0.0, 0.0], [0, 0]),
    (np.array([[1, 1, 1], [1, 1, 1], [1, 1, 2.0]]), [-1, -1, -2], [0, 0, 1]),
])
def test_dependent_zero_impulse_rows_keep_a_unique_impulse(W, u, J):
    # Review F4(d): ker(W_CC) offers no redistribution that keeps J >= 0 at the zero-impulse rows.
    out = plastic_projection(W, u, **TOL)
    assert out.identifiable
    np.testing.assert_allclose(out.J, J, atol=1e-12)


@pytest.mark.parametrize("W, u", [
    ([[1.0, -1.0], [-1.0, 1.0]], [-1.0, 1.0]),   # opposite stops: J = (1 + t, t)
    ([[1.0, 0.0], [0.0, 0.0]], [-1.0, 0.0]),     # zero-mobility row at rest: any J_1 >= 0
])
def test_genuine_impulse_ambiguity_is_withheld(W, u):
    out = plastic_projection(W, u, **TOL)
    assert out.J is None and not out.identifiable


def test_symmetry_tolerance_is_separate_from_rank_tolerance():
    W = [[1.0, 0.501], [0.5, 1.0]]
    with pytest.raises(ValueError, match="not symmetric"):
        plastic_projection(W, [-1.0, -1.0], rank_rtol=1e-2, **TOL)


def test_multiscale_rows_are_resolved_when_declared():
    # Review F4(a): rows of very different mobility are equilibrated before the rank test; a row below
    # rank_rtol * max|W| is zero-mobility at the declared resolution.
    out = plastic_projection(np.diag([1.0, 1e-10]), [0.0, -1.0], rank_rtol=1e-12, velocity_tol=1e-10,
                             impulse_tol=1e-3)
    np.testing.assert_allclose(out.J, [0, 1e10], rtol=1e-12)
    with pytest.raises(ValueError, match="outside range"):
        plastic_projection(np.diag([1.0, 1e-10]), [0.0, -1.0], **TOL)


def test_large_rates_with_unresolvable_tolerance_are_refused():
    # Re-check R1: velocity_tol 1e-10 against rates of 1e6 is below double-precision roundoff.
    with pytest.raises(ValueError, match="roundoff"):
        plastic_projection([[1.0, 0.5], [0.5, 1.0]], [-1e6, -5e5 + 1e-8], **TOL)


def test_large_rates_resolve_at_a_consistent_tolerance():
    out = plastic_projection([[1.0, 0.5], [0.5, 1.0]], [-1e6, -5e5 + 1e-3], velocity_tol=1e-6, impulse_tol=1e-6)
    assert out.active == ["row0"] and out.released == ["row1"] and out.identifiable


def test_multiscale_kernel_and_uniqueness_use_the_equilibrated_matrix():
    # Re-check R2: W = G G' with diag(W) = (1, 2.9e-9) is well conditioned once equilibrated (cond 27),
    # although its raw smallest eigenvalue 4e-10 is below rank_rtol * max|W|.
    G = np.array([[1.0, 0.0], [5e-5, 2e-5]])
    W = G @ G.T
    out = plastic_projection(W, G @ [0.0, -5.0], **TOL)          # in range(W): no false refusal
    assert out.active == ["row1"]
    J = np.array([1.0, 1e4])
    out = plastic_projection(W, -(W @ J), stationary_references=False, **TOL)
    assert out.identifiable
    np.testing.assert_allclose(out.J, J, rtol=1e-8)
