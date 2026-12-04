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


def test_dependent_rows_give_unique_rates_but_no_impulse_split():
    out = plastic_projection(np.ones((2, 2)), [-1.0, -1.0], **TOL)
    np.testing.assert_allclose(out.u_plus, [0, 0], atol=1e-12)
    assert out.J is None and not out.identifiable and out.delta_k is None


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
    ([[0.0]], [-1.0], "No admissible"),
])
def test_refusals(W, u, message):
    with pytest.raises(ValueError, match=message):
        plastic_projection(W, u, **TOL)
