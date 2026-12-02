"""Trajectory completion checks for the native ledger regressions."""
import numpy as np
from scipy.io import loadmat


def read_trajectory(mat_path):
    mat = loadmat(mat_path, chars_as_strings=False)
    names = ["".join(chars).strip() for chars in mat["name"].T]
    index = dict(zip(names, mat["dataInfo"][:2].T, strict=True))
    time = mat["data_2"][0].astype(float)

    def read(name):
        table, row = index[name]
        values = mat[f"data_{table}"][abs(row) - 1].astype(float) * np.sign(row)
        return np.broadcast_to(values[:1] if table == 1 else values, time.shape)

    return time, read


def require_coverage(time, end, step, label, *, end_tol=1e-8):
    assert time.size > 1 and np.isfinite(time).all(), f"{label}: missing finite trajectory"
    np.testing.assert_allclose(time[0], 0.0, rtol=0, atol=1e-10, err_msg=f"{label}: wrong start time")
    np.testing.assert_allclose(time[-1], end, rtol=0, atol=end_tol, err_msg=f"{label}: wrong final time")
    gaps = np.diff(time)
    # Keep event-side duplicates while rejecting skipped output intervals.
    assert np.all(gaps >= 0) and np.max(gaps) <= 1.01 * step, f"{label}: incomplete time grid"
