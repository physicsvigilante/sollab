"""Read native MAT without dropping event pairs."""
from pathlib import Path
import numpy as np
from scipy.io import loadmat

here = Path(__file__).resolve().parent

def read(path):
    d = loadmat(path, chars_as_strings=False)
    keys = ["".join(row).strip() for row in d["name"].T]
    t = d["data_2"][0]
    assert t.dtype == np.float64 and np.isfinite(d["data_2"]).all()
    assert t[0] == 0 and np.all(np.diff(t) >= 0)
    def y(key):
        table, j = d["dataInfo"][:2, keys.index(key)]
        r = np.sign(j)*d[f"data_{table}"][abs(j)-1]
        return r if table == 2 else np.full_like(t,r[0])
    return t,y
