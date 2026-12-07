"""Shared locations for the pinned Windows analysis environment."""
import os
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
VIEWER = REPO.parent


def _location(variable, default):
    override = os.environ.get(variable)
    return Path(override).expanduser().resolve() if override else default


TOOLS = _location("SOLLAB_TOOLS", VIEWER.parent / "sollab-tools")  # local OpenModelica install, profiles, caches

OM = _location("SOLLAB_OMHOME", TOOLS / "openmodelica-1.28.0-dev-2213")
PROFILE = _location("SOLLAB_OMC_APPDATA", TOOLS / "profiles/om-1.28-dev/AppData/Roaming")
PM = _location(
    "SOLLAB_PLANARMECHANICS",
    VIEWER / "m1-native/libraries/PlanarMechanics-8cfd91913caf663ee4b7918790165a266f477f95/PlanarMechanics/package.mo",
)


def environment():
    env = os.environ.copy()
    env.update(APPDATA=str(PROFILE), OPENMODELICALIBRARY=str(PROFILE / ".openmodelica/libraries"))
    bins = ("bin", "lib/omc", "tools/msys/ucrt64/bin", "tools/msys/mingw64/bin")
    env["PATH"] = os.pathsep.join([*(str(OM / p) for p in bins), env.get("PATH", "")])
    return env


def require_overrides_applied(log_text: str) -> None:
    """Reject native results when OpenModelica skipped an override."""
    rejection = re.compile(
        r"(?:not possible to override|cannot override)"
        r"(?:\s+(?:the following quantity|parameter|variable))?"
        r"|override variable name not found in model",
        re.IGNORECASE,
    )
    rejected = [line[match.end():].lstrip(" :\t") or line.strip()
                for line in log_text.splitlines() if (match := rejection.search(line))]
    if rejected:
        raise RuntimeError("OpenModelica rejected override(s): " + "; ".join(dict.fromkeys(rejected)))


def load_mat(path: str | Path) -> list[dict[str, float]]:
    """Load OpenModelica v4 MAT result into per-sample dicts, resolving parameters and aliases."""
    from scipy.io import loadmat

    mat = loadmat(str(path), chars_as_strings=False)
    name_arr = mat["name"]
    names = ["".join(ch for ch in name_arr[:, i] if ch != "\x00").strip() for i in range(name_arr.shape[1])]
    data_info = mat["dataInfo"]
    d1 = mat["data_1"]
    d2 = mat["data_2"]
    n_samples = d2.shape[1]
    cols: dict[str, list[float]] = {}
    for idx, nm in enumerate(names):
        table = int(data_info[0, idx])
        row_signed = int(data_info[1, idx])
        sign = -1.0 if row_signed < 0 else 1.0
        row_idx = abs(row_signed) - 1
        if table == 0:
            cols[nm] = [float(d2[0, j]) for j in range(n_samples)]
        elif table == 1:
            val = float(sign * d1[row_idx, 0])
            cols[nm] = [val] * n_samples
        elif table == 2:
            cols[nm] = [float(sign * d2[row_idx, j]) for j in range(n_samples)]
    return [{nm: vals[j] for nm, vals in cols.items()} for j in range(n_samples)]


def require_effective_overrides(mat_path, requested):
    """Check numeric or Boolean overrides against an unfiltered native MAT result."""
    if not requested:
        return
    if isinstance(requested, str):
        requested = dict(item.split("=", 1) for item in re.split(r",(?![^\[]*\])", requested))

    import numpy as np
    from scipy.io import loadmat

    mat = loadmat(mat_path, chars_as_strings=False)
    if "".join(mat["Aclass"][-1]).strip() != "binTrans":
        raise ValueError(f"Expected an OMC binTrans result at {mat_path}")
    names = ["".join(chars).strip() for chars in mat["name"].T]
    columns = dict(zip(names, mat["dataInfo"][:2].T, strict=True))
    for name, expected in requested.items():
        name = name.strip()
        value = str(expected).strip().lower()
        expected = float({"true": "1", "false": "0"}.get(value, value))
        table, row = columns.get(name, (0, 0))
        if table not in (1, 2) or row == 0:
            raise ValueError(f"Missing effective override {name!r} in {mat_path}")
        samples = np.sign(row)*mat[f"data_{table}"][abs(row)-1]
        if not samples.size or not np.isfinite(expected) or not np.allclose(samples, expected, rtol=1e-12, atol=0):
            raise ValueError(f"Effective override {name!r}: requested {expected!r}, "
                             f"recorded {samples.min(initial=np.inf)!r} to {samples.max(initial=-np.inf)!r} in {mat_path}")
