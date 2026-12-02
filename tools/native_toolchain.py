"""Shared locations for the pinned Windows analysis environment."""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
VIEWER = REPO.parent
TOOLS = VIEWER.parent / "sollab-tools"


def _location(variable, default):
    override = os.environ.get(variable)
    return Path(override).expanduser().resolve() if override else default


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
