"""Shared locations for the pinned Windows analysis environment."""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
VIEWER = REPO.parent
TOOLS = VIEWER.parent / "sollab-tools"
OM = TOOLS / "openmodelica-1.28.0-dev-2213"
PROFILE = TOOLS / "profiles/om-1.28-dev/AppData/Roaming"
PM = VIEWER / "m1-native/libraries/PlanarMechanics-8cfd91913caf663ee4b7918790165a266f477f95/PlanarMechanics/package.mo"


def environment():
    env = os.environ.copy()
    env.update(APPDATA=str(PROFILE), OPENMODELICALIBRARY="L:/")
    bins = ("bin", "lib/omc", "tools/msys/ucrt64/bin", "tools/msys/mingw64/bin")
    env["PATH"] = os.pathsep.join([*(str(OM / p) for p in bins), env["PATH"]])
    return env
