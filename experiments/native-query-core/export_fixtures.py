"""Regenerate the native exports used by qualify.py into a scratch directory (nothing is committed).

One OMC session, through the pinned helpers in this repository's tools/:
  - instance JSON via sollab_analysis.export_energy_instance (adds connectEquations, so
    for-loop connections can be resolved);
  - result MATs via simulate() with the exact settings of the historical exports.

Usage: python experiments/native-query-core/export_fixtures.py <out_dir>
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import native_query_core as nqc  # noqa: E402  (verifies helper pins before anything else)

from native_toolchain import OM, PM, environment  # noqa: E402
from OMPython import OMCSessionLocal  # noqa: E402
from sollab_analysis import export_energy_instance  # noqa: E402

# (class, file to load or None if inside Sollab, output prefix, simulate settings) -- historical settings
CASES = [
    ("HeldOutIncline.Slide", HERE / "fixtures/HeldOutIncline.mo", "Slide", "stopTime=2.0, numberOfIntervals=4000, tolerance=1e-11"),
    ("HeldOutIncline.Stick", HERE / "fixtures/HeldOutIncline.mo", "Stick", "stopTime=2.0, numberOfIntervals=4000, tolerance=1e-11"),
    ("Sollab.Examples.RopePulledCylinderOnPlank", None, "CS2", "stopTime=2.0, numberOfIntervals=2000, tolerance=1e-11"),
    ("ReviewCX.CondInactive", HERE / "historical/review/cx/ReviewCX.mo", "CondInactive", "stopTime=1.0, numberOfIntervals=200, tolerance=1e-10"),
    ("ReviewCX.ForChain", HERE / "historical/review/cx/ReviewCX.mo", "ForChain", "stopTime=1.0, numberOfIntervals=200, tolerance=1e-10"),
    ("ReviewCX.HiddenMass", HERE / "historical/review/cx/ReviewCX.mo", "HiddenMass", "stopTime=1.0, numberOfIntervals=200, tolerance=1e-10"),
    ("ReviewCX.FlangeInside", HERE / "historical/review/cx/ReviewCX.mo", "FlangeInside", "stopTime=1.0, numberOfIntervals=200, tolerance=1e-10"),
    ("QueryContract.FreeFall", HERE / "fixtures/QueryContract.mo", "FreeFall", "stopTime=1.0, numberOfIntervals=200, tolerance=1e-10"),
]


class _Session:
    """Minimal object with the sendExpression() that export_energy_instance needs."""

    def __init__(self, session):
        self.sendExpression = session.sendExpression


def main(out: Path) -> dict:
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    os.environ.update({k: v for k, v in environment().items() if k in ("APPDATA", "PATH", "OPENMODELICALIBRARY")})
    session = OMCSessionLocal(omhome=str(OM))
    import subprocess
    git = lambda *a: subprocess.run(["git", "-C", str(REPO), *a], capture_output=True, text=True).stdout.strip()
    provenance = {"repo_head": git("rev-parse", "HEAD"), "repo_dirty_paths": git("status", "--porcelain").splitlines(),
                  "helper_pins": nqc.verify_helper_pins(), "omc_version": None, "modelica": None,
                  "planarmechanics": None, "cases": {}}
    try:
        send = session.sendExpression
        for expr in ('loadModel(Modelica,{"4.1.0"})', f'loadFile("{Path(PM).as_posix()}")', f'loadFile("{(REPO / "Sollab/package.mo").as_posix()}")'):
            if not send(expr):
                raise RuntimeError(f"{expr}: {send('getErrorString()')}")
        loaded = set()
        for _, mo, _, _ in CASES:
            if mo is not None and mo not in loaded:
                if not send(f'loadFile("{mo.as_posix()}")'):
                    raise RuntimeError(f"loadFile {mo}: {send('getErrorString()')}")
                loaded.add(mo)
        send('setCommandLineOptions("-d=infoXmlOperations")')
        send(f'cd("{out.as_posix()}")')
        provenance["omc_version"] = send("getVersion()")
        provenance["modelica"] = send("getVersion(Modelica)")
        provenance["planarmechanics"] = send("getVersion(PlanarMechanics)")
        for cls, mo, prefix, settings in CASES:
            export_energy_instance(_Session(session), cls, out / f"{prefix}.instance.json")
            res = send(f'simulate({cls}, {settings}, fileNamePrefix="{prefix}")')
            ok = (out / f"{prefix}_res.mat").is_file()
            msg = res.get("messages", "") if isinstance(res, dict) else str(res)
            if not ok:
                raise RuntimeError(f"Simulation of {cls} produced no result: {msg} {send('getErrorString()')}")
            provenance["cases"][prefix] = {"class": cls, "settings": settings,
                                           "source": None if mo is None else mo.relative_to(REPO).as_posix()}
    finally:
        session.sendExpression("quit()")
    (out / "export-provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")
    return provenance


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1])), indent=2))
