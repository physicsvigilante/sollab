"""Thin driver running frozen interpretation layers on HeldOutIncline."""
from __future__ import annotations

import json
import sys
import traceback
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))

import attribute
import composite
import heldout_oracle
import regime_audit
import rope_attribute
import symbolic_rope
from followup_native import REGIME_SOURCES, ROPE_SOURCES, export, output_directory, setup
from native_symbolic import extract
from native_toolchain import load_mat
from verify import result

CASES = ("Slide", "Stick")
PINS = REGIME_SOURCES | ROPE_SOURCES


def native(out: Path, stop: float, mathml: bool = False) -> None:
    commands = setup([HERE / "HeldOutIncline.mo"], PINS)
    for name in CASES:
        cls = f"HeldOutIncline.{name}"
        commands += [f'writeFile("{name}.instance.json",getModelInstance({cls}));']
        if mathml:
            commands += [
                f'dumpXMLDAE({cls},"flat",addMathMLCode=true,fileNamePrefix="{name}_mathml");'
            ]
        commands += [
            f'simulate({cls},stopTime={stop},numberOfIntervals={round(stop * 2000)},'
            f'tolerance=1e-11,fileNamePrefix="{name}");',
            "getErrorString();",
        ]
    export(out, commands, PINS, CASES)


def capture(call) -> dict:
    try:
        return {"result": call()}
    except Exception as exc:
        frame = traceback.extract_tb(exc.__traceback__)[-1]
        return {
            "exception": type(exc).__name__,
            "message": str(exc),
            "site": f"{Path(frame.filename).name}:{frame.lineno} {frame.line}",
        }


def admissibility(name: str, out: Path) -> dict:
    _, get = result(name, out)
    normal, tension = get("inclineGuide.N"), get("rope.T")
    leg = min(np.min(get(f"rope.L_seg[{i}]")) for i in (1, 2)) - get("rope.minLegLength")[0]
    wrap = get("rope.wrap[1]")
    wrap_margin = np.min(np.minimum(wrap, 2 * np.pi - wrap)) - get("rope.minWrap")[0]
    margins = {
        "normal_above_limit": float(np.min(normal - get("inclineGuide.normalTol"))),
        "tension": float(np.min(tension)),
        "leg_above_limit": float(leg),
        "wrap_above_limit": float(wrap_margin),
    }
    assert all(np.isfinite(v) and v > 0 for v in margins.values()), margins
    assert not np.any(get("inclineGuide.refusedLiftOff"))
    return margins


def main() -> None:
    out = output_directory()
    if out.exists() and any(out.iterdir()):
        raise ValueError(f"Use an empty evidence directory: {out}")
    cuts_dir = out / "cuts"
    regimes_dir = out / "regimes"
    native(cuts_dir, 2, mathml=True)
    native(regimes_dir, 3.1)

    oracle_results = heldout_oracle.run_all(cuts_dir, cases=CASES)
    symbolic_rope.OUT = cuts_dir
    regime_audit.OUT = regimes_dir
    omc_version = (cuts_dir / "omc.log").read_text(encoding="utf-8").splitlines()[0].strip().strip('"')

    report = {"omc_version": omc_version, "cases": {}}
    for name in CASES:
        model = json.loads((cuts_dir / f"{name}.instance.json").read_bytes())
        checks = {
            "native": admissibility(name, cuts_dir),
            "oracle": oracle_results[name]["oracle"],
            "energy_ledger": oracle_results[name]["energy_ledger"],
            "attribute": capture(lambda n=name, m=model: attribute.attribute(n, m, cuts_dir)),
            "composite": capture(
                lambda m=model, n=name: composite.pendulum(m, load_mat(cuts_dir / f"{n}_res.mat"))
            ),
            "rope_attribute": capture(lambda n=name: rope_attribute.audit(n, 2, cuts_dir)[0]),
            "symbolic_rope": capture(lambda n=name: symbolic_rope.run(n, 2)),
            "regime_audit": capture(lambda n=name: regime_audit.audit(n)),
            "native_symbolic": capture(
                lambda n=name: str(extract(cuts_dir / f"{n}_info.json", cuts_dir / f"{n}_init.xml"))
            ),
        }
        report["cases"][name] = checks
        print(name, json.dumps(checks, default=lambda a: a.tolist()), flush=True)

    (out / "heldout-report.json").write_text(
        json.dumps(report, indent=2, default=lambda a: a.tolist()) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
