"""Regenerate the native inputs of the examples (nothing generated is committed).

Uses the historical settings exactly:
  - CompareOne/Two/Three: -d=visxml, stopTime=10, numberOfIntervals=5000, tolerance=1e-10;
  - Sollab.Examples.RopePulledCylinderOnPlank as CS2Native: -d=visxml, stopTime=2,
    numberOfIntervals=2000, tolerance=1e-11.
It also writes CS2.instance.json through sollab_analysis.export_energy_instance, for the query-core link.
Right after OMC writes each result/scene pair, its hashes are recorded in inputs-provenance.json
(cases[<prefix>]["pair"]); the overlay and the assembler check that association before augmenting.

Usage: python simulate_inputs.py <inputs_dir> <query_core_dir>
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
from examples import load_query_core  # noqa: E402
from native_shapes import pair_record  # noqa: E402

CASES = [("CompareOne", HERE / "fixtures/CompareOne.mo", "CompareOne", "stopTime=10, numberOfIntervals=5000, tolerance=1e-10"),
         ("CompareTwo", HERE / "fixtures/CompareTwo.mo", "CompareTwo", "stopTime=10, numberOfIntervals=5000, tolerance=1e-10"),
         ("CompareThree", HERE / "fixtures/CompareThree.mo", "CompareThree", "stopTime=10, numberOfIntervals=5000, tolerance=1e-10"),
         ("Sollab.Examples.RopePulledCylinderOnPlank", None, "CS2Native", "stopTime=2, numberOfIntervals=2000, tolerance=1e-11")]


class _Session:
    def __init__(self, session):
        self.sendExpression = session.sendExpression


def main(out, query_core):
    nqc = load_query_core(query_core)
    pins = nqc.verify_helper_pins(REPO / "tools")  # this branch's tools/ must equal the query core's pins
    sys.path.insert(0, str(REPO / "tools"))
    from native_toolchain import OM, PM, environment
    from OMPython import OMCSessionLocal
    from sollab_analysis import export_energy_instance
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    os.environ.update({k: v for k, v in environment().items() if k in ("APPDATA", "PATH", "OPENMODELICALIBRARY")})
    session = OMCSessionLocal(omhome=str(OM))
    send = session.sendExpression
    record = {"helper_pins": pins, "cases": {}}
    try:
        for expr in ('loadModel(Modelica,{"4.1.0"})', f'loadFile("{Path(PM).as_posix()}")',
                     f'loadFile("{(REPO / "Sollab/package.mo").as_posix()}")'):
            if not send(expr):
                raise RuntimeError(f"{expr}: {send('getErrorString()')}")
        send('setCommandLineOptions("-d=visxml")')
        for _, mo, _, _ in CASES:
            if mo is not None and not send(f'loadFile("{mo.as_posix()}")'):
                raise RuntimeError(f"loadFile {mo.name}: {send('getErrorString()')}")
        send(f'cd("{out.as_posix()}")')
        record.update(omc=send("getVersion()"), modelica=send("getVersion(Modelica)"),
                      planarmechanics=send("getVersion(PlanarMechanics)"))
        for cls, mo, prefix, settings in CASES:
            send(f'simulate({cls}, {settings}, fileNamePrefix="{prefix}")')
            for suffix in ("_res.mat", "_visual.xml"):
                if not (out / f"{prefix}{suffix}").is_file():
                    raise RuntimeError(f"{cls}: missing {prefix}{suffix}: {send('getErrorString()')}")
            record["cases"][prefix] = {"class": cls, "settings": settings,
                                       "source": None if mo is None else mo.relative_to(REPO).as_posix(),
                                       "pair": pair_record(out / f"{prefix}_res.mat", out / f"{prefix}_visual.xml")}
        export_energy_instance(_Session(session), "Sollab.Examples.RopePulledCylinderOnPlank", out / "CS2.instance.json")
    finally:
        send("quit()")
    (out / "inputs-provenance.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return record


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
