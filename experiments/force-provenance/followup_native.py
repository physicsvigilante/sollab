"""Shared native export and class source verification for the follow-ups."""
import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_toolchain import OM, PM, REPO, environment

# SHA-256 of OMC list() text encoded as UTF-8 with LF line endings.
ROPE_SOURCES = {
    "Sollab.Ropes.PlanarRope":
        "b10ef99e030f2e9a0b7e4f4a0145ce554ad4f2187bf548d01c92a2b63dd8e85e",
}
COMPONENT_SOURCES = {
    "Modelica.Mechanics.Translational.Components.Spring":
        "1063a702aeb3de7d7d6a24bcc61bea8c606f67b4f0a9fec762dcac4650ca5ddb",
    "Modelica.Mechanics.Translational.Components.Damper":
        "f6fbbab489bd9b24367090b7f44dcccf07b04e6e65831495f5e1d6f60c259823",
    "Modelica.Mechanics.Translational.Components.Mass":
        "8daf24879dffe9e8d852b8a1a490bf25ea8a5dd2303d7efc1df00df7a0580b0b",
    "Modelica.Mechanics.Translational.Interfaces.PartialCompliant":
        "d56c5257eaea0767b5901f86e4fee7257c667d02e3683499b7cd30987a43cf2c",
    "Modelica.Mechanics.Translational.Interfaces.PartialCompliantWithRelativeStates":
        "9f76a47bf10e5ea00172762ca23c52a19a3f77837913e72e927c26db32108a02",
    "Modelica.Mechanics.Translational.Interfaces.PartialRigid":
        "a3467894a25065dc3f708122c1161aef1a7d7ae3f04c2944a0b83a29998647c8",
}
REGIME_SOURCES = {
    "Sollab.Mechanics.GuideFriction":
        "b39c52e03eb1ac3b90112abe6bab455419099e198513b167a8bb16b56d80c5af",
    "Modelica.Mechanics.Translational.Components.Brake":
        "ddecd1e16489c17e03d73fbc656a9d4ea023c1d12afef8bc368e35999cfd3433",
    "Modelica.Mechanics.Translational.Interfaces.PartialFriction":
        "15eb9b20073fd74ea6d240726fccd1b6529f4a501f2e8e10eebef81d138fde42",
    "PlanarMechanics.Parts.Spring":
        "47f2396ca4f4d5b2bb8ba8cd088486b682a2b81e2ece9a160f036c6da5c69a71",
    "PlanarMechanics.Sources.WorldForce":
        "30b347ec79ec323da28e1b1319f76cf9e8456d4380fb45bb13b618aec537a3c2",
}


class SourceRefusal(ValueError):
    pass


def output_directory():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path, help="Directory for native evidence and results")
    return parser.parse_args().output.resolve()


def source_listing(cls):
    return f"{cls.split('.')[-1]}.source.mo"


def require_sources(out, pins):
    for cls, expected in pins.items():
        try:
            source = (out / source_listing(cls)).read_text(encoding="utf-8")
        except (OSError, UnicodeError) as error:
            raise SourceRefusal(f"Missing or unreadable OMC class source for {cls}") from error
        actual = hashlib.sha256(source.encode("utf-8")).hexdigest()
        if actual != expected:
            raise SourceRefusal(f"Class source changed for {cls}. Expected {expected}, found {actual}.")


def setup(sources, pins, *, planar=True):
    libraries = (PM, REPO / "Sollab/package.mo") if planar else ()
    loads = [f'loadFile("{path.as_posix()}")' for path in (*libraries, *sources)]
    return [
        "getVersion();",
        *(f'if not {command} then print(getErrorString()); exit(1); end if;'
          for command in ('loadModel(Modelica, {"4.1.0"})', *loads)),
        'setCommandLineOptions("-d=infoXmlOperations");',
        *(f'writeFile("{source_listing(cls)}",list({cls}));' for cls in pins),
    ]


def export(out, commands, pins, cases):
    out.mkdir(parents=True, exist_ok=True)
    # Remove old evidence before rerunning so a failed OMC call cannot reuse it.
    for cls in pins:
        (out / source_listing(cls)).unlink(missing_ok=True)
    for name in cases:
        for suffix in ("_res.mat", "_info.json", "_init.xml", ".instance.json"):
            (out / f"{name}{suffix}").unlink(missing_ok=True)
    script = out / "export.mos"
    script.write_text("\n".join(commands) + "\n", encoding="utf-8")
    with (out / "omc.log").open("w", encoding="utf-8") as log:
        subprocess.run([OM / "bin/omc.exe", script.name], cwd=out,
                       env=environment() | {"OPENMODELICAHOME": str(OM)},
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    require_sources(out, pins)
    for name in cases:
        if not (out / f"{name}_res.mat").is_file():
            raise RuntimeError(f"Missing native result for {name}. See {out / 'omc.log'}")
