"""Reproducible build of the OMEdit animation bridge plugin (plugins/generic/sollabbridge.dll).

Uses only what is pinned: the compiler bundled with OpenModelica 1.28.0-dev-2213 (tools/msys/ucrt64, g++ 16.1) and the
MSYS2 Qt 6.11.0 packages whose DLLs are byte-identical to the ones OMEdit ships (headers, import libraries, moc).
The packages are downloaded once into <sollab-tools>/cache/omedit-bridge-qt and verified by SHA-256, so any mirror
serves: MSYS2 removes superseded versions from its live repository over time, so keep that cache, or point
SOLLAB_QT_PACKAGES at a folder or URL that still holds these exact files.

    python build.py            # build (about 10 s)
    python build.py --check    # also verify the Qt DLLs of the installation match the packages
"""
import hashlib
import os
import shutil
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from native_toolchain import OM, TOOLS  # noqa: E402  (SOLLAB_OMHOME overrides the pinned install)
UCRT = OM / "tools" / "msys" / "ucrt64" / "bin"
QT = TOOLS / "cache" / "omedit-bridge-qt"  # outside the repository (about 270 MB once downloaded)
PKGS = {
    "mingw-w64-ucrt-x86_64-qt6-base-6.11.0-6-any.pkg.tar.zst": "b24aeeeacdd70a5c73557680289a8e5978ee66f6d228121080c52df99f785519",
    "mingw-w64-ucrt-x86_64-qt6-declarative-6.11.0-3-any.pkg.tar.zst": "1eb2a64c1f4c15fadc753f5d81a2946966dd7845d31ab220c3a48deac6e0d80b",
}
MODULES = ["QtCore", "QtGui", "QtWidgets", "QtNetwork", "QtQuickWidgets", "QtQuick", "QtQml"]
LIBS = ["Qt6Core", "Qt6Gui", "Qt6Widgets", "Qt6Network", "Qt6QuickWidgets", "Qt6Quick", "Qt6Qml"]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch():
    root = QT / "root"
    stamp = QT / "extracted.ok"
    if stamp.exists():
        return root / "ucrt64"
    (QT / "pkg").mkdir(parents=True, exist_ok=True)
    for name, want in PKGS.items():
        dst = QT / "pkg" / name
        if not dst.exists():
            print("downloading", name)
            src = os.environ.get("SOLLAB_QT_PACKAGES", "https://repo.msys2.org/mingw/ucrt64/").rstrip("/\\") + "/"
            if src.startswith(("http://", "https://")):
                urllib.request.urlretrieve(src + name, dst)
            else:
                shutil.copy(Path(src) / name, dst)
        got = sha256(dst)
        if got != want:
            dst.unlink()
            sys.exit(f"{name}: sha256 {got} != pinned {want}")
        tar = dst.with_suffix("")  # .pkg.tar
        subprocess.run([str(UCRT / "zstd.exe"), "-d", "-f", "-q", str(dst), "-o", str(tar)], check=True)
        with tarfile.open(tar) as t:
            members = [m for m in t.getmembers() if m.name.startswith(("ucrt64/include/", "ucrt64/lib/", "ucrt64/share/qt6/bin/moc",
                                                                       "ucrt64/bin/Qt6"))]
            t.extractall(root, members=members)
        tar.unlink()
    stamp.write_text("ok")
    return root / "ucrt64"


def check_dlls(qt):
    bad = [d for d in LIBS if sha256(qt / "bin" / f"{d}.dll") != sha256(OM / "bin" / f"{d}.dll")]
    if bad:
        sys.exit(f"installed Qt DLLs differ from the pinned packages: {bad}")
    print("installed Qt DLLs are byte-identical to the pinned packages:", ", ".join(LIBS))


def build():
    qt = fetch()
    if "--check" in sys.argv:
        check_dlls(qt)
    env = dict(os.environ, PATH=str(UCRT) + os.pathsep + str(OM / "bin") + os.pathsep + os.environ["PATH"])
    src = HERE / "plugin"
    inc = [f"-I{src}", f"-I{qt / 'include' / 'qt6'}"] + [f"-I{qt / 'include' / 'qt6' / m}" for m in MODULES]
    subprocess.run([str(qt / "share" / "qt6" / "bin" / "moc.exe"), *inc, str(src / "bridge.cpp"), "-o", str(src / "bridge.moc")],
                   check=True, env=env)
    out = HERE / "plugins" / "generic"
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / "sollabbridge.dll.new"
    subprocess.run([str(UCRT / "g++.exe"), "-std=c++17", "-O2", "-Wall", "-shared", "-DQT_NO_DEBUG", "-o", str(tmp),
                    str(src / "bridge.cpp"), *inc, f"-L{qt / 'lib'}", *[f"-l{l}" for l in LIBS]], check=True, env=env)
    dst = out / "sollabbridge.dll"
    try:
        shutil.move(tmp, dst)
    except PermissionError:
        sys.exit(f"{dst} is in use by a running OMEdit; close it (or build elsewhere) and retry. New build left at {tmp}")
    print(f"built {dst}  sha256 {sha256(dst)}")


if __name__ == "__main__":
    build()
