"""Finite-surface admission and exact arc ends (UnilateralStop1D with useAvailable, CircleCirclePort.onSurface).

A finite surface is one-sided: a body that comes over its span from behind (beyond an end, under a plank, outside a rim)
gets no contact until it is on the free side over the span; each such entry is counted in law.blockedEntries.
An arc end is exact up to CircleCirclePort.spanTol (1e-9 rad), so a pose exactly at an end is on the arc without
extending the geometry.

1. Flat finite face (CircleLinePort, s in [0, 1]):
   wrong-side entry (no load, counted), entry exactly at gap 0 and with clearance (impacts at the right times),
   available at the start (impact), behind the face over its span at the start (refused), a late entry behind that then
   reaches the free side (contact admitted from above afterwards), contactStart beyond the span (refused), and the
   useAvailable = false control.
2. Catalogue 09 free bowl (frictionless floor): with the real vertical rims the release leaves with zero relative
   horizontal velocity and every return is a grazing recapture (no elastic rebounds, no escape), with and without
   friction; with the former 1 mrad lip the rebounds return but nothing is admitted from behind.

Usage: python experiments/contact-admission/verify.py [out_dir]
"""
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "tools"))
from native_run import build_models  # noqa: E402

MO = HERE / "ContactAdmission.mo"
OBS = ("law.mode", "law.gap", "law.N", "law.nImpacts", "law.blockedEntries", "disk.r[2]", "disk.v[2]")


def close(label, got, want, atol):
    err = float(np.max(np.abs(np.asarray(got, float) - np.asarray(want, float))))
    assert err <= atol, f"{label}: got {got}, want {want}, err {err:.3g} > {atol:.3g}"
    print(f"  {label}: err {err:.2e} (<= {atol:.0e})")


def first_impact(r):
    k = np.nonzero(r.data["law.mode"] == 2)[0]
    return r.time[k[0]] if k.size else None


def flat(out):
    print("1. Flat finite face")
    nb = build_models(["ContactAdmission.FlatFace", "ContactAdmission.Unbounded"], [MO], out=out / "flat", stop=1.5, intervals=15000, tol=1e-10)

    r = nb.run("wrong_side", params=dict(y0=0.25), observables=OBS)  # enters the span at t = 0.5 with gap -0.15
    assert r.data["law.blockedEntries"][-1] == 1 and r.data["law.nImpacts"][-1] == 0
    close("wrong-side entry: no load, counted once", np.max(np.abs(r.data["law.N"])), 0, 0)
    close("wrong-side entry: the disk keeps its straight path", r.data["disk.v[2]"] + 0.6, 0, 1e-12)

    r = nb.run("edge_zero", params=dict(y0=0.4), observables=OBS)  # gap 0 exactly as the span begins (t = 0.5)
    close("entry exactly at gap 0 at the edge: impact at t = 0.5", first_impact(r), 0.5, 2e-4)
    assert r.data["law.blockedEntries"][-1] == 0

    r = nb.run("edge_clear", params=dict(y0=0.41), observables=OBS)  # +1 cm clearance at entry, contact 1/60 s later
    close("entry with clearance, then contact: impact at t = 0.516667", first_impact(r), 0.5 + 0.01/0.6, 2e-4)

    r = nb.run("start_available", params=dict(x0=0.25, y0=0.25, vx0=0, vy0=-0.6), observables=OBS)
    close("available at the start, falling: impact at t = 0.25", first_impact(r), 0.25, 2e-4)
    close("  rebound e = 0.5", r.data["disk.v[2]"][-1], 0.3, 1e-6)

    # behind the face over its span at the start: refused (most likely a pose or normal-sign error)
    r = nb.run("start_behind", params=dict(x0=0.25, y0=-0.05, vx0=0, vy0=1.2, gy=-2), allow_fail=True)
    assert r.returncode != 0 and "starts penetrating (over the surface)" in r.log and "during initialization" in r.log, r.log[-500:]
    print("  behind the face over its span at the start: refused at initialisation")

    # starts beyond the end below the face level (allowed), comes over the span behind it (t = 0.5, gap -0.05), rises
    # through it to the free side, and falls back onto it from above
    r = nb.run("late_behind", params=dict(x0=-0.5, y0=-0.6, vx0=1, vy0=1.8, gy=-2), observables=OBS)
    t_back = (1.8 + math.sqrt(1.8**2 - 4*0.7)) / 2
    close("late entry behind, then on the free side: contact admitted from above", first_impact(r), t_back, 2e-4)
    assert r.data["law.blockedEntries"][-1] == 1
    pre = r.time < t_back - 1e-3
    close("  no load while it passed up through the face", np.max(np.abs(r.data["law.N"][pre])), 0, 0)

    # contactStart beyond the span (resting at gap 0 on the face's extension, left of the face): refused, not held mid-air
    r = nb.run("contact_start_off", params=dict(x0=-0.5, y0=0.1, vx0=1, vy0=0, contactStart=True), allow_fail=True)
    assert r.returncode != 0 and "contactStart, but the surface is not available" in r.log, r.log[-500:]
    print("  contactStart beyond the span: refused at initialisation")

    # resting exactly at the upper end of a face tilted 0.37 rad (rounding puts s a hair beyond the end: sTol), sliding down onto it
    c, sn = math.cos(0.37), math.sin(0.37)
    r = nb.run("tilted_end", params=dict(facePhi=0.37, x0=c - 0.1*sn, y0=sn + 0.1*c, vx0=0, vy0=0, gy=-9.81, contactStart=True), observables=OBS)
    k = np.searchsorted(r.time, 0.2)
    assert np.all(r.data["law.mode"][:k] == 1), "contact must hold while the disk slides down onto the face"
    close("exact end of a tilted face: contactStart accepted and held", np.max(np.abs(r.data["law.gap"][:k])), 0, 1e-9)

    r = nb.run("control", model="ContactAdmission.Unbounded", params=dict(x0=0.25, y0=0.25, vx0=0, vy0=-0.6), observables=OBS)
    close("control (useAvailable = false): impact at t = 0.25", first_impact(r), 0.25, 2e-4)
    assert r.data["law.blockedEntries"][-1] == 0


def bowl(out):
    print("\n2. Free bowl: exact vertical rims (spanTol) and the former 1 mrad lip")
    nb = build_models(["ContactAdmission.Bowl", "ContactAdmission.LippedBowl"], [MO], out=out / "bowl", stop=8, intervals=80000, tol=1e-10)
    obs = ("law.mode", "law.gap", "law.gapRate", "law.nImpacts", "law.blockedEntries", "xRel", "vxRel", "recess.onSurface")
    for mu in (1.5, 0.0):
        r = nb.run(f"vertical_mu{mu}", params=dict(mu=mu), observables=obs)
        d = r.data
        rel = np.nonzero((d["law.mode"][1:] == 0) & (d["law.mode"][:-1] != 0))[0] + 1
        arrivals = np.nonzero((d["law.mode"][1:] == 2) & (d["law.mode"][:-1] == 0))[0] + 1
        assert rel.size >= 1, "the cylinder must leave the rim"
        close(f"mu = {mu}: zero relative horizontal velocity when leaving the vertical rim", d["vxRel"][rel], 0, 1e-7)
        close(f"mu = {mu}: no elastic rebound (every return is a grazing recapture)", np.max(-d["law.gapRate"][arrivals], initial=0), 0, 1e-3)
        close(f"mu = {mu}: never escapes over the rim", max(0.0, float(np.max(np.abs(d["xRel"]))) - 0.6), 0, 1e-7)
        over = d["recess.onSurface"] > 0.5  # the gap of the full circle means nothing beyond the arc (in flight above a rim)
        close(f"mu = {mu}: never passes through the bowl (min gap over the arc)", max(0.0, -float(np.min(d["law.gap"][over]))), 0, 1e-4)
        assert d["law.blockedEntries"][-1] == 0
    r = nb.run("lipped", model="ContactAdmission.LippedBowl", params=dict(mu=1.5), observables=obs)
    d = r.data
    starts = np.nonzero(np.diff(d["law.mode"]) != 0)[0] + 1
    print(f"  1 mrad lip: {int(d['law.nImpacts'][-1])} impacts, {int(d['law.blockedEntries'][-1])} blocked entries from behind")
    close("1 mrad lip: no contact admitted from behind (no mode change at gap < -1 mm)", max(0.0, -float(np.min(d["law.gap"][starts]))) if starts.size else 0, 0, 1e-3)


def main(out):
    flat(out)
    bowl(out)
    print("\nALL FINITE-SURFACE ADMISSION CHECKS PASSED.")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(tempfile.mkdtemp(prefix="sollab-admission-")))
