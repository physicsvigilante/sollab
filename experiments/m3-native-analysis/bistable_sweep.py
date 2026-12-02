"""Run the cookbook on the bistable rope lift with a translational absorber."""
import logging
import os
import re
import tempfile
from pathlib import Path
import numpy as np
from build import HERE, OM, OUT, PM, PROFILE, REPO, environment

WORK = OUT / "batch2"
WORK.mkdir(exist_ok=True)
WORK = Path(tempfile.mkdtemp(prefix="run-", dir=WORK))
os.environ.update(environment())
os.environ["OPENMODELICALIBRARY"] = str(PROFILE / ".openmodelica/libraries")
from OMPython import ModelicaSystemOMC, OMCSessionLocal

def investigate(model, preload, seed, sign):
    label = f"p{preload}_s{seed}"
    mat = WORK / (label + ".mat")
    mat.unlink(missing_ok=True)
    model.setParameters(preload=preload, seed=seed)
    result = model.linearize(lintime=0, simargs={"r": mat.as_posix()})
    # Python export labels and result-file names differ on this compiler.
    aliases = {"a_s":"a.s", "a_v":"a.v", "absorber_s":"absorber.s", "absorber_v":"absorber.v", "rope_wrap(1)":"rope.wrap[1]"}
    names = [aliases[name] for name in result.stateVars]
    A = np.array(result.A)
    values, modes = np.linalg.eig(A)
    np.testing.assert_allclose(A @ modes, modes * values, atol=1e-8)
    quantities = ["time", *names, "a.s", "b.s", "absorber.s", "a.v", "b.v", "absorber.v",
                  "a.frame_a.fx", "b.frame_a.fx", "p.frame.fx", "a.a", "b.a", "absorber.a", "rope.T", "p.frame.fy", "rope.L_total",
                  "rope.L_seg[1]", "rope.L_seg[2]", "rope.wrap[1]", "rope.minWrap", "rope.minLegLength"]
    quantities = list(dict.fromkeys(quantities))
    row = dict(zip(quantities, model.getSolutions(quantities, resultfile=mat)[:, 0]))
    def check(actual, expected):
        np.testing.assert_allclose(actual, expected, atol=2e-7, rtol=1e-7)
    check(row["time"], 0)
    check([row[n] for n in names], np.ravel(result.x0))
    x = row["a.s"] - 1
    expected = sign * np.sqrt(max(preload-16, 0)/64)
    check([x, row["b.s"]-1, row["absorber.s"]-1], [expected, -expected, expected])
    check([row[n] for n in ("a.v","b.v","absorber.v","a.a","b.a","absorber.a")], 0)
    check([row["rope.T"], row["p.frame.fy"], row["rope.L_total"]], [19.62,-39.24,4+np.pi/4])
    check([row[n] for n in ("a.frame_a.fx", "b.frame_a.fx", "p.frame.fx")], 0)
    span = min(row["rope.L_seg[1]"], row["rope.L_seg[2]"]) - row["rope.minLegLength"]
    wrap = min(row["rope.wrap[1]"], 2*np.pi-row["rope.wrap[1]"]) - row["rope.minWrap"]
    if min(span, wrap) <= 0:
        raise ValueError("Rope domain exit")
    # Modal ansatz M q'' + K q = 0, mu = squared angular frequency.
    tangent = 16-preload+192*expected**2
    mus = np.sort(np.roots([4, -(tangent+20), 4*tangent]))
    roots = np.sqrt(-mus.astype(complex))
    expected_values = np.r_[0, roots, -roots]
    # All five roots are distinct at the sampled noncritical points.
    check([min(abs(values-z)) for z in expected_values], 0)
    check(len(values), len(expected_values))
    zero_mode = modes[:, np.argmin(abs(values))]
    check(abs(zero_mode[names.index("rope.wrap[1]")]), 1)
    ratios = []
    for mu in mus:
        target = np.sqrt(complex(-mu))
        idx = np.argmin(abs(values-target))
        v = modes[:, idx]
        ratio = v[names.index("absorber.s")] / v[names.index("a.s")]
        check(ratio, 4/(4-mu))
        ratios.append(ratio.real)
    np.savez(WORK/(label+".npz"), states=names, x0=result.x0, A=A, values=values, vectors=modes)
    print(label, "x", x, "spectrum", values, "absorber/a", ratios, "margins", span, wrap)
    return x

def main():
    session = OMCSessionLocal(omhome=str(OM))
    try:
        for expr in ['loadModel(Modelica,{"4.1.0"})', *[f'loadFile("{p.as_posix()}")'
                     for p in (PM, REPO/"Sollab/package.mo", HERE/"RopeRest.mo")]]:
            if not session.sendExpression(expr):
                raise RuntimeError(expr)
        model = ModelicaSystemOMC(session=session, work_directory=WORK)
        model.model(model_name="BistableRopeAbsorber", model_file=HERE/"BistableRopeAbsorber.mo")
        for preload, seed, sign in [(8,0,0), (32,0,0), (32,-0.55,-1), (32,0.55,1)]:
            investigate(model, preload, seed, sign)
        for h in (0.4, 0.2):
            plus = investigate(model, 32+h, 0.55, 1)
            minus = investigate(model, 32-h, 0.55, 1)
            gradient = (plus-minus)/(2*h)
            np.testing.assert_allclose(gradient, 1/64, rtol=1e-4)
            print("h", h, "dx/dpreload", gradient)
    finally:
        session.sendExpression("quit()")

if __name__ == "__main__":
    logging.basicConfig(filename=WORK/"native.log", filemode="w", level=logging.DEBUG)
    main()
    log = (WORK/"native.log").read_text()
    warnings = [line for line in log.splitlines() if re.match(r"LOG_\w+\s*\|\s*(?:warning|error|assert)\s*\|", line)]
    if any("You are overriding seed with a small value or zero." not in line for line in warnings):
        raise RuntimeError(f"Review native diagnostics in {WORK}")
    print("Evidence", WORK)
