"""Repeat native t=0 linearizations and check the measured operating point and modes."""
import re

import subprocess
import time
import numpy as np
from build import OUT, environment
from native_toolchain import load_mat, require_effective_overrides, require_overrides_applied


def run(case, overrides, label):
    root = OUT / case
    dest = root / label
    dest.mkdir(exist_ok=True)
    matrix = dest / "linearized_model.mo"
    matrix.unlink(missing_ok=True)
    (dest / "point.mat").unlink(missing_ok=True)
    args = [root / (case + ".exe"), "-inputPath=" + str(root), "-l=0", "-outputFormat=mat", "-r=point.mat"]
    if overrides:
        args.append("-override=" + ",".join(f"{k}={v}" for k, v in overrides.items()))
    start = time.perf_counter()
    proc = subprocess.run(args, cwd=dest, env=environment(), capture_output=True, text=True)
    log = proc.stdout + proc.stderr
    (dest / "runtime.log").write_text(log)
    require_overrides_applied(log)
    if proc.returncode or not matrix.exists() or re.search(r'\|\s*(?:error|assert)\s*\|', log):
        raise RuntimeError(f"Invalid native run at {dest}")
    model = matrix.read_text()
    rows = re.search(r"Real A\[n, n\]\s*=\s*\[([^\]]+)\]", model)[1]
    A = np.array([[float(v) for v in row.split(",")] for row in rows.split(";")])
    names = re.findall(r"Real 'x_(.*?)' = x\[", model)
    values, modes = np.linalg.eig(A)
    check(A @ modes, modes * values, atol=1e-9)
    np.savez(dest / "modes.npz", states=names, A=A, values=values, vectors=modes)
    if len(names) != A.shape[0]:
        raise ValueError("Missing native state aliases")
    require_effective_overrides(dest / "point.mat", overrides)
    point = load_mat(dest / "point.mat")[0]
    return point, A, values, time.perf_counter()-start


def check(value, expected, atol=1e-6):
    np.testing.assert_allclose(value, expected, atol=atol, rtol=0)


if __name__ == "__main__":
    for k in (4, 7, 9.5, 10, 14):
        for seed in (-2, 0, 2):
            row, A, vals, elapsed = run("PendulumRest", {"spring.c":k,"seed":seed}, f"k{k}_s{seed}")
            q = row["joint.phi"]
            check([row["joint.w"],row["joint.z"],9.81*np.sin(q)-k*q], 0)
            if k < 9.81 and np.sign(q) != np.sign(seed):
                raise ValueError("Native initialization selected a different branch")
            check(A, [[0,1],[9.81*np.cos(q)-k,0]], atol=2e-5)
            print(f"k={k} seed={seed} q={q:.8f} slope={A[1,0]:.8f} seconds={elapsed:.3f}")
    for m in (1.5, 2, 2.5, 3):
        row, A, vals, elapsed = run("RopeRest", {"mb.m":m}, f"m{m}")
        check([row[x] for x in ("a.v","b.v","a.a","b.a")], 0)
        check([row["a.s"],row["a.s"]+row["b.s"],row["rope.T"]],
              [1+(m-2)*9.81/16,2,m*9.81])
        check(sorted(abs(vals)), [0,*[np.sqrt(16/(2+m))]*2])
        print(f"m={m} a.s={row['a.s']:.7f} omega={max(vals.imag):.8f} seconds={elapsed:.3f}")
    inferred, *_ = run("RopeInferRest", {}, "length_from_pose")
    check([inferred["a.s"],inferred["b.s"],inferred["rope.L_total"]], [1.3065625, 1, 4+np.pi/4-0.3065625])
    print("Inferred length",inferred["rope.L_total"])
    row, A, vals, elapsed = run("WedgeRest", {}, "stock_guess")
    check([row[j+"."+v] for j in ("floorRail","inclineRail","railB","railC") for v in ("a","v")],0)
    check(sorted(v.imag for v in vals if v.imag>1e-5),[1.15170168,2.26794120,3.57125651])
    check(row["rope.L_total"],10.48873665530161)
    check(row["rope.T"],18.34831970)
    assert min(row["N_floor"],row["N_incline"])>0
    print("Wedge frequencies", sorted(vals.imag), "seconds",elapsed)
