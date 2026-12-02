"""Thin native build, run, stop-reason and regime-bracketing helpers (no physics)."""
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
import re, subprocess, tempfile, xml.etree.ElementTree as ET

import numpy as np
from scipy.io import loadmat

from native_toolchain import OM, PM, REPO, environment, require_effective_overrides, require_overrides_applied


@dataclass(frozen=True)
class RunResult:
    time: np.ndarray; data: dict; stop_reason: str | None; stop_time: float
    at_init: bool; log: str; mat: Path; returncode: int; read: object


def read_trajectory(mat_path):
    mat = loadmat(mat_path, chars_as_strings=False)
    assert "".join(mat["Aclass"][-1]).strip() == "binTrans", f"Expected binTrans MAT: {mat_path}"
    index = dict(zip(["".join(c).strip() for c in mat["name"].T], mat["dataInfo"][:2].T, strict=True))
    time = mat["data_2"][0].astype(float)
    def read(name):
        t, r = index[name]
        v = mat[f"data_{t}"][abs(r) - 1].astype(float) * np.sign(r)
        return np.broadcast_to(v[:1] if t == 1 else v, time.shape)
    return time, read


def extract_stop_reason(log):
    """Return (message_or_None, term_time_or_None, at_init) from a native OMC log."""
    m = re.search(r"Simulation call terminate\(\) at (initialization|time ([-+0-9.eE]+))[^\r\n]*(?:\r?\n[^\n]*Message\s*:\s*([^\r\n]+))?", log)
    if not m:
        return None, None, False
    at_init = m.group(1) == "initialization"
    return (m.group(3).strip() if m.group(3) else ""), (0.0 if at_init else float(m.group(2))), at_init


def _check_grid(time, end, step, label, end_tol=1e-8):
    assert time.size > 1 and np.isfinite(time).all(), f"{label}: missing finite trajectory"
    np.testing.assert_allclose([time[0], time[-1]], [0.0, end], rtol=0, atol=end_tol, err_msg=f"{label}: time endpoints")
    gaps = np.diff(time)
    assert np.all(gaps >= 0) and np.max(gaps) <= 1.01 * step, f"{label}: incomplete time grid"


class NativeBuild:
    def __init__(self, out, env, prefixes, stop, step):
        self.out, self.env, self.prefixes, self.stop, self.step = out, env, prefixes, float(stop), float(step)

    def run(self, label, *, model=None, params=None, observables=(), event=None,
            init_refusal=False, allow_fail=False, timeout=60):
        mat = self.out / f"{label}.mat"
        args = [self.out / f"{model or self.prefixes[0]}.exe", f"-r={mat}"]
        if params:
            args.append("-override=" + ",".join(
                f"{k}={'true' if v is True else 'false' if v is False else f'{v:.17g}'}" for k, v in params.items()))
        proc = subprocess.run(args, cwd=self.out, env=self.env, capture_output=True, text=True, timeout=timeout)
        log = proc.stdout + proc.stderr
        mat.with_suffix(".log").write_text(log, encoding="utf8")
        require_overrides_applied(log)
        reason, term_time, at_init = extract_stop_reason(log)
        if allow_fail:
            return RunResult(np.empty(0), {}, reason, float("nan"), at_init, log, mat, proc.returncode, None)
        assert proc.returncode == 0 and "simulation finished successfully" in log, log
        require_effective_overrides(mat, params)
        time, read = read_trajectory(mat)
        if init_refusal:
            assert at_init and (event is None or event in (reason or "")) and time.size and np.all(time == 0), log
        elif event is not None:
            assert not at_init and reason is not None and event in reason and 0 < term_time <= self.stop, f"{label}: {reason!r}"
            _check_grid(time, term_time, self.step, label, end_tol=5.1e-7)
        else:
            assert reason is None, f"{label}: unexpected termination {reason!r}"
            _check_grid(time, self.stop, self.step, label)
        data = {k: read(k) for k in observables}
        assert all(np.isfinite(v).all() for v in data.values()), f"{label}: nonfinite observable"
        return RunResult(time, data, reason, float(time[-1]), at_init, log, mat, proc.returncode, read)


def build_models(models, sources, *, out=None, prefix="sollab-", stop=1.0, intervals=50,
                 tol=1e-10, visxml=False, visuals=None, extra_mos=(), timeout=180):
    """Build native model(s) once via OMC and optionally verify visual-XML idents."""
    out = Path(out) if out else Path(tempfile.mkdtemp(prefix=prefix))
    out.mkdir(parents=True, exist_ok=True)
    env = environment(); env.update(TMP=str(out), TEMP=str(out))
    specs = [(models, models)] if isinstance(models, str) else [(m, m) if isinstance(m, str) else m for m in models]
    cmds = (['setCommandLineOptions("-d=visxml");'] if visxml or visuals else []) + ['loadModel(Modelica,{"4.1.0"});']
    cmds += [f'loadFile("{Path(s).resolve().as_posix()}");' for s in (PM, REPO / "Sollab/package.mo", *sources)] + list(extra_mos)
    cmds += [f'buildModel({c},stopTime={stop:.17g},numberOfIntervals={intervals},tolerance={tol:.17g},outputFormat="mat"'
             + (f',fileNamePrefix="{n}"' if n != c else "") + ");" for c, n in specs]
    (out / "build.mos").write_text("\ngetErrorString();\n".join(cmds) + "\ngetErrorString();\n", encoding="utf8")
    proc = subprocess.run([OM / "bin/omc.exe", "build.mos"], cwd=out, env=env, capture_output=True, text=True, timeout=timeout)
    log = proc.stdout + proc.stderr; (out / "build.log").write_text(log, encoding="utf8")
    prefixes = [n for _, n in specs]
    assert proc.returncode == 0 and all((out / f"{p}.exe").is_file() for p in prefixes), log
    for p, spec in ({prefixes[0]: visuals} if visuals and not isinstance(visuals, dict) else (visuals or {})).items():
        objs = {n.text for n in ET.parse(out / f"{p}_visual.xml").iter("ident")}
        present, absent = spec if isinstance(spec, tuple) else (spec, ())
        assert set(present) <= objs and not (set(absent) & objs), f"{p}: visual objects mismatch"
    return NativeBuild(out, env, prefixes, stop, stop / intervals)


def bracket(run_flank, low, high, *, expect_low, expect_high):
    """Run two flanks low < high, enforce opposite regime predicates, return (lo, hi, width)."""
    if not (np.isfinite(low) and np.isfinite(high) and low < high):
        raise ValueError(f"Expected finite bracket low < high, got [{low}, {high}]")
    lo, hi = run_flank(low), run_flank(high)
    if not expect_low(lo):
        raise AssertionError(f"Lower flank {low} failed expected regime (stop_reason={getattr(lo, 'stop_reason', None)!r})")
    if not expect_high(hi):
        raise AssertionError(f"Upper flank {high} failed expected regime (stop_reason={getattr(hi, 'stop_reason', None)!r})")
    return lo, hi, float(high - low)


@dataclass(frozen=True)
class LocateResult:
    low: float; high: float; width: float; runs: int; low_result: object; high_result: object
    @property
    def midpoint(self): return 0.5 * (self.low + self.high)


def locate(run_point, low, high, *, expect_low, expect_high, tol, max_iter=64):
    """Bisect a scalar boundary until width <= tol, reusing bracket's regime predicates."""
    if not (np.isfinite(tol) and tol > 0) or max_iter < 0:
        raise ValueError(f"Expected finite tol > 0 and max_iter >= 0, got tol={tol}, max_iter={max_iter}")
    lo_val, hi_val = float(low), float(high)
    lo, hi, width = bracket(run_point, lo_val, hi_val, expect_low=expect_low, expect_high=expect_high)
    runs = 2
    while width > tol:
        if runs - 2 >= max_iter:
            raise RuntimeError(f"Exceeded max_iter={max_iter} with width={width} > tol={tol}")
        mid = 0.5 * (lo_val + hi_val)
        if mid == lo_val or mid == hi_val:
            raise RuntimeError(f"Floating-point precision limit at [{lo_val}, {hi_val}] > tol={tol}")
        res = run_point(mid); runs += 1
        in_lo, in_hi = bool(expect_low(res)), bool(expect_high(res))
        if in_lo == in_hi:
            raise AssertionError(f"Midpoint {mid} unclassified/ambiguous: expect_low={in_lo}, expect_high={in_hi}")
        if in_lo:
            lo_val, lo = mid, res
        else:
            hi_val, hi = mid, res
        width = float(hi_val - lo_val)
    return LocateResult(lo_val, hi_val, width, runs, lo, hi)


def spectral_point(model, params, *, zero_tol=1e-8, **op_kwargs):
    """Linearize via operating_point/spectrum and report max Re(lambda) on non-zero modes."""
    from sollab_analysis import operating_point, spectrum
    op = operating_point(model, params, **op_kwargs)
    spec = spectrum(op, zero_tol=zero_tol)
    active = [row["growth"] for row in spec.table if not row["zero"]]
    if not active:
        raise ValueError("No non-zero eigenvalues available to classify stability")
    return SimpleNamespace(op=op, spectrum=spec, max_real=float(max(active)))


def is_stable(margin=0.0): return lambda pt: pt.max_real < -margin
def is_unstable(margin=0.0): return lambda pt: pt.max_real > margin
