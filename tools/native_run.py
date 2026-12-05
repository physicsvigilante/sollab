"""Thin native build, run, stop-reason and regime-bracketing helpers (no physics)."""
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
import re, subprocess, tempfile, xml.etree.ElementTree as ET

import numpy as np
from scipy.io import loadmat

from native_toolchain import OM, PM, REPO, environment, require_effective_overrides, require_overrides_applied

_AUTO_INNER_RE = re.compile(
    r"An inner declaration for outer component\b[^\r\n]*could not be found and was automatically generated",
    re.IGNORECASE,
)


def _is_str_collection(obj):
    return (
        not isinstance(obj, (str, bytes, dict))
        and hasattr(obj, "__iter__")
        and all(isinstance(x, str) for x in obj)
    )


def _unpack_visual_spec(spec):
    """Unpack visuals spec into (present, absent) identifier sets.

    Accepts any non-string iterable of ident strings as present-only (including
    tuples of strings like ``("a", "b")``), or a 2-tuple ``(present, absent)``
    of iterables of ident strings.
    """
    if isinstance(spec, (str, bytes, dict)) or not hasattr(spec, "__iter__"):
        raise TypeError(
            f"visuals spec must be an iterable of ident strings or a (present, absent) pair, got {spec!r}"
        )
    items = list(spec)
    if isinstance(spec, tuple) and len(items) == 2 and all(_is_str_collection(part) for part in items):
        return set(items[0]), set(items[1])
    if all(isinstance(x, str) for x in items):
        return set(items), set()
    raise ValueError(
        f"Invalid or ambiguous visuals spec {spec!r}; pass an iterable of ident strings "
        "or a (present, absent) 2-tuple of iterables of ident strings"
    )


def _check_witnesses(witness, params, read, label):
    if not witness:
        return
    if not hasattr(witness, "items"):
        raise TypeError(f"{label}: witness must be a mapping from observable name to witness spec")
    p_map = dict(params or {})
    for obs, spec in witness.items():
        if callable(spec):
            out = spec(p_map)
            if not (isinstance(out, tuple) and len(out) == 2):
                raise TypeError(f"{label}: witness callable for {obs!r} must return (expected, tol)")
            expected, tol = out
        elif isinstance(spec, tuple) and len(spec) == 2 and callable(spec[0]):
            expected, tol = spec[0](p_map), spec[1]
        else:
            raise TypeError(
                f"{label}: witness for {obs!r} must be callable(params) -> (expected, tol) or (callable, tol)"
            )
        if not (np.isfinite(expected) and np.isfinite(tol) and tol >= 0):
            raise ValueError(
                f"{label}: witness for {obs!r} requires finite expected and tol >= 0, got ({expected!r}, {tol!r})"
            )
        actual = float(read(obs)[0])
        if not np.isfinite(actual) or abs(actual - expected) > tol:
            raise AssertionError(
                f"{label}: witness {obs!r} at t0={actual:.12g} != expected {expected:.12g} "
                f"(|diff|={abs(actual - expected):.3e} > tol={tol:g}); "
                "parameter override may have been folded at compile time"
            )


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
            init_refusal=False, allow_fail=False, witness=None, timeout=60):
        mat = self.out / f"{label}.mat"
        log_path = mat.with_suffix(".log")
        mat.unlink(missing_ok=True)
        log_path.unlink(missing_ok=True)
        args = [self.out / f"{model or self.prefixes[0]}.exe", f"-r={mat}"]
        if params:
            args.append("-override=" + ",".join(
                f"{k}={'true' if v is True else 'false' if v is False else f'{v:.17g}'}" for k, v in params.items()))
        proc = subprocess.run(args, cwd=self.out, env=self.env, capture_output=True, text=True, timeout=timeout)
        log = proc.stdout + proc.stderr
        log_path.write_text(log, encoding="utf8")
        require_overrides_applied(log)
        reason, term_time, at_init = extract_stop_reason(log)
        if allow_fail and (proc.returncode != 0 or bool(reason)):
            return RunResult(np.empty(0), {}, reason, float("nan"), at_init, log, mat, proc.returncode, None)
        assert proc.returncode == 0 and "simulation finished successfully" in log, log
        assert mat.is_file(), f"{label}: missing result file {mat}"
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
        _check_witnesses(witness, params, read, label)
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
    prefixes = [n for _, n in specs]
    visual_map = {} if visuals is None else (visuals if isinstance(visuals, dict) else {prefixes[0]: visuals})
    visual_checks = {p: _unpack_visual_spec(spec) for p, spec in visual_map.items()}
    want_visxml = bool(visxml or visual_checks)
    for p in prefixes:
        for suffix in (".exe", "_init.xml", "_info.json", "_visual.xml"):
            (out / f"{p}{suffix}").unlink(missing_ok=True)
    cmds = (['setCommandLineOptions("-d=visxml");'] if want_visxml else []) + ['loadModel(Modelica,{"4.1.0"});']
    cmds += [f'loadFile("{Path(s).resolve().as_posix()}");' for s in (PM, REPO / "Sollab/package.mo", *sources)] + list(extra_mos)
    cmds += [f'buildModel({c},stopTime={stop:.17g},numberOfIntervals={intervals},tolerance={tol:.17g},outputFormat="mat"'
             + (f',fileNamePrefix="{n}"' if n != c else "") + ");" for c, n in specs]
    (out / "build.mos").write_text("\ngetErrorString();\n".join(cmds) + "\ngetErrorString();\n", encoding="utf8")
    proc = subprocess.run([OM / "bin/omc.exe", "build.mos"], cwd=out, env=env, capture_output=True, text=True, timeout=timeout)
    log = proc.stdout + proc.stderr; (out / "build.log").write_text(log, encoding="utf8")
    assert proc.returncode == 0, log
    auto_inners = _AUTO_INNER_RE.findall(log)
    if auto_inners:
        raise RuntimeError(
            "OMC auto-generated a missing inner component (check world instance name, e.g. "
            "`inner PlanarMechanics.PlanarWorld planarWorld;` or `inner Modelica.Mechanics.MultiBody.World world;`):\n"
            + "\n".join(dict.fromkeys(auto_inners))
        )
    build_pairs = re.findall(r'\{\s*"([^"]*)"\s*,\s*"([^"]*)"\s*\}', proc.stdout)
    hint = ("\nHint: OMC reports a reserved Modelica word used as a name (e.g. a component called `block`, "
            "`model`, `class`, `type`, `record`, `connector`, `function`, `package`, `end`) as \"No viable "
            "alternative near token: <the type before it>\"; rename it.") if "No viable alternative near token" in log else ""
    assert len(build_pairs) >= len(specs) and all(a and b for a, b in build_pairs[-len(specs):]), (
        f"buildModel returned empty result(s): {build_pairs[-len(specs):]!r}\n{log}{hint}"
    )
    for p in prefixes:
        for suffix in (".exe", "_init.xml", "_info.json"):
            assert (out / f"{p}{suffix}").is_file(), f"Missing fresh build artifact {p}{suffix}\n{log}"
        if want_visxml:
            assert (out / f"{p}_visual.xml").is_file(), f"Missing fresh visual artifact {p}_visual.xml\n{log}"
    for p, (present, absent) in visual_checks.items():
        objs = {n.text for n in ET.parse(out / f"{p}_visual.xml").iter("ident")}
        assert present <= objs and not (absent & objs), f"{p}: visual objects mismatch"
    return NativeBuild(out, env, prefixes, stop, stop / intervals)


def _check_indeterminate(point, x):
    if getattr(point, "indeterminate", False):
        raise ValueError(f"Indeterminate band at {x}: {getattr(point, 'indeterminate_reasons', ())}")


def bracket(run_flank, low, high, *, expect_low, expect_high):
    """Run two flanks low < high, enforce exclusive opposite regime predicates, return (lo, hi, width)."""
    if not (np.isfinite(low) and np.isfinite(high) and low < high):
        raise ValueError(f"Expected finite bracket low < high, got [{low}, {high}]")
    lo, hi = run_flank(low), run_flank(high)
    _check_indeterminate(lo, low)
    _check_indeterminate(hi, high)
    lo_in_lo, lo_in_hi = bool(expect_low(lo)), bool(expect_high(lo))
    if not lo_in_lo or lo_in_hi:
        raise AssertionError(
            f"Lower flank {low} failed exclusive regime check: expect_low={lo_in_lo}, expect_high={lo_in_hi} "
            f"(stop_reason={getattr(lo, 'stop_reason', None)!r})"
        )
    hi_in_lo, hi_in_hi = bool(expect_low(hi)), bool(expect_high(hi))
    if hi_in_lo or not hi_in_hi:
        raise AssertionError(
            f"Upper flank {high} failed exclusive regime check: expect_low={hi_in_lo}, expect_high={hi_in_hi} "
            f"(stop_reason={getattr(hi, 'stop_reason', None)!r})"
        )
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
        _check_indeterminate(res, mid)
        in_lo, in_hi = bool(expect_low(res)), bool(expect_high(res))
        if in_lo == in_hi:
            raise AssertionError(f"Midpoint {mid} unclassified/ambiguous: expect_low={in_lo}, expect_high={in_hi}")
        if in_lo:
            lo_val, lo = mid, res
        else:
            hi_val, hi = mid, res
        width = float(hi_val - lo_val)
    return LocateResult(lo_val, hi_val, width, runs, lo, hi)


def spectral_point(model, params, *, zero_tol=1e-8, neutral=(), neutral_count=None, **op_kwargs):
    """Linearize via operating_point/spectrum; require near-zero modes to be declared in neutral."""
    from sollab_analysis import operating_point, spectrum
    op = operating_point(model, params, **op_kwargs)
    spec = spectrum(op, zero_tol=zero_tol)
    neutral_set = set(neutral)
    active, excluded, indeterminate_reasons = [], [], []
    for val, row in zip(spec.values, spec.table):
        if row["zero"]:
            dom = row["dominant"]
            if dom in neutral_set:
                excluded.append(dict(
                    value=val, dominant=dom,
                    reason=f"declared neutral direction {dom!r} (|lambda|={abs(val):.3e} <= {zero_tol:g})",
                ))
            else:
                indeterminate_reasons.append(
                    f"undeclared near-zero mode dominant={dom!r} (lambda={val:.3e}, |lambda|={abs(val):.3e} <= {zero_tol:g})"
                )
        else:
            active.append(row["growth"])
    if neutral_count is not None and len(excluded) != neutral_count:
        indeterminate_reasons.append(
            f"expected {neutral_count} declared neutral mode(s) for {sorted(neutral_set)}, found {len(excluded)}"
        )
    if not active:
        raise ValueError("No non-zero eigenvalues available to classify stability")
    indeterminate = bool(indeterminate_reasons)
    max_real = float("nan") if indeterminate else float(max(active))
    return SimpleNamespace(
        op=op,
        spectrum=spec,
        max_real=max_real,
        indeterminate=indeterminate,
        excluded=tuple(excluded),
        indeterminate_reasons=tuple(indeterminate_reasons),
    )


def _require_determinate(pt):
    if getattr(pt, "indeterminate", False):
        raise ValueError(f"Indeterminate stability point (indeterminate band): {getattr(pt, 'indeterminate_reasons', ())}")


def is_stable(margin=0.0):
    def _check(pt):
        _require_determinate(pt)
        return pt.max_real < -margin
    return _check


def is_unstable(margin=0.0):
    def _check(pt):
        _require_determinate(pt)
        return pt.max_real > margin
    return _check
