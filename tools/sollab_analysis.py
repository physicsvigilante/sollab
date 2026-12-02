"""Operating points on the pinned Windows toolchain (OMPython 4.1, NumPy)."""
import logging
import os
import re
import tempfile
from collections import defaultdict
from contextlib import closing, contextmanager
from pathlib import Path
from types import SimpleNamespace
from uuid import uuid4

import numpy as np
from OMPython import ModelicaSystemOMC, OMCSessionLocal
from native_toolchain import OM, PM, PROFILE, REPO, environment


@contextmanager
def open_model(model_name, files, workdir):
    """Build once. files lists dependencies first and the defining .mo last."""
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    build = tempfile.mkdtemp(prefix=model_name.split(".")[-1] + "-", dir=workdir)
    prior = {k: os.environ.get(k) for k in ("APPDATA", "PATH", "OPENMODELICALIBRARY")}
    env = environment()
    os.environ.update({k: env[k] for k in prior})
    os.environ["OPENMODELICALIBRARY"] = str(PROFILE / ".openmodelica/libraries")
    try:
        session = OMCSessionLocal(omhome=str(OM))
        try:
            setup = ['loadModel(Modelica,{"4.1.0"})']
            for path in (PM, REPO / "Sollab/package.mo", *files[:-1]):
                setup.append(f'loadFile("{Path(path).resolve().as_posix()}")')
            for expr in setup:
                if not session.sendExpression(expr):
                    raise RuntimeError(f"{expr}: {session.sendExpression('getErrorString()')}")
            model = ModelicaSystemOMC(session=session, work_directory=build)
            model.set_command_line_options(command_line_option="-d=infoXmlOperations")
            model.model(model_name=model_name, model_file=Path(files[-1]).resolve())
            yield model
        finally:
            session.sendExpression("quit()")
    finally:
        for key, value in prior.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def operating_point(model, params, observables=(), must_be_zero=(), log_check=True):
    """Run serially per model. OMPython retains previous parameter overrides."""
    mat = model.getWorkDirectory() / f"point-{uuid4().hex}.mat"
    if params:
        model.setParameters(**params)
    logger = logging.getLogger("OMPython.model_execution")
    level = logger.level
    log = mat.with_suffix(".log")
    with closing(logging.FileHandler(log, encoding="utf8")) as handler:
        logger.addHandler(handler)
        logger.setLevel(logging.DEBUG)
        try:
            result = model.linearize(lintime=0, simargs={"r": mat.as_posix()})
        finally:
            logger.removeHandler(handler)
            logger.setLevel(level)
    if log_check:
        native = log.read_text(encoding="utf8")
        for severity, message in re.findall(r"^LOG_\w+\s*\|\s*(warning|error|assert)\s*\|\s*(.*)$", native, re.M | re.I):
            if severity.lower() == "warning" and message in {
                f"You are overriding {key} with a small value or zero." for key in params
            }:
                continue
            raise ValueError(f"{log}: {message}")
        if "initialization finished successfully" not in native or "simulation finished successfully" not in native:
            raise ValueError(f"Incomplete run: {log}")
    available = model.getSolutions(resultfile=mat)
    aliases = defaultdict(list)
    for name in available:
        aliases[name.translate(str.maketrans(".[]", "_()"))].append(name)
    states = []
    for label in result.stateVars:
        matches = aliases[label]
        if len(matches) != 1:
            raise ValueError(f"State {label!r} has candidates {matches}")
        states.append(matches[0])
    ropes = {}
    required = ["time", *states, *observables, *must_be_zero]
    for marker in available:
        if marker == "minLegLength" or marker.endswith(".minLegLength"):
            prefix = marker.removesuffix("minLegLength")
            spans = [n for n in available if n.startswith(prefix + "L_seg[")]
            wraps = [n for n in available if n.startswith(prefix + "wrap[")]
            ropes[prefix] = spans, wraps
            required.extend([marker, prefix+"minWrap", prefix+"T", *spans, *wraps])
    names = list(dict.fromkeys(required))
    row = dict(zip(names, model.getSolutions(names, resultfile=mat)[:, 0], strict=True))
    if not np.all(np.isfinite(list(row.values()))):
        raise ValueError(f"Nonfinite operating point: {mat}")
    x0 = np.ravel(result.x0)
    np.testing.assert_allclose([row[n] for n in states], x0, atol=2e-7, rtol=1e-7)
    np.testing.assert_allclose([row["time"], *(row[n] for n in must_be_zero)], 0, atol=2e-7)
    margins = {}
    for prefix, (spans, wraps) in ropes.items():
        span = min(row[n] for n in spans) - row[prefix+"minLegLength"]
        reserve = dict(span=span, tension=row[prefix+"T"])
        if len(spans) != len(wraps) + 1:
            raise ValueError(f"Incomplete rope geometry: {prefix}")
        if wraps:
            reserve["wrap"] = min(min(row[n], 2*np.pi-row[n]) for n in wraps) - row[prefix+"minWrap"]
        if min(reserve.values()) <= 0:
            raise ValueError(f"{prefix} outside taut smooth domain: {reserve}")
        margins[prefix[:-1]] = reserve
    return SimpleNamespace(A=np.asarray(result.A), states=states, x0=x0, row=row, margins=margins, file=mat)


def spectrum(op, zero_tol=1e-8):
    """One row per eigenpair, in NumPy order. Dominance uses raw state units."""
    values, vectors = np.linalg.eig(op.A)
    np.testing.assert_allclose(op.A @ vectors, vectors * values, atol=1e-8, rtol=1e-7)
    table = []
    for value, vector in zip(values, vectors.T):
        zero = abs(value) <= zero_tol
        table.append(dict(omega=abs(value.imag), growth=value.real, zero=zero,
                          dominant=op.states[np.argmax(abs(vector))] if zero else None))
    return SimpleNamespace(values=values, vectors=vectors, table=table)


def mode_shape(op, mode, coords, reference):
    """Project a full right eigenvector; keep complex relative phases."""
    ref = mode[op.states.index(reference)]
    if abs(ref) <= 1e-12 * np.max(abs(mode)):
        raise ValueError(f"Unresolved reference component {reference}")
    return np.array([mode[op.states.index(n)] / ref for n in coords])
