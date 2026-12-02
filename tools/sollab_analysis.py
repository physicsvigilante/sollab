"""Native operating-point and trajectory analysis on the pinned Windows toolchain."""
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


def _assembly_elements(instance):
    """OMC leaves inherited declarations under extends, with modifiers applied."""
    for element in instance.get("elements", []):
        if element["$kind"] == "extends":
            yield from _assembly_elements(element["baseClass"])
        elif element["$kind"] == "component" and element.get("condition") is not False:
            yield element


def energy_ledger(result_file, instance_file, *, energy_tol, rope_power_tol):
    """Mechanical energy [J] on the native event grid. See cookbook section 10.

    Pair an unfiltered OMC MAT with getModelInstance JSON from the same build.
    Assumes an audited assembly with no custom work, storage or impact laws.
    Tolerances are absolute, in joules and watts respectively.
    """
    import json
    from scipy.integrate import cumulative_trapezoid
    from scipy.io import loadmat

    if not all(np.isfinite(x) and x >= 0 for x in (energy_tol, rope_power_tol)):
        raise ValueError("Expected finite nonnegative energy and rope power tolerances")
    instance = json.loads(Path(instance_file).read_bytes())
    if instance.get("restriction") not in {"model", "class", "block"} or "elements" not in instance:
        raise ValueError("Expected an OMC model instance from the simulation build")
    mat = loadmat(result_file, chars_as_strings=False)
    if "".join(mat["Aclass"][-1]).strip() != "binTrans":
        raise ValueError("Expected OMC binTrans MAT trajectory")
    names = ["".join(chars).strip() for chars in mat["name"].T]
    index = dict(zip(names, mat["dataInfo"][:2].T, strict=True))
    time = mat["data_2"][0].astype(float)
    if len(time) < 2 or not np.isfinite(time).all() or np.any(np.diff(time) < 0) or time[-1] <= time[0]:
        raise ValueError("Expected a finite forward trajectory with positive duration")

    def read(path):
        if path not in index:
            raise ValueError(f"Missing required result {path}")
        table, row = index[path]
        if table not in (1, 2) or row == 0:
            raise ValueError(f"Invalid MAT result index for {path}")
        values = mat[f"data_{table}"][abs(row)-1].astype(float) * np.sign(row)
        if not np.all(np.isfinite(values)):
            raise ValueError(f"Nonfinite result {path}")
        return values[0] if table == 1 else values

    def integrate(effort, coordinate):
        return cumulative_trapezoid(np.broadcast_to(effort, time.shape),
                                    np.broadcast_to(coordinate, time.shape), initial=0.)

    trans = "Modelica.Mechanics.Translational."
    rot = "Modelica.Mechanics.Rotational."
    planar = "PlanarMechanics."
    world_class = planar + "PlanarWorld"
    passive = {world_class, planar+"Parts.Fixed", planar+"Parts.FixedTranslation",
               planar+"Joints.Prismatic", planar+"Joints.Revolute", rot+"Components.IdealGearR2T",
               trans+"Components.Fixed", rot+"Components.Fixed",
               "Modelica.Thermal.HeatTransfer.Components.HeatCapacitor"}
    passive.update("Sollab.Visualizers." + view for view in
                   ("BoxView", "RodView", "SpringView", "DiskView", "WeightView"))
    passive.update({trans+"Sensors.PowerSensor", rot+"Sensors.PowerSensor", planar+"Sensors.Power"})
    components = {}
    for e in _assembly_elements(instance):
        typ = e["type"]
        if isinstance(typ, str):
            if typ in {"Real", "Boolean", "Integer", "String"}:
                continue
            raise ValueError(f"Unresolved component type {typ}")
        if typ["restriction"] in {"type", "enumeration"}:
            continue
        if e.get("dims") or e.get("condition", True) is not True:
            raise ValueError(f"Unsupported component array or conditional {e['name']}")
        components[e["name"]] = typ
    worlds = [n for n, typ in components.items() if typ["name"] == world_class]
    kinetic, gravity, elastic, heat, work = (np.zeros_like(time) for _ in range(5))
    ropes = {}
    for name, typ in components.items():
        cls = typ["name"]

        def v(field):
            return read(f"{name}.{field}")

        if cls in passive:
            continue
        if cls == planar+"Parts.Body":
            kinetic += .5*(v("m")*(v("v[1]")**2 + v("v[2]")**2) + v("I")*v("w")**2)
            switch = next(e for e in typ["elements"] if e.get("name") == "enableGravity")
            enabled = switch.get("value", {}).get("binding")
            if not isinstance(enabled, bool) or len(worlds) != 1:
                raise ValueError(f"Unresolved gravity for {name}")
            if enabled:
                for axis in (1, 2):
                    gravity -= v("m")*read(f"{worlds[0]}.g[{axis}]")*v(f"r[{axis}]")
        elif cls == trans+"Components.Mass":
            kinetic += .5*v("m")*v("v")**2
        elif cls == rot+"Components.Inertia":
            kinetic += .5*v("J")*v("w")**2
        elif cls in {trans+"Components.Spring", rot+"Components.Spring"}:
            q = "s_rel" if cls.startswith(trans) else "phi_rel"
            elastic += .5*v("c")*(v(q)-v(q+"0"))**2
        elif cls in {trans+"Components.SupportFriction", rot+"Components.BearingFriction",
                     trans+"Components.Damper", rot+"Components.Damper"}:
            heat += integrate(v("lossPower"), time)
        elif cls in {trans+"Sources.Force", rot+"Sources.Torque"}:
            if cls.startswith(trans):
                effort, coord = v("f"), v("s")
            else:
                effort, coord = v("tau"), v("flange.phi")
                support = next(e for e in _assembly_elements(typ) if e["name"] == "useSupport")
                enabled = support.get("value", {}).get("binding")
                if not isinstance(enabled, bool):
                    raise ValueError(f"Unresolved support for {name}")
                if enabled:
                    coord = coord - v("support.phi")
            work += integrate(effort, coord)
        elif cls == "Sollab.Ropes.PlanarRope":
            ropes[name] = float(np.max(np.abs(v("totalPower"))))
            if ropes[name] > rope_power_tol:
                raise ValueError(f"{name} net power exceeds tolerance: {ropes[name]} W")
        else:
            raise ValueError(f"Unsupported component {name} ({cls})")
    budget = kinetic + gravity + elastic + heat - work
    residual = budget - budget[0]
    error = np.max(np.abs(residual))
    if not np.isfinite(error) or error > energy_tol:
        raise ValueError(f"Energy closure exceeds tolerance: {error} J")
    return SimpleNamespace(time=time, kinetic=kinetic, gravity=gravity, elastic=elastic,
                           heat=heat, work=work, budget=budget, residual=residual,
                           rope_peak_power=ropes)
