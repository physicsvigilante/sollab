"""Native operating-point and trajectory analysis on the pinned Windows toolchain."""
import ast
import json
import logging
import os
import re
import tempfile
from collections import defaultdict
from contextlib import closing, contextmanager
from fractions import Fraction
from itertools import product
from pathlib import Path
from types import SimpleNamespace
from uuid import uuid4

import numpy as np
from OMPython import ModelicaSystemOMC, OMCSessionLocal
from native_toolchain import OM, PM, REPO, environment


def _parse_omc_string(raw):
    if not isinstance(raw, str):
        return ""
    text = raw.strip()
    try:
        decoded = json.loads(text)
        return decoded.strip() if isinstance(decoded, str) else ""
    except json.JSONDecodeError:
        return text.strip('"').strip()


def _omc_error(session, workdir, stmt=None):
    """Return OMC's getErrorString(), re-running stmt via runScript if OMPython drained the queue."""
    err = _parse_omc_string(session.sendExpression("getErrorString()", parsed=False))
    if err or not stmt:
        return err
    workdir = Path(workdir)
    mos = workdir / "_omc_error_probe.mos"
    out = workdir / "_omc_error_probe.txt"
    out.unlink(missing_ok=True)
    mos.write_text(f'{stmt};\nwriteFile("{out.as_posix()}", getErrorString());\n', encoding="utf8")
    session.sendExpression(f'runScript("{mos.as_posix()}")', parsed=False, raise_on_error=False)
    return out.read_text(encoding="utf8").strip() if out.exists() else ""


@contextmanager
def open_model(model_name, files, workdir, flags=()):
    """Build once. files lists dependencies first and the defining .mo last.

    flags are extra OMC command-line options applied before the build, for example
    "--maxSizeLinearization=2000" for chains with more than 500 states.
    """
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    build = tempfile.mkdtemp(prefix=model_name.split(".")[-1] + "-", dir=workdir)
    prior = {k: os.environ.get(k) for k in ("APPDATA", "PATH", "OPENMODELICALIBRARY")}
    env = environment()
    os.environ.update({k: env[k] for k in prior})
    try:
        session = OMCSessionLocal(omhome=str(OM))
        try:
            setup = ['loadModel(Modelica,{"4.1.0"})']
            for path in (PM, REPO / "Sollab/package.mo", *files[:-1]):
                setup.append(f'loadFile("{Path(path).resolve().as_posix()}")')
            for expr in setup:
                if not session.sendExpression(expr):
                    raise RuntimeError(f"{expr}: {_omc_error(session, build, expr)}")
            model = ModelicaSystemOMC(session=session, work_directory=build)
            model.set_command_line_options(command_line_option="-d=infoXmlOperations")
            for flag in flags:
                model.set_command_line_options(command_line_option=flag)
            model_file = Path(files[-1]).resolve()
            try:
                model.model(model_name=model_name, model_file=model_file)
            except Exception as exc:
                if not model_file.is_file():
                    raise
                err = _omc_error(session, build)
                if not err:
                    if not session.sendExpression(f"existClass({model_name})", raise_on_error=False):
                        err = _omc_error(session, build, f'loadFile("{model_file.as_posix()}")')
                    if not err:
                        err = _omc_error(session, build, f"buildModel({model_name})")
                if err:
                    raise RuntimeError(f"Failed to build {model_name}:\n{err}") from exc
                raise
            model._sollab_baseline = dict(model.getParameters())
            yield model
        finally:
            session.sendExpression("quit()")
    finally:
        for key, value in prior.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value


def phase_transfer(run, bindings, *, atol):
    """Apply {start_parameter: (native_column, value)} and verify scalar starts.

    run(**overrides) returns a mapping of observable names to native sample
    arrays. The caller owns event checks, the state map and physical balances.
    """
    if not bindings or not np.isfinite(atol) or atol < 0:
        raise ValueError("Expected start bindings and a finite nonnegative absolute tolerance")
    overrides = {key: float(value) for key, (_, value) in bindings.items()}
    if not np.isfinite(list(overrides.values())).all():
        raise ValueError("Nonfinite start value")
    data = run(**overrides)
    for key, (column, _) in bindings.items():
        values = np.asarray(data[column], dtype=float)
        if values.ndim != 1 or not values.size or not np.isfinite(values[0]):
            raise ValueError(f"Expected a finite first sample for {column}")
        if abs(values[0] - overrides[key]) > atol:
            raise ValueError(f"{key} initialized {column} to {values[0]}, expected {overrides[key]}")
    return data


def operating_point(model, params, observables=(), must_be_zero=(), log_check=True, tension_free=()):
    """Run serially per model, resetting overrides to the open_model baseline before applying params.

    tension_free names ropes (instance paths) whose length port is a probe row: their geometric
    reserves are still required and tension may be zero, but compression beyond the rope's own
    zeroTensionTol is refused. The reported tension margin is the true tension.
    """
    mat = model.getWorkDirectory() / f"point-{uuid4().hex}.mat"
    baseline = getattr(model, "_sollab_baseline", None)
    if baseline is not None:
        if hasattr(model, "_params") and hasattr(model, "_override_variables"):
            model._params.update(baseline)
            model._override_variables.clear()
        else:
            model.setParameters(**baseline)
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
        except Exception as exc:
            native = log.read_text(encoding="utf8") if log.exists() else ""
            if "maxSizeLinearization" in native:
                raise ValueError("System too big to linearize: rebuild with "
                                 "open_model(..., flags=('--maxSizeLinearization=<n>',))") from exc
            raise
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
    unknown = set(tension_free) - {p[:-1] for p in ropes}
    if unknown:
        raise ValueError(f"tension_free names no rope in the model: {sorted(unknown)}")
    flags = ("useLengthPort", "allowZeroTension")
    for prefix in ropes:
        if prefix[:-1] in tension_free:
            required.append(prefix + "zeroTensionTol")
            required.extend(prefix + f for f in flags if prefix + f in available)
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
        # A probe rope's length port carries the effort input: zero tension is expected, compression is not.
        free = prefix[:-1] in tension_free
        reserve = dict(span=span, tension=row[prefix+"T"])
        if free:
            present = [f for f in flags if prefix + f in row]
            if present and not any(row[prefix + f] for f in present):
                raise ValueError(f"tension_free rope {prefix[:-1]} has neither useLengthPort nor allowZeroTension")
            if row[prefix+"T"] < -row[prefix+"zeroTensionTol"]:
                raise ValueError(f"{prefix} probe rope is compressive: T={row[prefix+'T']} N")
        if len(spans) != len(wraps) + 1:
            raise ValueError(f"Incomplete rope geometry: {prefix}")
        if wraps:
            reserve["wrap"] = min(min(row[n], 2*np.pi-row[n]) for n in wraps) - row[prefix+"minWrap"]
        if min(v for k, v in reserve.items() if not (free and k == "tension")) <= 0:
            raise ValueError(f"{prefix} outside taut smooth domain: {reserve}")
        margins[prefix[:-1]] = reserve
    inputs, outputs = list(result.inputVars), list(result.outputVars)
    return SimpleNamespace(
        A=np.asarray(result.A), states=states, x0=x0, row=row, margins=margins, file=mat,
        B=np.asarray(result.B).reshape(len(states), len(inputs)),
        C=np.asarray(result.C).reshape(len(outputs), len(states)),
        D=np.asarray(result.D).reshape(len(outputs), len(inputs)),
        inputs=inputs, outputs=outputs,
    )


def spectrum(op, zero_tol=1e-8):
    """One row per eigenpair, in NumPy order. Dominance uses raw state units."""
    values, vectors = np.linalg.eig(op.A)
    # Backward-error check scaled by ||A||: float64 eig residuals grow as eps*||A||, which
    # matters for stiff chains (||A|| ~ 1e8) whose rigid-body mode gets no help from rtol.
    atol = max(1e-8, 64 * np.finfo(float).eps * np.linalg.norm(op.A))
    np.testing.assert_allclose(op.A @ vectors, vectors * values, atol=atol, rtol=1e-7)
    table = []
    for value, vector in zip(values, vectors.T):
        zero = abs(value) <= zero_tol
        table.append(dict(omega=abs(value.imag), growth=value.real, zero=zero,
                          dominant=op.states[np.argmax(abs(vector))] if zero else None))
    return SimpleNamespace(values=values, vectors=vectors, table=table)


def mode_shape(op, mode, coords, reference):
    """Project a full right eigenvector onto coords; normalize by reference in coords' own units."""
    ref = mode[op.states.index(reference)]
    selected = np.array([mode[op.states.index(n)] for n in coords])
    scale = max(abs(ref), float(np.max(np.abs(selected))) if selected.size else 0.0)
    if scale == 0.0 or abs(ref) <= 1e-12 * scale:
        raise ValueError(f"Unresolved reference component {reference}")
    return selected / ref


def _resolve_condition(element):
    """Resolve bare bool or OMC {'binding': bool} condition; return None if unresolved."""
    if "condition" not in element:
        return True
    cond = element["condition"]
    if isinstance(cond, bool):
        return cond
    if isinstance(cond, dict) and set(cond) == {"binding"} and isinstance(cond["binding"], bool):
        return cond["binding"]
    return None


def _assembly_elements(instance):
    """OMC leaves inherited declarations under extends, with modifiers applied."""
    for element in instance.get("elements", []):
        if element["$kind"] == "extends":
            yield from _assembly_elements(element["baseClass"])
        elif element["$kind"] == "component" and _resolve_condition(element) is not False:
            yield element


trans = "Modelica.Mechanics.Translational."
rot = "Modelica.Mechanics.Rotational."
planar = "PlanarMechanics."
mb = "Modelica.Mechanics.MultiBody."
elec = "Modelica.Electrical.Analog."
therm = "Modelica.Thermal.HeatTransfer."
world_class = planar + "PlanarWorld"
mb_world_class = mb + "World"
_visualizer_inputs = {
    "Sollab.Visualizers.ArcWrapView": frozenset({"center", "thetaIn", "wrap"}),
    "Sollab.Visualizers.ArcSurfaceView": frozenset({"center", "startAngle"}),
    "Sollab.Visualizers.BoxView": frozenset({"x", "y", "phi"}),
    "Sollab.Visualizers.ConicOrbitView": frozenset({"center", "r_xy", "v_xy"}),
    "Sollab.Visualizers.DiskView": frozenset({"x", "y", "phi"}),
    "Sollab.Visualizers.RodView": frozenset({"A", "B"}),
    "Sollab.Visualizers.SheaveView": frozenset({"center", "phi", "wrap"}),
    "Sollab.Visualizers.SpringView": frozenset({"A", "B"}),
    "Sollab.Visualizers.WeightView": frozenset({"x", "yTop"}),
    planar + "Visualizers.Advanced.Arrow": frozenset({
        "R", "r", "r_tail", "r_head", "diameter", "headDiameter", "headLength", "color", "specularCoefficient",
    }),
}
passive_visualizers = frozenset(_visualizer_inputs)
transducers = frozenset({
    rot + "Components.IdealGear", rot + "Components.IdealGearR2T",
    elec + "Basic.TranslationalEMF", elec + "Basic.RotationalEMF",
    elec + "Basic.IdealTransformer", "Sollab.Ropes.PlanarRope",
})
passive = frozenset({
    "Sollab.Mechanics.PointLinePort", world_class, mb_world_class,
    planar + "Parts.Fixed", planar + "Parts.FixedTranslation", planar + "Parts.FixedRotation",
    planar + "Joints.Prismatic", planar + "Joints.Revolute",
    trans + "Components.Fixed", rot + "Components.Fixed",
    trans + "Sensors.PowerSensor", rot + "Sensors.PowerSensor", planar + "Sensors.Power",
    elec + "Basic.Ground", "Modelica.Blocks.Sources.BooleanStep",
    therm + "Components.ThermalConductor", therm + "Components.ThermalResistor",
    therm + "Components.Convection", therm + "Components.BodyRadiation",
    therm + "Sensors.HeatFlowSensor", therm + "Sensors.TemperatureSensor",
}) | passive_visualizers
dissipators = {
    **{c: "lossPower" for c in (
        trans + "Components.SupportFriction", rot + "Components.BearingFriction",
        trans + "Components.ElastoGap", rot + "Components.Clutch",
        "Sollab.Mechanics.GuideFriction",
        *(domain + "Components." + part for domain in (trans, rot) for part in ("Brake", "Damper")),
    )},
    **{c: "LossPower" for c in (
        elec + "Basic.Resistor",
        elec + "Ideal.IdealOpeningSwitch", elec + "Ideal.IdealClosingSwitch",
        elec + "Ideal.IdealTwoWaySwitch",
    )},
}
stores = frozenset({
    planar + "Parts.Body", mb + "Parts.PointMass", "Sollab.Mechanics.OpenMass1D",
    trans + "Components.Mass", rot + "Components.Inertia",
    trans + "Components.Spring", rot + "Components.Spring",
    trans + "Components.ElastoGap",
    elec + "Basic.Capacitor", elec + "Basic.Inductor",
    elec + "Basic.Transformer",
    therm + "Components.HeatCapacitor",
    "Sollab.Thermo.IdealGasCylinder", "Sollab.Thermo.PhaseChangeBody",
    "Sollab.Fluids.SubmergedBody1D",
})
sources = {
    trans + "Sources.Force": "translational",
    rot + "Sources.Torque": "rotational",
    **{elec + "Sources." + s: "electrical"
       for s in ("ConstantVoltage", "SignalVoltage", "ConstantCurrent", "SignalCurrent")},
    **{therm + "Sources." + s: "thermal"
       for s in ("FixedTemperature", "PrescribedTemperature", "FixedHeatFlow", "PrescribedHeatFlow")},
}
ENERGY_ROLES = {
    "store": stores,
    "dissipator": frozenset(dissipators),
    "source": frozenset(sources),
    "transducer": transducers,
    "passive": passive,
}
SUPPORTED_ENERGY_CLASSES = tuple(sorted(set().union(*ENERGY_ROLES.values())))


def _is_connect_only(lines):
    """True when an equation section contains only connect(...) statements and for-loops over them."""
    depth = 0
    for line in lines:
        if re.fullmatch(r"for\s+[A-Za-z_]\w*\s+in\s+.+\s+loop", line):
            depth += 1
        elif line == "end for;":
            depth -= 1
            if depth < 0:
                return False
        elif not re.fullmatch(r"connect\([^;]*\);", line):
            return False
    return depth == 0


def export_energy_instance(model, class_name, path):
    """Capture native assembly declarations and whole equation sections in the build session."""
    path = Path(path).resolve()
    if not model.sendExpression(f'writeFile("{path.as_posix()}", getModelInstance({class_name}))'):
        raise ValueError(f"Unable to export {class_name}")
    instance = json.loads(path.read_bytes())

    def capture(node):
        name = node["name"]
        items, connect_items = [], []
        for section in ("Equation", "InitialEquation", "Algorithm", "InitialAlgorithm"):
            count = model.sendExpression(f"get{section}Count({name})")
            if type(count) is not int or count < 0:
                raise ValueError(f"Missing {section} inventory for {name}")
            for i in range(1, count+1):
                item = model.sendExpression(f"getNth{section}({name},{i})")
                if not isinstance(item, str) or not item.strip():
                    raise ValueError(f"Missing {section} item {i} in {name}")
                lines = [line.strip() for line in item.splitlines() if line.strip() and not line.lstrip().startswith("//")]
                if section == "Equation" and _is_connect_only(lines):
                    connect_items.append(item.strip())
                else:
                    items.append(f"{name} {section}: {item.strip()}")
        node["assemblyStatements"] = items
        node["connectEquations"] = connect_items
        for e in node.get("elements", []):
            if e["$kind"] == "extends":
                capture(e["baseClass"])

    capture(instance)
    path.write_text(json.dumps(instance), encoding="utf8")
    return path


def _modifier_items(owner, typ, modifiers, *, skip_fields=()):
    """Bindings on a flange, input or nested component can also impose work."""
    fields = {e["name"]: e for e in _assembly_elements(typ)}
    for name, value in modifiers.items():
        field = fields.get(name, {})
        if field.get("prefixes", {}).get("variability") in ("parameter", "constant"):
            continue
        if name in skip_fields:
            continue
        if isinstance(value, dict) and set(value) <= {"start", "fixed", "nominal", "stateSelect", "min", "max", "each"}:
            continue
        yield f"{owner} modifier: {name} = {json.dumps(value, sort_keys=True)}"


def _audit_items(node):
    if "assemblyStatements" not in node:
        raise ValueError("Missing equation inventory; use export_energy_instance in the build session")
    yield from node["assemblyStatements"]
    for e in node["elements"]:
        if e["$kind"] == "extends":
            yield from _modifier_items(node["name"], e["baseClass"], e.get("modifiers", {}))
            yield from _audit_items(e["baseClass"])
        elif e["$kind"] == "component" and _resolve_condition(e) is not False:
            if (isinstance(e["type"], dict) and e["type"].get("restriction") in ("model", "block", "class")
                    and isinstance(e.get("modifiers"), dict)):
                skip = _visualizer_inputs.get(e["type"].get("name"), ())
                yield from _modifier_items(f"{node['name']}.{e['name']}", e["type"], e["modifiers"], skip_fields=skip)
            elif ("binding" in e.get("value", {})
                  and e.get("prefixes", {}).get("variability") not in ("parameter", "constant")):
                expr = e.get("modifiers", e["value"]["binding"])
                if isinstance(expr, dict):
                    expr = expr.get("$value", json.dumps(e["value"]["binding"], sort_keys=True))
                yield f"{node['name']} binding: {e['name']} = {expr}"


def _assembly_connections(node):
    yield from node.get("connections", [])
    for element in node["elements"]:
        if element["$kind"] == "extends":
            yield from _assembly_connections(element["baseClass"])


def _bool_param(typ, field, owner):
    el = next((e for e in _assembly_elements(typ) if e.get("name") == field), None)
    val = el.get("value", {}).get("binding") if el else None
    if not isinstance(val, bool):
        raise ValueError(f"Unresolved {field} for {owner}")
    return val


# Array expansion and subscripted connection matching adapted from physlab/ledger.py
# (_instances/_groups pattern, commit 991c4d0e; reused with owner permission under BSD-3).
def _expand_array_names(name, dims):
    raw = dims.get("typed") if isinstance(dims, dict) else dims
    if not isinstance(raw, list) or not raw:
        raise ValueError(f"Unsupported component array or conditional {name}")
    shape = []
    for dim in raw:
        if isinstance(dim, bool) or not str(dim).isdigit() or int(dim) <= 0:
            raise ValueError(f"Unsupported component array or conditional {name}")
        shape.append(int(dim))
    return [f"{name}[{','.join(map(str, idx))}]" for idx in product(*(range(1, d + 1) for d in shape))]


def _assembly_connect_equations(node):
    yield from node.get("connectEquations", [])
    for element in node["elements"]:
        if element["$kind"] == "extends":
            yield from _assembly_connect_equations(element["baseClass"])


def _eval_int_ast(node, env):
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return node.value
    if isinstance(node, ast.Name) and node.id in env:
        return env[node.id]
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        v = _eval_int_ast(node.operand, env)
        return v if isinstance(node.op, ast.UAdd) else -v
    if isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub, ast.Mult)):
        a, b = _eval_int_ast(node.left, env), _eval_int_ast(node.right, env)
        return a + b if isinstance(node.op, ast.Add) else a - b if isinstance(node.op, ast.Sub) else a * b
    raise ValueError(f"Unresolved integer expression: {ast.dump(node)}")


def _eval_int_str(expr, env):
    try:
        tree = ast.parse(expr.strip(), mode="eval")
    except SyntaxError as exc:
        raise ValueError(f"Unresolved integer expression {expr!r}") from exc
    return _eval_int_ast(tree.body, env)


def _eval_omc_subscript(sub, env):
    if type(sub) is int:
        return sub
    if isinstance(sub, str) and sub.isdigit():
        return int(sub)
    if isinstance(sub, dict):
        kind = sub.get("$kind")
        if kind == "cref" and len(sub.get("parts", [])) == 1:
            name = sub["parts"][0]["name"]
            if name in env:
                return env[name]
            raise ValueError(f"Unresolved subscript symbol {name!r}")
        if kind == "binary_op" and sub.get("op") in ("+", "-", "*"):
            a = _eval_omc_subscript(sub["lhs"], env)
            b = _eval_omc_subscript(sub["rhs"], env)
            op = sub["op"]
            return a + b if op == "+" else a - b if op == "-" else a * b
        if kind == "unary_op" and sub.get("op") in ("+", "-"):
            v = _eval_omc_subscript(sub["operand"], env)
            return v if sub["op"] == "+" else -v
    raise ValueError(f"Unresolved symbolic subscript {sub!r}")


def _subscript_symbols(sub):
    if isinstance(sub, dict):
        if sub.get("$kind") == "cref" and len(sub.get("parts", [])) == 1:
            return {sub["parts"][0]["name"]}
        out = set()
        for k in ("lhs", "rhs", "operand"):
            if k in sub:
                out |= _subscript_symbols(sub[k])
        return out
    return set()


def _loop_ranges_for_ports(instance, param_env):
    """Collect resolved for-loop iteration environments per (component_base, port) from connectEquations."""
    per_port = defaultdict(list)
    for block in _assembly_connect_equations(instance):
        stack = []
        for raw in block.splitlines():
            line = raw.strip()
            if not line or line.startswith("//"):
                continue
            m_for = re.fullmatch(r"for\s+([A-Za-z_]\w*)\s+in\s+(.+):(.+)\s+loop", line)
            if m_for:
                var, lo_s, hi_s = m_for.group(1), m_for.group(2), m_for.group(3)
                try:
                    lo, hi = _eval_int_str(lo_s, param_env), _eval_int_str(hi_s, param_env)
                except ValueError as exc:
                    raise ValueError(f"Unresolved connection loop range 'for {var} in {lo_s}:{hi_s}'") from exc
                stack.append((var, range(lo, hi + 1)))
            elif line == "end for;":
                if not stack:
                    raise ValueError("Unbalanced 'end for;' in connectEquations")
                stack.pop()
            elif stack and line.startswith("connect("):
                for base, port in re.findall(r"([A-Za-z_]\w*)\s*\[[^\]]+\]\s*\.\s*([A-Za-z_]\w*)", line):
                    per_port[(base, port)].append(tuple(stack))
    return per_port


def _connected_ports(instance, components, read_param=None):
    param_env = {}
    for e in _assembly_elements(instance):
        if e.get("prefixes", {}).get("variability") in ("parameter", "constant"):
            b = e.get("value", {}).get("binding")
            if type(b) is int:
                param_env[e["name"]] = b
            elif read_param is not None:
                val = read_param(e["name"])
                if val is not None:
                    param_env[e["name"]] = val
    loop_map = _loop_ranges_for_ports(instance, param_env)
    ports = set()
    for conn in _assembly_connections(instance):
        for side in ("lhs", "rhs"):
            parts = conn[side]["parts"]
            if len(parts) != 2:
                continue
            head, port = parts[0], parts[1]["name"]
            subs = head.get("subscripts")
            if not subs:
                ports.add((head["name"], port))
                continue
            free = set().union(*(_subscript_symbols(s) for s in subs)) - set(param_env)
            if not free:
                idxs = [_eval_omc_subscript(s, param_env) for s in subs]
                ports.add((f"{head['name']}[{','.join(map(str, idxs))}]", port))
                continue
            loop_stacks = loop_map.get((head["name"], port))
            if not loop_stacks:
                raise ValueError(f"Unresolved symbolic subscript {subs!r} on {head['name']}.{port}")
            matched_any = False
            for stack in loop_stacks:
                vars_in_stack = {v for v, _ in stack}
                if not (free <= vars_in_stack):
                    continue
                matched_any = True
                for combo in product(*(rng for _, rng in stack)):
                    env = {**param_env, **{v: val for (v, _), val in zip(stack, combo)}}
                    idxs = [_eval_omc_subscript(s, env) for s in subs]
                    ports.add((f"{head['name']}[{','.join(map(str, idxs))}]", port))
            if not matched_any:
                raise ValueError(f"Unresolved symbolic subscript {subs!r} on {head['name']}.{port}")
    return ports


def energy_ledger(result_file, instance_file, *, energy_tol, rope_power_tol=None, audited_equations=()):
    """Role-based multi-domain energy ledger [J] on the native event grid. See cookbook §§10, 16–17.

    Pair an unfiltered OMC MAT with export_energy_instance output from the same build.
    Assumes an audited assembly with no custom work, storage or impact laws.
    Tolerances are absolute, in joules and watts respectively; ``rope_power_tol``
    may be omitted when the assembly contains no ``Sollab.Ropes.PlanarRope`` and is
    required whenever any ``PlanarRope`` is present.
    """
    from scipy.io import loadmat

    if energy_tol is None or not (np.isfinite(energy_tol) and energy_tol >= 0):
        raise ValueError("Expected finite nonnegative energy tolerance")
    if rope_power_tol is not None and not (np.isfinite(rope_power_tol) and rope_power_tol >= 0):
        raise ValueError("Expected finite nonnegative rope power tolerance")
    instance = json.loads(Path(instance_file).read_bytes())
    if instance.get("restriction") not in {"model", "class", "block"} or "elements" not in instance:
        raise ValueError("Expected an OMC model instance from the simulation build")
    required = tuple(_audit_items(instance))
    if sorted(required) != sorted(audited_equations):
        raise ValueError(f"Equation audit mismatch. Required items: {required!r}")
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

    if "t_refusal" in index:
        refusal = np.atleast_1d(read("t_refusal"))
        latched = refusal[refusal >= 0]
        if latched.size and time[-1] > latched.min():
            raise ValueError("Trajectory extends beyond the recorded refusal")

    # Event-split Stieltjes quadrature adapted from physlab/ledger.py (stieltjes_split, 991c4d0e).
    # Across a duplicate-timestamp event row (dt == 0) the work coordinate must be continuous;
    # a jump there would be impulsive work this ledger cannot attribute, so it refuses.
    event_dt = np.diff(time) == 0.0

    def integrate(effort, coordinate):
        e = np.broadcast_to(effort, time.shape)
        x = np.broadcast_to(coordinate, time.shape)
        dx = np.diff(x)
        jump = event_dt & (np.abs(dx) > 1e-12 * (1.0 + np.abs(x[1:])))
        if np.any(jump):
            raise ValueError(f"Work coordinate jumps at event time {time[1:][jump][0]:g}; impulsive work is unsupported")
        dx = np.where(event_dt, 0.0, dx)
        return np.concatenate(([0.0], np.cumsum(0.5 * (e[:-1] + e[1:]) * dx)))

    components = {}
    for e in _assembly_elements(instance):
        typ = e["type"]
        if isinstance(typ, str):
            if typ in {"Real", "Boolean", "Integer", "String"}:
                continue
            raise ValueError(f"Unresolved component type {typ}")
        if typ["restriction"] in {"type", "enumeration"}:
            continue
        cond = _resolve_condition(e)
        conditional_physics = "condition" in e and typ["name"] not in passive_visualizers
        if conditional_physics or cond is not True:
            raise ValueError(f"Unsupported component array or conditional {e['name']}")
        if e.get("dims"):
            for inst_name in _expand_array_names(e["name"], e["dims"]):
                components[inst_name] = typ
        else:
            components[e["name"]] = typ
    def _read_int_param(pname):
        if pname not in index:
            return None
        table, row = index[pname]
        if table != 1 or row == 0:
            return None
        val = float(mat["data_1"][abs(row) - 1][0] * np.sign(row))
        return int(round(val)) if np.isfinite(val) and abs(val - round(val)) < 1e-12 else None

    connected_ports = _connected_ports(instance, components, read_param=_read_int_param)
    worlds = [n for n, typ in components.items() if typ["name"] == world_class]
    mb_worlds = [n for n, typ in components.items() if typ["name"] == mb_world_class]
    mb_gravity_modes = {}
    for wname in mb_worlds:
        gfield = next((e for e in _assembly_elements(components[wname]) if e.get("name") == "gravityType"), None)
        binding = gfield.get("value", {}).get("binding") if gfield else None
        gtype = binding.get("name") if isinstance(binding, dict) else binding
        if gtype == mb + "Types.GravityTypes.PointGravity":
            mu_val = read(f"{wname}.mu")
            if np.ptp(mu_val) != 0 or np.any(mu_val <= 0):
                raise ValueError(f"Invalid or time-varying point-gravity mu for {wname}")
            mb_gravity_modes[wname] = ("point", mu_val)
        elif gtype == mb + "Types.GravityTypes.NoGravity":
            mb_gravity_modes[wname] = ("none", 0.0)
        else:
            raise ValueError(f"Unsupported MultiBody gravityType for {wname}: {gtype!r}")
    kinetic, gravity, elastic, electrical, thermal, heat, work, convected, internal_flux = (
        np.zeros_like(time) for _ in range(9)
    )
    ropes = {}
    for name, typ in components.items():
        cls = typ["name"]

        def v(field):
            return read(f"{name}.{field}")

        if cls in passive:
            continue
        handled = False
        if cls in transducers:
            handled = True
            if cls == "Sollab.Ropes.PlanarRope":
                if rope_power_tol is None:
                    raise ValueError(f"rope_power_tol is required when {name} (PlanarRope) is present")
                ropes[name] = float(np.max(np.abs(v("totalPower"))))
                if ropes[name] > rope_power_tol:
                    raise ValueError(f"{name} net power exceeds tolerance: {ropes[name]} W")
        if cls in stores:
            handled = True
            if cls == planar + "Parts.Body":
                kinetic += .5 * (v("m") * (v("v[1]")**2 + v("v[2]")**2) + v("I") * v("w")**2)
                if len(worlds) != 1:
                    raise ValueError(f"Unresolved gravity for {name}")
                if _bool_param(typ, "enableGravity", name):
                    for axis in (1, 2):
                        acceleration = read(f"{worlds[0]}.g[{axis}]")
                        if np.ptp(acceleration) != 0:
                            raise ValueError(f"Time-varying gravity for {name}")
                        gravity -= v("m") * acceleration * v(f"r[{axis}]")
            elif cls == mb + "Parts.PointMass":
                if len(mb_worlds) != 1:
                    raise ValueError(f"Unresolved MultiBody world for {name}")
                m_val = v("m")
                if np.ptp(m_val) != 0 or np.any(m_val <= 0):
                    raise ValueError(f"Invalid or time-varying mass for {name}")
                kinetic += .5 * m_val * (v("v_0[1]")**2 + v("v_0[2]")**2 + v("v_0[3]")**2)
                mode, mu_val = mb_gravity_modes[mb_worlds[0]]
                if mode == "point":
                    r_norm = np.sqrt(v("r_0[1]")**2 + v("r_0[2]")**2 + v("r_0[3]")**2)
                    if np.any(r_norm <= 0):
                        raise ValueError(f"Non-positive radius for {name}")
                    gravity -= mu_val * m_val / r_norm
            elif cls == "Sollab.Mechanics.OpenMass1D":
                m_val, m_min_val = v("m"), v("m_min")
                if np.any(m_min_val <= 0) or np.any(m_val < m_min_val - 1e-12):
                    raise ValueError(f"{name} mass dropped below positive floor m_min")
                g_axis = v("g_axis")
                if np.ptp(g_axis) != 0:
                    raise ValueError(f"Time-varying gravity for {name}")
                s_val, vel_val, q_val, v_stream = v("s"), v("v"), v("q"), v("v_stream")
                kinetic += .5 * m_val * vel_val**2
                gravity -= m_val * g_axis * s_val
                e_conv_calc = integrate(q_val * (.5 * v_stream**2 - g_axis * s_val), time)
                e_int_calc = integrate(-.5 * q_val * (v_stream - vel_val)**2, time)
                conv_err = float(np.max(np.abs(v("E_conv") - e_conv_calc)))
                int_err = float(np.max(np.abs(v("E_int") - e_int_calc)))
                if conv_err > energy_tol:
                    raise ValueError(f"{name} convected energy flux mismatch exceeds tolerance: {conv_err} J")
                if int_err > energy_tol:
                    raise ValueError(f"{name} internal/mixing energy flux mismatch exceeds tolerance: {int_err} J")
                convected += e_conv_calc
                internal_flux += e_int_calc
            elif cls == trans + "Components.Mass":
                kinetic += .5 * v("m") * v("v")**2
            elif cls == rot + "Components.Inertia":
                kinetic += .5 * v("J") * v("w")**2
            elif cls in {trans + "Components.Spring", rot + "Components.Spring"}:
                q = "s_rel" if cls.startswith(trans) else "phi_rel"
                elastic += .5 * v("c") * (v(q) - v(q + "0"))**2
            elif cls == trans + "Components.ElastoGap":
                exponent, length, force = v("n"), v("s_ref"), v("f_ref")
                if exponent < 1 or length <= 0 or force < 0 or v("d") < 0:
                    raise ValueError(f"Invalid ElastoGap parameters for {name}")
                compression = np.maximum(v("s_rel0") - v("s_rel"), 0.)
                elastic += force * compression * (compression / length)**exponent / (exponent + 1)
            elif cls in {elec + "Basic.Capacitor", elec + "Basic.Inductor"}:
                param, state = ("C", "v") if cls.endswith("Capacitor") else ("L", "i")
                coeff = v(param)
                if np.ptp(coeff) != 0 or np.any(coeff < 0):
                    raise ValueError(f"Invalid or time-varying {param} for {name}")
                electrical += .5 * coeff * v(state)**2
            elif cls == elec + "Basic.Transformer":
                l1, l2, mutual = v("L1"), v("L2"), v("M")
                if any(np.ptp(coeff) != 0 for coeff in (l1, l2, mutual)):
                    raise ValueError(f"Time-varying transformer inductance for {name}")
                # Compare the stored parameter values without squaring in floating point.
                a, b, m = (Fraction(float(np.ravel(coeff)[0])) for coeff in (l1, l2, mutual))
                if a < 0 or b < 0 or m**2 > a * b:
                    raise ValueError(f"Transformer inductance matrix is not positive semidefinite for {name}")
                # MSL FourPin defines both winding currents entering their positive pins.
                i1, i2 = v("i1"), v("i2")
                electrical += .5 * (l1 * i1**2 + 2 * mutual * i1 * i2 + l2 * i2**2)
            elif cls == therm + "Components.HeatCapacitor":
                cap = v("C")
                if np.ptp(cap) != 0 or np.any(cap < 0):
                    raise ValueError(f"Invalid or time-varying C for {name}")
                temp = np.broadcast_to(v("T"), time.shape)
                thermal += cap * (temp - temp[0])
            elif cls == "Sollab.Thermo.IdealGasCylinder":
                n_val, cv_val, p_amb = v("n"), v("C_v"), v("p_amb")
                if (np.ptp(n_val) != 0 or np.any(n_val <= 0) or np.ptp(cv_val) != 0 or np.any(cv_val <= 0)
                        or np.ptp(p_amb) != 0 or np.any(p_amb < 0)):
                    raise ValueError(f"Invalid or time-varying parameters for {name}")
                temp = np.broadcast_to(v("T"), time.shape)
                vol = np.broadcast_to(v("V"), time.shape)
                thermal += n_val * cv_val * (temp - temp[0]) + p_amb * (vol - vol[0])
            elif cls == "Sollab.Thermo.PhaseChangeBody":
                enth = np.broadcast_to(v("H"), time.shape)
                thermal += enth - enth[0]
            elif cls == "Sollab.Fluids.SubmergedBody1D":
                m_val, rho_val, a_val, h_val = v("m"), v("rho_f"), v("A"), v("h")
                geff_val, lam_val, z0_val = v("g_eff"), v("lambda"), v("surfaceZ0")
                if (any(np.ptp(x) != 0 for x in (m_val, rho_val, a_val, h_val, geff_val, lam_val, z0_val))
                        or any(np.any(x <= 0) for x in (m_val, rho_val, a_val, h_val, geff_val, lam_val))):
                    raise ValueError(f"Invalid or time-varying parameters for {name}")
                z_val = np.broadcast_to(v("z"), time.shape)
                vel_val = np.broadcast_to(v("v"), time.shape)
                draft_val = np.broadcast_to(v("draft"), time.shape)
                z_full = z0_val - lam_val * h_val
                kinetic += .5 * m_val * vel_val**2
                gravity += (m_val * geff_val * z_val
                            + .5 * rho_val * geff_val * a_val * lam_val * draft_val**2
                            + rho_val * geff_val * a_val * h_val * np.maximum(0., z_full - z_val))
        if cls in dissipators:
            handled = True
            p_field = dissipators[cls]
            if _bool_param(typ, "useHeatPort", name):
                if (name, "heatPort") not in connected_ports:
                    raise ValueError(f"Unconnected heatPort on {name}")
                hp_err = float(np.max(np.abs(integrate(v("heatPort.Q_flow") + v(p_field), time))))
                if hp_err > energy_tol:
                    raise ValueError(f"{name} heatPort flux mismatch exceeds tolerance: {hp_err} J")
            else:
                heat += integrate(v(p_field), time)
        if cls in sources:
            handled = True
            kind = sources[cls]
            if kind == "translational":
                work += integrate(v("f"), v("s"))
            elif kind == "rotational":
                coord = v("flange.phi") - (v("support.phi") if _bool_param(typ, "useSupport", name) else 0.)
                work += integrate(v("tau"), coord)
            elif kind == "electrical":
                work += integrate(-v("v") * v("i"), time)
            elif kind == "thermal":
                work += integrate(-v("port.Q_flow"), time)
        if not handled:
            raise ValueError(f"Unsupported component {name} ({cls})")
    budget = kinetic + gravity + elastic + electrical + thermal + heat - work - convected - internal_flux
    residual = budget - budget[0]
    error = np.max(np.abs(residual))
    if not np.isfinite(error) or error > energy_tol:
        raise ValueError(f"Energy closure exceeds tolerance: {error} J")
    return SimpleNamespace(time=time, kinetic=kinetic, gravity=gravity, elastic=elastic,
                           electrical=electrical, thermal=thermal, heat=heat, work=work,
                           convected=convected, internal_flux=internal_flux,
                           budget=budget, residual=residual,
                           rope_peak_power=ropes, supported_classes=SUPPORTED_ENERGY_CLASSES,
                           roles=ENERGY_ROLES, audited_equations=required)
