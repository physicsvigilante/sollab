"""Experimental extraction of smooth, autonomous OMC simulation equations.

Use matching, fresh *_info.json and *_init.xml from the same successful build.
Expressions are conditional on the compiled topology and successful native
initialization. Native initialization and its assertions remain OMC's job.
"""
import ast
from collections import defaultdict
from collections.abc import Mapping
from dataclasses import dataclass, field
import json
import operator
import re
import xml.etree.ElementTree as ET

import sympy as sp
from sympy.solvers.solveset import NonlinearError


class SymbolicRefusal(ValueError):
    """The export or requested reduction is outside the supported subset."""


_NAME = re.compile(r"[A-Za-z_$][\w.$]*(?:\[\d+(?:,\d+)*\][\w.$]*)*")
_TOKEN = re.compile(r"\d+(?:\.\d*)?(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?|" + _NAME.pattern)
_FUNCTIONS = {"sin": sp.sin, "cos": sp.cos, "sqrt": sp.sqrt}
_OPERATORS = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul,
              ast.Div: operator.truediv, ast.Pow: operator.pow}
# MSL 4.1 ConstantForce uses flange.f = f = -f_constant.
# ConstantTorque uses flange.tau = -tau = -tau_constant.
_SOURCES = (
    ("Translational.Sources.ConstantForce", "f", "s", "m/s"),
    ("Rotational.Sources.ConstantTorque", "tau", "phi", "rad/s"),
)


def _symbol(name):
    match = re.fullmatch(r"der\((.*)\)", name)
    if match:
        return sp.Symbol("$DER." + _symbol(match[1]).name, real=True)
    if not _NAME.fullmatch(name):
        raise SymbolicRefusal(f"Unsupported scalar name {name!r}")
    return sp.Symbol(name, real=True)


def _parse(source, resolve, denominators):
    tokens = {}

    def replace(match):
        key = f"_omc_{len(tokens)}"
        tokens[key] = match[0]
        return key

    def visit(node):
        if isinstance(node, ast.Name) and node.id in tokens:
            token = tokens[node.id]
            if not _NAME.fullmatch(token):
                return sp.Rational(token)
            return resolve(token)
        if isinstance(node, ast.UnaryOp) and type(node.op) in (ast.UAdd, ast.USub):
            value = visit(node.operand)
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.BinOp) and type(node.op) in _OPERATORS:
            left, right = visit(node.left), visit(node.right)
            if isinstance(node.op, ast.Div):
                denominators.add(right)
            if isinstance(node.op, ast.Pow):
                if not right.is_Integer:
                    raise SymbolicRefusal(f"Unsupported exponent in {source!r}")
                if right < 0:
                    denominators.add(left)
            return _OPERATORS[type(node.op)](left, right)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            name = tokens.get(node.func.id)
            if name in _FUNCTIONS and len(node.args) == 1 and not node.keywords:
                arg = visit(node.args[0])
                if name == "sqrt" and arg.is_nonnegative is not True:
                    raise SymbolicRefusal(f"Unproven real square root in {source!r}")
                return _FUNCTIONS[name](arg)
        raise SymbolicRefusal(f"Unsupported scalar expression {source!r}")

    if not re.fullmatch(r"[+*/^(),\s-]*", _TOKEN.sub("", source)):
        raise SymbolicRefusal(f"Unsupported scalar expression {source!r}")
    if "**" in source or "//" in source:
        raise SymbolicRefusal(f"Unsupported scalar operator in {source!r}")
    try:
        tree = ast.parse(_TOKEN.sub(replace, source).replace("^", "**").strip(), mode="eval")
        return visit(tree.body)
    except (SyntaxError, TypeError, ZeroDivisionError) as exc:
        raise SymbolicRefusal(f"Unsupported scalar expression {source!r}") from exc


def _simplify(expression):
    return sp.trigsimp(sp.cancel(expression))


@dataclass(frozen=True)
class MechanicalReduction:
    coordinates: tuple
    velocities: tuple
    mass: sp.ImmutableMatrix
    forces: sp.ImmutableMatrix
    nonzero: tuple
    positive_definite: tuple

    def stiffness(self, equilibrium):
        """Return -d(forces)/dq at a verified rest equilibrium."""
        if set(self.coordinates + self.velocities) - equilibrium.keys():
            raise SymbolicRefusal("Supply coordinates and velocities at rest equilibrium")
        if any(_simplify(sp.sympify(equilibrium[v])) != 0 for v in self.velocities):
            raise SymbolicRefusal("Stiffness requires zero equilibrium velocities")
        symbols = set(self.coordinates + self.velocities)
        if any(sp.sympify(equilibrium[s]).free_symbols & symbols for s in symbols):
            raise SymbolicRefusal("Equilibrium must eliminate state symbols")
        if any(sp.sympify(value).has(sp.nan, sp.zoo, sp.oo, -sp.oo) for value in equilibrium.values()):
            raise SymbolicRefusal("Equilibrium has undefined values")
        for condition in self.nonzero:
            if condition.subs(equilibrium, simultaneous=True).equals(0) is not False:
                raise SymbolicRefusal(f"Equilibrium may violate nonzero condition {condition}")
        if any(_simplify(f.subs(equilibrium, simultaneous=True)) != 0 for f in self.forces):
            raise SymbolicRefusal("The supplied point does not resolve to an equilibrium")
        stiffness = -self.forces.jacobian(self.coordinates).subs(equilibrium, simultaneous=True)
        if stiffness.has(sp.nan, sp.zoo, sp.oo, -sp.oo):
            raise SymbolicRefusal("Undefined stiffness at equilibrium")
        return stiffness.applyfunc(_simplify)


@dataclass(frozen=True)
class SymbolicSystem:
    states: tuple
    parameters: tuple
    rates: tuple
    relations: dict
    nonzero: tuple
    effort_sources: dict = field(default_factory=dict)
    velocity_units: dict = field(default_factory=dict)
    effort_refusals: dict = field(default_factory=dict)

    def relation(self, name):
        """A scalar assignment or signed native alias in state coordinates."""
        try:
            return self.relations[_symbol(name)]
        except KeyError as exc:
            raise SymbolicRefusal(f"No resolved scalar relation for {name}") from exc

    def linearization(self, equilibrium):
        """Return the Jacobian at a complete, verified equilibrium substitution."""
        if set(self.states) - equilibrium.keys():
            raise SymbolicRefusal("Supply all native states at equilibrium")
        for expression in self.nonzero:
            if expression.subs(equilibrium).equals(0) is not False:
                raise SymbolicRefusal(f"Equilibrium may violate nonzero condition {expression}")
        if any(sp.trigsimp(rate.subs(equilibrium)) != 0 for rate in self.rates):
            raise SymbolicRefusal("The supplied point does not resolve to an equilibrium")
        jacobian = sp.Matrix(self.rates).jacobian(self.states).subs(equilibrium)
        if jacobian.has(sp.nan, sp.zoo, sp.oo, -sp.oo):
            raise SymbolicRefusal("Undefined Jacobian at equilibrium")
        return jacobian

    def mechanical_reduction(self, coordinates, velocities, efforts):
        """Recover M and unforced F in M(q) dv/dt = F(q,v) + efforts.

        Supply native state symbols and a mapping from effort parameter names
        to MSL source flange paths, in the order of the coordinate pairs.
        """
        if not isinstance(efforts, Mapping) or any(not isinstance(key, str) for key in efforts):
            raise SymbolicRefusal("Expected a mapping from independent effort parameters to source flanges")
        q, v, u = tuple(coordinates), tuple(velocities), tuple(map(_symbol, efforts))
        rates = dict(zip(self.states, self.rates))
        if (not q or len(q) != len(v) or len(q) != len(u)
                or len(set(q + v)) != len(q + v) or set(q + v) != rates.keys()
                or len(set(u)) != len(u) or not set(u) <= set(self.parameters)
                or any(_simplify(rates[x] - speed) != 0 for x, speed in zip(q, v))):
            raise SymbolicRefusal("Expected complete position/velocity pairs and independent effort probes")
        for (name, flange), speed in zip(efforts.items(), v):
            source = self.effort_sources.get(name)
            if source is None or source[0] != flange:
                reason = self.effort_refusals.get(name)
                raise SymbolicRefusal(f"No verified unit effort source at {flange!r} for {name}"
                                      + (f": {reason}" if reason else ""))
            _, position, unit = source
            flange_speed = sum(position.diff(state) * rate for state, rate in rates.items())
            if self.velocity_units.get(speed) != unit or _simplify(flange_speed - speed) != 0:
                raise SymbolicRefusal(f"Source flange {flange!r} velocity is not identically {speed}")
        if any(condition.free_symbols & set(u) for condition in self.nonzero):
            raise SymbolicRefusal("Mechanical domain depends on effort probes")
        acceleration = sp.Matrix([rates[speed] for speed in v])
        mobility = acceleration.jacobian(u).applyfunc(_simplify)
        if (any(value.free_symbols & set(v + u) for value in mobility)
                or any(_simplify(value) != 0 for value in mobility - mobility.T)):
            raise SymbolicRefusal("Expected symmetric, position-dependent mobility affine in effort probes")
        determinant = _simplify(mobility.det())
        if determinant == 0:
            raise SymbolicRefusal("Singular mechanical mobility")
        mass = (mobility.adjugate() / determinant).applyfunc(_simplify)
        forces = (mass * acceleration.xreplace(dict.fromkeys(u, sp.S.Zero))).applyfunc(_simplify)
        if mass.has(sp.nan, sp.zoo, sp.oo, -sp.oo) or forces.has(sp.nan, sp.zoo, sp.oo, -sp.oo):
            raise SymbolicRefusal("Undefined mechanical reduction")
        conditions = self.nonzero + ((determinant,) if determinant.is_nonzero is not True else ())
        # Sylvester's criterion for the symmetric reduced mass.
        positive_definite = []
        for size in range(1, len(q) + 1):
            minor = _simplify(mass[:size, :size].det())
            if minor.is_positive is False:
                raise SymbolicRefusal("Mechanical mass is not positive definite")
            if minor.is_positive is not True:
                positive_definite.append(sp.StrictGreaterThan(minor, 0, evaluate=False))
        return MechanicalReduction(q, v, mass.as_immutable(), forces.as_immutable(),
                                   conditions, tuple(positive_definite))


def _rhs(eq):
    values = eq.get("equation", [])
    if len(values) != 1 or not isinstance(values[0], str):
        raise SymbolicRefusal(f"Expected scalar text in equation {eq['eqIndex']}")
    return values[0]


_STRING = re.compile(r'"(?:[^"\\]|\\.)*"')
_SECTION = re.compile(r"^\s*(?:(initial\s+)?(equation|algorithm)|protected|public)\b", re.S)
_PREFIXES = {"protected", "public", "final", "parameter", "constant", "discrete", "input",
             "output", "flow", "stream", "inner", "outer"}
_FLOW_SUM = re.compile(r"\s*(" + _NAME.pattern + r")(\s*\+\s*" + _NAME.pattern + r")*\s*=\s*0(?:\.0*)?\s*")


def _flat_isolation(flat, model, name, key, instance, flow):
    """Return None if the probe acts only through one source's flange flow, else a reason.

    Reads the flattened model (instantiateModel) of the same build, where OMC has not yet
    merged aliases. The independent parameter, the source parameter and the source's force
    variables may appear only in: the declarations of name and key (key bound to exactly
    name), the source's own equations, and a single connection flow sum containing the
    source flange flow once. Any other use, such as a second source reading the probe, a
    calculated parameter or a start value, is refused.
    """
    if flat is None:
        return "isolation needs the flattened model (instantiateModel) of the same build"
    text = _STRING.sub("", flat)
    body = re.search(r"^class " + re.escape(model) + r"\b(.*?)^end " + re.escape(model) + r";",
                     text, re.M | re.S)
    if body is None:
        return f"the flattened model is not class {model}"
    flange_flow = f"{instance}.flange.{flow}"
    family = {name, key, f"{instance}.{flow}", flange_flow}
    section, sums, declared = "declaration", 0, set()
    for statement in body[1].split(";"):
        while (match := _SECTION.match(statement)):
            if match[2]:
                section = "initial " + match[2] if match[1] else match[2]
            statement = statement[match.end():]
        names = [t for t in _TOKEN.findall(statement) if _NAME.fullmatch(t)]
        hits = [t for t in names if t in family]
        if section == "declaration":
            rest = [t for t in names if t not in _PREFIXES]
            if len(rest) >= 2:
                declared.add(rest[1])
        if not hits:
            continue
        if section == "declaration":
            target = rest[1] if len(rest) >= 2 else None
            if hits == [target]:
                continue
            if (target == key and hits == [key, name]
                    and re.search(r"=\s*" + re.escape(name) + r"\s*$", statement)):
                continue
            return f"the probe family is used in the declaration {statement.strip()[:120]!r}"
        if section == "equation" and all(t.startswith(instance + ".") for t in names):
            continue
        if (section == "equation" and hits == [flange_flow] and _FLOW_SUM.fullmatch(statement)):
            sums += 1
            continue
        return f"the probe family is used outside its source in {statement.strip()[:120]!r}"
    if not {name, key} <= declared:
        return f"the flattened model does not declare {name} and {key}"
    if sums != 1:
        return f"expected one connection flow sum for {flange_flow}, found {sums}"
    return None


def _effort_sources(info, variables, symbolic, parameter, binding, relation, flat=None, model=None):
    """Qualify MSL sources from typed bindings, resolved flange variables and flat-model isolation.

    Returns the admitted sources and, per probe name, the reason a typed source was refused.
    """
    sources, refused = {}, {}
    for kind, flow, position, speed_unit in _SOURCES:
        parameter_suffix = "." + flow + "_constant"
        for key, metadata in info.get("variables", {}).items():
            types = metadata.get("source", {}).get("typeLst", [])
            if not (key.endswith(parameter_suffix) and types
                    and types[-1] == "Modelica.Mechanics." + kind):
                continue
            instance = key.removesuffix(parameter_suffix)
            flange = instance + ".flange"
            equations = parameter[key]
            if len(equations) != 1 or equations[0]["tag"] != "assign":
                continue
            eq = equations[0]
            name = _rhs(eq).strip()
            if name not in symbolic or eq["defines"] != [key]:
                continue
            # The independent knob must enter the dynamic model only through
            # this source binding, including when the compiler preserves aliases.
            # The compiled export can hide reuse through merged aliases, so these checks are
            # necessary but not sufficient; _flat_isolation below completes them.
            if any(var.get("aliasVariable") == name for var in variables.values()):
                refused[name] = "the compiled export aliases the independent parameter"
                continue
            if any(other is not eq and other.get("section") in ("regular", "parameter")
                   and any(({name, key} if other["section"] == "parameter" else {name})
                           .intersection(_TOKEN.findall(rhs)) for rhs in other.get("equation", ())
                           if isinstance(rhs, str))
                   for other in info["equations"]):
                refused[name] = "the compiled export reuses the probe in another equation"
                continue
            real = variables[name].find("Real")
            if real.get("unit") not in (None, "", metadata.get("unit")):
                continue
            # The admitted one-port sources have their support disabled.
            flag = parameter[instance + ".useSupport"]
            if (len(flag) != 1 or flag[0]["tag"] != "assign" or _rhs(flag[0]) != "false"):
                continue
            try:
                port = relation(flange + "." + position)
                if binding(flange + "." + flow) != -_symbol(name):
                    continue
            except SymbolicRefusal:
                continue
            reason = _flat_isolation(flat, model, name, key, instance, flow)
            if reason is not None:
                refused[name] = reason
                continue
            sources[name] = (flange, port, speed_unit)
    return sources, refused


def extract(info_path, init_path, *, symbolic=(), flat_path=None):
    """Expand complete supported regular equations in OMC's selected states.

    flat_path names the instantiateModel output of the same build. It is needed only to
    qualify effort probes for mechanical_reduction; without it every probe is refused.
    """
    try:
        info = json.loads(info_path.read_text(encoding="utf8"))
        init = ET.parse(init_path).getroot()
        flat = None if flat_path is None else flat_path.read_text(encoding="utf8")
        return _extract(info, init, tuple(symbolic), flat)
    except SymbolicRefusal:
        raise
    except (KeyError, TypeError, ValueError, ArithmeticError, ET.ParseError) as exc:
        raise SymbolicRefusal(f"Unsupported compiler export: {exc}") from exc


def _extract(info, init, symbolic, flat=None):
    if (info["format"], info["version"], info["info"]["name"]) != (
        "Transformational debugger info", 1, init.get("modelName")
    ):
        raise SymbolicRefusal("Expected matching OMC transformation JSON v1 and init XML")
    if any(init.get("numberOf" + field) != "0" for field in (
        "EventIndicators", "TimeEvents", "ExternalObjects", "InputVariables"
    )):
        raise SymbolicRefusal("Event indicators, time events, external objects or inputs")
    # These builds list an inert record constructor for the PlanarWorld.
    if set(info["functions"]) - {"Modelica.Mechanics.MultiBody.Frames.Orientation"}:
        raise SymbolicRefusal("Export lists unsupported Modelica functions")
    entries = list(init.iter("ScalarVariable"))
    variables = {v.attrib["name"]: v for v in entries}
    if len(variables) != len(entries) or len(set(symbolic)) != len(symbolic):
        raise SymbolicRefusal("Duplicate variable or requested parameter")
    indices = [eq["eqIndex"] for eq in info["equations"]]
    if len(set(indices)) != len(indices):
        raise SymbolicRefusal("Duplicate equation index")
    states = tuple(_symbol(name) for name, var in variables.items() if var.get("classType") == "rSta")
    if not states or len(states) != int(init.attrib["numberOfContinuousStates"]):
        raise SymbolicRefusal("Missing or unsupported continuous states")
    parameters = tuple(_symbol(name) for name in symbolic)
    for name in symbolic:
        var = variables.get(name)
        if (var is None or var.find("Real") is None or var.get("alias") != "noAlias"
                or var.get("variability") != "parameter" or var.get("isValueChangeable") != "true"
                or var.get("causality") != "parameter"):
            raise SymbolicRefusal(f"Requested parameter {name!r} was folded, absent, or is not an independent Real parameter")

    regular, initial, parameter = [], defaultdict(list), defaultdict(list)
    for eq in info["equations"]:
        section, tag = eq.get("section"), eq["tag"]
        if section == "regular":
            regular.append(eq)
        elif section in ("initial", "parameter"):
            target = initial if section == "initial" else parameter
            for name in eq.get("defines", ()):
                target[name].append(eq)
            if tag == "algorithm" and not re.fullmatch(r'assert\((?:[^;"\\]|"(?:[^"\\]|\\.)*")*\);', _rhs(eq)):
                raise SymbolicRefusal(f"Unsupported {section} algorithm")
        elif (section, tag) != (None, "dummy") and (section, tag) != ("nominal", "assign"):
            raise SymbolicRefusal(f"Unsupported equation section {section!r}")

    defined = {_symbol(name) for eq in regular if eq["tag"] not in ("jacobian", "algorithm")
               for name in eq.get("defines", ())}
    selected = {p.name: p for p in parameters}
    constants = {}
    denominators = set()
    resolving = set()

    def vector_binding(name, equation):
        match = re.fullmatch(r"(.+)\[([1-9]\d*)\]", name)
        rhs = _rhs(equation)
        division = re.fullmatch(r"(" + _NAME.pattern + r")\s*/\s*(sqrt\(.+\))", rhs)
        if match is None or division is None:
            raise SymbolicRefusal(f"Unsupported vector parameter binding for {name}")
        target, index = match.groups()
        source, divisor = division.groups()

        def components(base):
            prefix = base + "["
            return {n[len(prefix):] for n in variables if n.startswith(prefix)}

        shape = components(source)
        if (source in variables or target in variables or shape != components(target)
                or shape != {f"{i}]" for i in range(1, len(shape) + 1)}
                or any(parameter[target + "[" + suffix] or initial[target + "[" + suffix]
                       for suffix in shape)):
            raise SymbolicRefusal(f"Ambiguous vector parameter binding for {name}")
        uses = {source + "[" + suffix for suffix in shape}

        def dependency(dep):
            uses.add(dep)
            return constant(dep, parameter_only=True)

        value = _parse(f"{source}[{index}] / {divisor}", dependency, denominators)
        if uses != set(equation.get("uses", ())):
            raise SymbolicRefusal(f"Unverified vector parameter dependencies for {name}")
        # Validate every component's provenance, including components outside the divisor.
        for suffix in shape:
            constant(source + "[" + suffix, parameter_only=True)
            component = variables[target + "[" + suffix]
            if not calculated(component) or component.get("alias") != "noAlias":
                raise SymbolicRefusal(f"Unverified vector parameter component for {name}")
        return value

    def calculated(var):
        return (var is not None and var.find("Real") is not None
                and var.get("variability") == "parameter"
                and var.get("causality") == "calculatedParameter")

    def constant(name, *, parameter_only=False):
        if name in selected:
            return selected[name]
        var = variables.get(name)
        parameter_only = parameter_only or calculated(var)
        key = (name, parameter_only)
        if key in constants:
            return constants[key]
        if name in resolving:
            raise SymbolicRefusal(f"Cyclic constant binding for {name}")
        if var is None or var.find("Real") is None or _symbol(name) in set(states) | defined:
            raise SymbolicRefusal(f"Unresolved scalar {name}")
        if parameter_only and var.get("variability") not in ("parameter", "constant"):
            raise SymbolicRefusal(f"Non-parameter dependency {name}")
        resolving.add(name)
        bindings = parameter[name] or ([] if parameter_only else initial[name])
        scalar = re.fullmatch(r"(.+)\[[1-9]\d*\]", name)
        vector = parameter[scalar[1]] if calculated(var) and scalar else []
        if var.get("alias") in ("alias", "negatedAlias"):
            value = constant(var.attrib["aliasVariable"], parameter_only=parameter_only)
            if var.get("alias") == "negatedAlias":
                value = -value
        elif vector:
            if len(vector) != 1 or vector[0]["tag"] != "assign" or vector[0]["defines"] != [scalar[1]]:
                raise SymbolicRefusal(f"Unresolved vector parameter binding for {name}")
            value = vector_binding(name, vector[0])
        elif len(bindings) == 1 and bindings[0]["tag"] == "assign":
            if bindings[0]["defines"] != [name]:
                raise SymbolicRefusal(f"Ambiguous scalar binding for {name}")
            rhs = _rhs(bindings[0])
            conditional = re.fullmatch(r"if (" + _NAME.pattern + r") then (.+) else (.+)", rhs)
            if conditional:
                if parameter_only:
                    raise SymbolicRefusal(f"Unsupported calculated parameter conditional for {name}")
                flag, yes, no = conditional.groups()
                flag_var = variables.get(flag)
                flag_eqs = parameter[flag]
                if (flag_var is None or flag_var.find("Boolean") is None
                        or flag_var.get("variability") not in ("parameter", "constant")
                        or flag_var.get("alias") != "noAlias"):
                    raise SymbolicRefusal(f"Unresolved configuration conditional {rhs!r}")
                if len(flag_eqs) == 1 and flag_eqs[0]["tag"] == "assign":
                    setting = _rhs(flag_eqs[0])
                elif not flag_eqs and flag_var.find("Boolean").get("fixed") == "true":
                    setting = flag_var.find("Boolean").get("start")
                else:
                    setting = None
                if setting not in ("true", "false"):
                    raise SymbolicRefusal(f"Unresolved configuration conditional {rhs!r}")
                rhs = yes if setting == "true" else no
            value = _parse(rhs, lambda dep: constant(dep, parameter_only=parameter_only), denominators)
        elif (not bindings and (not parameter_only or not initial[name])
              and var.get("variability") in ("parameter", "constant")
              and var.get("causality") != "calculatedParameter"
              and var.find("Real").get("fixed") == "true"):
            start = var.find("Real").get("start")
            if start is None:
                raise SymbolicRefusal(f"No explicit default for {name}")
            value = sp.Rational(start)
        else:
            raise SymbolicRefusal(f"Unresolved constant binding for {name}")
        resolving.remove(name)
        constants[key] = value
        return value

    bindings = {state: state for state in states}
    blocks = defaultdict(list)
    for eq in regular:
        if eq["tag"] in ("torn", "residual", "jacobian"):
            blocks[eq.get("parent")].append(eq)
    if set(blocks) - {eq["eqIndex"] for eq in regular if eq["tag"] == "tornsystem"}:
        raise SymbolicRefusal("Orphaned torn block equation")

    def resolve(name):
        key = _symbol(name)
        if key in bindings:
            return bindings[key]
        if key in defined:
            raise SymbolicRefusal(f"Unresolved regular assignment {name}")
        return constant(name)

    def assign(eq):
        name, = eq["defines"]
        key = _symbol(name)
        if key in bindings:
            raise SymbolicRefusal(f"Multiple assignments to {name}")
        bindings[key] = _parse(_rhs(eq), resolve, denominators)

    for eq in regular:
        tag = eq["tag"]
        if tag == "assign":
            assign(eq)
        elif tag == "tornsystem" and eq.get("display") == "linear":
            unknowns = tuple(map(_symbol, eq["defines"]))
            members = blocks[eq["eqIndex"]]
            torn = [m for m in members if m["tag"] == "torn"]
            if (not 1 <= len(unknowns) <= 2 or len(set(unknowns)) != len(unknowns)
                    or set(unknowns) & bindings.keys()
                    or len(unknowns) + len(torn) != eq["unknowns"]):
                raise SymbolicRefusal("Unsupported torn block size or unknown list")
            bindings.update(zip(unknowns, unknowns))
            for member in torn:
                assign(member)
            residuals = [_parse(_rhs(m), resolve, denominators)
                         for m in members if m["tag"] == "residual"]
            if len(residuals) != len(unknowns) or any(
                d.free_symbols & set(unknowns) for d in denominators
            ):
                raise SymbolicRefusal("Unsupported torn residual count or denominator")
            try:
                matrix, rhs = sp.linear_eq_to_matrix([sp.trigsimp(r) for r in residuals], unknowns)
                determinant = sp.trigsimp(matrix.det())
                if determinant == 0:
                    raise SymbolicRefusal("Singular torn block")
                values = matrix.adjugate() * rhs / determinant
            except NonlinearError as exc:
                raise SymbolicRefusal("Nonlinear torn block") from exc
            denominators.add(determinant)
            solved = dict(zip(unknowns, values))
            bindings = {key: value.xreplace(solved) for key, value in bindings.items()}
        elif tag == "algorithm":
            # The MSL resistor retains a runtime assertion on invariant temperature.
            match = re.fullmatch(r'assert\((.+) >= (.+), "[^"\\]*"\);', _rhs(eq))
            if match is None:
                raise SymbolicRefusal("Unsupported regular algorithm or guard")
            left, right = (_parse(s, resolve, denominators) for s in match.groups())
            if (left - right).is_nonnegative is not True:
                raise SymbolicRefusal("Regular guard is not provably true")
        elif tag not in ("torn", "residual", "jacobian"):
            raise SymbolicRefusal(f"Unsupported regular equation tag {tag!r}")

    def resolve_alias(name, trail=()):
        key = _symbol(name)
        if key in bindings:
            return bindings[key]
        var = variables.get(name)
        if var is None or var.find("Real") is None or name in trail:
            raise SymbolicRefusal(f"No resolved scalar relation for {name}")
        if var.get("alias") in ("alias", "negatedAlias") and var.get("aliasVariable"):
            sign = -1 if var.get("alias") == "negatedAlias" else 1
            return sign * resolve_alias(var.attrib["aliasVariable"], (*trail, name))
        return constant(name)

    rates = tuple(bindings[_symbol(f"der({state.name})")] for state in states)
    allowed = set(states + parameters)
    for name, var in variables.items():
        target = var.get("aliasVariable")
        if var.find("Real") is not None and target and _symbol(target) in bindings:
            sign = -1 if var.get("alias") == "negatedAlias" else 1
            bindings.setdefault(_symbol(name), sign * bindings[_symbol(target)])
    for name, var in variables.items():
        if var.get("classType") == "rAlg" and _symbol(name) not in bindings:
            bindings[_symbol(name)] = constant(name)
    effort_sources, effort_refusals = _effort_sources(info, variables, symbolic, parameter, constant,
                                                      resolve_alias, flat, init.get("modelName"))
    expressions = [*bindings.values(), *denominators]
    if any(e.free_symbols - allowed or e.has(sp.nan, sp.zoo, sp.oo, -sp.oo) for e in expressions):
        raise SymbolicRefusal("Unresolved symbols or undefined expressions")
    if any(not any(p in e.free_symbols for e in bindings.values()) for p in parameters):
        raise SymbolicRefusal("Requested parameter absent from regular model equations")
    conditions = tuple(sorted({d for d in denominators if d.is_nonzero is not True}, key=str))
    if any(d.is_zero is True for d in conditions):
        raise SymbolicRefusal("Zero denominator")
    units = {state: variables[state.name].find("Real").get("unit") for state in states}
    return SymbolicSystem(states, parameters, rates, bindings, conditions, effort_sources, units,
                          effort_refusals)
