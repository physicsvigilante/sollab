"""Minimal, read-only native Modelica query operations (exploratory; corrected pass).

Corrected from the frozen scratch core (historical/neon-frozen, SHA-256 3a188f46...)
for exactly the six defects in historical/review/REVIEW.md:
  C3  explicit completeness contract; no apparently complete resultant when mass,
      gravity or closure is unaccounted (nested PlanarMechanics.Parts.Body, failed closure);
  C1  connections to disabled conditional components/connectors are dropped and recorded
      (legal Modelica), while unknown components still refuse;
  C2  for-loop connections are resolved with the existing sollab_analysis loop/subscript
      helpers (instance exported with sollab_analysis.export_energy_instance);
  R   every planar load record carries the same fields (gravity records: port=None);
  D   no new parser: subscript/loop resolution reuses sollab_analysis helpers;
  P   helper modules are imported from this repository's tools/ and pinned by SHA-256.
Second pass (independent review of 92d530a, 2026-12-04): inertia ownership by class ancestry
and mass/inertia declarations (Body subclasses, empty inventories), the requested event side
inside a duplicate-timestamp block, and finite reference points.

Reuses existing Sollab helpers (sollab_analysis._assembly_elements,
_assembly_connections, _resolve_condition, _bool_param, _expand_array_names;
native_run.read_trajectory) without duplicating physics, solvers, or authoring.

Supported scope (explicitly fail-closed outside this scope):
  - Top-level active components from OMC getModelInstance JSON (constant integer
    arrays expanded via _expand_array_names; unresolved conditionals refused).
  - Two-part connection endpoints (component.port) with optional constant integer
    subscripts on either part; nested (>2-part) or symbolic subscripts refused.
  - Planar 2-D frame connectors (PlanarMechanics.Interfaces.Frame/_a/_b) with
    world-frame (x, y, phi) potentials and inward-positive (fx, fy, t) flows.
  - 1-D translational and rotational flanges are preserved explicitly as
    non-planar boundary cuts (never coerced into 2-D world vectors or dropped).
  - Other connector domains are preserved with their Modelica class name and
    flagged unsupported rather than ignored.
  - Internal gravity for PlanarMechanics.Parts.Body requires a unique
    PlanarMechanics.PlanarWorld and checks enableGravity and COM coincidence.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np

_TOOLS = Path(__file__).resolve().parents[2] / "tools"
# SHA-256 of the LF-normalized helper sources at Sollab main 7d18b5a. Fail closed on drift.
HELPER_PINS = {
    "sollab_analysis.py": "c44505431a27ac2187cbd7ad09bdb58186222cd8aa6912c6820f19e156cd3f86",
    "native_run.py": "f4844c2c0af4ea2d4c493c510664fe0f4568c259766f9e02bab2a6b4ced2a4ae",
    "event_balance.py": "ec0ec9ef68d3d117cd8e0e368b9424dd1544b8c50f7b94590d705081dc0cfa45",
    "native_toolchain.py": "4a21e30c1e16c39daa29e40d1b6d47d7a8967b149baf4879c88f67f847840614",
}


def verify_helper_pins(tools: Path = _TOOLS) -> dict:
    """Refuse to run against helper sources other than the pinned ones."""
    found = {}
    for name, expected in HELPER_PINS.items():
        path = tools / name
        if not path.is_file():
            raise RuntimeError(f"Pinned helper missing: {path}")
        actual = hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        if actual != expected:
            raise RuntimeError(f"Helper {name} differs from its pin: expected {expected}, found {actual}")
        found[name] = actual
    return found


verify_helper_pins()
if str(_TOOLS) not in sys.path:
    sys.path.insert(0, str(_TOOLS))

import native_run as _native_run  # noqa: E402
import sollab_analysis as _sollab_analysis  # noqa: E402

for _mod in (_native_run, _sollab_analysis):
    if Path(_mod.__file__).resolve().parent != _TOOLS.resolve():
        raise RuntimeError(f"{_mod.__name__} resolved outside the pinned tools/: {_mod.__file__}")

from native_run import read_trajectory  # noqa: E402
from sollab_analysis import (  # noqa: E402
    _assembly_connections,
    _assembly_elements,
    _bool_param,
    _eval_omc_subscript,
    _expand_array_names,
    _loop_ranges_for_ports,
    _resolve_condition,
    _subscript_symbols,
)

PLANAR_WORLD_CLASS = "PlanarMechanics.PlanarWorld"
PLANAR_BODY_CLASS = "PlanarMechanics.Parts.Body"
INERTIAL_TYPES = {"Modelica.Units.SI.Mass", "Modelica.Units.SI.Inertia", "Modelica.Units.SI.MomentOfInertia"}

CONNECTOR_DOMAINS = {
    "PlanarMechanics.Interfaces.Frame": ("planar_frame", "m,rad,N,N*m"),
    "PlanarMechanics.Interfaces.Frame_a": ("planar_frame", "m,rad,N,N*m"),
    "PlanarMechanics.Interfaces.Frame_b": ("planar_frame", "m,rad,N,N*m"),
    "Modelica.Mechanics.Translational.Interfaces.Flange_a": ("translational_1d", "m,N"),
    "Modelica.Mechanics.Translational.Interfaces.Flange_b": ("translational_1d", "m,N"),
    "Modelica.Mechanics.Translational.Interfaces.Support": ("translational_1d", "m,N"),
    "Modelica.Mechanics.Rotational.Interfaces.Flange_a": ("rotational_1d", "rad,N*m"),
    "Modelica.Mechanics.Rotational.Interfaces.Flange_b": ("rotational_1d", "rad,N*m"),
    "Modelica.Mechanics.Rotational.Interfaces.Support": ("rotational_1d", "rad,N*m"),
}


def _endpoint_parts(ref: Mapping) -> tuple[Mapping, Mapping]:
    parts = ref.get("parts")
    if not isinstance(parts, list) or len(parts) != 2:
        raise ValueError(f"Unsupported non-two-part connection endpoint: {ref!r}")
    return parts[0], parts[1]


def _endpoint_symbols(ref: Mapping) -> set:
    comp_part, port_part = _endpoint_parts(ref)
    out = set()
    for part in (comp_part, port_part):
        for sub in part.get("subscripts") or []:
            out |= _subscript_symbols(sub)
    return out


def _format_endpoint(ref: Mapping, env: Mapping | None = None) -> tuple[str, str, str]:
    """Return (full_port_name, owner_component_name, base_port_name); subscripts via sollab_analysis."""
    env = env or {}
    comp_part, port_part = _endpoint_parts(ref)
    comp_name = comp_part["name"]
    if comp_part.get("subscripts"):
        idxs = [_eval_omc_subscript(s, env) for s in comp_part["subscripts"]]
        comp_name = f"{comp_name}[{','.join(map(str, idxs))}]"
    base_port = port_part["name"]
    port_name = base_port
    if port_part.get("subscripts"):
        idxs = [_eval_omc_subscript(s, env) for s in port_part["subscripts"]]
        port_name = f"{base_port}[{','.join(map(str, idxs))}]"
    return f"{comp_name}.{port_name}", comp_name, base_port


def _integer_parameter_env(data: Mapping) -> dict:
    """Top-level literal Integer parameter bindings (same rule as sollab_analysis._connected_ports)."""
    env = {}
    for e in _assembly_elements(data):
        if (e.get("prefixes") or {}).get("variability") in ("parameter", "constant"):
            b = (e.get("value") or {}).get("binding")
            if type(b) is int:
                env[e["name"]] = b
    return env


def _expand_connection(conn: Mapping, env: Mapping, loop_map: Mapping) -> list[tuple]:
    """Resolve one connect() into concrete (lhs, rhs) endpoint triples, expanding for-loops."""
    free = (_endpoint_symbols(conn["lhs"]) | _endpoint_symbols(conn["rhs"])) - set(env)
    if not free:
        return [(_format_endpoint(conn["lhs"], env), _format_endpoint(conn["rhs"], env))]
    keyed = []
    for side in ("lhs", "rhs"):
        comp_part, port_part = _endpoint_parts(conn[side])
        if comp_part.get("subscripts") or port_part.get("subscripts"):
            keyed.append(set(loop_map.get((comp_part["name"], port_part["name"]), ())))
    stacks = set.intersection(*keyed) if keyed else set()
    stacks = {st for st in stacks if free <= {v for v, _ in st}}
    if not stacks:
        raise ValueError(
            f"Unresolved loop-generated connection (free symbols {sorted(free)}); export the instance with "
            "sollab_analysis.export_energy_instance so connectEquations carry the loop ranges"
        )
    if len(stacks) != 1:
        raise ValueError(f"Ambiguous loop ranges for one connection: {sorted(map(str, stacks))}")
    (stack,) = stacks
    from itertools import product

    out = []
    for combo in product(*(rng for _, rng in stack)):
        loop_env = {**env, **{v: val for (v, _), val in zip(stack, combo)}}
        out.append((_format_endpoint(conn["lhs"], loop_env), _format_endpoint(conn["rhs"], loop_env)))
    return out


def _disabled_elements(node: Mapping):
    """Mirror of sollab_analysis._assembly_elements that yields only components disabled by a False condition."""
    for element in node.get("elements", []):
        if element["$kind"] == "extends":
            yield from _disabled_elements(element["baseClass"])
        elif element["$kind"] == "component" and _resolve_condition(element) is False:
            yield element


def _class_ancestry(typ: Mapping) -> list[str]:
    """The class name followed by every base class name reached through OMC's extends/baseClass tree."""
    names = [typ.get("name")]
    for element in typ.get("elements") or []:
        if element.get("$kind") == "extends" and isinstance(element.get("baseClass"), Mapping):
            names += _class_ancestry(element["baseClass"])
    return names


def _inertial_declarations(typ: Mapping, prefix: str = "") -> list[str]:
    """Paths of mass or inertia declarations anywhere in a class tree, including inherited ones.

    A declaration counts when its type descends from an SI mass or inertia type, or when it is
    a Real with unit kg or kg.m2. This is native evidence from getModelInstance, not a registry.
    """
    found = []
    for sub in _assembly_elements(typ):
        st = sub.get("type")
        path = f"{prefix}{sub['name']}"
        if isinstance(st, Mapping) and st.get("restriction") == "type":
            if set(_class_ancestry(st)) & INERTIAL_TYPES:
                found.append(path)
        elif st == "Real":
            modifiers = sub.get("modifiers")
            unit = modifiers.get("unit") if isinstance(modifiers, Mapping) else None
            unit = unit.get("$value") if isinstance(unit, Mapping) else unit
            if unit in ('"kg"', '"kg.m2"'):
                found.append(path)
        elif isinstance(st, Mapping) and st.get("restriction") in {"model", "block", "class"}:
            found += _inertial_declarations(st, path + ".")
    return found


def _nested_planar_bodies(typ: Mapping, prefix: str = "") -> tuple[list[str], list[str]]:
    """Find PlanarMechanics.Parts.Body instances, including subclasses, inside a component's class tree (and unresolved conditions)."""
    bodies, unresolved = [], []
    for sub in _assembly_elements(typ):
        st = sub.get("type")
        if not isinstance(st, dict) or st.get("restriction") not in {"model", "block", "class"}:
            continue
        cond = _resolve_condition(sub)
        if cond is False:
            continue
        path = f"{prefix}{sub['name']}"
        if cond is not True:
            unresolved.append(path)
            continue
        if PLANAR_BODY_CLASS in _class_ancestry(st):
            bodies.append(path)
        else:
            b, u = _nested_planar_bodies(st, path + ".")
            bodies += b
            unresolved += u
    return bodies, unresolved


def extract_connection_sets(instance: Path | str | Mapping) -> dict:
    """Extract active components, typed connector domains, and disjoint connection sets."""
    data = json.loads(Path(instance).read_bytes()) if isinstance(instance, (Path, str)) else dict(instance)
    if data.get("restriction") not in {"model", "class", "block"} or "elements" not in data:
        raise ValueError("Expected an OMC getModelInstance model/class/block JSON")

    components: dict[str, str] = {}
    port_types: dict[tuple[str, str], str] = {}
    planar_worlds: list[str] = []
    planar_bodies: dict[str, dict] = {}
    disabled_components: set[str] = set()
    disabled_ports: set[tuple[str, str]] = set()
    nested_bodies: dict[str, dict] = {}
    unaccounted_inertia: dict[str, dict] = {}

    for el in _disabled_elements(data):
        disabled_components.update(_expand_array_names(el["name"], el["dims"]) if el.get("dims") else [el["name"]])
    for el in _assembly_elements(data):
        typ = el.get("type")
        if not isinstance(typ, dict) or typ.get("restriction") not in {"model", "block", "class"}:
            continue
        cond = _resolve_condition(el)
        names = _expand_array_names(el["name"], el["dims"]) if el.get("dims") else [el["name"]]
        if cond is not True:
            raise ValueError(f"Unresolved conditional component: {el.get('name')!r}")
        cls = typ["name"]
        declared_ports = {}
        for sub in _disabled_elements(typ):
            if isinstance(sub.get("type"), dict) and sub["type"].get("restriction") == "connector":
                disabled_ports.update((n, sub["name"]) for n in names)
        for sub in _assembly_elements(typ):
            st = sub.get("type")
            causality = (sub.get("prefixes") or {}).get("causality")
            if isinstance(st, dict) and st.get("restriction") == "connector":
                declared_ports[sub["name"]] = st["name"]
            elif causality in {"input", "output"}:
                tname = st["name"] if isinstance(st, dict) and "name" in st else str(st)
                declared_ports[sub["name"]] = f"signal:{causality}:{tname}"
        for comp in names:
            components[comp] = cls
            for pname, pcls in declared_ports.items():
                port_types[(comp, pname)] = pcls
            if cls == PLANAR_WORLD_CLASS:
                planar_worlds.append(comp)
            elif cls == PLANAR_BODY_CLASS:
                planar_bodies[comp] = {"enable_gravity": _bool_param(typ, "enableGravity", comp)}
        if cls != PLANAR_BODY_CLASS:
            inner, unresolved = _nested_planar_bodies(typ)
            if inner or unresolved:
                for comp in names:
                    nested_bodies[comp] = {"class": cls, "planar_bodies": inner, "unresolved_conditions": unresolved}
            # Only the exact Body class is accounted. A subclass or any other member that declares
            # mass or inertia owns inertia this core cannot account for.
            ancestry = _class_ancestry(typ)
            declarations = _inertial_declarations(typ)
            if PLANAR_BODY_CLASS in ancestry or declarations:
                for comp in names:
                    unaccounted_inertia[comp] = {
                        "class": cls,
                        "planar_body_subclass": PLANAR_BODY_CLASS in ancestry,
                        "inertial_declarations": declarations,
                    }

    env = _integer_parameter_env(data)
    loop_map = _loop_ranges_for_ports(data, env)
    raw_groups: list[set[tuple[str, str, str]]] = []
    dropped_connections: list[dict] = []
    resolved_pairs = []
    for conn in _assembly_connections(data):
        resolved_pairs.extend(_expand_connection(conn, env, loop_map))
    for lhs, rhs in resolved_pairs:
        drop = None
        for full, comp, base_port in (lhs, rhs):
            if comp in disabled_components:
                drop = f"disabled conditional component {comp!r}"
            elif comp not in components:
                raise ValueError(f"Connection references unknown component {comp!r} in {full!r}")
            elif (comp, base_port) in disabled_ports:
                drop = f"disabled conditional connector {comp}.{base_port}"
            elif (comp, base_port) not in port_types:
                raise ValueError(f"Unknown connector port {base_port!r} on {comp!r} ({components[comp]})")
        if drop:
            dropped_connections.append({"lhs": lhs[0], "rhs": rhs[0], "reason": drop})
            continue
        ends = {lhs, rhs}
        touched = [g for g in raw_groups if g & ends]
        raw_groups = [g for g in raw_groups if g not in touched] + [ends.union(*touched)]

    nodes = []
    for g in raw_groups:
        sorted_items = sorted(g, key=lambda x: x[0])
        c_classes = sorted({port_types[(comp, base)] for _, comp, base in sorted_items})
        domains = {CONNECTOR_DOMAINS.get(c, (f"other:{c}", "unspecified")) for c in c_classes}
        if len(domains) != 1:
            raise ValueError(f"Mixed connector domains in one node {[x[0] for x in sorted_items]}: {domains}")
        domain, units = next(iter(domains))
        nodes.append(
            {
                "domain": domain,
                "units": units,
                "connector_classes": c_classes,
                "ports": [x[0] for x in sorted_items],
                "owners": [x[1] for x in sorted_items],
            }
        )
    nodes.sort(key=lambda n: n["ports"][0])

    return {
        "model": data.get("name"),
        "components": components,
        "planar_worlds": sorted(planar_worlds),
        "planar_bodies": planar_bodies,
        "nested_planar_bodies": nested_bodies,
        "unaccounted_inertia": unaccounted_inertia,
        "dropped_connections": dropped_connections,
        "loop_connections_resolved": bool(loop_map),
        "nodes": nodes,
    }


class TrajectoryView:
    """Thin channel reader over native_run.read_trajectory with explicit missing-channel errors."""

    def __init__(self, mat_path: Path | str):
        self.path = Path(mat_path)
        self.time, self._read = read_trajectory(self.path)
        self.n = int(self.time.size)

    def read(self, name: str) -> np.ndarray:
        try:
            arr = np.asarray(self._read(name), dtype=float)
        except KeyError as exc:
            raise KeyError(f"Missing or unexported MAT channel {name!r} in {self.path.name}") from exc
        if not np.all(np.isfinite(arr)):
            raise ValueError(f"Non-finite sample(s) in channel {name!r} in {self.path.name}")
        return arr

    def has(self, name: str) -> bool:
        try:
            self._read(name)
            return True
        except KeyError:
            return False

    def vec2(self, prefix: str, keys: tuple[str, str] = ("x", "y")) -> np.ndarray:
        return np.vstack((self.read(f"{prefix}.{keys[0]}"), self.read(f"{prefix}.{keys[1]}")))


def event_rows(time: np.ndarray) -> dict:
    """Identify duplicate-timestamp event pairs and contiguous smooth row-index segments."""
    t = np.asarray(time, dtype=float)
    if t.ndim != 1 or t.size == 0 or np.any(np.diff(t) < 0):
        raise ValueError("Expected non-empty monotonic 1-D time vector")
    dups = np.where(np.diff(t) == 0.0)[0]
    pairs = [{"left": int(i), "right": int(i + 1), "time": float(t[i])} for i in dups]
    starts = [0] + [int(i + 1) for i in dups]
    ends = [int(i) for i in dups] + [int(t.size - 1)]
    segments = [
        {"start": s, "end": e, "t_start": float(t[s]), "t_end": float(t[e]), "rows": e - s + 1}
        for s, e in zip(starts, ends, strict=True)
    ]
    return {"total_rows": int(t.size), "event_pairs": pairs, "segments": segments}


def snapshot_index(time: np.ndarray, target_t: float, *, side: str = "nearest", event_tol: float = 1e-12) -> dict:
    """Resolve target_t to a row index while surfacing duplicate-timestamp ambiguity."""
    t = np.asarray(time, dtype=float)
    if side not in {"nearest", "left", "right"}:
        raise ValueError(f"Invalid side {side!r}; expected 'nearest', 'left', or 'right'")
    matches = np.where(np.abs(t - float(target_t)) <= event_tol)[0]
    if matches.size > 1:
        idx = int(matches[0] if side in {"left", "nearest"} else matches[-1])
        return {"index": idx, "time": float(t[idx]), "at_event": True, "matching_rows": [int(m) for m in matches], "side_used": side}
    idx = int(np.argmin(np.abs(t - float(target_t))))
    # The nearest sample may sit in a duplicate-timestamp event block; apply the requested side there too.
    block = np.flatnonzero(t == t[idx])
    if block.size > 1:
        if side != "nearest":
            idx = int(block[0] if side == "left" else block[-1])
        return {"index": idx, "time": float(t[idx]), "at_event": True, "matching_rows": [int(m) for m in block], "side_used": side}
    return {"index": idx, "time": float(t[idx]), "at_event": False, "matching_rows": [idx], "side_used": side}


def cross2(r: np.ndarray, f: np.ndarray) -> np.ndarray:
    return r[0] * f[1] - r[1] * f[0]


def transport_wrench(point: np.ndarray, force: np.ndarray, couple: np.ndarray | float, reference_point: np.ndarray) -> np.ndarray:
    """Instantaneous 2-D moment about reference_point: couple + (point - reference_point) x force.

    For a moving reference_point(t), this is the instantaneous transported moment,
    NOT the time derivative of angular momentum about the moving origin.
    """
    return np.asarray(couple, dtype=float) + cross2(np.asarray(point, dtype=float) - np.asarray(reference_point, dtype=float), np.asarray(force, dtype=float))


def project_vector(vec: np.ndarray, axis: np.ndarray, normal: np.ndarray | None = None, *, tol: float = 1e-9) -> dict:
    """Project a 2-D world vector (or (2, N) trajectory) onto caller-supplied unit axis (and optional normal)."""
    v = np.asarray(vec, dtype=float)
    e = np.asarray(axis, dtype=float)
    if v.shape[0] != 2 or e.shape[0] != 2:
        raise ValueError("Expected 2-row vector(s) along axis 0")
    enorm = np.hypot(e[0], e[1])
    if float(np.max(np.abs(enorm - 1.0))) > tol:
        raise ValueError(f"Projection axis is not unit length within tol={tol:g} (max |norm-1|={float(np.max(np.abs(enorm - 1.0))):.3e})")
    out = {"along_axis": v[0] * e[0] + v[1] * e[1]}
    if normal is not None:
        n = np.asarray(normal, dtype=float)
        if n.shape[0] != 2:
            raise ValueError("Expected 2-row normal vector")
        nnorm = np.hypot(n[0], n[1])
        if float(np.max(np.abs(nnorm - 1.0))) > tol:
            raise ValueError(f"Projection normal is not unit length within tol={tol:g}")
        out["along_normal"] = v[0] * n[0] + v[1] * n[1]
        out["axis_normal_dot_max"] = float(np.max(np.abs(e[0] * n[0] + e[1] * n[1])))
    return out


def reduce_planar_loads(records: Iterable[Mapping], reference_point: np.ndarray, *, idx: int | None = None) -> dict:
    """Transport unsummed planar load records to reference_point and sum without mutating originals."""
    ref = np.asarray(reference_point, dtype=float)
    rec_list = list(records)
    if idx is not None and ref.ndim == 2:
        ref = ref[:, idx]
    total_f = np.zeros_like(ref, dtype=float)
    total_m = np.zeros(ref.shape[1], dtype=float) if ref.ndim == 2 else 0.0
    transported = []
    for rec in rec_list:
        p = np.asarray(rec["point"], dtype=float)
        f = np.asarray(rec["force"], dtype=float)
        c = np.asarray(rec.get("couple", 0.0), dtype=float)
        if idx is not None and p.ndim == 2:
            p, f = p[:, idx], f[:, idx]
            c = c[idx] if c.ndim >= 1 else c
        m = transport_wrench(p, f, c, ref)
        total_f = total_f + f
        total_m = total_m + m
        entry = {k: v for k, v in rec.items() if k not in {"point", "force", "couple"}}
        entry.update({"point": p, "force": f, "couple": c, "moment_about_ref": m})
        transported.append(entry)
    return {"reference_point": ref, "records": transported, "total_force": total_f, "total_moment": total_m}


def check_node_conservation(topology: Mapping, traj: TrajectoryView) -> list[dict]:
    """Verify kinematic coincidence and zero-sum flow on all supported connection sets."""
    results = []
    for node in topology["nodes"]:
        dom, ports = node["domain"], node["ports"]
        if dom == "planar_frame":
            p0 = traj.vec2(ports[0], ("x", "y"))
            phi0 = traj.read(f"{ports[0]}.phi")
            pos_err = max((float(np.max(np.abs(traj.vec2(p, ("x", "y")) - p0))) for p in ports[1:]), default=0.0)
            phi_err = max((float(np.max(np.abs(traj.read(f"{p}.phi") - phi0))) for p in ports[1:]), default=0.0)
            f_err = float(np.max(np.abs(sum(traj.vec2(p, ("fx", "fy")) for p in ports))))
            t_err = float(np.max(np.abs(sum(traj.read(f"{p}.t") for p in ports))))
            results.append({"domain": dom, "ports": ports, "pos_err": pos_err, "phi_err": phi_err, "flow_f_err": f_err, "flow_t_err": t_err})
        elif dom in {"translational_1d", "rotational_1d"}:
            pot, flw = ("s", "f") if dom == "translational_1d" else ("phi", "tau")
            q0 = traj.read(f"{ports[0]}.{pot}")
            q_err = max((float(np.max(np.abs(traj.read(f"{p}.{pot}") - q0))) for p in ports[1:]), default=0.0)
            f_err = float(np.max(np.abs(sum(traj.read(f"{p}.{flw}") for p in ports))))
            results.append({"domain": dom, "ports": ports, "potential_err": q_err, "flow_err": f_err})
        else:
            results.append({"domain": dom, "ports": ports, "status": "unchecked_unsupported_domain"})
    return results


def _load_record(*, kind, port, owner, owner_class, node_ownership, point, force, couple, ref, source_note) -> dict:
    """One planar load record; every record carries exactly these fields (port is None for body fields)."""
    return {
        "kind": kind,
        "port": port,
        "owner": owner,
        "owner_class": owner_class,
        "node_ownership": node_ownership,
        "point": point,
        "force": force,
        "couple": couple,
        "moment_about_ref": transport_wrench(point, force, couple, ref),
        "source_note": source_note,
    }


def subsystem_cut(
    topology: Mapping,
    traj: TrajectoryView,
    selected: Iterable[str],
    *,
    reference_point: np.ndarray | None = None,
    reference_label: str = "world_origin",
    include_gravity: bool = True,
    com_tol: float = 1e-12,
    closure_rtol: float = 1e-9,
) -> dict:
    """Cut a caller-selected component set and return unsummed signed boundary + gravity loads.

    Flow sign convention: native Modelica connector flows (fx, fy, t, f, tau) are positive
    INTO the port's owning component. The force/couple exerted BY an exterior port ON the
    selected subsystem is therefore (-fx, -fy, -t) of that exterior port.
    """
    sel = set(selected)
    if not sel:
        raise ValueError("Selected subsystem must be non-empty")
    unknown = sorted(sel - set(topology["components"]))
    if unknown:
        raise ValueError(f"Unknown component(s) in selection: {unknown}")

    ref = np.zeros((2, traj.n), dtype=float) if reference_point is None else np.asarray(reference_point, dtype=float)
    if ref.shape == (2,):
        ref = np.broadcast_to(ref[:, None], (2, traj.n)).copy()
    if ref.shape != (2, traj.n):
        raise ValueError(f"reference_point must have shape (2,) or (2, {traj.n}), got {ref.shape}")
    if not np.all(np.isfinite(ref)):
        raise ValueError("reference_point must be finite")

    planar_cuts = []
    non_planar_cuts = []
    unsummed_planar_records = []

    for node in topology["nodes"]:
        inside = [p for p, owner in zip(node["ports"], node["owners"], strict=True) if owner in sel]
        outside = [p for p, owner in zip(node["ports"], node["owners"], strict=True) if owner not in sel]
        if not inside or not outside:
            continue
        dom = node["domain"]
        ownership = "single_port_pair" if (len(inside) == 1 and len(outside) == 1) else "multi_port_node_no_pairwise_allocation"
        if dom == "planar_frame":
            p_app = traj.vec2(inside[0], ("x", "y"))
            f_in = sum(traj.vec2(p, ("fx", "fy")) for p in inside)
            t_in = sum(traj.read(f"{p}.t") for p in inside)
            f_out = -sum(traj.vec2(p, ("fx", "fy")) for p in outside)
            t_out = -sum(traj.read(f"{p}.t") for p in outside)
            ext_loads = []
            for op in outside:
                owner = op.split(".", 1)[0]
                f_by = -traj.vec2(op, ("fx", "fy"))
                t_by = -traj.read(f"{op}.t")
                rec = _load_record(
                    kind="exterior_planar_port",
                    port=op,
                    owner=owner,
                    owner_class=topology["components"][owner],
                    node_ownership=ownership,
                    point=p_app,
                    force=f_by,
                    couple=t_by,
                    ref=ref,
                    source_note="Native port cut only; a single port may bundle multiple internal physical sources.",
                )
                ext_loads.append(rec)
                unsummed_planar_records.append(rec)
            planar_cuts.append(
                {
                    "inside_ports": inside,
                    "outside_ports": outside,
                    "node_ownership": ownership,
                    "point": p_app,
                    "net_force": f_in,
                    "net_couple": t_in,
                    "net_moment_about_ref": transport_wrench(p_app, f_in, t_in, ref),
                    "cut_flow_consistency_f_err": float(np.max(np.abs(f_in - f_out))),
                    "cut_flow_consistency_t_err": float(np.max(np.abs(t_in - t_out))),
                    "exterior_port_loads": ext_loads,
                }
            )
        elif dom in {"translational_1d", "rotational_1d"}:
            pot, flw = ("s", "f") if dom == "translational_1d" else ("phi", "tau")
            q_node = traj.read(f"{inside[0]}.{pot}")
            f_in = sum(traj.read(f"{p}.{flw}") for p in inside)
            f_out = -sum(traj.read(f"{p}.{flw}") for p in outside)
            ext_scalar = [
                {
                    "port": op,
                    "owner": op.split(".", 1)[0],
                    "owner_class": topology["components"][op.split(".", 1)[0]],
                    "flow_on_subsystem": -traj.read(f"{op}.{flw}"),
                }
                for op in outside
            ]
            non_planar_cuts.append(
                {
                    "domain": dom,
                    "units": node["units"],
                    "inside_ports": inside,
                    "outside_ports": outside,
                    "node_ownership": ownership,
                    "potential": q_node,
                    "net_scalar_flow_into_subsystem": f_in,
                    "cut_flow_consistency_err": float(np.max(np.abs(f_in - f_out))),
                    "exterior_port_loads": ext_scalar,
                    "note": "1-D flange boundary; requires explicit host-joint axis/power semantics before mixing with 2-D planar balances.",
                }
            )
        else:
            non_planar_cuts.append(
                {
                    "domain": dom,
                    "units": node["units"],
                    "inside_ports": inside,
                    "outside_ports": outside,
                    "node_ownership": ownership,
                    "status": "unsupported_connector_domain",
                    "note": "Connector domain outside planar/1-D mechanical scope; preserved rather than ignored.",
                }
            )

    selected_bodies = sorted(sel & set(topology["planar_bodies"]))
    non_body_members = {c: topology["components"][c] for c in sorted(sel - set(selected_bodies))}
    gravity_records = []
    g_vec = None
    if include_gravity and any(topology["planar_bodies"][b]["enable_gravity"] for b in selected_bodies):
        if len(topology["planar_worlds"]) != 1:
            raise ValueError(f"Expected exactly 1 PlanarWorld for gravity; found {topology['planar_worlds']}")
        wname = topology["planar_worlds"][0]
        g_vec = traj.vec2(wname, ("g[1]", "g[2]"))

    body_inert_f = np.zeros((2, traj.n), dtype=float)
    body_inert_m = np.zeros(traj.n, dtype=float)
    for b in selected_bodies:
        m_b = traj.read(f"{b}.m")
        I_b = traj.read(f"{b}.I")
        r_b = traj.vec2(b, ("r[1]", "r[2]"))
        fa_b = traj.vec2(f"{b}.frame_a", ("x", "y"))
        if float(np.max(np.abs(r_b - fa_b))) > com_tol:
            raise ValueError(f"Body {b!r} COM r[1..2] deviates from frame_a by > {com_tol:g} m")
        a_b = traj.vec2(b, ("a[1]", "a[2]"))
        z_b = traj.read(f"{b}.z")
        ma = m_b * a_b
        body_inert_f += ma
        body_inert_m += I_b * z_b + cross2(r_b - ref, ma)
        if include_gravity and topology["planar_bodies"][b]["enable_gravity"]:
            w_b = m_b * g_vec
            g_rec = _load_record(
                kind="internal_gravity",
                port=None,
                owner=b,
                owner_class=PLANAR_BODY_CLASS,
                node_ownership="body_field",
                point=r_b,
                force=w_b,
                couple=np.zeros(traj.n, dtype=float),
                ref=ref,
                source_note=f"Uniform gravity of {topology['planar_worlds'][0]} on {b} at its COM (no connector port).",
            )
            g_rec.update(body=b, world=topology["planar_worlds"][0])
            gravity_records.append(g_rec)
            unsummed_planar_records.append(g_rec)

    reduced = reduce_planar_loads(unsummed_planar_records, ref)
    diff_f = float(np.max(np.abs(reduced["total_force"] - body_inert_f)))
    diff_m = float(np.max(np.abs(reduced["total_moment"] - body_inert_m)))
    scale_f = max(1.0, float(np.max(np.abs(body_inert_f))), float(np.max(np.abs(reduced["total_force"]))))
    scale_m = max(1.0, float(np.max(np.abs(body_inert_m))), float(np.max(np.abs(reduced["total_moment"]))))
    reasons = []
    hidden = {c: topology.get("nested_planar_bodies", {}).get(c) for c in sorted(sel)}
    hidden = {c: v for c, v in hidden.items() if v}
    if hidden:
        reasons.append({"reason": "nested_planar_body_or_unresolved_condition_not_accounted", "members": hidden})
    unaccounted = {c: topology.get("unaccounted_inertia", {}).get(c) for c in sorted(sel)}
    unaccounted = {c: v for c, v in unaccounted.items() if v}
    if unaccounted:
        reasons.append({"reason": "member_inertia_not_accounted", "members": unaccounted})
    if not selected_bodies:
        # Closure against an empty inertia inventory only shows that the accounted loads cancel.
        reasons.append({"reason": "no_accounted_body_inertia"})
    if not (np.isfinite(diff_f) and np.isfinite(diff_m)) or diff_f > closure_rtol * scale_f or diff_m > closure_rtol * scale_m:
        reasons.append({"reason": "same_solve_closure_failed", "max_force_diff_N": diff_f, "max_moment_diff_Nm": diff_m})
    complete = not reasons
    completeness = {
        "status": "complete_same_solve_closed" if complete else "incomplete",
        "reasons": reasons,
        "closure_rtol": closure_rtol,
        "scope_note": (
            "Planar force/moment accounting at the sampled rows only. 'complete' means at least one "
            "exact PlanarMechanics.Parts.Body is selected; no other selected member is a Body subclass, "
            "contains a Body or an unresolved condition, or declares mass or inertia anywhere in its native "
            "class tree; and the accounted loads close against selected-Body inertia (same-solve evidence, "
            "not independent physics). Inertia written only into custom equations is caught by closure alone. "
            "non_planar_cuts are never added to planar balances."
        ),
    }
    return {
        "selected": sorted(sel),
        "selected_planar_bodies": selected_bodies,
        "non_body_members": non_body_members,
        "reference_label": reference_label,
        "reference_point": ref,
        "planar_cuts": planar_cuts,
        "non_planar_cuts": non_planar_cuts,
        "has_non_planar_boundary": bool(non_planar_cuts),
        "gravity_records": gravity_records,
        "unsummed_planar_records": unsummed_planar_records,
        "completeness": completeness,
        "accounted_planar_force": reduced["total_force"],
        "accounted_planar_moment": reduced["total_moment"],
        # Exposed only when the accounting is complete; None otherwise, so a partial sum is never a "resultant".
        "planar_resultant_force": reduced["total_force"] if complete else None,
        "planar_resultant_moment": reduced["total_moment"] if complete else None,
        "same_solve_body_inertia": {
            "scope_note": "Same-solve bookkeeping over selected PlanarMechanics.Parts.Body members only; does not certify masslessness of non_body_members or account for non_planar_cuts.",
            "force": body_inert_f,
            "moment_about_ref": body_inert_m,
            "max_force_diff_N": diff_f,
            "max_moment_diff_Nm": diff_m,
        },
    }
