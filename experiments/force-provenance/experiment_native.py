"""Native runs and connection sets for the force-provenance experiment."""
import json
import os
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
from native_toolchain import OM, PM, REPO, environment
from sollab_analysis import (
    OMCSessionLocal, export_energy_instance, _assembly_elements, _resolve_condition,
    _assembly_connections, _expand_array_names, _eval_omc_subscript,
    _loop_ranges_for_ports, _subscript_symbols,
)


RIGID = {"PlanarMechanics.Parts.FixedTranslation", "PlanarMechanics.Parts.FixedRotation"}


class ConnectionSets:
    def __init__(self, edges=()):
        self.parent = {}
        for a, b in edges:
            self.union(a, b)

    def root(self, port):
        parent = self.parent.setdefault(port, port)
        if parent != port:
            self.parent[port] = self.root(parent)
        return self.parent[port]

    def union(self, a, b):
        self.parent[self.root(a)] = self.root(b)

    def groups(self):
        grouped = defaultdict(set)
        for port in self.parent:
            grouped[self.root(port)].add(port)
        return {p: group for group in grouped.values() for p in group}


def owner(port):
    return port.split(".")[0]


def graph(instance):
    kinds, active = {}, set()
    params = {}
    for element in _assembly_elements(instance):
        if _resolve_condition(element) is None:
            raise ValueError(f"Unresolved activation: {element['name']}")
        name, kind = element["name"], element["type"]
        active.add(name)
        dims = element.get("dimensions")
        for key in _expand_array_names(name, dims) if dims else [name]:
            kinds[key] = kind if isinstance(kind, str) else kind["name"]
        binding = element.get("value", {}).get("binding")
        if (element.get("prefixes", {}).get("variability") in ("parameter", "constant")
                and type(binding) is int):
            params[name] = binding
    loops = _loop_ranges_for_ports(instance, params)
    edges = []
    for connection in _assembly_connections(instance):
        endpoints = [connection[side]["parts"] for side in ("lhs", "rhs")]
        if any(parts[0]["name"] not in active for parts in endpoints):
            continue
        free = set().union(*(_subscript_symbols(sub) for parts in endpoints
                             for part in parts for sub in part.get("subscripts", []))) - params.keys()
        stack = ()
        if free:
            candidates = {
                candidate for parts in endpoints if len(parts) == 2
                for candidate in loops.get((parts[0]["name"], parts[1]["name"]), [])
                if free <= {var for var, _ in candidate}
            }
            if len(candidates) != 1:
                raise ValueError(f"Cannot identify one connection loop for {endpoints}")
            stack, = candidates
        for values in product(*(rng for _, rng in stack)):
            env = params | {var: value for (var, _), value in zip(stack, values)}
            pair = []
            for parts in endpoints:
                path = []
                for part in parts:
                    subs = [_eval_omc_subscript(s, env) for s in part.get("subscripts", [])]
                    path.append(part["name"] + ("[" + ",".join(map(str, subs)) + "]" if subs else ""))
                pair.append(".".join(path))
            if any(owner(port) not in kinds for port in pair):
                raise ValueError(f"Unresolved component endpoint: {pair}")
            edges.append(tuple(pair))
    return kinds, ConnectionSets(edges).groups()


def rigid_groups(kinds, nodes):
    """Collapse only the two qualified rigid planar transfers."""
    sets = ConnectionSets((p, peer) for p, group in nodes.items() for peer in group)
    for name, kind in kinds.items():
        if kind in RIGID:
            sets.union(name + ".frame_a", name + ".frame_b")
    return sets.groups()


def simulate_cases(out, cases):
    """Export the instance and simulate in one native compiler session."""
    out.mkdir(parents=True, exist_ok=True)
    os.environ.update(environment())
    os.environ["OPENMODELICAHOME"] = str(OM)
    session = OMCSessionLocal(omhome=str(OM))
    try:
        print(session.sendExpression("getVersion()"), flush=True)
        sources = dict.fromkeys(source for source, _, _, _ in cases)
        setup = [f'cd("{out.as_posix()}")', 'loadModel(Modelica,{"4.1.0"})']
        for path in (PM, REPO / "Sollab/package.mo", *sources):
            setup.append(f'loadFile("{path.as_posix()}")')
        for expr in setup:
            if not session.sendExpression(expr):
                raise RuntimeError(f"{expr}: {session.sendExpression('getErrorString()')}")
        if not session.sendExpression('setCommandLineOptions("-d=infoXmlOperations")'):
            raise RuntimeError(session.sendExpression("getErrorString()"))
        for _, model, stop, intervals in cases:
            name = model.split(".")[-1]
            print(name, flush=True)
            export_energy_instance(session, model, out / f"{name}.instance.json")
            result = session.sendExpression(
                f'simulate({model},stopTime={stop},numberOfIntervals={intervals},'
                f'tolerance=1e-10,fileNamePrefix="{name}")'
            )
            if not result.get("resultFile") or not (out / f"{name}_res.mat").is_file():
                raise RuntimeError(f"{result}\n{session.sendExpression('getErrorString()')}")
    finally:
        session.sendExpression("quit()")


def read_instance(out, name):
    return json.loads((out / f"{name}.instance.json").read_bytes())
