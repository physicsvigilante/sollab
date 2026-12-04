"""Re-run the preserved force and ideal-rope cases using the shared native export."""
import argparse
import json
from pathlib import Path

import numpy as np

from attribute import Refusal, attribute
from experiment_native import ConnectionSets, HERE, read_instance, simulate_cases
from rope_attribute import BODY, CASES, ROPE, audit, ideal_rope, receiving_node

PLANAR = ("SpringMass", "CartPendulum", "SpringCartPendulum", "MovingWedgeGF")
ROPE_SOURCE = HERE / "routed-rope/RopeAttributionCases.mo"


def check_refusal(fn, exception, expected):
    try:
        fn()
    except exception as exc:
        if expected not in str(exc):
            raise
        return str(exc)
    raise AssertionError(f"Control failed to refuse: {expected}")


def compare(actual, expected):
    """Compare every field, allowing only numerical roundoff in float fields."""
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        return max((compare(actual[k], v) for k, v in expected.items()), default=0)
    if isinstance(expected, list):
        assert len(actual) == len(expected)
        return max((compare(a, b) for a, b in zip(actual, expected)), default=0)
    if type(expected) is float:
        np.testing.assert_allclose(actual, expected, atol=1e-10, rtol=1e-10)
        return abs(actual - expected)
    assert type(actual) is type(expected) and actual == expected
    return 0


def run(out, reference, verify_only):
    if not verify_only:
        simulate_cases(out, [
            *((HERE / "ForceProvenance.mo", "ForceProvenance." + name, 2, 200) for name in PLANAR),
            (HERE / "HeldOut.mo", "HeldOut", 2, 200),
            (HERE / "SharedNode.mo", "SharedNode", 2, 200),
            *((ROPE_SOURCE, "RopeAttributionCases." + name, stop, 100 if stop == .25 else 200)
              for name, stop in CASES.items()),
        ])
    body = {name: attribute(name, read_instance(out, name), out) for name in (*PLANAR, "HeldOut")}
    body["ambiguity_control"] = {
        "kind": "simulated model with two bodies on one rigid node",
        "refusal": check_refusal(lambda: attribute("SharedNode", read_instance(out, "SharedNode"), out),
                                 Refusal, "spare.frame_a"),
    }
    audited = {name: audit(name, stop, out) for name, stop in CASES.items()}
    rope = {name: data[0] for name, data in audited.items()}
    renamed, original = audited["TwoPulleyRenamed"][1], audited["TwoPulleyOblique"][1]
    np.testing.assert_allclose(renamed, original, rtol=0, atol=1e-7)
    two_receivers = ConnectionSets([("route.frame_start", "a.frame_a"),
                                   ("a.frame_a", "b.frame_a")]).groups()
    rope["controls"] = {
        "rename_error": float(np.max(np.abs(renamed - original))),
        "synthetic_multi_receiver_refusal": check_refusal(
            lambda: receiving_node("route.frame_start", two_receivers, {"route": ROPE, "a": BODY, "b": BODY}),
            ValueError, "Ambiguous receiver"),
    }
    # SplitSheave has two ideal rope sections with independent tensions and a shaft.
    print(check_refusal(lambda: ideal_rope({"incoming": ROPE, "outgoing": ROPE,
                                           "shaft": "PlanarMechanics.Joints.Revolute"}),
                        ValueError, "split routes need a shaft map"))
    for filename, records, old in (
        ("attribution-samples.json", body, reference / "attribution-samples.json"),
        ("rope-attribution.json", rope, reference / "routed-rope/rope-attribution.json"),
    ):
        expected = json.loads(old.read_bytes())
        for case in records:
            delta = compare(records[case], expected[case])
            print(f"{case}: maximum numeric difference {delta:.3g}")
        (out / filename).write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("reference", type=Path, help="preserved scratch report directory")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    run(args.out.resolve(), args.reference.resolve(), args.verify_only)
