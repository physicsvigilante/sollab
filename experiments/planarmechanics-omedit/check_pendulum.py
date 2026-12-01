"""Check the solved pendulum and its native attachment geometry."""

import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from scipy.integrate import solve_ivp
from scipy.io import loadmat
from scipy.special import ellipk


def check(directory, prefix, length):
    result = loadmat(directory / f"{prefix}_res.mat", chars_as_strings=False)
    names = ["".join(name).rstrip(" \0") for name in result["name"].T]
    columns = {name: index for index, name in enumerate(names)}

    def value(name):
        if name == "time":
            return result["data_2"][0]
        dataset, row = map(int, result["dataInfo"][:2, columns[name]])
        data = result[f"data_{dataset}"][abs(row) - 1] * np.sign(row)
        return data[0] if dataset == 1 else data

    time = value("time")
    assert time[0] == 0 and time[-1] == 6 and np.all(np.diff(time) >= 0)
    np.testing.assert_allclose(value("L"), length, atol=1e-12, rtol=0)
    mass, g, release = 1.2, 9.81, np.pi / 6
    reference = solve_ivp(
        lambda _, y: (y[1], -g / length * np.sin(y[0])),
        (0, 6),
        (release, 0),
        dense_output=True,
        method="DOP853",
        rtol=1e-12,
        atol=1e-13,
    )
    assert reference.success
    angle, speed = value("hinge.phi"), value("hinge.w")
    angle_error = np.max(abs(angle - reference.sol(time)[0]))
    speed_error = np.max(abs(speed - reference.sol(time)[1]))
    energy = mass * (length**2 * speed**2 / 2 + g * length * (1 - np.cos(angle)))
    energy_error = np.max(abs(energy - mass * g * length * (1 - np.cos(release))))
    assert angle_error < 1e-6 and speed_error < 3e-6 and energy_error < 1e-5

    crossing = np.flatnonzero((angle[:-1] > 0) & (angle[1:] <= 0))
    crossings = time[crossing] - angle[crossing] * (
        time[crossing + 1] - time[crossing]
    ) / (angle[crossing + 1] - angle[crossing])
    period = float(np.mean(np.diff(crossings)))
    expected_period = 4 * np.sqrt(length / g) * ellipk(np.sin(release / 2) ** 2)
    assert abs(period - expected_period) < 1e-5

    scene = ET.parse(directory / f"{prefix}_visual.xml")
    refs = {node.text for node in scene.iter("cref")}
    for name in refs:
        assert np.all(np.isfinite(value(name))), name
    shapes = {shape.findtext("ident"): shape for shape in scene.findall("./shape")}

    def field(shape, name, index=0):
        node = shapes[shape].find(name)[index]
        return value(node.text) if node.tag == "cref" else float(node.text)

    np.testing.assert_allclose(field("rod.cylinder", "length"), length)
    np.testing.assert_allclose(field("rod.cylinder", "width"), length / 20)
    np.testing.assert_allclose(field("bob.sphere", "length"), length / 9)
    expected_positions = (length * np.sin(angle), -length * np.cos(angle), 0)
    for axis, expected in enumerate(expected_positions):
        pivot = field("rod.cylinder", "r", axis)
        direction = field("rod.cylinder", "lengthDir", axis)
        bob = field("bob.sphere", "r", axis)
        np.testing.assert_allclose(pivot + length * direction, bob, atol=1e-12, rtol=0)
        np.testing.assert_allclose(bob, expected, atol=1e-12, rtol=0)

    return {
        "length_m": length, "period_s": period, "samples": len(time),
        "max_angle_error_rad": angle_error, "max_speed_error_rad_per_s": speed_error,
        "max_energy_error_J": energy_error, "scene_shapes": len(shapes),
        "resolved_scene_refs": len(refs),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--warm", action="store_true", help="also check the optional warm replay")
    args = parser.parse_args()
    results = Path(__file__).resolve().parent / "results"
    cases = [("sollab-pendulum", 0.9), ("sollab-pendulum-long", 1.4)]
    if args.warm:
        cases.append(("sollab-pendulum-warm", 1.4))
    print(json.dumps({prefix: check(results, prefix, length) for prefix, length in cases}, indent=2))
