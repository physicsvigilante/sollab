"""Negative controls and comparison with the original scratch outputs.

Usage: python controls.py <inputs> <out> <query_core_dir> [<original_scratch_root>]
<original_scratch_root> optionally names the folder that holds the original sollab-three-case-lab,
sollab-native-motion-views and sollab-overlay-consolidation outputs, for the data-identity comparison.
"""
import json
import shutil
import sys
import tempfile
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from examples import hooke_check, load_query_core  # noqa: E402
from native_shapes import mat_table, verify_pairing, verify_provenance  # noqa: E402
from overlay import Overlay, on_playback  # noqa: E402


def refused(fn, exc, needle=""):
    try:
        fn()
    except exc as e:
        assert needle in str(e), (needle, str(e))
        return f"{type(e).__name__}: {str(e)[:160]}"
    raise AssertionError(f"expected {exc.__name__} containing {needle!r}")


def main(inputs, out, query_core, original=None):
    nqc = load_query_core(query_core)
    tv = nqc.TrajectoryView
    res = {}
    # 1. Metadata round-trip
    _, n_in, d_in = mat_table(inputs/"CS2Native_res.mat")
    _, n_out, d_out = mat_table(out/"CS2FrictionPower_res.mat")
    added = d_out[len(d_in):]
    assert n_out[:len(n_in)] == n_in and d_out[:len(d_in)] == d_in
    assert all(d.startswith(("Display only", "Derived after simulation")) and "[" in d for d in added)
    _, pn, pd = mat_table(out/"ThreeCasePlayback_res.mat")
    play = dict(zip(pn, pd))
    _, n1, d1 = mat_table(inputs/"CompareOne_res.mat")
    native_one = dict(zip(n1, d1))
    assert play["rail.s"] == native_one["rail.s"] and "zero-filled" in play["hinge2.phi"]
    assert all(pd) and play["time"].startswith("Derived playback clock")
    res["metadata"] = {"cs2_native_descriptions_preserved": f"{sum(a == b for a, b in zip(d_in, d_out))}/{len(d_in)}",
                       "cs2_native_with_units": sum("[" in d for d in d_in),
                       "cs2_added_labelled": len(added),
                       "playback_rail_s": play["rail.s"], "playback_hinge2_phi": play["hinge2.phi"],
                       "playback_time": play["time"],
                       "plot_without_description": refused(lambda: Overlay(inputs/"CS2Native_res.mat", inputs/"CS2Native_visual.xml",
                                                          inputs/"CompareOne_visual.xml", tv(inputs/"CS2Native_res.mat")).plot("x", np.zeros(1), "", "W"),
                                                          ValueError, "explicit description")}
    # 2. Pairing
    res["pairing"] = {
        "scene_vs_result": refused(lambda: Overlay(inputs/"CS2Native_res.mat", out/"ThreeCasePlayback_visual.xml",
                                                   inputs/"CompareOne_visual.xml", tv(inputs/"CS2Native_res.mat")), KeyError, "Missing"),
        "instance_vs_result": refused(lambda: nqc.subsystem_cut(nqc.extract_connection_sets(inputs/"CS2.instance.json"),
                                                                tv(inputs/"CompareOne_res.mat"), {"cylBody"}), KeyError, "Missing"),
        "template_without_arrow_shapes": refused(lambda: Overlay(inputs/"CS2Native_res.mat", inputs/"CS2Native_visual.xml",
                                                                 inputs/"CS2Native_visual.xml", tv(inputs/"CS2Native_res.mat")), ValueError, "template"),
    }
    # 2b. Pairing provenance versus channel compatibility (independent review, 2026-12-04)
    record = inputs/"inputs-provenance.json"
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        tree = ET.parse(inputs/"CS2Native_visual.xml")
        shape = next(s for s in tree.getroot() if s.find("r_shape") is not None and s.find("r_shape")[0].tag == "exp")
        offset = shape.find("r_shape")[0]
        offset_original = offset.text
        offset.text = str(float(offset_original) + 2.4)  # static shape offset moved by 2.4 m; channels unchanged
        altered = t/"CS2Native_visual.xml"  # same name, same channels, different static geometry
        tree.write(altered, encoding="utf-8", xml_declaration=True)
        free = Overlay(inputs/"CS2Native_res.mat", altered, inputs/"CompareOne_visual.xml", tv(inputs/"CS2Native_res.mat"))
        free.dot("probe", free.view.vec2("cylBody", ("r[1]", "r[2]")), .05, (0, 0, 0))
        sidecar = free.write(t/"Altered", tv)
        res["pairing_provenance"] = {
            "altered_shape": shape.findtext("ident"), "r_shape_x_original_m": float(offset_original), "r_shape_x_altered_m": float(offset_original) + 2.4,
            "without_record_accepted_as": sidecar["pairing"]["input_pairing"]["status"],
            "without_record_channel_compatibility": sidecar["pairing"]["channel_compatibility"]["status"],
            "with_record_refused": refused(lambda: Overlay(inputs/"CS2Native_res.mat", altered, inputs/"CompareOne_visual.xml",
                                                           tv(inputs/"CS2Native_res.mat"), pairing=(record, "CS2Native")),
                                           ValueError, "not the scene recorded"),
            "other_case_record_refused": refused(lambda: verify_pairing(record, inputs/"CS2Native_res.mat",
                                                                        inputs/"CS2Native_visual.xml", "CompareOne"),
                                                 ValueError, "not the result recorded"),
            "native_pair_verified": verify_pairing(record, inputs/"CS2Native_res.mat", inputs/"CS2Native_visual.xml",
                                                   "CS2Native")["status"],
            "cs2_overlay_input_pairing": json.loads((out/"CS2FrictionPower_provenance.json").read_bytes())["pairing"]["input_pairing"]["status"],
            "cart_overlay_input_pairing": json.loads((out/"CartSpringCOM_provenance.json").read_bytes())["pairing"]["input_pairing"]["status"],
            "playback_input_pairing": sorted({v["status"] for v in json.loads((out/"ThreeCasePlayback_provenance.json").read_bytes())["pairing"]["input_pairing"].values()}),
        }
    assert res["pairing_provenance"]["without_record_accepted_as"] == "caller_supplied_unverified"
    assert {res["pairing_provenance"][k] for k in ("native_pair_verified", "cs2_overlay_input_pairing", "cart_overlay_input_pairing")} == {"verified_recorded_pair"}
    assert res["pairing_provenance"]["playback_input_pairing"] == ["verified_recorded_pair"]
    # 3. Event rows (existing safe refusals kept)
    cs2 = Overlay(inputs/"CS2Native_res.mat", inputs/"CS2Native_visual.xml", inputs/"CompareOne_visual.xml", tv(inputs/"CS2Native_res.mat"))
    src = tv(inputs/"CS2Native_res.mat")
    keep = np.r_[np.diff(src.time) > 0, True]
    class Clock:
        def read(self, k):
            return np.ones(int(keep.sum())) if k == "caseNumber" else src.time[keep]
    res["events"] = {
        "duplicate_time_rows": int(np.sum(np.diff(src.time) == 0)),
        "trail": refused(lambda: cs2.trail("t", cs2.view.vec2("cylBody", ("r[1]", "r[2]")), (.05,), .02, (0, 0, 0)), ValueError, "unambiguous"),
        "on_playback": refused(lambda: on_playback(Clock(), [src], lambda s, j: s.read("f_friction")), ValueError, "duplicate-timestamp"),
    }
    # 4. Provenance
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        code = [*[HERE/f for f in ("examples.py", "overlay.py", "native_shapes.py", "assemble_playback.py")], Path(nqc.__file__)]
        files = [out/"CS2FrictionPower_res.mat", out/"CS2FrictionPower_visual.xml", inputs/"CS2Native_res.mat",
                 inputs/"CS2Native_visual.xml", inputs/"CompareOne_visual.xml", inputs/"CS2.instance.json", *code]
        verify_provenance(out/"CS2FrictionPower_provenance.json", files)
        bad = t/"CS2FrictionPower_res.mat"
        shutil.copy(out/"CS2FrictionPower_res.mat", bad)
        data = bytearray(bad.read_bytes())
        data[-1] ^= 1
        bad.write_bytes(bytes(data))
        res["provenance"] = {"verified_files": len(files),
                             "tampered_output": refused(lambda: verify_provenance(out/"CS2FrictionPower_provenance.json", [bad]), ValueError, "mismatch"),
                             "unrecorded_file": refused(lambda: verify_provenance(out/"CS2FrictionPower_provenance.json", [HERE/"controls.py"]), ValueError, "not recorded"),
                             "empty_list": refused(lambda: verify_provenance(out/"CS2FrictionPower_provenance.json", []), ValueError, "not supplied"),
                             "outputs_only": refused(lambda: verify_provenance(out/"CS2FrictionPower_provenance.json", files[:2]), ValueError, "not supplied")}
        play = [out/"ThreeCasePlayback_res.mat", out/"ThreeCasePlayback_visual.xml",
                *[inputs/f"Compare{n}{x}" for n in ("One", "Two", "Three") for x in ("_res.mat", "_visual.xml")], *code]
        verify_provenance(out/"ThreeCasePlayback_provenance.json", play)
        res["provenance"]["playback_verified_files"] = len(play)
        res["provenance"]["playback_added_channels_described"] = len(json.loads((out/"ThreeCasePlayback_provenance.json").read_bytes())["added_channels"])
    # 5. Force signs
    one = tv(inputs/"CompareOne_res.mat")
    good = hooke_check(one)
    flipped = float(np.max(np.abs(one.vec2("spring.frame_b", ("fx", "fy"))[0]
                                  - (-one.read("spring.c_x")*(one.read("rail.s")-one.read("spring.s_relx0"))))))
    assert good[0] <= 1e-9 and flipped > 1.0
    summary = json.loads((out/"run-summary.json").read_bytes())
    res["force_signs"] = {"hooke_correct_sign_max_dFx_N": good[0], "hooke_flipped_sign_max_dFx_N": flipped,
                          "cs2_rope_record_vs_oracle": [summary["query_link"]["rope_force_0p1_N"], summary["query_link"]["oracle_tension_N"]]}
    # 6. Existing input refusals
    res["refusals"] = {
        "missing_channel": refused(lambda: cs2.view.read("noSuch.x"), KeyError, "Missing"),
        "nonfinite_vector": refused(lambda: cs2.arrow("a", np.zeros((2, cs2.view.n)), np.full((2, cs2.view.n), np.nan), 1, (0, 0, 0)), ValueError, "finite"),
        "negative_scale": refused(lambda: cs2.arrow("b", np.zeros((2, cs2.view.n)), np.ones((2, cs2.view.n)), -1, (0, 0, 0)), ValueError, "positive"),
        "existing_outputs": refused(lambda: cs2.write(out/"CS2FrictionPower", tv), FileExistsError, "exists"),
    }
    # 7. Identity with the original scratch outputs (data and scene semantics; descriptions intentionally changed)
    if original:
        o = Path(original)
        def data_same(a, b):
            ma, na, _ = mat_table(a)
            mb, nb, _ = mat_table(b)
            ia, ib = tv(a), tv(b)
            common = [n for n in na if n in set(nb) and n != "time"]
            same = all(np.array_equal(ia.read(n), ib.read(n)) for n in common)
            return {"common_channels": len(common), "identical": same and np.array_equal(ia.time, ib.time),
                    "only_new": len(set(na) - set(nb)), "only_original": len(set(nb) - set(na))}
        def sem(e):
            return (e.tag, (e.text or "").strip(), [sem(c) for c in e])
        def scene_same(a, b):
            sa = {s.findtext("ident"): sem(s) for s in ET.parse(a).getroot()}
            sb = {s.findtext("ident"): sem(s) for s in ET.parse(b).getroot()}
            common = set(sa) & set(sb)
            return {"common_shapes": len(common), "identical": all(sa[k] == sb[k] for k in common),
                    "only_new": len(set(sa) - set(sb)), "only_original": len(set(sb) - set(sa))}
        res["original_identity"] = {
            "inputs": {n: data_same(inputs/f"{n}_res.mat", o/f"sollab-three-case-lab/{n}_res.mat") for n in ("CompareOne", "CompareTwo", "CompareThree")}
                      | {"CS2Native": data_same(inputs/"CS2Native_res.mat", o/"sollab-native-motion-views/CS2Native_res.mat")},
            "playback": data_same(out/"ThreeCasePlayback_res.mat", o/"sollab-three-case-lab/ThreeCasePlayback_res.mat"),
            "playback_scene": scene_same(out/"ThreeCasePlayback_visual.xml", o/"sollab-three-case-lab/ThreeCasePlayback_visual.xml"),
            "cart": data_same(out/"CartSpringCOM_res.mat", o/"sollab-overlay-consolidation/CartSpringCOM_res.mat"),
            "cart_scene": scene_same(out/"CartSpringCOM_visual.xml", o/"sollab-overlay-consolidation/CartSpringCOM_visual.xml"),
            "cs2": data_same(out/"CS2FrictionPower_res.mat", o/"sollab-overlay-consolidation/CS2FrictionPower_res.mat"),
            "cs2_scene": scene_same(out/"CS2FrictionPower_visual.xml", o/"sollab-overlay-consolidation/CS2FrictionPower_visual.xml"),
        }
    (out/"controls.json").write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    return res


if __name__ == "__main__":
    r = main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(sys.argv[3]),
             Path(sys.argv[4]) if len(sys.argv) > 4 else None)
    print(json.dumps(r, indent=2))
