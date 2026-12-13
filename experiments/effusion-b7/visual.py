from native import run, out, metrics, np, json, repo, build_dir
import os, struct, sys

os.environ["SOLLAB_REPO"] = str(repo)
sys.path.insert(0, str(repo.parent / "live-pilot"))
from scene_packer import pack_scene_binary

for name, tag, params in [
    ("Pair", "balance", {}),
    ("Pair", "opposed", dict(ratio=0.375)),
    ("Mixture", "exchange", {}),
    ("Mixture", "sieve", dict(theta=900)),
    ("Mixture", "limit", dict(theta=900, fraction=0.99)),
    ("Mixture", "reverseLimit", dict(theta=900, fraction=0.01)),
]:
    t, y, m = run(name, tag, 30 if name == "Pair" else 60, 0.02, **params)
    payload, h, _ = pack_scene_binary(
        out / (tag + ".mat"), build_dir / (name + "_visual.xml"), model_meta={}
    )
    offset = (struct.unpack_from("<I", payload)[0] + 11) // 8 * 8
    assert np.array_equal(t, np.frombuffer(payload, "<f8", len(t), offset))
    count = len(h["shapes"])
    s = (
        np.frombuffer(payload, "<f4", len(t) * count * 19, offset + 8 * len(t))
        .reshape(-1, count, 19)
        .astype(float)
    )
    shapes = {item["id"]: s[:, i] for i, item in enumerate(h["shapes"])}
    print(tag, list(shapes))
    assert np.isfinite(s).all() and count == (6 if name == "Pair" else 9)
    if name == "Mixture":
        marker = shapes["marker.boxShape"]
        m["positionError"] = max(
            abs(marker[:, 9] + marker[:, 12] / 2 - np.clip(y("deltaT") / 50, -1, 1))
        )
        assert m["positionError"] < 1e-7
        assert np.max(abs(y("offScale") - np.maximum(0, abs(y("deltaT")) - 50))) < 1e-10
        m["maxExcess"] = max(y("offScale"))
        if tag in ("limit", "reverseLimit"):
            assert m["maxExcess"] > 0
        else:
            assert m["maxExcess"] == 0 and min(y("deltaT")) < 0 < max(y("deltaT"))
    for i in (1, 2):
        for k, ch, f in (
            [("number", "j[%d]", 100000), ("power", "e[%d]", 1 / 0.15)]
            if name == "Pair"
            else [("helium", "n[%d,1]", 1e5), ("argon", "n[%d,2]", 1e5)]
        ):
            q = shapes[f"{k}[{i}].tile"]
            assert max(abs(q[:, 12] - f * y(ch % i))) < 1e-7
            if name == "Pair":
                assert max(abs(q[:, 9] + (i - 1) * q[:, 12])) < 1e-7
    (out / (tag + ".bin")).write_bytes(payload)
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2))
