"""Two explicit physical selections plus one query-core link, all through the same renderer and MAT writer.

Corrected copy of historical/consolidation/examples.py: explicit inputs, a pinned query core, labelled
derived channels and provenance sidecars. Physical selections are unchanged.

Usage:
  python simulate_inputs.py <inputs> <query_core_dir>
  python examples.py <inputs> <out> <query_core_dir>
where <query_core_dir> is experiments/native-query-core of lab/native-query-core at 04916b4 or later
with the pinned core.
"""
import hashlib
import json
import sys
from pathlib import Path
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from overlay import Overlay, body_com, on_playback  # noqa: E402

# lab/native-query-core @ 04916b4, experiments/native-query-core/native_query_core.py (LF-normalised).
QUERY_CORE_SHA256 = "838e8c5a2f8359f1be8128a9140aa8f8fd6cfbfb089c5002fdc7f4e1b9f9b241"
CODE = [HERE / name for name in ("examples.py", "overlay.py", "native_shapes.py", "assemble_playback.py")]


def load_query_core(directory):
    """Import the pinned native_query_core from an explicit directory; refuse any other version."""
    path = Path(directory).resolve() / "native_query_core.py"
    digest = hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    if digest != QUERY_CORE_SHA256:
        raise RuntimeError(f"native_query_core.py at {path.parent.name} is not the pinned version ({digest})")
    loaded = sys.modules.get("native_query_core")
    if loaded is None:
        sys.path.insert(0, str(path.parent))
        import native_query_core as loaded
    if Path(loaded.__file__).resolve() != path:
        raise RuntimeError(f"A different native_query_core is already imported: {loaded.__file__}")
    return loaded


def hooke_check(source):
    """Constitutive cross-check: native spring cut against c_x*(s_relx0 - x) from parameters and rail position."""
    force = -source.vec2("spring.frame_b", ("fx", "fy"))
    hooke = -source.read("spring.c_x") * (source.read("rail.s") - source.read("spring.s_relx0"))
    assert np.all(source.read("support.frame.x") == 0) and np.all(source.read("support.frame.y") == 0)
    return float(np.max(np.abs(force[0] - hooke))), float(np.max(np.abs(force[1])))


def cart(view, cases):
    start = perf_counter()
    # Selection: exterior spring port on cart; world COM of cart plus present bobs.
    com = on_playback(view.view,cases,lambda v,j: body_com(v,("cart","bob") if j==1 else ("cart","bob","bob2")))
    point = on_playback(view.view,cases,lambda v,j: v.vec2("cart.frame_a"))
    force = on_playback(view.view,cases,lambda v,j: -v.vec2("spring.frame_b",("fx","fy")))
    speed = on_playback(view.view,cases,lambda v,j: v.read("cart.v[1]"))
    view.arrow("cartSpringForce",point,force,.075,(22,105,215))
    view.dot("movingCOM",com,.065,(148,37,175))
    view.trail("comHistory",com,(.1,.2,.3),.027,(181,118,194),case=view.view.read("caseNumber"))
    view.plot("plot.springPowerOnCart_W",force[0]*speed,
              "Spring force on the cart (x) times cart velocity; signed exchange, not the subsystem energy change","W")
    for t in (10.,20.):
        i = np.searchsorted(view.view.time,t)
        assert not any(view.data[f"comHistory.{j}.length[1]"][i] for j in (1,2,3))
    hooke = [hooke_check(c) for c in cases]
    for dx, fy in hooke:
        assert dx <= 1e-9 and fy == 0
    elapsed = perf_counter()-start
    print(f"Cart selection, glyphs and cut checks: {elapsed:.3f} s; Hooke cross-check max |dFx| {max(d for d, _ in hooke):.2e} N")
    return {"selection_s": elapsed, "hooke_max_dFx_N": max(d for d, _ in hooke)}


def cylinder(view):
    start = perf_counter()
    v = view.view
    r = v.read
    # Selection: bottom contact on cylinder; source-signed native friction.
    center = v.vec2("cylBody",("r[1]","r[2]"))
    contact = center-np.vstack((np.zeros(v.n),r("R")))
    assert np.max(np.abs(contact[1]-r("t_p")))<1e-12
    valid = (abs(r("s"))<r("L_p")/2-1e-9)&(r("N")>0)&(r("refusedEdge")==0)
    friction = np.vstack((r("f_friction"),np.zeros(v.n)))
    power = -r("f_friction")*r("u")
    np.testing.assert_allclose(power,r("contact.lossPower"),atol=1e-12)
    view.arrow("contactFriction",contact,friction,.024,(220,55,42),z=.24,valid=valid)
    view.dot("plankCylinderCOM",body_com(v,("cylBody","plankBody")),.065,(148,37,175),z=.23)
    view.plot("plot.frictionDissipation_W",power,"Friction dissipation -f_friction*u at the cylinder-plank contact","W")
    view.plot("plot.contactArrowValid",valid.astype(float),"Friction-arrow validity mask (on plank, N > 0, no edge refusal)","1")
    i = np.searchsorted(v.time,.1)
    # Independent check (parameters only): kinetic friction on the cylinder in the initial slip phase.
    slip = -r("mu_k")[0]*r("m_c")[0]*r("g")[0]
    assert abs(r("f_friction")[i]-slip) <= 1e-9*abs(slip)
    elapsed = perf_counter()-start
    print(f"CS2 selection and native power check: {elapsed:.3f} s; P(0.1 s)={power[i]:.6f} W; f(0.1 s)={r('f_friction')[i]:.6f} N vs -mu_k*m_c*g={slip:.6f} N")
    events = []
    for i in np.flatnonzero(np.diff(v.time)==0):
        if r("frictionMode")[i]!=r("frictionMode")[i+1]:
            events.append({"t": float(v.time[i]), "friction_sides": friction[0,i:i+2].tolist(), "dissipation_sides": power[i:i+2].tolist()})
            print(f"CS2 event {v.time[i]:.12f}: friction sides {friction[0,i:i+2]}, dissipation sides {power[i:i+2]}")
    return {"selection_s": elapsed, "P_0p1_W": float(power[np.searchsorted(v.time,.1)]), "events": events}


def query_link(view, nqc, instance):
    """Draw native port-cut records from the query core directly; never split aggregate cuts into sources."""
    start = perf_counter()
    topo = nqc.extract_connection_sets(instance)
    cut = nqc.subsystem_cut(topo, view.view, {"cylBody", "cylSpin"})
    status = cut["completeness"]["status"]
    drawn = []
    for rec in cut["unsummed_planar_records"]:
        label = rec["port"] or f"gravity.{rec['owner']}"
        view.arrow("qc." + label.replace(".", "_"), rec["point"], rec["force"], .024, (30, 140, 90), z=.26)
        drawn.append({"label": label, "kind": rec["kind"], "node_ownership": rec["node_ownership"]})
    if status == "complete_same_solve_closed":  # a resultant is drawn only for complete accounting
        com = view.view.vec2("cylBody", ("r[1]", "r[2]"))
        view.arrow("qc.resultant", com, cut["planar_resultant_force"], .024, (0, 0, 0), z=.27)
    # Independent check (parameters only): rope tension on the cylinder in the slip phase.
    r = view.view.read
    i = np.searchsorted(view.view.time, .1)
    m_h, m_c, g, mu_k = (r(k)[0] for k in ("m_h", "m_c", "g", "mu_k"))
    a_c = (m_h*g - mu_k*m_c*g)/(m_c + m_h)
    t_oracle = m_h*(g - a_c)
    rope = next(rec for rec in cut["unsummed_planar_records"] if rec["port"] == "rope.frame_start")
    assert abs(rope["force"][0, i] - t_oracle) <= 1e-9*t_oracle and abs(rope["force"][1, i]) <= 1e-12
    elapsed = perf_counter()-start
    print(f"Query-core link: {len(drawn)} records drawn, status {status}; rope force (0.1 s) "
          f"{rope['force'][:, i]} N vs oracle tension {t_oracle:.6f} N; {elapsed:.3f} s")
    return {"status": status, "records": drawn, "rope_force_0p1_N": rope["force"][:, i].tolist(),
            "oracle_tension_N": t_oracle, "selection_s": elapsed}


def main(inputs, out, query_core):
    from assemble_playback import assemble
    nqc = load_query_core(query_core)
    tv = nqc.TrajectoryView
    out.mkdir(parents=True, exist_ok=True)
    code = [*CODE, Path(nqc.__file__).resolve()]
    template = inputs/"CompareOne_visual.xml"  # native PlanarWorld gravity-arrow shapes
    summary = {"query_core_sha256": QUERY_CORE_SHA256}
    record = inputs/"inputs-provenance.json"  # written by simulate_inputs.py at export
    play, play_scene = assemble(inputs, out, tv, code, record)
    start = perf_counter()
    # The assembler wrote this pair together; its sidecar is the pair record.
    view = Overlay(play, play_scene, template, tv(play), pairing=(out/"ThreeCasePlayback_provenance.json", None))
    cases = [tv(inputs/f"Compare{n}_res.mat") for n in ("One","Two","Three")]
    summary["cart"] = cart(view, cases)
    view.write(out/"CartSpringCOM", tv, code=code,
               extra_inputs={f"Compare{n}_result": inputs/f"Compare{n}_res.mat" for n in ("One","Two","Three")})
    summary["cart"]["total_s"] = perf_counter()-start
    start = perf_counter()
    view = Overlay(inputs/"CS2Native_res.mat", inputs/"CS2Native_visual.xml", template, tv(inputs/"CS2Native_res.mat"),
                   pairing=(record, "CS2Native"))
    summary["cs2"] = cylinder(view)
    summary["query_link"] = query_link(view, nqc, inputs/"CS2.instance.json")
    view.write(out/"CS2FrictionPower", tv, code=code, extra_inputs={"instance": inputs/"CS2.instance.json"})
    summary["cs2"]["total_s"] = perf_counter()-start
    (out/"run-summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(sys.argv[3]))
