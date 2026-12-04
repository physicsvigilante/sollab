"""Class-aware graph substitution plus the existing native symbolic extractor."""
import json
from xml.etree import ElementTree as ET

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.io import loadmat

from followup_native import COMPONENT_SOURCES, output_directory, require_sources
from attribute import graph, node_at, owner, Refusal

from native_symbolic import extract, SymbolicRefusal

TR="Modelica.Mechanics.Translational.Components."
MASS,FIXED,SPRING,DAMPER=[TR+n for n in ("Mass","Fixed","Spring","Damper")]
CASE=("Original","Modified","DamperMoved")


def oracle(name,t):
    # Independent textbook force balances for the three written fixtures.
    def rates(_,z):
        if name=="Original":
            x,v=z
            return [v,(-12*(x-.2)-1.7*v)/2]
        x,y,v,w=z
        coupling=7*(y-x-.6)
        f1=-12*x+coupling-(1.7*v if name=="Modified" else 0)
        f2=-coupling-(1.7*w if name=="DamperMoved" else 0)
        return [v,w,f1/2,f2/3]
    start=[.4,0] if name=="Original" else [.4,1.1,0,0]
    return solve_ivp(rates,[0,1],start,dense_output=True,rtol=2e-13,atol=2e-14).sol(t)


def export_summary(name):
    rows={}
    math="{http://www.w3.org/1998/Math/MathML}"
    for stage in ("flat","backEnd","stateSpace"):
        root=ET.parse(OUT/f"{name}-{stage}.xml")
        rows[stage]={"math_nodes":len(list(root.iter(math+"math")))}
        for element in root.iter():
            if element.tag not in ("equation","bindExpression"):
                continue
            raw=(element.text or element.get("string","")).strip()
            lhs=raw.split("=")[0].strip()
            rhs=element.find(".//"+math+"math")
            if lhs.endswith(".f") and rhs is not None and any(k in raw for k in ("s_rel0","v_rel")):
                rows[stage].setdefault("law_rows",[]).append(dict(
                    text=raw,mathml=ET.tostring(rhs,encoding="unicode"),
                    identifiers=[(e.text or "").strip() for e in rhs.iter(math+"ci")]))
    return rows


def run(name):
    instance=json.loads((OUT/f"{name}.instance.json").read_bytes())
    kinds,edges=graph(instance)
    masses=[b for b,k in kinds.items() if k==MASS]
    mat=loadmat(OUT/f"{name}_res.mat",chars_as_strings=False)
    names={"".join(c).strip(" \0"):i for i,c in enumerate(mat["name"].T)}
    t=mat["data_2"][0]
    assert t[-1]==1
    def read(k):
        if k not in names:
            raise Refusal("No native MAT channel: "+k)
        d,i=mat["dataInfo"][:2,names[k]]
        a=np.sign(i)*mat[f"data_{d}"][abs(i)-1]
        return np.full(t.shape,a[0]) if d==1 else a
    def sym(k): return sp.Symbol(k,real=True)
    def num(expr): return sp.lambdify(sorted(expr.free_symbols,key=str),expr)(
        *(read(str(k)) for k in sorted(expr.free_symbols,key=str)))
    def error(a,b):
        value=float(np.max(abs(a-b)))
        assert value<2e-7,value
        return value
    def attachment(source_port):
        peers=node_at(source_port,edges)
        anchors=[p for p in peers if kinds[owner(p)] in (MASS,FIXED)]
        if len(anchors)!=1 or any(kinds[owner(p)] not in (MASS,FIXED,SPRING,DAMPER) for p in peers):
            raise Refusal(f"No unique physical attachment for {source_port}: {peers}")
        p=anchors[0]
        body=owner(p)
        if kinds[body]==FIXED:
            return p,sym(body+".s0"),sp.S.Zero
        sign={"flange_a":-1,"flange_b":1}[p.split(".")[1]]
        return p,sym(body+".s")+sign*sym(body+".L")/2,sym(body+".v")

    sums={b:sp.S.Zero for b in masses}
    records=[]
    for source,cls in kinds.items():
        if cls not in (SPRING,DAMPER):
            continue
        ports=[source+".flange_"+p for p in "ab"]
        (a,x,v),(b,y,w)=map(attachment,ports)
        raw="f = c*(s_rel - s_rel0);" if cls==SPRING else "f = d*v_rel;"
        expr=(sym(source+".c")*(y-x-sym(source+".s_rel0")) if cls==SPRING else sym(source+".d")*(w-v))
        law_error=error(num(expr),read(source+".f"))
        for port,receiver,point,F in zip(ports,(a,b),(x,y),(expr,-expr)):
            e=error(num(F),-read(port+".f"))
            point_error=error(num(point),read(port+".s"))
            if owner(receiver) in sums:
                sums[owner(receiver)]+=F
            i=int(np.argmin(abs(t-.5)))
            records.append(dict(source=source,source_port=port,receiver=receiver,
                source_law=raw,coordinate=str(point),force=str(F),sample_force=float(num(F)[i]),
                sample_position=float(num(point)[i]),sign="positive world +x force on receiver",
                force_error=e,point_error=point_error,law_error=law_error))
    balances={b:dict(force=str(F),error=error(num(F),read(b+".m")*read(b+".a"))) for b,F in sums.items()}
    actual=np.array([read(b+"."+c) for c in ("s","v") for b in masses])
    reference=oracle(name,t)
    trajectory_error=error(actual,reference)
    info=OUT/f"{name}_info.json"
    init=OUT/f"{name}_init.xml"
    init_entries={x.get("name"):x for x in ET.parse(init).iter("ScalarVariable")}
    desired=("m","L","k","rest","d") if name=="Original" else ("m1","m2","L1","L2","k","kc","rest","restc","d","baseX")
    backend={"requested_parameters":desired,"changeable":{k:init_entries[k].get("isValueChangeable") for k in desired}}
    try:
        system=extract(info,init,symbolic=desired)
        backend.update(states=list(map(str,system.states)),parameters=list(map(str,system.parameters)),
                       nonzero=list(map(str,system.nonzero)))
        backend["force_relations"]={n:str(system.relation(n+".f")) for n,c in kinds.items() if c in (SPRING,DAMPER)}
        backend["acceleration_relations"]={b:str(system.relation(b+".a")) for b in sums}
        backend["force_errors"]={n:error(num(system.relation(n+".f")),read(n+".f"))
                                 for n,c in kinds.items() if c in (SPRING,DAMPER)}
        backend["acceleration_errors"]={b:error(num(system.relation(b+".a")),read(b+".a")) for b in sums}
        for k in ("spring.s_rel0","anchor.s_rel0","link.s_rel0"):
            if k in init_entries:
                try:
                    backend.setdefault("local_rest_bindings",{})[k]=str(system.relation(k))
                except SymbolicRefusal as err:
                    backend.setdefault("local_rest_bindings",{})[k]=str(err)
    except SymbolicRefusal as e:
        backend["refusal"]=str(e)
    return dict(records=records,balances=balances,independent_trajectory_error=trajectory_error,
                mathml=export_summary(name),backend=backend)


if __name__=="__main__":
    OUT = output_directory()
    require_sources(OUT, COMPONENT_SOURCES)
    report={n:run(n) for n in CASE}
    for n,r in report.items():
        print(n,"oracle error",r["independent_trajectory_error"],"backend",r["backend"])
        print("MathML",[(k,v["math_nodes"],len(v.get("law_rows",[]))) for k,v in r["mathml"].items()])
    for name, key in (("MovingWedgeGF", "guide_boundary"), ("RopeRest", "rope_boundary")):
        try:
            extract(OUT / f"{name}_info.json", OUT / f"{name}_init.xml")
        except SymbolicRefusal as error:
            if "Event indicators" not in str(error):
                raise
            report[key] = {"native_symbolic_refusal": str(error)}
        else:
            raise AssertionError(f"Expected the event boundary for {name}")
    (OUT/"component-results.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
