"""Bounded symbolic substitution of known PlanarRope rows, plus independent checks."""
import json
from xml.etree import ElementTree as ET

import numpy as np
import sympy as s
from scipy.io import loadmat

import rope_attribute as rope
from followup_native import ROPE_SOURCES, output_directory, require_sources
from attribute import graph, node_at, owner

CASES={"RedirectedPulleySpring":5,"TwoPulleyOblique":2,
       "TwoPulleyShifted":2,"ThreeMovablePulley":.25}


def run(name,stop):
    model=json.loads((OUT/f"{name}.instance.json").read_bytes())
    kinds, edges = graph(model)
    r = rope.ideal_rope(kinds)
    mat=loadmat(OUT/f"{name}_res.mat",chars_as_strings=False)
    idx={"".join(col).strip(" \0"):i for i,col in enumerate(mat["name"].T)}
    time=mat["data_2"][0]
    assert time[-1]==stop
    def read(key):
        d,i=mat["dataInfo"][:2,idx[key]]
        a=np.sign(i)*mat[f"data_{d}"][abs(i)-1]
        return np.full(time.shape,a[0]) if d==1 else a
    def scalar(key):
        x=read(key)
        if np.ptp(x)>1e-10:
            raise ValueError(f"Nonconstant geometry: {key}")
        return s.Rational(str(round(float(x[0]),13)))
    def xy(port):
        return s.Matrix([scalar(port+".x"),scalar(port+".y")])
    def trajectory(port):
        return np.array([read(port+".x"),read(port+".y")]).T

    n=int(scalar(r+".nPulleys"))
    ports=[r+".frame_start",*(f"{r}.frame_pulley[{i}]" for i in range(1,n+1)),r+".frame_end"]
    p,q,axes,rails,receivers=[],{}, {}, {}, {}
    for port in ports:
        receiver,peers=rope.receiving_node(port,edges,kinds)
        receivers[port]=receiver
        body=owner(receiver)
        if kinds[body]==rope.FIXED:
            p.append(xy(receiver))
            continue
        rail_port,=[a for a in peers if kinds[owner(a)]==rope.RAIL and a.endswith(".frame_b")]
        rail=owner(rail_port)
        ground,=[a for a in node_at(rail+".frame_a",edges) if kinds[owner(a)]==rope.FIXED]
        direction=s.Matrix([scalar(f"{rail}.e0[{i}]") for i in (1,2)])
        assert direction.dot(direction)==1
        q.setdefault(body,s.Symbol(rail+"_s",real=True))
        axes[body]=direction
        rails[body]=rail
        p.append(xy(ground)+direction*q[body])
    q=dict(sorted(q.items(),key=lambda item:rails[item[0]]))
    coords=list(q.values())
    Q,V,A=[np.array([read(rails[b]+"."+key) for b in q]).T for key in ("s","v","a")]
    def eval_rows(expr,qs=Q):
        f=s.lambdify(coords,expr,modules="numpy",cse=True)
        return np.array([f(*row) for row in qs],dtype=float)
    for port,position in zip(ports,p):
        np.testing.assert_allclose(eval_rows(list(position)),trajectory(port),atol=1e-10,rtol=0)

    radii=[s.Integer(0),*(scalar(f"{r}.R[{i}]") for i in range(1,n+1)),s.Integer(0)]
    sense=[0,*(int(scalar(f"{r}.s[{i}]")) for i in range(1,n+1)),0]
    offset=[sense[i+1]*radii[i+1]-sense[i]*radii[i] for i in range(n+1)]
    legs,u,branch=[],[],{}
    dp=[p[i+1]-p[i] for i in range(n+1)]
    for D,b in zip(dp,offset):
        d2=s.factor(D.dot(D))
        leg=s.sqrt(s.factor(d2-b*b))
        # Only strip abs on an affine factor with a single strict sign on the tested branch.
        for x in leg.atoms(s.Abs):
            v=eval_rows(x.args[0])
            if s.Poly(x.args[0],*coords).total_degree()==1 and (min(v)>1e-4 or max(v)<-1e-4):
                sign=1 if min(v)>0 else -1
                branch[str(x.args[0])]="> 0" if sign>0 else "< 0"
                leg=leg.subs(x,sign*x.args[0])
            else:
                raise ValueError("Undeclared absolute-value branch")
        legs.append(leg)
        u.append(s.Matrix([s.cancel((leg*D[0]+b*D[1])/d2),
                           s.cancel((leg*D[1]-b*D[0])/d2)]))
    wraps=[s.pi+s.atan2(-sense[i+1]*rope.cross(u[i],u[i+1]),-u[i].dot(u[i+1])) for i in range(n)]
    length=sum(legs)+sum(R*w for R,w in zip(radii[1:-1],wraps))
    J=s.zeros(1,len(coords))
    for U,D in zip(u,dp):
        J+=U.T*D.jacobian(coords)
    H=J.T.jacobian(coords)
    j=eval_rows(J)[:,0,:]
    h=eval_rows(H)
    ell=eval_rows(length)
    np.testing.assert_allclose(ell,read(r+".L0"),atol=1e-7,rtol=0)
    for i in range(n):
        np.testing.assert_allclose(eval_rows(wraps[i]),read(f"{r}.wrap[{i+1}]"),atol=1e-7,rtol=0)
    # Local derivative of the explicit branch length must agree with the compact rate row.
    selected=np.linspace(0,len(Q)-1,5,dtype=int)
    grad=eval_rows(s.Matrix([length]).jacobian(coords),Q[selected])[:,0,:]
    np.testing.assert_allclose(grad,j[selected],atol=1e-8,rtol=0)
    bias=np.einsum("ti,tij,tj->t",V,h,V)
    vel=np.einsum("ti,ti->t",j,V)
    acc=np.einsum("ti,ti->t",j,A)+bias
    np.testing.assert_allclose(vel,read(r+".L_rate"),atol=1e-7,rtol=0)
    assert max(abs(vel))<1e-7 and max(abs(acc))<1e-6
    checks={}
    for body,e in axes.items():
        force=np.zeros(len(time))
        for port,receiver in receivers.items():
            if owner(receiver)==body:
                force-=sum(float(x)*read(port+"."+c) for x,c in zip(e,("fx","fy")))
        expected=-read(r+".T")*j[:,list(q).index(body)]
        checks[body]=float(max(abs(force-expected)))
    assert max(checks.values())<1e-7

    # Independent polar construction (centre bearing minus the tangent angle).
    pos=s.lambdify(coords,[list(x) for x in p],"numpy",cse=True)
    def oracle(z):
        delta=np.diff(np.array(pos(*z),float),axis=0)
        distance=np.linalg.norm(delta,axis=1)
        b=np.array(offset,float)
        angle=np.arctan2(delta[:,1],delta[:,0])-np.arcsin(b/distance)
        arcs=np.mod(np.array(sense[1:-1])*np.diff(angle),2*np.pi)
        return np.sqrt((distance-b)*(distance+b)).sum()+np.dot(arcs,np.array(radii[1:-1],float))
    eps=1e-3
    identity=np.eye(len(coords))*eps
    independent=[]
    for k in selected:
        z=Q[k]
        center=oracle(z)
        jo=np.array([(oracle(z+e)-oracle(z-e))/(2*eps) for e in identity])
        ho=np.array([[(oracle(z+e+f)-oracle(z+e-f)-oracle(z-e+f)+oracle(z-e-f))/(4*eps**2)
                      for f in identity] for e in identity])
        np.testing.assert_allclose(center,ell[k],atol=1e-7,rtol=0)
        np.testing.assert_allclose(jo,j[k],atol=2e-6,rtol=0)
        np.testing.assert_allclose(ho,h[k],atol=1e-5,rtol=0)
        sample=dict(t=float(time[k]),J=j[k].tolist(),bias=float(bias[k]),oracle_J=jo.tolist(),
                    oracle_bias=float(V[k]@ho@V[k]))
        if name!="RedirectedPulleySpring":
            masses=np.array([read(body+".m")[0] for body in q])
            g=np.array([read(f"planarWorld.g[{i}]")[0] for i in (1,2)])
            gq=np.array([np.array(list(e),float)@g for e in (axes[body] for body in q)])
            T=(jo@gq+V[k]@ho@V[k])/np.sum(jo*jo/masses)
            aq=gq-jo*T/masses
            np.testing.assert_allclose(aq,A[k],atol=1e-4,rtol=0)
            np.testing.assert_allclose(T,read(r+".T")[k],atol=1e-4,rtol=0)
            sample.update(oracle_T=float(T),native_T=float(read(r+".T")[k]),oracle_accel=aq.tolist(),native_accel=A[k].tolist())
        independent.append(sample)
    if name=="RedirectedPulleySpring":
        assert list(J)==[1,-2] and length==coords[0]-2*coords[1]+30+2*s.pi, (J,length)
        cos=np.cos(np.sqrt(20/11)*time)
        refs=np.array([1+.5*cos,6.5+.25*cos,20+(20/11)*cos]).T
        err=float(np.max(abs(np.column_stack((Q,read(r+".T")))-refs)))
        assert err<5e-7
    else:
        err=None
    # Reuse the prior source-attribution clearance checks, with their actual port metadata.
    domain,_=rope.audit(name,stop,OUT)
    xml=ET.parse(OUT/f"{name}_mathml.xml")
    return dict(ports=receivers,coordinates=[str(qi) for qi in coords],node_positions=[str(x.T) for x in p],
                abs_branch=branch,length_expression=str(length),native_length=float(read(r+".L0")[0]),
                span_tangents=[str(U.T) for U in u],span_force_rule="+T*u at Ta, -T*u at Tb",
                jacobian=str(J),acceleration_bias="qdot.T * d(J.T)/dq * qdot",
                max_abs_bias=float(max(abs(bias))),length_residual=float(max(abs(ell-read(r+".L0")))),
                velocity_residual=float(max(abs(vel))),acceleration_residual=float(max(abs(acc))),
                projected_force_residual=checks,independent_samples=independent,vertical_oracle_error=err,
                mathml_elements=sum(x.tag.split("}")[-1]=="math" for x in xml.iter()),
                validity=domain["minimum_margins"],exemptions=domain["declared_span_pulley_exemptions"])


if __name__=="__main__":
    OUT = output_directory()
    require_sources(OUT, ROPE_SOURCES)
    report={}
    for name,stop in CASES.items():
        report[name]=r=run(name,stop)
        print(name,"bias",r["max_abs_bias"],"constraint residuals",
              [r[k] for k in ("length_residual","velocity_residual","acceleration_residual")],
              "MathML",r["mathml_elements"],"oracle",r["vertical_oracle_error"],flush=True)
        print("initial J",r["independent_samples"][0]["J"],"validity",r["validity"],flush=True)
    (OUT/"symbolic-results.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
