"""Case-specific independent checks; not a new general-purpose verifier."""
import csv
import json
import re
import shutil
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

out = Path("results")
csv_path = Path("step_res.csv")
with csv_path.open(newline="") as f:
    rows = list(csv.DictReader(f))
def col(name):
    return np.array([float(r[name]) for r in rows])

t = col("time")
x, v, i = (col(name) for name in ("x", "velocity", "current"))
assert len(t) >= 801 and np.all(np.diff(t) >= 0)
assert abs(t[0]) < 1e-12 and abs(t[-1]-8) < 1e-10
assert np.isfinite([t,x,v,i]).all()
assert max(abs(x[0]),abs(v[0]),abs(i[0])) < 1e-9

# Independent Newton + Kirchhoff equations, in order x, velocity, current.
A = np.array([[0.,1.,0.],[-20.,-1.2,3.],[0.,-6.,-4.]])
B = np.array([[0.],[0.],[2.]])
C = np.array([[1.,0.,0.]])
D = np.zeros((1,1))
ref = solve_ivp(lambda time,z: A@z+B[:,0]*4, (0,8), np.zeros(3),
                method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
assert ref.success
err = np.max(np.abs(np.array([x,v,i])-ref.sol(t)),axis=1)
assert np.all(err < 2e-6), err

# Independently reconstruct stored energy from trajectory, rather than trusting its label.
E = .5*v*v + 10*x*x + .25*i*i
energy_report_error = np.max(np.abs(col("stored")-E))
energy_residual = np.max(np.abs(col("supplied")-col("dissipated")-E))
assert energy_report_error < 1e-8, energy_report_error
assert energy_residual < 1e-5, energy_residual

# Native linearize output is a Modelica model. Parse only this case's literal matrices.
# Compare transfer functions, not raw state ordering (compiler may select other coordinates).
candidates = [p for p in Path(".").glob("linear*.mo")
              if "parameter Real A" in p.read_text()]
assert len(candidates) == 1, [str(p) for p in candidates]
native = candidates[0]
s = native.read_text()
print("NATIVE LINEARIZATION:\n"+s)
def matrix(name, shape):
    match = re.search(r"parameter\s+Real\s+"+name+r"\s*\[[^\]]+\]\s*=\s*(\[[^\]]*\]|zeros\([^)]*\))",s)
    assert match, "Missing native matrix "+name
    expr = match.group(1)
    if expr.startswith("zeros"):
        result = np.zeros(shape)
    else:
        result = np.array([[float(x.strip()) for x in row.split(",")]
                           for row in expr[1:-1].split(";")])
    assert result.shape == shape, (name,result.shape,shape)
    assert np.isfinite(result).all()
    return result
def vector(name,n):
    match = re.search(r"parameter\s+Real\s+"+name+r"\s*\[[^\]]+\]\s*=\s*(\{[^}]*\}|zeros\([^)]*\))",s)
    assert match, "Missing native vector "+name
    expr=match.group(1)
    vals=np.zeros(n) if expr.startswith("zeros") else np.array([float(x) for x in expr[1:-1].split(",")])
    assert vals.shape == (n,) and np.isfinite(vals).all()
    return vals
An,Bn,Cn,Dn = [matrix(name,shape) for name,shape in (("A",(3,3)),("B",(3,1)),("C",(1,3)),("D",(1,1)))]
assert np.max(np.abs(vector("x0",3))) < 1e-8
assert np.max(np.abs(vector("u0",1))) < 1e-8
poles = np.linalg.eigvals(An)
expected_poles = np.linalg.eigvals(A)
pole_err = max(min(abs(p-q) for q in expected_poles) for p in poles)
assert pole_err < 1e-5 and np.max(poles.real)<0, poles
def H(a,b,c,d,omega):
    return (c@np.linalg.solve(1j*omega*np.eye(3)-a,b)+d)[0,0]
omegas=[0.,.3,1.,3.,5.,10.,30.]
fr=[]
for omega in omegas:
    h=H(An,Bn,Cn,Dn,omega)
    refh=H(A,B,C,D,omega)
    fr.append({"omega_rad_s":omega,"magnitude_m_per_V":float(abs(h)),
               "phase_deg":float(np.angle(h,deg=True)),
               "relative_error":float(abs(h-refh)/abs(refh))})
freq_err=max(row["relative_error"] for row in fr)
assert freq_err < 2e-5, freq_err

shutil.copyfile(csv_path,out/"trajectory.csv")
shutil.copyfile(native,out/"linearized.mo")
result={"status":"PASS","samples":len(t),
    "max_abs_errors_x_m_v_m_per_s_i_A":err.tolist(),
    "max_energy_residual_J":float(energy_residual),
    "max_stored_energy_error_J":float(energy_report_error),
    "steady_position_m":0.3,"steady_current_A":2.0,
    "final_position_m":float(x[-1]),"final_current_A":float(i[-1]),
    "sampled_peak_position_m":float(x.max()),
    "sampled_peak_time_s":float(t[x.argmax()]),
    "native_poles_per_s":[[float(p.real),float(p.imag)] for p in poles],
    "max_pole_error_per_s":float(pole_err),
    "max_frequency_response_relative_error":freq_err,
    "native_A":An.tolist(),"native_B":Bn.tolist(),"native_C":Cn.tolist(),"native_D":Dn.tolist(),
    "frequency_response":fr}
(out/"result.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result,indent=2))
