"""Independent oracle: closed forms for the default phase plan and a SciPy ODE for general stream settings."""
import math, numpy as np
from scipy.integrate import solve_ivp
def phases(M0=3.0, mu=0.6, F=5.0, t0=1.5):
    v1 = F*t0/(M0+mu*t0); m1 = M0+mu*t0
    def v(t):
        if t <= t0: return F*t/(M0+mu*t)
        if t <= 2*t0: return F/mu-(F/mu-v1)*math.exp(-mu*(t-t0)/m1)
        return v(2*t0)
    return v, m1
def ode(M0=3.0, mu=0.6, qLeak=0.6, F=5.0, tFillEnd=3.0, tLeakStart=1.5, tLeakEnd=3.0, tForceEnd=3.0, tHold=1e9, v0=0.0, vIn=0.0, vOutRel=0.0, T=6.0):
    brk = sorted({0.0, tFillEnd, tLeakStart, tLeakEnd, tForceEnd, T} & set(x for x in [0.0, tFillEnd, tLeakStart, tLeakEnd, tForceEnd, T]))
    brk = sorted(set(b for b in brk if 0 <= b <= T))
    y = [v0, M0, 0.0]; ts = [0.0]; ys = [list(y)]
    for a, b in zip(brk[:-1], brk[1:]):
        tm = 0.5*(a+b); qin = mu if tm < tFillEnd else 0.0; qout = qLeak if tLeakStart <= tm < tLeakEnd else 0.0
        hold = tm >= tHold; Fon = F if tm < tForceEnd else 0.0
        def f(t, y):
            v, m, W = y
            Fc = qin*(v-vIn)+qout*vOutRel if hold else Fon
            return [(Fc+qin*(vIn-v)-qout*vOutRel)/m, qin-qout, Fc*v]
        s = solve_ivp(f, [a, b], y, rtol=1e-12, atol=1e-13, dense_output=True)
        y = list(s.y[:, -1]); ts.append(b); ys.append(list(y))
        if a == brk[0]: pass
    return np.array(ts), np.array(ys)
