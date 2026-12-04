"""Independent oracle: the reduced equations written as a plain 1-DOF ODE and integrated with SciPy (no Modelica),
plus a SymPy derivation of the lift-off point from the force balance."""
import math
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp

def symbolic_liftoff():
    """Solve N = 0 (vertical balance of A) with the spring stretch geometry; return closed forms."""
    mA, k, L, g, c = sp.symbols("m_A k L g c", positive=True)
    dL = L * (1 / c - 1)
    sol = sp.solve(sp.Eq(k * dL * c, mA * g), c)        # N = mA g - k dL cos(theta) = 0
    return sol[0]                                         # = 1 - mA g/(k L)

def trajectory(m_A, m_B, k, L, g, t_end=5.0, rtol=1e-12, atol=1e-14):
    """Reduced equations (A on table, rigid light line, point pulley): (mA+mB) x'' = mB g - k dL x / s, s = sqrt(L^2+x^2).
    Returns solution with event N = mA g - k dL L / s = 0 (terminal) if it occurs."""
    def f(t, y):
        x, v = y; s = math.hypot(L, x); dL = s - L
        return [v, (m_B * g - k * dL * x / s) / (m_A + m_B)]
    def N(t, y):
        s = math.hypot(L, y[0]); return m_A * g - k * (s - L) * L / s
    N.terminal = True; N.direction = -1
    return solve_ivp(f, [0, t_end], [0.0, 0.0], events=N, rtol=rtol, atol=atol, dense_output=True)

def liftoff(m_A, m_B, k, L, g):
    """Return dict with t*, x*, v* (None if no lift-off within the horizon)."""
    sol = trajectory(m_A, m_B, k, L, g)
    if sol.t_events[0].size == 0: return None
    t = sol.t_events[0][0]; x, v = sol.y_events[0][0]
    return dict(t=t, x=x, v=v)

def closed_form(m_A, m_B, k, L, g):
    if k * L <= m_A * g: return None
    c = 1 - m_A * g / (k * L); dL = L * (1 / c - 1); x = L * math.sqrt(1 / c**2 - 1)
    v2 = (2 * m_B * g * x - k * dL**2) / (m_A + m_B)
    return dict(cos=c, dL=dL, x=x, v2=v2, mB_reach=k * dL**2 / (2 * g * x))

if __name__ == "__main__":
    print(symbolic_liftoff())
    print(closed_form(.40, .35, 45, .45, 9.81), liftoff(.40, .35, 45, .45, 9.81))
