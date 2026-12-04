"""Independent oracle: Lagrange equations of (trolley x, thread angle phi) integrated with SciPy, plus closed forms."""
import math, numpy as np
from scipy.integrate import solve_ivp

def closed(m_s=0.8, m_b=1.2, M=15.0, u0=22.0, alpha=math.radians(55), L=1.1, g=9.81):
    mC = m_s + m_b; va = u0*math.cos(alpha); v = m_s*va/mC
    return dict(vApex=va, vCommon=v, dE_impact=0.5*m_s*va**2-0.5*mC*v**2, H=(u0*math.sin(alpha))**2/(2*g),
                tApex=u0*math.sin(alpha)/g, vJoint=mC*v/(M+mC), cosThetaMax=1-M*v*v/(2*g*L*(M+mC)))

def swing(m_s=0.8, m_b=1.2, M=15.0, u0=22.0, alpha=math.radians(55), L=1.1, g=9.81):
    """Returns dict: theta at max (rigid link), tension-zero angle/time (thread) or None."""
    mC = m_s + m_b; v0 = m_s*u0*math.cos(alpha)/mC
    def rhs(t, y):
        ph, w, X, V = y
        A = np.array([[M+mC, mC*L*math.cos(ph)], [math.cos(ph), L]])
        b = np.array([mC*L*w*w*math.sin(ph), -g*math.sin(ph)])
        Xdd, wd = np.linalg.solve(A, b); return [w, wd, V, Xdd]
    def tension(y):
        ph, w, X, V = y; d = rhs(0, y); wd, Xdd = d[1], d[3]
        ax = Xdd + L*(wd*math.cos(ph) - w*w*math.sin(ph)); ay = L*(wd*math.sin(ph) + w*w*math.cos(ph))
        return mC*(-ax*math.sin(ph) + ay*math.cos(ph)) + mC*g*math.cos(ph)
    top = lambda t, y: y[1]; top.terminal = True; top.direction = -1
    slack = lambda t, y: tension(y); slack.terminal = True; slack.direction = -1
    y0 = [0, v0/L, 0, 0]
    r = solve_ivp(rhs, [0, 20], y0, events=top, rtol=1e-11, atol=1e-12)
    s = solve_ivp(rhs, [0, 20], y0, events=[slack, top], rtol=1e-11, atol=1e-12)
    out = dict(thetaMax=float(r.y[0, -1]), tTop=float(r.t[-1]))
    if len(s.t_events[0]): out.update(slackTheta=float(s.y_events[0][0][0]), slackT=float(s.t_events[0][0]))
    else: out.update(slackTheta=None, slackT=None)
    return out
