"""Independent twin cross-check. Central symmetry fixes half displacement at all angles."""
import math
import numpy as np
from scipy.integrate import solve_ivp

def reference(times,step):
    spacing=.12
    J=8*((.1**2+.4**2)/12+spacing**2)
    def rhs(_,state):
        phi,omega=state
        s,c=math.sin(phi),math.cos(phi)
        moment=0
        for d in [-spacing,spacing]:
            p=[(u*c-z*s,u*s+z*c) for u,z in [(d-.05,-.2),(d+.05,-.2),(d+.05,.2),(d-.05,.2)]]
            clipped=[]
            for (x,y),(X,Y) in zip(p,p[1:]+p[:1]):
                if y<=0:clipped.append((x,y))
                if (y>0)!=(Y>0):clipped.append((x-y*(X-x)/(Y-y),0))
            moment+=sum((x+X)*(x*Y-X*y) for (x,y),(X,Y) in zip(clipped,clipped[1:]+clipped[:1]))/6
        return omega,9810*.2*moment/J
    sol=solve_ivp(rhs,[0,times[-1]],[.01,0],method='DOP853',dense_output=True,
                  max_step=step,rtol=1e-13,atol=1e-15)
    assert sol.success
    return sol.sol(times)[0]
