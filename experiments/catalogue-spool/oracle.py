"""Independent symbolic oracle: Newton-Euler + kinematic constraints solved with SymPy (no reduction by hand)."""
import sympy as sp
m,M,J,r,Ro,g,th,f,T,N = sp.symbols('m M J r Ro g theta f T N', positive=True)
ac,ap,al = sp.symbols('ac ap alpha')   # down-slope positive, alpha sign convention a_c = r*alpha
s,c = sp.sin(th), sp.cos(th)
eqs = [
 sp.Eq(m*g*s + f - T, m*ac),                 # spool along slope (f = traction on plank, up-slope; spool feels it down-slope)
 sp.Eq(M*g*s - f, M*ap),                     # plank along slope
 sp.Eq(T*r - f*Ro, J*al),                    # spool torque about centre
 sp.Eq(ac - r*al, 0),                        # line tangent point at rest
 sp.Eq(ac - Ro*al, ap),                      # no slip at plank contact
]
sol = sp.solve(eqs,[ac,ap,al,f,T],dict=True)[0]
fn = {k: sp.lambdify((m,M,J,r,Ro,g,th), v, 'numpy') for k,v in sol.items()}
names = {str(k):k for k in sol}
def predict(**p):
    a=(p['m'],p['M'],p['J'],p['r'],p['Ro'],p['g'],p['theta'])
    return {n: float(fn[k](*a)) for n,k in names.items()}
def slip_predict(mu_k, **p):
    """Kinetic regime, traction f = mu_k*m*g*cos(theta) on the plank (up-slope), slipping solved from the same Newton-Euler set without the contact constraint."""
    fk = mu_k*m*g*c
    eq2=[sp.Eq(m*g*s + fk - T, m*ac), sp.Eq(M*g*s - fk, M*ap), sp.Eq(T*r - fk*Ro, J*al), sp.Eq(ac - r*al, 0)]
    s2=sp.solve(eq2,[ac,ap,al,T],dict=True)[0]
    sub={m:p['m'],M:p['M'],J:p['J'],r:p['r'],Ro:p['Ro'],g:p['g'],th:p['theta']}
    return {str(k):float(v.subs(sub)) for k,v in s2.items()}
if __name__=="__main__":
    print(sp.simplify(sol[al]))
    print(sp.simplify(sol[ap]))
    # special-case form check: Ro = 2r
    tb = (m-M)*g*s*r/(J+(m+M)*r**2)
    print('special-case (Ro = 2r) residual:', sp.simplify(sol[al].subs(Ro,2*r)-tb))
    print('f:', sp.simplify(sol[f])); print('mu_min:', sp.simplify(sol[f]/(m*g*c)))
