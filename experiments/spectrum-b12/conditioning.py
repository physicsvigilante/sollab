"""Conditioning of exchanging nearly equal fluxes. Record failures of relative accuracy."""
from verify import *
assert __debug__ and sys.argv[1].isalnum() and sys.argv[2].isalnum()
if len(sys.argv)==4:
    from native import run
else:
    def run(name,tag,end,step,**params):
        folder=here/'results'/sys.argv[1]/sys.argv[2]
        t,y=read(folder/(tag+'.mat'))
        assert t[-1]==end and all(y(key)[0]==v for key,v in params.items())
        assert 'simulation finished successfully' in (folder/(tag+'.log')).read_text()
        return t,y,{}
def reference(a,b):
    # Stable difference of the Bose factors using expm1, wavelength quadrature
    L=(11+3*x)*1e-6
    za=h*c/(k*a*L)
    zb=h*c/(k*b*L)
    dz=h*c/(k*L)*((a-b)/a/b)
    return .01*3e-6*np.dot(w,2*np.pi*h*c**2/L**5*np.exp(za)*np.expm1(dz)/np.expm1(za)/np.expm1(zb))
for n in [4,6,8,10,12,14]:
    a,b=300.+10.**(-n),300.
    _,y,_=run('Exchange','near'+str(n),.01,.005,Ta=a,Tb=b)
    q=y('P')[0]
    ref=reference(a,b)
    print(n,a-b,q,ref,q/ref-1 if ref else 'identical inputs')
    assert abs(q-ref)<5e-14
    if n<=6:assert abs(q/ref-1)<1e-6
