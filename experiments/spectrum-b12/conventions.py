"""Exercise Exp1 and jee-8h measurement conventions on native Probe results."""
from verify import *
assert __debug__
if len(sys.argv)==4:
    from native import run
else:
    def run(name,tag,end,step,**params):
        folder=here/'results'/sys.argv[1]/sys.argv[2]
        t,y=read(folder/(tag+'.mat'))
        assert all(y(key)[0]==v for key,v in params.items())
        assert 'simulation finished successfully' in (folder/(tag+'.log')).read_text()
        return t,y,{}
def measure(tag,T,l,r):
    t,y,_=run('Probe',tag,1,.5,T0=T,lo=l,hi=r)
    f=y('f')[0]
    power=sb*f*T**4
    assert abs(power/window(l,r)(T)-1)<1e-10
    return f,power
peak=h*c/(k*3000*4.965114231744276)
small=measure('oneNm',3000,peak-.5e-9,peak+.5e-9)[1]
wide=measure('broad',3000,peak-250e-9,peak+250e-9)[1]
density=2*np.pi*h*c**2/peak**5/np.expm1(h*c/(k*3000*peak))
print(small,density*500e-9/wide-1)
assert abs(small-3126.67)<.01 and .057<density*500e-9/wide-1<.058
assert abs(measure('visible',5000,400e-9,760e-9)[0]-.3766)<.0001
a,b=[measure('ir'+str(T),T,760e-9,.1) for T in (3000,5000)]
print(a,b,b[1]/a[1])
assert a[0]>b[0] and abs(b[1]/a[1]-4.859)<.001
hot,cold=[measure('red'+str(T),T,649.9995e-9,650.0005e-9)[1] for T in (1400,300)]
eps=np.array([.15,.9])
assert np.allclose(eps*hot+(1-eps)*hot,hot)
J=eps*hot+(1-eps)*cold
print(J[1]/J[0])
assert abs(J[1]/J[0]-6)<1e-10
