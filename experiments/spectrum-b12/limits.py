from verify import *
assert __debug__ and sys.argv[1].isalnum() and sys.argv[2].isalnum()
if len(sys.argv)==4:
    from native import run
else:
    def run(name,tag,end,step,**params):
        path=here/'results'/sys.argv[1]/sys.argv[2]
        t,y=read(path/(tag+'.mat'))
        assert t[-1]==end and all(y(key)[0]==v for key,v in params.items())
        assert 'simulation finished successfully' in (path/(tag+'.log')).read_text()
        return t,y,{}
def probe(name,T,l,r):
    t,y,_=run('Probe',name,1,.5,T0=T,lo=l,hi=r)
    nu=c/r+(x+1)*(c/l-c/r)/2
    z=h*nu/(k*T)
    # Split exponential before multiplying so even an exponent of 720 is safe.
    coeff=np.pi*h/c**2*(c/l-c/r)*nu**3
    ref=np.dot(w,coeff*np.exp(-z/2)*np.exp(-z/2)/(-np.expm1(-z)))/(sb*T**4)
    f=y('f')[0]
    print(name,f,ref)
    return f,ref
a,b=probe('windowIR',300,8e-6,14e-6)
d,e=probe('windowVis',6000,400e-9,700e-9)
assert max(abs(a-b),abs(d-e),abs(a-d))<1e-13
a,b=probe('maxShare',6791.0955,400e-9,760e-9)
assert abs(a-b)<1e-13 and abs(a-.44435452)<1e-8
a,b=probe('millimetres',300,.001,.01)
assert abs(a/b-1)<1e-12
a,b=probe('wienLimit',300,h*c/(k*300*750),h*c/(k*300*720))
assert abs(b/1.1729327179303e-305-1)<1e-11
assert abs(a/b-1)<1e-11
