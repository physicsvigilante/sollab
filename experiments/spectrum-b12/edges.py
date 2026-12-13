"""Scan the public temperature/wavelength edges and both kernel switches."""
import math
import mpmath as mp


def suite(run):
    with mp.workdps(65):
        c2 = mp.mpf('6.62607015e-34')*299792458/mp.mpf('1.380649e-23')

        def tail(x):
            # Integrate the exponential series analytically using polylogarithms.
            r = mp.exp(-x)
            return sum(mp.factorial(3)/mp.factorial(3-i)*x**(3-i)*
                       (-mp.log1p(-r) if i==0 else mp.polylog(i+1,r)) for i in range(4))*15/mp.pi**4

        bands = [(1.,1e-12,1.),(1e6,1e-12,1.),(1e6,1e-12,1.01e-12),
                 (1.,.99,1.),(1e6,math.nextafter(1.,0.),1.)]
        for z in [.1,2.,56.,680.,720.]:
            hi = float(c2/(z*300))
            for lo in [math.nextafter(hi,0.),hi*.999,hi*.7]:
                bands.append((300.,lo,hi))
        for i,(T,lo,hi) in enumerate(bands):
            t,y,m=run('Probe','edge'+str(i),1,.5,T0=T,lo=lo,hi=hi)
            ref=float(tail(c2/T/hi)-tail(c2/T/lo))
            f=float(y('f')[0])
            assert 0<=f<=1 and abs(f-ref)<=max(1e-10*ref,1e-321),(i,f,ref)
            m.update(value=f,expected=ref)
