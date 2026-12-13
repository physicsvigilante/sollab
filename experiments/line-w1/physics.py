"""Numerical controls shared by main and tight native runs."""
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from saved import read


def validate(folder):
    result = {}
    for tag in ['Pulseuniform','Pulsefree','Pulsestep','Pulseshunt','Coarseuniform',
                'Coarsestep','Refineduniform','Refinedstep','Springheavy','Springlight','Springscaled']:
        t,y = read(folder/(tag+'.mat'))
        e = y('total')[0]
        m = result[tag] = dict(drift=np.ptp(y('total'))/e)
        assert m['drift'] < 1e-4
        if tag.startswith(('Pulse','Spring')):
            tt,z = read(folder/('Bare'+tag+'.mat'))
            assert np.array_equal(t,tt)
            for line in (['line'] if tag.startswith('Spring') else ['left','right']):
                n = int(y(line+'.n')[0])
                keys = ['E','power_a','power_b']
                keys += [f'{k}[{i}]' for k in ('s','v') for i in range(1,n+2)]
                for k in keys:
                    delta = max(abs(y(line+'.'+k)-z(line+'.'+k)))
                    observable = 'displayDelta_'+k.split('[')[0]
                    m[observable] = max(delta,m.get(observable,0.0))
                    # Separate translations may reorder floating-point expressions.
                    assert delta <= (1e-11 if line=='line' else 0),(tag,k,delta)
        if tag.startswith('Spring'):
            mass,tip = y('mass')[0],y('tip')[0]
            a = brentq(lambda x:x*np.tan(x)-mass/tip,0,np.pi/2)
            assert abs(y('phase')[0]-a)<1e-11
            masses = np.full(n,mass/n)
            masses[-1] = tip+mass/(2*n)
            eig,B = eigh_tridiagonal(20*n*np.r_[np.full(n-1,2),1]/masses,
                                      -20*n/np.sqrt(masses[1:]*masses[:-1]))
            s = .07*np.sin(a*np.arange(1,n+1)/n)/np.sin(a)
            q = np.cos(np.outer(t,np.sqrt(eig)))@((B.T@(np.sqrt(masses)*s))*B[-1]/np.sqrt(masses[-1]))
            roots = CubicSpline(t[:-1],y('bob.s')[:-1]).roots(extrapolate=False)
            m.update(tipError=max(abs(q-y('bob.s'))),period=roots[2]-roots[0],
                     continuum=2*np.pi*np.sqrt(mass/20)/a)
            assert m['tipError']<1e-6 and abs(m['period']-2*np.pi/np.sqrt(eig[0]))<1e-5
            continue
        p = y('left.power_b')+y('right.power_a')+(y('k')*y('q')+y('d')*y('v'))*y('v')
        assert max(abs(p)) < 1e-12
        for side in ['left','right']:
            power = y(side+'.power_a')+y(side+'.power_b')
            E = y(side+'.E')
            err = max(abs(cumulative_trapezoid(power,t,initial=0)-E+E[0]))/e
            assert err<.001,(tag,err)
            m[side+'WorkError'] = err
        j = np.argmin(abs(t-.115))
        m.update(left=y('left.E')[j]/e,right=y('right.E')[j]/e,loss=y('lost')[j]/e,
                 echo=y('q')[np.argmin(abs(t-.245))])
    assert result['Pulsefree']['echo']>.0009 and abs(result['Pulseuniform']['echo'])<1e-5
    assert abs(result['Pulsestep']['right']-8/9)<3e-5
    assert abs(result['Pulseshunt']['loss']-.2283177653)<.005
    assert result['Coarseuniform']['left']>result['Refineduniform']['left']>result['Pulseuniform']['left']
    assert result['Coarsestep']['right']>result['Refinedstep']['right']>8/9

    for name,n in [('Pipes',32),('Matched',24)]:
        for tag,F in [('above',332.2),('below',327.8),('equal',330)]:
            t,y = read(folder/(name+tag+'.mat'))
            freq = []
            for key,p,L,N,b,ideal,shape in [('u','pc',.75,n,.75,330,np.sin),('v','po',330/F,32,1,F,np.cos)]:
                z = CubicSpline(t[:-1],y(key)[:-1]).roots(extrapolate=False)
                f = (len(z)-1)/(2*(z[-1]-z[0]))
                fd = ideal*np.sinc(b/N)
                assert abs(f-fd)<.001
                freq.append(f)
                dp = -1.2*330**2*1e-4*np.diff(shape(2*np.pi*b*np.arange(N+1)/N))*N/L
                err = max(max(abs(y(f'{p}[{i+1}]')-val*np.cos(2*np.pi*fd*t))) for i,val in enumerate(dp))
                assert err<.01
            beat = abs(freq[0]-freq[1])
            result[name+tag] = dict(beat=beat)
            if n==24:
                assert abs(beat-abs(F-330)*np.sinc(1/32))<.001
            else:
                assert abs(beat-abs(F-330))>.22

    for tag in ['continuum','tuned','free']:
        t,y = read(folder/(tag+'.mat'))
        ids = np.searchsorted(t,np.arange(1000,1500)*.001-1e-9)
        power = (y('absorbed')[-1]-y('absorbed')[ids[0]])*2
        balance = max(abs(y('inputWork')-y('absorbed')-y('wire.E')))
        m = result[tag] = dict(power=power,balance=balance)
        assert balance<1e-8
        if tag=='free':
            assert power==0
            continue
        # Fit both directions at the terminal plane over five complete periods.
        assert 43e-6<power<46e-6
        th = 2*np.arcsin(np.pi/12)
        q = np.array([y(f'wire.s[{i}]')[ids] for i in range(1,26)])@np.exp(-20j*np.pi*t[ids])/250
        A = np.exp(1j*np.outer(np.arange(-24,1),[-th,th]))
        b = np.linalg.lstsq(A,q,rcond=None)[0]
        r = y('ratio')[0]
        expected = (np.cos(th/2)-r)/(np.cos(th/2)+r)
        m.update(reflection=abs(b[1]/b[0]),residual=max(abs(A@b-q))/abs(b[0]))
        assert m['residual']<.0002 and abs(b[1]/b[0]-expected)<.0002
        assert abs(y('wire.cutoff')[0]-120/np.pi)<1e-10
    t,y = read(folder/'revival.mat')
    E = y('left.E')+y('right.E')
    first = y('right.E')[np.argmin(abs(t-.115))]/E[0]
    second = y('right.E')[-1]/E[0]
    assert np.ptp(E)/E[0]<1e-4 and abs(first-8/9)<5e-5 and second<.001,(first,second)
    result['revival'] = dict(first=first,second=second)
    return result
