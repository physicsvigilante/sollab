"""Tests shared by the executable harness and read-only MAT replay."""
import numpy as np
from scipy.interpolate import CubicSpline

def integrate(t):
    idx = np.r_[np.diff(t)>0, True]
    return lambda a: CubicSpline(t[idx], a[idx]).antiderivative()(t)

def peak(a):
    return float(np.max(np.abs(a)))

def phases(y, prefix):
    def get(k):
        return y(prefix + '.' + k)
    x, T, V, p, U, M, liquid, steam = map(get,
        ['x','T','V','p','U','M','liquidVolume','vapourVolume'])
    assert min(x)>.001 and max(x)<.999 and min(T)>=350-1e-8 and max(T)<=622+1e-8
    assert min(liquid)>0 and min(steam)>0 and min(M)>0 and np.ptp(M)==0
    assert peak((steam+liquid)/V-1)<1e-12
    assert peak(V-get('V0')-get('A')*get('flange.s'))<1e-13
    assert peak(get('flange.f')+(p-get('exterior'))*get('A'))<1e-7
    assert abs(T[0]-get('T0')[0])<1e-7 and abs(x[0]-get('x0')[0])<1e-9
    return x, T, p, U

def suite(run):
    cases = {f't{i}d{j}':dict(T0=T,delta=d,kick=.15 if j==0 else 0.)
             for i,T in enumerate([355.,393.15,550.,621.]) for j,d in enumerate([0.,10.,-10.])}
    cases.update(low=dict(x0=.002), high=dict(x0=.998),
        tiny=dict(A=.0001,V0=.0001), large=dict(A=.1,V0=.1),
        preload=dict(bias=1000.), unload=dict(bias=-5000.),
        insulated=dict(G=0.,damping=0.,delta=10.), light=dict(inertia=10.,k=5e4),
        stiff=dict(inertia=150.,k=3e5,damping=500.),
        lowerLimit=dict(T0=350.,kick=0.), upperLimit=dict(T0=622.,kick=0.))
    for tag,params in cases.items():
        t,y,m=run('Bench',tag,.6,.0002,**params)
        x,T,p,U=phases(y,'gas')
        v,z,B,D,S,I,k,c,A,P,G=map(y,['mass.v','mass.s','bath.T','loss','generated',
            'inertia','k','damping','A','gas.exterior','G'])
        assert peak(y('gas.port.Q_flow')-G*(B-T))<1e-7
        integ=integrate(t)
        E=U-U[0]+1000*(B-B[0])+.5*I*(v*v-v[0]**2)+.5*k*z*z+P*A*z+D
        imp=I*(v-v[0])-integ(A*(p-P)-k*z-c*v)
        entropy=integ(G*(B-T)/T)+1000*np.log(B/B[0])-S
        m.update(energy=peak(E),impulse=peak(imp),entropy=peak(entropy),
            travel=peak(z-integ(v)),loss=peak(D-integ(c*v*v)),
            heat=peak(U-U[0]-integ(G*(B-T)-p*A*v)),endX=float(x[-1]))
        assert min(S)>-1e-10 and min(D)>-1e-10
        assert m['energy']<1e-5 and m['impulse']<1e-5 and m['entropy']<1e-7, (tag,m)
        assert m['travel']<1e-8 and m['loss']<1e-6 and m['heat']<1e-4, (tag,m)
        if tag.endswith('d1'): assert x[-1]>x[0]
        if tag.endswith('d2'): assert x[-1]<x[0]
        if tag=='insulated':assert peak(D)==0 and peak(S)==0 and np.ptp(B)==0
    t,y,m=run('FixedStart','locked',.6,.0002)
    x,T,p,U=phases(y,'gas')
    m.update(energy=peak(U-U[0]-1000*t))
    assert m['energy']<1e-6 and np.ptp(y('gas.V'))==0 and T[-1]>T[0]
    for tag,params in dict(tooCold=dict(T0=349.),tooHot=dict(T0=623.15),
        lowerX=dict(x0=.001),upperX=dict(x0=.999),badX=dict(x0=-1.),
        zeroArea=dict(A=0.),zeroVolume=dict(V0=0.),vacuum=dict(bias=-2e5)).items():
        run('Bench',tag,.1,.001,'Invalid wet cylinder parameters',**params)
    run('Bench','displaced',.1,.001,'Start wet cylinder',offset=.01)
    for tag,params in dict(hot=dict(T0=621.99,kick=-.5),cold=dict(T0=350.01,kick=.5),
            dry=dict(x0=.998,delta=100.),wet=dict(x0=.001001,kick=-.5,delta=-100.)).items():
        run('Bench',tag,.6,.0002,'Outside wet cylinder range',**params)
    run('WetPiston','badContact',.1,.001,'Invalid thermal contact',G=-10.)

if __name__=='__main__':
    from native import run,metrics,out,json
    suite(run)
    (out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
    print(len(metrics),'cases')
