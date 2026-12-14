"""Offline measurements on native scalar histories. SI seconds and radians."""
from pathlib import Path
from io import BytesIO
from hashlib import sha256
from numbers import Real, Integral
import numpy as np
from scipy.io import loadmat
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

def scalar(x):
    if isinstance(x, (bool, np.bool_)) or not isinstance(x, Real):
        raise ValueError("expected a finite real scalar")
    try:
        value = float(x)
    except OverflowError as exc:
        raise ValueError("scalar outside float64 range") from exc
    if not np.isfinite(value):
        raise ValueError("expected a finite real scalar")
    return value

def records(t,*ys):
    if any(np.asarray(x).dtype.kind not in "iuf" for x in (t,*ys)):
        raise ValueError("expected real numeric samples")
    a=np.asarray([t,*ys])
    if a.ndim!=2 or a.shape[1]<2 or a.dtype.kind not in 'iuf':
        raise ValueError("expected equal-length real vectors")
    a=a.astype(float,copy=False)
    if not np.isfinite(a).all() or np.any(np.diff(a[0])<0) or a[0,-1]<=a[0,0]:
        raise ValueError("invalid time or values")
    return a

def bounds(t,start,end):
    a=t[0] if start is None else scalar(start)
    b=t[-1] if end is None else scalar(end)
    if not t[0]<=a<b<=t[-1]:raise ValueError("outside record or empty interval")
    return a,b

def segments(t,y,a,b):
    dt=np.diff(t)
    i=np.flatnonzero((dt>0)&(t[:-1]<b)&(t[1:]>a))
    l=np.maximum(a,t[i])
    r=np.minimum(b,t[i+1])
    ts=np.column_stack((l,r)).ravel()
    j=np.repeat(i,2)
    f=(ts-t[j])/dt[j]
    vals=(1-f)*y[j]+f*y[j+1]
    weights=np.repeat((r-l)/(2*(b-a)),2)
    return ts,vals,weights,dt[i].max()

def extrema(t,y,start=None,end=None):
    """Sample extrema with interpolated boundaries. Include both sides of interior jumps."""
    t,y=records(t,y)
    a,b=bounds(t,start,end)
    s,u,_,_=segments(t,y,a,b)
    i,j=u.argmin(),u.argmax()
    return dict(min=u[i],max=u[j],tmin=s[i],tmax=s[j])

def fit(t,y,omega,cycles=3,end=None,order=1,floor=0):
    """Joint time-weighted fit to dc + Re(sum H[k-1] exp(i k omega t)).
    Phase is relative to time zero, in radians. A positive floor in signal units enables phase output.
    """
    t,y=records(t,y)
    omega,floor=scalar(omega),scalar(floor)
    if omega<=0 or floor<0 or any(isinstance(k,bool) or not isinstance(k,Integral) or k<1 for k in (cycles,order)):
        raise ValueError("invalid harmonic request")
    # Check before constructing the design matrix, even for an oversized CLI request.
    if cycles * order > (len(t)-1) // 24 + 1:
        raise ValueError("under-resolved highest harmonic")
    period=2*np.pi/omega
    b=t[-1] if end is None else scalar(end)
    a=b-cycles*period
    if a<t[0] and t[0]-a<=1e-12*period:a=t[0]
    a,b=bounds(t,a,b)
    s,u,w,gap=segments(t,y,a,b)
    if gap>period/(24*order)*(1+1e-10):raise ValueError("under-resolved highest harmonic")
    phi=np.outer((s-a)*omega,np.arange(1,order+1))
    design=np.column_stack((np.ones(len(u)),np.cos(phi),np.sin(phi)))
    root=np.sqrt(w)
    center=np.dot(w,u)
    coeff,_,rank,sv=np.linalg.lstsq(root[:,None]*design,root*(u-center),rcond=None)
    if rank!=2*order+1 or sv[0]>100*sv[-1]:raise ValueError("ill-conditioned fit")
    h=(coeff[1:order+1]-1j*coeff[order+1:])*np.exp(-1j*omega*a*np.arange(1,order+1))
    threshold=max(floor,64*np.finfo(float).eps*np.max(abs(u)))
    return dict(start=a,end=b,dc=center+coeff[0],coeff=h,
                phase=[float(np.angle(z)) if floor>0 and abs(z)>threshold else None for z in h],
                residual=np.linalg.norm(root*((u-center)-design@coeff)),maxStep=gap,
                min=u.min(),max=u.max())

def mean_rate(t,e,start=None,end=None,rate=None):
    """Endpoint change per second. Optional matching derivative for Hermite clipping."""
    a=records(t,e) if rate is None else records(t,e,rate)
    t,e=a[:2]
    start,end=bounds(t,start,end)
    dt=np.diff(t)
    if np.any(np.diff(e)[(dt==0)&(t[:-1]>=start)&(t[:-1]<=end)]!=0):raise ValueError("discontinuous cumulative channel")
    def value(s):
        i=np.searchsorted(t,s,side='right')-1
        if t[i]==s:return e[i]
        h=dt[i]
        r=(s-t[i])/h
        change=e[i+1]-e[i]
        if rate is None:return e[i]+r*change
        # Refuse a contradicted monotone segment rather than reverse its slope.
        left,right=a[2,i:i+2]
        noise=64*np.finfo(float).eps*max(abs(e[i]),abs(e[i+1]))
        if abs(change)>noise and change*left<0 and change*right<0:
            raise ValueError("endpoint derivatives oppose increment; check sign or refine")
        return e[i]+r*r*(3-2*r)*change+h*r*(1-r)*((1-r)*a[2,i]-r*a[2,i+1])
    return (value(end)-value(start))/(end-start)

def jumps(t,y,start=None,end=None):
    """Recorded unequal one-sided values at identical times, including either boundary."""
    t,y=records(t,y)
    a,b=bounds(t,start,end)
    i=np.flatnonzero((t[:-1]>=a)&(t[:-1]<=b)&(np.diff(t)==0)&(np.diff(y)!=0))
    return [dict(time=t[j],before=y[j],after=y[j+1]) for j in i]

def crossings(t,y,level=0,direction=1,start=None,end=None,method="linear",event_tol=0):
    """Strict bracketed crossings, rising +1 or falling -1. No jump or plateau times."""
    t,y=records(t,y)
    a,b=bounds(t,start,end)
    if scalar(direction) not in (-1,1):raise ValueError("choose direction")
    z=direction*(y-scalar(level))
    event_tol=scalar(event_tol)
    if event_tol<0:raise ValueError("negative event tolerance")
    if event_tol:
        # Coalesce only same-time groups lying entirely within a user-specified
        # absolute tolerance of the threshold, at the recorded event time.
        edges=np.flatnonzero(np.diff(t)==0)
        for group in np.split(edges,np.flatnonzero(np.diff(edges)>1)+1):
            if group.size:
                part=z[group[0]:group[-1]+2]
                if max(abs(part))<=event_tol:part[:]=0
    # Jumps themselves have no continuous crossing time.
    i=np.flatnonzero((z[:-1]<0)&(z[1:]>0)&(np.diff(t)>0))
    i=i[(t[i]<=b)&(t[i+1]>=a)]
    roots=t[i]-z[i]*(t[i+1]-t[i])/(z[i+1]-z[i])
    if method=="cubic":
        # Only refine strict sign brackets. Never infer roots from spline overshoot.
        for ids in np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)==0)+1):
            if len(ids)<4:continue
            spline=CubicSpline(t[ids],z[ids])
            for j in range(np.searchsorted(i,ids[0]),np.searchsorted(i,ids[-1])):
                k=i[j]
                step=t[k+1]-t[k]
                def local(f):
                    if f==0:return z[k]
                    if f==1:return z[k+1]
                    return spline(t[k]+f*step)
                roots[j]=t[k]+step*brentq(local,0,1,xtol=1e-14)
    elif method!="linear":raise ValueError("unknown interpolation method")
    # Preserve identical event copies as interpolation boundaries above.
    # For exact sample hits, equivalent event sides describe one crossing.
    keep=np.r_[True,(np.diff(t)!=0)|(np.diff(z)!=0)]
    t,z=t[keep],z[keep]
    exact=t[1:-1][(z[:-2]<0)&(z[1:-1]==0)&(z[2:]>0)&
                  (t[:-2]<t[1:-1])&(t[1:-1]<t[2:])]
    x=np.sort(np.r_[roots,exact])
    return x[(x>=a)&(x<=b)]

def periods(t,y,level=0,direction=1,start=None,end=None,method="linear",event_tol=0):
    """Intervals between like crossings. Reject intervening level jumps and dwells."""
    t,y=records(t,y)
    x=crossings(t,y,level,direction,start,end,method,event_tol)
    if len(x)<2:raise ValueError("need at least two crossings")
    z=y-level
    inside=(t[:-1]<x[-1])&(t[1:]>x[0])
    touches=(np.minimum(z[:-1],z[1:])<=0)&(np.maximum(z[:-1],z[1:])>=0)
    jump=(np.diff(t)==0)&(np.diff(y)!=0)&touches
    jump&=np.maximum(abs(z[:-1]),abs(z[1:]))>event_tol
    dwell=(np.diff(t)>0)&(z[:-1]==0)&(z[1:]==0)
    if np.any(inside&(jump|dwell)):raise ValueError("ambiguous period record")
    return np.diff(x)

class Run:
    """OpenModelica transposed double MAT. Retain signed aliases and duplicate times."""
    def __init__(self,path):
        self.path=Path(path)
        raw=self.path.read_bytes()
        self.sha256=sha256(raw).hexdigest()
        self._data=loadmat(BytesIO(raw),chars_as_strings=False)
        layout=[''.join(row).strip() for row in self._data['Aclass']]
        if layout[:2]!=['Atrajectory','1.1'] or layout[-1]!='binTrans':
            raise ValueError("expected transposed trajectory 1.1")
        names=[''.join(row).strip() for row in self._data['name'].T]
        info=self._data['dataInfo']
        if info.shape[1]!=len(names) or info.shape[0]<2 or info.dtype.kind!='i':
            raise ValueError("invalid MAT index")
        self._index=dict(zip(names,info[:2].T))
        self.t=self._data['data_2'][0]
        if self.t.dtype!=np.float64 or len(names)!=len(self._index):raise ValueError("unsupported MAT")
        if tuple(self._index.get('time',()))!=(0,1):raise ValueError("invalid time channel")
        records(self.t)
        self.t.flags.writeable=False
    def keys(self):return self._index.keys()
    def __contains__(self,key):return key in self._index
    def __getitem__(self,key):
        if key=="time":return self.t.copy()
        table,j=self._index[key]
        if table not in (1,2) or not j:raise ValueError("unsupported channel")
        matrix=self._data[f'data_{table}']
        if abs(int(j))>len(matrix):raise ValueError("invalid MAT alias index")
        v=matrix[abs(int(j))-1]
        if v.dtype!=np.float64 or not np.isfinite(v).all():raise ValueError("expected double channel")
        if table==1 and np.any(v!=v[0]):raise ValueError("nonconstant parameter channel")
        return np.sign(j)*v if table==2 else np.full_like(self.t,np.sign(j)*v[0])
    def fit(self,key,*args,**kwargs):return fit(self.t,self[key],*args,**kwargs)
    def jumps(self,key,*args,**kwargs):return jumps(self.t,self[key],*args,**kwargs)
    def periods(self,key,*args,**kwargs):return periods(self.t,self[key],*args,**kwargs)
    def crossings(self,key,*args,**kwargs):return crossings(self.t,self[key],*args,**kwargs)
    def extrema(self,key,*args,**kwargs):return extrema(self.t,self[key],*args,**kwargs)
    def mean_rate(self,key,start=None,end=None,rate=None):
        return mean_rate(self.t,self[key],start,end,self[rate] if isinstance(rate,str) else rate)
