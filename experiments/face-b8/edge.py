from native import run,metrics,json,np,out
from scipy.integrate import quad
b=np.sqrt(300*8.31446261815324/.039948)
for i,z in enumerate([-4.99,-3.,-.3,0,.3,3.,4.99]):
    t,y,m=run('Generator','edge'+str(i),.0001,.000001,startV=-z*b,left=.37,right=.61)
    m['nJ']=1e9*y('delivered')[-1]
    for j,a in [(1,.37),(2,.61)]:
        s=z if j==1 else -z
        I=lambda k:quad(lambda w:w**k*np.exp(-.5*(w-s)**2)/np.sqrt(2*np.pi),0,20,epsabs=1e-22,epsrel=2e-13)[0]
        q=a*1e-8*b*(.5*I(3)-7*I(1))
        f=(3-2*j)*1e-8*((2-a)*I(2)+a*np.sqrt(2*np.pi)*I(1)-1)
        dy=lambda var:y(f'face[{j}].'+var)[0]
        m[str(j)]=[abs(dy('Q')/q-1),abs(dy('F')-f)]
        assert m[str(j)][0]<1e-10 and m[str(j)][1]<1e-20,m
    print(z,m)
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
