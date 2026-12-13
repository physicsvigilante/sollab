from native import run,metrics,out,json,np
b=np.sqrt(300*8.31446261815324/.039948)
h=1/np.sqrt(2*np.pi)
D=8*h*1e-8/b
g=2*1e-8*b*h/300
k=2e-5
opt=1+k*k/D
print('drag, stationary optimum',D,opt)
L=15*np.pi/8*(1-np.log(1.5))
for i,a in enumerate([1/16,1/256,1/1024,1/4096]):
    for j,(K,R) in enumerate([(0,1),(k,1),(k,opt),(k,2*opt)]):
        tag=f'w{i}r{j}'
        t,y,m=run('Generator',tag,2/a,.001/a,left=a,k=K,loadR=R)
        d=D+K*K/(1+R)
        X=L*D/d
        slope=(K/(1+R))**2*R*(1e-8/(2*d))**2*5e-10/g*(4*np.log(1.5)-1)
        E=y('delivered')[-1]
        x=y('plate.s')[-1]
        m.update(alpha=a,R=R,k=K,X=X,slope=slope,x=x,E=E,minV=min(y('v')),endT=y('Tw')[-1],res=max(abs(y('residual'))))
        print(tag,x,x-X,E/a,slope,m['minV'])
        assert abs(m['endT']-300)<1e-4 and m['res']<1e-14
        if i==3:
            assert abs(x-X)<1e-4 and abs(E/a-slope)<2e-12
    assert metrics[f'w{i}r2']['E']>max(metrics[f'w{i}r{j}']['E'] for j in (0,1,3))
(out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False))
