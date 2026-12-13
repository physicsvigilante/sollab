def suite(run):
    for tag,T,lo,hi,slope in [
     ('sky',300,8e-6,14e-6,0),('sun',5778,380e-9,780e-9,0),
     ('scan',300,380e-9,780e-9,9700),('thin',350,8e-6,8.00000001e-6,0),
     ('deep',300,400e-9,450e-9,0),('long',6000,.01,.02,0),
     ('wide',1000,2e-9,.1,0),('tiny',300,2e-9,4e-9,0)]:
     run('Probe',tag,1,.01,T0=T,lo=lo,hi=hi,slope=slope)
    for tag,params in dict(normal={},reverseBoth=dict(Ta=300,Tb=600,Ca=20,Cb=10),swap=dict(Ta=300,Tb=600),equal=dict(Tb=600),mirror=dict(pass_=0),partial=dict(pass_=0.4),far=dict(lo=20e-6,hi=50e-6),full=dict(lo=2e-9,hi=.1)).items():
     run('Exchange',tag,250,.25,**{k.rstrip('_'):v for k,v in params.items()})
    for tag,params in dict(shell={},wideShell=dict(lo=2e-9,hi=.1),red=dict(lo=3e-6,hi=8e-6),idle=dict(heating=0)).items():
     run('Shell',tag,3600,2,**params)
    for tag,params in dict(tooHot=dict(T0=1000001),tooLong=dict(hi=1.1),tooShort=dict(lo=1e-13),equalBand=dict(lo=14e-6),zeroT=dict(T0=0),reversed=dict(lo=16e-6),zero=dict(lo=0),invalid=dict(T0=-1)).items():
     run('Probe',tag,1,.01,'Invalid Planck window',**params)
    for tag,v in [('gain',1.1),('negative',-0.1)]:
     run('Exchange',tag,1,.01,'Invalid optical coupling',**{'pass':v})
    run('Exchange','zeroArea',1,.01,'Invalid optical coupling',A=0)
    run('Exchange','badStore',1,.01,'Invalid storage',Ca=-1)
    run('Shell','badHeat',1,.01,'Invalid heater',heating=-1)
