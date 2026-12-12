model FogMixingLive
  import V=Sollab.Visualizers;
  parameter Real inletRH=0.71;
  FogMixer mix(rA=inletRH,rB=inletRH);
  Real warmPercent=100*mix.f;
  Real outletPercentRH=100*mix.vapourRH;
  Real condensateMg=1e6*mix.liquid "Milligrams per kilogram of dry air";
  Real enthalpyResidual=mix.hCheck-mix.h;
  V.BoxView coldPort(x=-0.78,y=0.24,length=0.12,height=0.18,depth=0.05,color={64,155,221});
  V.BoxView warmPort(x=-0.78,y=-0.24,length=0.12,height=0.18,depth=0.05,color={230,138,77});
  V.RodView inputs[2](A={{-0.72,0.24,0},{-0.72,-0.24,0}},each B={0,0,0},
    each radius=0.025,color={{107,151,185},{183,125,90}});
  V.BoxView mixer(x=0.05,y=0,length=0.17,height=0.19,depth=0.07,color={153,171,194});
  V.ProcessViews.Strip outlet(x=0.13,y=0,span=0.55,width=0.13,value=(mix.T-278.15)/30);
  V.ProcessViews.Gauge fog(x=0.82,y=-0.25,height=0.52,width=0.12,
    fraction=noEvent(min(1,condensateMg/2200)));
  V.ProcessViews.Strip coldShare(x=-0.71,y=0.42,span=0.58*(1-mix.f),width=0.055,value=0);
  V.ProcessViews.Strip warmShare(x=-0.71,y=-0.42,span=0.58*mix.f,width=0.055,value=1);
  annotation(experiment(StopTime=1,Interval=0.001,Tolerance=1e-9));
end FogMixingLive;
