model KickedPistonLive
  import SI=Modelica.Units.SI;
  import V=Sollab.Visualizers;
  parameter SI.Velocity kick=1;
  parameter Real damping(unit="N.s/m")=20;
  parameter Real gamma=1.4;
  constant SI.Mass mass=14;
  constant SI.Area area=0.01;
  constant SI.Length initialHeight=0.5;
  constant SI.Acceleration g=9.81;
  Piston.Run gasHeat[2](each m=mass,each A=area,each h=initialHeight,each amb=0,
    each p0=mass*g/area,each loadF=mass*g,each kick=kick,each d=damping,
    each gamma=gamma,recycle={true,false});
  final parameter SI.Position x[2]={-0.48,0.48};
  SI.Position displayHeight[2]=fill(initialHeight,2)+2*gasHeat.x;
  Real displacementMm[2]=1000*gasHeat.x;
  SI.Energy dissipated[2](each start=0,each fixed=true);
  SI.Energy balance[2]={0.5*mass*(gasHeat[i].v^2-kick^2)+mass*g*gasHeat[i].x
    +gasHeat[i].gas.n*gasHeat[i].gas.C_v*(gasHeat[i].temp-gasHeat[i].T0)
    +(if i==1 then 0 else dissipated[i]) for i in 1:2};
  V.ProcessViews.Vessel view[2](x=x,each height=0.78,each width=0.28,each t=0.014,
    level=displayHeight,T=gasHeat.temp,each cold=285,each hot=340);
  V.BoxView piston[2](x=x,y=displayHeight,each length=0.28,each height=0.028,
    each depth=0.04,each color={218,188,124});
  V.BoxView initialMark[2](x=x+fill(0.18,2),each y=initialHeight,each length=0.052,
    each height=0.009,each depth=0.024,each color={223,208,162});
equation
  for i in 1:2 loop
    der(dissipated[i])=damping*gasHeat[i].v^2;
  end for;
  annotation(experiment(StopTime=14,Interval=0.005,Tolerance=1e-9));
end KickedPistonLive;
