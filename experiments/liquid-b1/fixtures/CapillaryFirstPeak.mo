model CapillaryFirstPeak
  import SI = Modelica.Units.SI;
  parameter SI.Radius radius=0.0008;
  parameter SI.Angle theta=0;
  parameter SI.DynamicViscosity wallOnly=0.00185795947;
  parameter SI.DynamicViscosity controlViscosity=0;
  parameter Real controlPickup=1;
  Sollab.Fluids.CapillaryColumn tube[3](each r=radius, each theta=theta,
    mu={0.001,wallOnly,controlViscosity}, pickup={1,0,controlPickup});
  final parameter SI.Position x[3]={-0.019,0,0.019};
  Sollab.Visualizers.ProcessViews.Vessel view[3](x=x, each height=0.055,
    each width=0.008, each t=0.00045, T={293.15,299.15,307.15},
    level={noEvent(max(0,tube[i].h)) for i in 1:3});
  Sollab.Visualizers.BoxView equilibriumMark[3](x=x+fill(0.0058,3),
    y=tube.equilibrium,each length=0.002,each height=0.00042,each depth=0.001,
    each color={230,230,230});
  SI.Energy lost[3](each start=0, each fixed=true);
  SI.Energy balance[3];
equation
  for i in 1:3 loop
    der(lost[i])=tube[i].dissipation;
    balance[i]=tube[i].kinetic+tube[i].potential+lost[i]
      - tube[i].equilibrium*tube[i].rho*tube[i].g*tube[i].A*tube[i].h;
  end for;
  annotation(experiment(StopTime=0.65,Interval=0.0002,Tolerance=1e-9));
end CapillaryFirstPeak;
