model Irodov2167
  import SI = Modelica.Units.SI;
  import T = Modelica.Mechanics.Translational;
  import V = Sollab.Visualizers;
  parameter SI.Length L=0.110;
  parameter SI.Radius radius=0.00001;
  parameter SI.SurfaceTension sigma=0.073;
  parameter SI.Angle theta=0;
  parameter SI.DynamicViscosity viscosity=0.001;
  constant SI.AbsolutePressure p0=101325;
  constant SI.Temperature temperature=293.15;
  constant SI.MolarHeatCapacity gasConstant=Modelica.Constants.R;
  final parameter SI.Area A=Modelica.Constants.pi*radius^2;
  final parameter SI.Pressure suction=2*sigma*cos(theta)/radius;
  final parameter SI.Length exactDepth=L*suction/(p0+suction);
  parameter SI.Length middleDepth=exactDepth;
  parameter SI.Length depth[3]={0.007,middleDepth,0.022};
  final parameter SI.Position x[3]={-0.54,0,0.54};
  constant Real visualScale=10;

  Sollab.Fluids.CapillaryColumn water[3](each r=radius, each sigma=sigma,
    each theta=theta, each mu=viscosity);
  Sollab.Thermo.IdealGasCylinder air[3](each n=p0*A*L/(gasConstant*temperature),
    each C_v=2.5*gasConstant,each R=gasConstant,each A=A,each V_0=A*L,
    each s_0=L,each e=1, each p_amb=p0,each V_min=1e-15);
  T.Components.Fixed cap[3](each s0=L);
  Modelica.Thermal.HeatTransfer.Sources.FixedTemperature bath(each T=temperature);
  T.Sources.ConstantForce immersion[3](f_constant={A*water[i].rho*water[i].g*depth[i] for i in 1:3});
  SI.Position level[3]=water.h-depth "Meniscus height relative to the bath";

  V.BoxView wallLeft[3](x=x-fill(0.065,3),y=visualScale*(fill(L/2,3)-depth),
    each length=0.009,each height=visualScale*L,each depth=0.035,each color={156,187,214});
  V.BoxView wallRight[3](x=x+fill(0.065,3),y=visualScale*(fill(L/2,3)-depth),
    each length=0.009,each height=visualScale*L,each depth=0.035,each color={156,187,214});
  V.BoxView lid[3](x=x,y=visualScale*(fill(L,3)-depth),
    each length=0.14,each height=0.014,each depth=0.04,each color={156,187,214});
  V.ProcessViews.Strip liquid[3](x=x,y=-visualScale*depth,each vertical=true,
    span={visualScale*noEvent(max(0,water[i].h)) for i in 1:3},each width=0.121,each value=0);
  V.BoxView meniscus[3](x=x,y=visualScale*level,each length=0.121,each height=0.009,
    each depth=0.042,each color={85,204,250});
  V.BoxView bathLevel(x=0,y=0,length=1.65,height=0.008,depth=0.015,
    centerLocal={0,0,-0.025},color={244,191,77});
equation
  for i in 1:3 loop
    connect(water[i].load,air[i].flange_a);
    connect(water[i].load,immersion[i].flange);
    connect(cap[i].flange,air[i].flange_b);
    connect(bath.port,air[i].heatPort);
  end for;
  annotation(experiment(StopTime=9,Interval=0.003,Tolerance=1e-9));
end Irodov2167;
