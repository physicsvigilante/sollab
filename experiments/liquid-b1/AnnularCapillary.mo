model AnnularCapillary
  import SI=Modelica.Units.SI;
  import M=Modelica.Mechanics.Translational;
  import V=Sollab.Visualizers;
  parameter SI.Radius outerRadius=0.001;
  parameter SI.Radius innerRadius=0.00075;
  parameter SI.DynamicViscosity viscosity=0.001;
  parameter SI.SurfaceTension sigma=0.073;
  parameter SI.Angle theta=0;
  constant SI.Density rho=1000;
  constant SI.Acceleration g=9.81;
  constant Real pi=Modelica.Constants.pi;
  final parameter SI.Area area=pi*(outerRadius^2-innerRadius^2);
  final parameter Real annularFactor(unit="m4")=outerRadius^4-innerRadius^4
    -(outerRadius^2-innerRadius^2)^2/log(outerRadius/innerRadius);
  final parameter SI.Force capillaryForce=2*pi*(outerRadius+innerRadius)*sigma*cos(theta);
  final parameter SI.Length annularEquilibrium=capillaryForce/(rho*g*area);
  Sollab.Fluids.LiquidColumn annulus(rho=rho,area=area,entrance=outerRadius-innerRadius);
  M.Components.Fixed bath;
  M.Components.Spring weight(c=rho*g*area);
  M.Sources.ConstantForce capillary(f_constant=capillaryForce);
  M.Sources.Force wall;
  Sollab.Fluids.CapillaryColumn plain(r=outerRadius,sigma=sigma,theta=theta,mu=viscosity);
  Real heightMm[2]=1000*{plain.h,annulus.h};
  constant Real scale=13;
  constant Real widthScale=140;
  constant SI.Length pictureHeight=1.55;
  V.ProcessViews.Vessel plainView(x=-0.33,height=pictureHeight,width=2*widthScale*outerRadius,
    t=0.009,level=scale*plain.h,T=293.15);
  V.ProcessViews.Strip annularView[2](x={0.33-widthScale*(outerRadius+innerRadius)/2,
    0.33+widthScale*(outerRadius+innerRadius)/2},each y=0,each vertical=true,
    each width=widthScale*(outerRadius-innerRadius),each span=scale*annulus.h,each value=0.18);
  V.BoxView core(x=0.33,y=pictureHeight/2,length=2*widthScale*innerRadius,height=pictureHeight,
    depth=0.018,color={101,126,152});
  V.BoxView walls[2](x={0.33-widthScale*outerRadius,0.33+widthScale*outerRadius},
    each y=pictureHeight/2,each length=0.009,each height=pictureHeight,
    each depth=0.035,each color={171,194,213});
  V.BoxView ticks[2](x={-0.54,0.55},y=scale*{plain.equilibrium,annularEquilibrium},
    each length=0.065,each height=0.01,each depth=0.022,each color={237,199,92});
equation
  assert(innerRadius>0 and outerRadius>innerRadius,"Choose a positive annular gap");
  connect(bath.flange,weight.flange_a);
  connect(weight.flange_b,annulus.flange);
  connect(capillary.flange,annulus.flange);
  connect(wall.flange,annulus.flange);
  wall.f=-8*viscosity*area^2*annulus.h*annulus.v/(pi*annularFactor);
  annotation(experiment(StopTime=12,Interval=0.005,Tolerance=1e-9));
end AnnularCapillary;
