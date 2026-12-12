within Sollab.Fluids;
model CapillaryColumn "Vertical wetting tube with entrance inertia and dissipative pickup"
  import SI=Modelica.Units.SI;
  import M=Modelica.Mechanics.Translational;
  constant Real pi=Modelica.Constants.pi;
  parameter SI.Radius r=0.0008;
  parameter SI.Density rho=1000;
  parameter SI.SurfaceTension sigma=0.072;
  parameter SI.Angle theta=0;
  parameter SI.Acceleration g=9.81;
  parameter SI.DynamicViscosity mu=0.001;
  parameter SI.Length entrance=r "Added inertance length";
  parameter Real pickup(min=0)=1 "Zero for reversible exchange";
  parameter SI.Length h0=0;
  final parameter SI.Area A=pi*r^2;
  final parameter SI.Length equilibrium=2*sigma*cos(theta)/(rho*g*r);
  M.Components.Fixed bath;
  M.Components.Spring head(c=rho*g*A);
  M.Sources.ConstantForce suction(f_constant=2*pi*r*sigma*cos(theta));
  M.Sources.Force drag;
  M.Interfaces.Flange_a load "Optional external force at column height";
  SI.Position h(start=h0,fixed=true);
  SI.Velocity v(start=0,fixed=true);
  SI.Energy kinetic=0.5*rho*A*(h+entrance)*v^2;
  SI.Energy potential=0.5*head.c*h^2;
  SI.Power dissipation=8*pi*mu*h*v^2+0.5*pickup*rho*A*abs(v)^3;
protected
  M.Sources.Force inertia;
equation
  assert(r>0 and rho>0 and g>0 and sigma>0 and mu>=0 and entrance>0 and
    theta>=0 and theta<pi/2 and pickup>=0 and h0>=0,"Invalid wetting column parameters");
  assert(noEvent(h>=-1e-10 and h+entrance>0),"Column left wetted domain");
  connect(bath.flange,head.flange_a);
  connect(head.flange_b,load);
  connect(drag.flange,load);
  connect(suction.flange,load);
  connect(inertia.flange,load);
  h=load.s;
  der(h)=v;
  drag.f=-8*pi*mu*h*v;
  inertia.f=-rho*A*((h+entrance)*der(v)+0.5*v*v+0.5*pickup*v*abs(v));
  annotation(Documentation(info="<html>Uniform tube fed from a large bath. Fixed contact angle,
  plug inertia, quasi-steady viscous loss. The half-square term follows from differentiating
  kinetic energy. Pickup is a modelling choice. No dry re-entry, contact hysteresis or overflow.</html>"));
end CapillaryColumn;
