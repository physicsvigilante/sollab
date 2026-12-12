within Sollab.Fluids;
model LiquidColumn "Variable plug inertia at a fixed inlet of constant area"
  import SI=Modelica.Units.SI;
  parameter SI.Area area "Uniform flow section";
  parameter SI.Density rho=1000;
  parameter SI.Length entrance=0 "Additional inertance length";
  parameter Real pickup(min=0)=1 "Passive exchange loss coefficient";
  parameter SI.Length h0=0 "Initial wetted length";
  parameter SI.Velocity v0=0 "Positive into the tube";
  Modelica.Mechanics.Translational.Interfaces.Flange_a flange
    "Position is wetted length. Positive force drives filling";
  SI.Length h(start=h0,fixed=true);
  SI.Velocity v(start=v0,fixed=true);
  SI.Energy kinetic=0.5*lineDensity*(h+entrance)*v^2;
  SI.Power loss=0.5*pickup*lineDensity*abs(v)^3;
protected
  function checkedLineDensity "Check before the solver divides by initial inertia"
    input SI.Density density;
    input SI.Area section;
    input SI.Length seed;
    input SI.Length extra;
    input Real coefficient;
    output Real result(unit="kg/m");
  algorithm
    assert(section>0 and density>0 and extra>=0 and seed>=0 and seed+extra>0,
      "LiquidColumn needs positive density, area and initial inertia, and nonnegative lengths");
    assert(coefficient>=0,"Invalid wetting column parameters: LiquidColumn needs nonnegative pickup");
    result:=density*section;
    annotation(Inline=false);
  end checkedLineDensity;
  final parameter Real lineDensity(unit="kg/m")=checkedLineDensity(rho,area,h0,entrance,pickup);
equation
  assert(noEvent(h>=-1e-10 and h+entrance>0),"LiquidColumn left its wetted domain");
  h=flange.s;
  der(h)=v;
  flange.f=lineDensity*((h+entrance)*der(v)+0.5*v*v+0.5*pickup*v*abs(v));
  annotation(Documentation(info="<html><p>Apply gravity, wall resistance, surface and external
  forces separately at the flange. The power entering the flange equals the rate of
  change of kinetic energy plus loss. The half-square term accounts for changing
  inertia on both filling and emptying. Pickup specifies a closure, not a universal
  entrance coefficient. Supply either an initial seed or an entrance length.</p>
  <p>One uniform incompressible plug relative to a stationary inlet. Stop before
  dry-out or overflow. No taper, contact-line model, bath motion or wave propagation.</p></html>"));
end LiquidColumn;
