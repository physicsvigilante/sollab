within Sollab.Fluids;
function fittingLoad "Fluid force and moment on a stationary planar two-port fitting"
  import SI = Modelica.Units.SI;
  input SI.MassFlowRate rate "Positive mass rate from inlet to outlet";
  input SI.Density rho "Common density";
  input SI.Area A1 "Inlet flow area";
  input SI.Area A2 "Outlet flow area";
  input SI.Pressure p1 "Inlet static pressure relative to exterior";
  input SI.Pressure p2 "Outlet static pressure relative to exterior";
  input Real e1[2] "Unit vector along incoming flow";
  input Real e2[2] "Unit vector along outgoing flow";
  input SI.Position r1[2] "Inlet centre minus moment reference";
  input SI.Position r2[2] "Outlet centre minus moment reference";
  output SI.Force force[2] "Load on fitting";
  output SI.Torque moment "Counterclockwise about reference";
  output SI.Force inlet[2] "Equivalent inlet contribution";
  output SI.Force outlet[2] "Equivalent outlet contribution";
algorithm
  assert(rate > 0 and rho > 0 and A1 > 0 and A2 > 0,
    "Positive rate, density and areas required");
  assert(abs(e1*e1 - 1) <= 1e-10 and abs(e2*e2 - 1) <= 1e-10,
    "Both downstream directions must be unit vectors");
  inlet := (p1*A1 + rate*(rate/(rho*A1)))*e1;
  outlet := -(p2*A2 + rate*(rate/(rho*A2)))*e2;
  force := inlet + outlet;
  moment := (r1[1]*inlet[2] - r1[2]*inlet[1])
          + (r2[1]*outlet[2] - r2[2]*outlet[1]);
  annotation(Documentation(info="<html>
<p>Steady incompressible plug flow normal to two uniform sections in a
horizontal plane. Use the same axes for all vectors. Both directions point
downstream, including at the inlet. Use static gauge pressures referred to
one uniform exterior. No in-plane body forces or stored momentum changes.</p>
<p>Apply the resultant and moment once at the reference or apply the two
contributions separately at the centres. The restraining force and torque
have opposite signs. The caller supplies the hydraulic state. Check sensitivity
near cancellation. Excludes moving boundaries and nonuniform velocity profiles.
See Sollab.Examples.Momentum.Bend.</p></html>"));
end fittingLoad;
