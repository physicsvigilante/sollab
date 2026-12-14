within Sollab.Fluids;
model SharedBuoyancy1D "Hydrostatic loads on guided upright prisms sharing one liquid"
  import SI = Modelica.Units.SI;
  parameter Integer n(min=1)=2;
  parameter SI.Area A;
  parameter SI.Area B[n];
  parameter SI.Length H[n];
  parameter SI.Height rim;
  parameter SI.Density rho=1000;
  parameter SI.Acceleration g=Modelica.Constants.g_n;
  input SI.Volume V "Liquid volume supplied by the assembly";
  Modelica.Mechanics.Translational.Interfaces.Flange_b flange[n]
    "s is bottom clearance, positive upward";
  SI.Height h;
  SI.Length d[n];
  Boolean wet[n],covered[n];
  Boolean belowRim;
  SI.Force lift[n] "Upward force on each body";
  SI.Energy potential "Liquid gravitational energy relative to floor";
equation
  assert(rho > 0 and g > 0 and rim > 0,"Positive density, gravity and rim required");
  (h,d) = sharedLevel(A,V,B,H,flange.s);
  for i in 1:n loop
    wet[i] = h > flange[i].s;
    covered[i] = h >= flange[i].s+H[i];
  end for;
  belowRim = h < rim;
  assert(belowRim,"Shared tank rim reached");
  lift = rho*g*(B .* d);
  flange.f = -lift;
  potential = rho*g*(A*h^2/2-sum(B[i]*d[i]*(flange[i].s+d[i]/2) for i in 1:n));
  annotation(Documentation(info="<html><p>Connect one zero-length mass or bottom datum per flange.
Supply weight, constraints and initial conditions externally. Require water access below
each base and non-overlapping footprints. V excludes displacement. Changing V supplies
hydrostatic power rho*g*h*der(V). No port momentum, overflow, added mass, slosh,
drag, entry impulse, bed reaction or sealed-base suction. Quasi-static liquid even
when bodies move. Locate threshold crossings separately when timing matters.</p></html>"));
end SharedBuoyancy1D;
