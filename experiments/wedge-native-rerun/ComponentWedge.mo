model ComponentWedge
  "Two native MSL masses, spring and constant gravity loads; reduced taut-rope coordinate"
  parameter Real m1(unit="kg")=2;
  parameter Real m2(unit="kg")=1.5;
  parameter Real theta(unit="rad")=Modelica.Constants.pi/6;
  parameter Real k(unit="N/m")=12;
  parameter Real g(unit="m/s2")=9.81;
  Modelica.Mechanics.Translational.Components.Fixed anchor;
  Modelica.Mechanics.Translational.Components.Spring spring(c=k,s_rel0=0);
  Modelica.Mechanics.Translational.Components.Mass inclineMass(
    m=m1,s(start=0,fixed=true),v(start=0,fixed=true));
  Modelica.Mechanics.Translational.Components.Mass hangingMass(
    m=m2,s(start=0,fixed=false),v(start=0,fixed=false));
  Modelica.Mechanics.Translational.Sources.ConstantForce slopeWeight(f_constant=-m1*g*sin(theta));
  Modelica.Mechanics.Translational.Sources.ConstantForce hangingWeight(f_constant=m2*g);
  output Real q(unit="m")=inclineMass.s;
  output Real v(unit="m/s")=inclineMass.v;
  output Real a(unit="m/s2")=der(v);
  output Real tension(unit="N")=-hangingMass.flange_a.f;
  output Real springForce(unit="N")=spring.f;
  output Real kinetic(unit="J")=(m1*inclineMass.v^2+m2*hangingMass.v^2)/2;
  output Real springEnergy(unit="J")=k*spring.s_rel^2/2;
  output Real gravityPotential(unit="J")=m1*g*sin(theta)*inclineMass.s-m2*g*hangingMass.s;
  output Real energy(unit="J")=kinetic+springEnergy+gravityPotential;
equation
  connect(anchor.flange,spring.flange_a);
  connect(spring.flange_b,inclineMass.flange_a);
  connect(slopeWeight.flange,inclineMass.flange_a);
  // Positive coordinates are uphill and downward respectively. The direct
  // connection is the ideal unit-ratio rope constraint, not a pulley model.
  connect(inclineMass.flange_b,hangingMass.flange_a);
  connect(hangingWeight.flange,hangingMass.flange_b);
end ComponentWedge;
