model WedgeSpringPulley
  parameter Real m1(unit="kg")=2;
  parameter Real m2(unit="kg")=1.5;
  parameter Real theta(unit="rad")=Modelica.Constants.pi/6;
  parameter Real k(unit="N/m")=12;
  parameter Real g(unit="m/s2")=9.81;
  Real q(unit="m",start=0,fixed=true) "Positive uphill and hanging mass downward";
  Real v(unit="m/s",start=0,fixed=true);
  Real a(unit="m/s2");
  Real tension(unit="N");
  Real springForce(unit="N") "Signed magnitude k*q";
  Real kinetic(unit="J");
  Real springEnergy(unit="J");
  Real gravityPotential(unit="J") "Change from release";
  Real energy(unit="J");
equation
  der(q)=v;
  der(v)=a;
  m1*a=tension-springForce-m1*g*sin(theta);
  m2*a=m2*g-tension;
  springForce=k*q;
  kinetic=(m1+m2)*v^2/2;
  springEnergy=k*q^2/2;
  gravityPotential=(m1*g*sin(theta)-m2*g)*q;
  energy=kinetic+springEnergy+gravityPotential;
end WedgeSpringPulley;
