within ;
model Probe
  parameter Real c(unit="mol/m3")=1, T(unit="K")=300, area(unit="m2")=1e-8;
  parameter Real molarMass(unit="kg/mol")=.004002602, theta(unit="K")=0;
  Real j(unit="mol/s"),e(unit="W");
equation
  (j,e)=Sollab.Fluids.molecularFlux(c,T,area,molarMass,theta);
end Probe;
