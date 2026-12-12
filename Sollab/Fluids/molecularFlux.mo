within Sollab.Fluids;
function molecularFlux "One-way molecular effusion and translational kinetic power"
  import SI=Modelica.Units.SI;
  import Modelica.Constants.R;
  input Real c(unit="mol/m3") "Donor molar concentration of this species";
  input SI.Temperature T "Donor temperature";
  input SI.Area area "Total open area of sparse thin pores in free molecular flow";
  input SI.MolarMass molarMass;
  input SI.TemperatureDifference theta=0 "Total kinetic energy cutoff per mole divided by R";
  output Real j(unit="mol/s") "One-way molar flow";
  output SI.Power e "One-way translational kinetic power";
protected
  Real x;
algorithm
  assert(c>=0 and T>0 and area>0 and molarMass>0 and theta>=0,
    "Invalid flux inputs: require c >= 0, T > 0, area > 0, molarMass > 0 and theta >= 0");
  x := theta/T;
  j := area*c*sqrt(R*T/(2*Modelica.Constants.pi*molarMass))*(1+x)*exp(-x);
  e := j*R*T*(1+x+1/(1+x));
  annotation(Documentation(info="<html>
<p>Local equilibrium Maxwellian at rest. Each pore is much thinner than its diameter,
which must be much smaller than the mean free path. The optional ideal selector acts
on total translational kinetic energy. A normal-energy barrier has a different law.</p>
<p>For passive exchange use the same area and cutoff in both directions.
Subtract molar and energy rates separately. Internal modes and enthalpy reference
offsets are excluded. Without selection each mole crossing carries 2 R T.
See Sollab.Examples.Effusion for monatomic storage and energy accounting.</p>
</html>"));
end molecularFlux;
