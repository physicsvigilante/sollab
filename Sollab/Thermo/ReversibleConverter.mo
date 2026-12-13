within Sollab.Thermo;
model ReversibleConverter
  "Cycle-averaged reversible conversion with fixed entropy displacement"
  import SI = Modelica.Units.SI;
  extends Modelica.Mechanics.Rotational.Interfaces.PartialElementaryOneFlangeAndSupport2;

  parameter Real k(unit="J/(K.rad)") "Positive entropy transferred per radian";
  Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a a "Positive j draws heat here"
    annotation(Placement(transformation(extent={{-70,90},{-50,110}})));
  Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a b "Positive j rejects heat here"
    annotation(Placement(transformation(extent={{50,90},{70,110}})));
  SI.AngularVelocity w "Shaft speed relative to housing";
  Real j(unit="W/K") "Entropy current from a to b";
  SI.Power power "Mechanical power delivered across shaft and housing";
equation
  assert(k > 0, "Entropy displacement must be positive");
  assert(a.T > 0 and b.T > 0, "Converter requires positive absolute temperatures");
  w = der(flange.phi - phi_support);
  j = k*w;
  a.Q_flow = a.T*j;
  b.Q_flow = -b.T*j;
  flange.tau = -k*(a.T - b.T);
  power = -flange.tau*w;

  annotation(Icon(graphics={
    Rectangle(extent={{-80,80},{80,-80}},lineColor={54,70,89},fillColor={245,248,250},fillPattern=FillPattern.Solid),
    Line(points={{-60,100},{-60,0},{60,0},{60,100}},color={185,60,35},thickness=1),
    Line(points={{0,0},{100,0}},color={54,70,89},thickness=2),
    Ellipse(extent={{-35,35},{35,-35}},lineColor={54,70,89},fillColor={235,197,97},fillPattern=FillPattern.Solid),
    Text(extent={{-140,-45},{140,-75}},textString="%name",textColor={0,0,160})}),
    Documentation(info="<html>
<p>Positive relative rotation carries entropy from a to b. Either port may be hotter.
The net heat input equals delivered mechanical power. At rest heat flow and power
vanish even when torque is finite. The housing is grounded by default. With
useSupport=true connect support and count its reaction power as well.</p>
<p>Supply thermal boundaries and a mechanically well-posed load or speed source.
Fixed temperatures with only an imposed torque can leave speed undetermined.
A prescribed speed with a linear rejection conductance G requires |j| &lt; G
for finite positive steady rejection temperature. Thermal storage can delay runaway.</p>
<p>The ideal core stores no heat or momentum and has no internal dissipation.
Add storage, contacts, losses and controls externally. It describes cycle averages
under an assumed entropy throughput. It cannot determine whether a particular piston
cycle can pump heat or clear compression. See Sollab.Examples.Conversion.Cycle.</p>
</html>"));
end ReversibleConverter;
