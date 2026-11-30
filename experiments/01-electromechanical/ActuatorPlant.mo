model ActuatorPlant
  "Voltage-driven linear actuator with inductance, spring and damping"
  parameter Modelica.Units.SI.Resistance R=2;
  parameter Modelica.Units.SI.Inductance L=0.5;
  parameter Modelica.Units.SI.ElectricalForceConstant k=3;
  parameter Modelica.Units.SI.Mass m=1;
  parameter Modelica.Units.SI.TranslationalSpringConstant c=20;
  parameter Modelica.Units.SI.TranslationalDampingConstant d=1.2;
  input Modelica.Units.SI.Voltage u(start=0);
  output Modelica.Units.SI.Position y=mass.s;
  Modelica.Units.SI.Velocity w=mass.v;
  Modelica.Units.SI.Current i=coil.i;
  Modelica.Blocks.Sources.RealExpression command(y=u);
  Modelica.Electrical.Analog.Sources.SignalVoltage source;
  Modelica.Electrical.Analog.Basic.Resistor resistor(R=R);
  Modelica.Electrical.Analog.Basic.Inductor coil(L=L, i(start=0, fixed=true));
  Modelica.Electrical.Analog.Basic.TranslationalEMF motor(k=k);
  Modelica.Electrical.Analog.Basic.Ground ground;
  Modelica.Mechanics.Translational.Components.Mass mass(
    m=m, s(start=0, fixed=true), v(start=0, fixed=true));
  Modelica.Mechanics.Translational.Components.Spring spring(c=c, s_rel0=0);
  Modelica.Mechanics.Translational.Components.Damper damper(d=d);
  Modelica.Mechanics.Translational.Components.Fixed fixed;
equation
  connect(command.y, source.v);
  connect(source.p, resistor.p);
  connect(resistor.n, coil.p);
  connect(coil.n, motor.p);
  connect(motor.n, source.n);
  connect(source.n, ground.p);
  connect(motor.flange, mass.flange_a);
  connect(mass.flange_b, spring.flange_b);
  connect(mass.flange_b, damper.flange_b);
  connect(spring.flange_a, fixed.flange);
  connect(damper.flange_a, fixed.flange);
end ActuatorPlant;
