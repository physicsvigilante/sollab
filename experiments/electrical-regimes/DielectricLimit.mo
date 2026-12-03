
model DielectricLimit
  "Lumped linear capacitance with a specified uniform-field voltage limit"
  parameter Modelica.Units.SI.Voltage V = 9.0;
  parameter Modelica.Units.SI.Voltage rating = 6.5;
  parameter Modelica.Units.SI.Resistance R = 4.2;
  parameter Modelica.Units.SI.Capacitance C = 0.35;

  Modelica.Electrical.Analog.Sources.ConstantVoltage supply(V=V);
  Modelica.Electrical.Analog.Basic.Resistor load(R=R);
  Modelica.Electrical.Analog.Basic.Capacitor capacitor(
    C=C, v(start=0, fixed=true));
  Modelica.Electrical.Analog.Basic.Ground ground;
equation
  connect(supply.p, load.p);
  connect(load.n, capacitor.p);
  connect(capacitor.n, ground.p);
  connect(supply.n, ground.p);
  when abs(capacitor.v) >= rating then
    terminate("Dielectric voltage limit reached");
  end when;
end DielectricLimit;
