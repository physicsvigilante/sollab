
model CoupledCoils
  "Linear coupled windings, isolated resistive loops, no saturation or core loss"
  parameter Modelica.Units.SI.Voltage V = 4.7;
  parameter Modelica.Units.SI.Resistance Rp = 1.3;
  parameter Modelica.Units.SI.Resistance Rs = 2.6;
  parameter Modelica.Units.SI.Inductance Lp = 0.46;
  parameter Modelica.Units.SI.Inductance Ls = 0.27;
  parameter Real k(unit="1") = 0.6;

  Modelica.Electrical.Analog.Sources.ConstantVoltage supply(V=V);
  Modelica.Electrical.Analog.Basic.Resistor primary(R=Rp);
  Modelica.Electrical.Analog.Basic.Resistor secondary(R=Rs);
  // Isolated two-ground wiring follows physlab E4_TransformerRectifier.
  Modelica.Electrical.Analog.Basic.Transformer coils(
    L1=Lp, L2=Ls, M=k*sqrt(Lp*Ls),
    i1(start=0, fixed=true), i2(start=0, fixed=true));
  Modelica.Electrical.Analog.Basic.Ground primaryGround;
  Modelica.Electrical.Analog.Basic.Ground secondaryGround;
equation
  connect(supply.p, primary.p);
  connect(primary.n, coils.p1);
  connect(supply.n, primaryGround.p);
  connect(coils.n1, primaryGround.p);
  connect(coils.p2, secondary.p);
  connect(coils.n2, secondaryGround.p);
  connect(secondary.n, secondaryGround.p);
end CoupledCoils;
