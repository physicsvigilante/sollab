model RCProbe
  Modelica.Electrical.Analog.Sources.ConstantVoltage supply(V=1);
  Modelica.Electrical.Analog.Basic.Resistor resistor(R=2);
  Modelica.Electrical.Analog.Basic.Capacitor capacitor(C=0.5, v(start=0, fixed=true));
  Modelica.Electrical.Analog.Basic.Ground ground;
  output Real v(unit="V") = capacitor.v;
equation
  connect(supply.p, resistor.p);
  connect(resistor.n, capacitor.p);
  connect(capacitor.n, supply.n);
  connect(supply.n, ground.p);
end RCProbe;
