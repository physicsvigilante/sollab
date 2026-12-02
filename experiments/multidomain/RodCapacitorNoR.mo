model RodCapacitorNoR "Resistor-free probe: emf directly across capacitor (R = 0 structurally)"
  import SI = Modelica.Units.SI;
  parameter SI.Mass m = 0.5;
  parameter SI.MagneticFluxDensity B = 1.2;
  parameter SI.Length L = 0.5;
  parameter SI.Capacitance C = 1.0;
  parameter SI.Velocity v0 = 4.0;
  parameter SI.Voltage vc0 = 0.0;

  Modelica.Mechanics.Translational.Components.Mass rod(
    m = m, s(start = 0.0, fixed = true), v(start = v0, fixed = true));
  Modelica.Electrical.Analog.Basic.TranslationalEMF emf(k = B * L);
  Modelica.Electrical.Analog.Basic.Capacitor cap(C = C, v(start = vc0, fixed = true));
  Modelica.Electrical.Analog.Basic.Ground gnd;
equation
  connect(rod.flange_b, emf.flange);
  connect(emf.p, cap.p);
  connect(cap.n, emf.n);
  connect(emf.n, gnd.p);
end RodCapacitorNoR;
