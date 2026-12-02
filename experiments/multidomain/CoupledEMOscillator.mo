model CoupledEMOscillator "Mass-spring conducting rod coupled via TranslationalEMF to a series RLC circuit"
  import SI = Modelica.Units.SI;

  parameter SI.Mass m = 1.0 "Rod mass";
  parameter SI.TranslationalSpringConstant k_s = 16.0 "Wall spring stiffness";
  parameter SI.TranslationalDampingConstant c_m = 0.0 "Mechanical viscous damping";
  parameter SI.MagneticFluxDensity B = 0.5 "Uniform magnetic field";
  parameter SI.Length ell = 1.0 "Active rod length";
  parameter SI.Inductance L_c = 0.25 "Circuit inductance";
  parameter SI.Capacitance C = 0.25 "Circuit capacitance";
  parameter SI.Resistance R = 0.0 "Series circuit resistance";
  parameter SI.Position x0 = 1.0 "Initial rod displacement";
  parameter SI.Velocity v0 = 0.0 "Initial rod velocity";
  parameter SI.Voltage vc0 = 0.0 "Initial capacitor voltage";
  parameter SI.Current i0 = 0.0 "Initial inductor current";
  parameter SI.HeatCapacity C_cal = 1.0 "Calorimeter heat capacity";
  parameter SI.Temperature T0 = 300.0 "Initial calorimeter temperature";

  Modelica.Mechanics.Translational.Components.Fixed wall(s0 = 0.0);
  Modelica.Mechanics.Translational.Components.Spring spring(c = k_s, s_rel0 = 0.0);
  Modelica.Mechanics.Translational.Components.Damper damper(d = c_m, useHeatPort = true);
  Modelica.Mechanics.Translational.Components.Mass rod(
    m = m,
    s(start = x0, fixed = true),
    v(start = v0, fixed = true));
  Modelica.Electrical.Analog.Basic.TranslationalEMF emf(k = B * ell);
  Modelica.Electrical.Analog.Basic.Resistor res(R = R, useHeatPort = true);
  Modelica.Electrical.Analog.Basic.Inductor ind(L = L_c, i(start = i0, fixed = true));
  Modelica.Electrical.Analog.Basic.Capacitor cap(C = C, v(start = vc0, fixed = true));
  Modelica.Electrical.Analog.Basic.Ground gnd;
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor cal(
    C = C_cal,
    T(start = T0, fixed = true));

equation
  connect(wall.flange, spring.flange_a);
  connect(spring.flange_b, rod.flange_a);
  connect(wall.flange, damper.flange_a);
  connect(damper.flange_b, rod.flange_a);
  connect(rod.flange_b, emf.flange);
  connect(emf.p, res.p);
  connect(res.n, ind.p);
  connect(ind.n, cap.p);
  connect(cap.n, emf.n);
  connect(emf.n, gnd.p);
  connect(res.heatPort, cal.port);
  connect(damper.heatPort, cal.port);
end CoupledEMOscillator;
