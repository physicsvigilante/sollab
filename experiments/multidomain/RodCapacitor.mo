model RodCapacitor "Conducting rod on frictionless rails with capacitor and small series resistance"
  import SI = Modelica.Units.SI;

  parameter SI.Mass m = 0.5 "Mass of conducting rod";
  parameter SI.MagneticFluxDensity B = 1.2 "Uniform perpendicular magnetic field";
  parameter SI.Length L = 0.5 "Rail spacing / rod active length";
  parameter SI.Capacitance C = 1.0 "Load capacitance";
  parameter SI.Resistance R = 0.5 "Series circuit resistance";
  parameter SI.Velocity v0 = 4.0 "Initial rod velocity";
  parameter SI.Voltage vc0 = 0.0 "Initial capacitor voltage";
  parameter SI.HeatCapacity C_cal = 1.0 "Calorimeter heat capacity for Joule heat readout";
  parameter SI.Temperature T0 = 300.0 "Initial calorimeter temperature";

  Modelica.Mechanics.Translational.Components.Mass rod(
    m = m,
    s(start = 0.0, fixed = true),
    v(start = v0, fixed = true));
  Modelica.Electrical.Analog.Basic.TranslationalEMF emf(k = B * L);
  Modelica.Electrical.Analog.Basic.Resistor res(R = R, useHeatPort = true);
  Modelica.Electrical.Analog.Basic.Capacitor cap(
    C = C,
    v(start = vc0, fixed = true));
  Modelica.Electrical.Analog.Basic.Ground gnd;
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor cal(
    C = C_cal,
    T(start = T0, fixed = true));

equation
  connect(rod.flange_b, emf.flange);
  connect(emf.p, res.p);
  connect(res.n, cap.p);
  connect(cap.n, emf.n);
  connect(emf.n, gnd.p);
  connect(res.heatPort, cal.port);
end RodCapacitor;
