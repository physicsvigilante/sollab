model GasSpring "Ruchardt thermal-mechanical oscillator: piston under gravity on IdealGasCylinder with ThermalConductor heat leak"
  import SI = Modelica.Units.SI;

  parameter SI.Mass M = 2.0 "Piston mass";
  parameter SI.Acceleration g = 9.81 "Gravitational acceleration";
  parameter SI.AmountOfSubstance n = 0.05 "Gas amount of substance";
  parameter SI.MolarHeatCapacity R = 8.314462618 "Universal gas constant";
  parameter Real gamma = 5.0 / 3.0 "Heat capacity ratio (5/3 monatomic, 7/5 diatomic)";
  parameter SI.Area A = 0.002 "Cylinder cross-sectional area";
  parameter SI.Temperature T0 = 300.0 "Thermal bath and equilibrium gas temperature";
  parameter SI.AbsolutePressure p_amb = 101325.0 "Ambient atmospheric pressure";
  parameter SI.ThermalConductance G = 5.0 "Gas-to-bath thermal conductance";
  parameter SI.Position x0 = 0.0 "Initial upward piston displacement from equilibrium";
  parameter SI.Velocity v0 = 0.0 "Initial piston velocity";

  final parameter SI.MolarHeatCapacity C_v = R / (gamma - 1.0);
  final parameter SI.AbsolutePressure p0 = p_amb + M * g / A "Equilibrium absolute pressure";
  final parameter SI.Volume V0 = n * R * T0 / p0 "Equilibrium gas volume";

  inner PlanarMechanics.PlanarWorld planarWorld(
    constantGravity = {0.0, -g},
    enableAnimation = false);
  PlanarMechanics.Parts.Fixed frameBase(r = {0.0, 0.0}, phi = 0.0);
  PlanarMechanics.Joints.Prismatic guide(
    r = {0.0, 1.0},
    useFlange = true,
    animate = false,
    s(start = x0, fixed = true),
    v(start = v0, fixed = true),
    stateSelect = StateSelect.always);
  PlanarMechanics.Parts.Body piston(m = M, I = 1e-4, animate = false);

  Modelica.Mechanics.Translational.Components.Fixed cylBase(s0 = 0.0);
  Sollab.Thermo.IdealGasCylinder gas(
    n = n, C_v = C_v, R = R, A = A, V_0 = V0, s_0 = 0.0,
    e = 1, p_amb = p_amb, T(start = T0, fixed = true));
  Modelica.Thermal.HeatTransfer.Components.ThermalConductor leak(G = G);
  Modelica.Thermal.HeatTransfer.Sources.FixedTemperature bath(T = T0);

equation
  connect(frameBase.frame, guide.frame_a);
  connect(guide.frame_b, piston.frame_a);
  connect(cylBase.flange, gas.flange_a);
  connect(gas.flange_b, guide.flange_a);
  connect(gas.heatPort, leak.port_a);
  connect(leak.port_b, bath.port);
end GasSpring;
