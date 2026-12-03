model GasEngine "Gas-driven PlanarMechanics slider-crank heat engine with flywheel and crank-angle-gated hot/cold baths"
  import SI = Modelica.Units.SI;

  parameter SI.Length r_crank = 0.05 "Crank radius (r_crank < l_rod)";
  parameter SI.Length l_rod = 0.20 "Connecting-rod length";
  parameter SI.Angle theta0 = 0.0 "Initial crank angle (top-level seeding parameter)";
  parameter SI.AngularVelocity omega0 = 10.0 "Initial crank angular velocity (top-level seeding parameter)";
  parameter SI.Mass m_slider = 0.5 "Slider piston mass";
  parameter SI.Inertia J_fly = 2.5 "Flywheel rotational inertia";
  parameter SI.RotationalDampingConstant d_load = 1.0 "Viscous load damper on crank shaft";

  parameter SI.AmountOfSubstance n = 0.08 "Working gas amount of substance";
  parameter SI.MolarHeatCapacity R = 8.314462618 "Universal gas constant";
  parameter Real gamma = 5.0 / 3.0 "Heat capacity ratio";
  parameter SI.Area A = 0.01 "Cylinder cross-sectional area";
  parameter SI.Volume V_min = 0.001 "Clearance volume at TDC (theta = pi)";
  parameter SI.AbsolutePressure p_amb = 101325.0 "Ambient atmospheric pressure";
  parameter SI.Temperature T_h = 600.0 "Hot reservoir temperature";
  parameter SI.Temperature T_c = 300.0 "Cold reservoir temperature";
  parameter SI.Temperature T0 = 450.0 "Initial gas temperature";
  parameter SI.ThermalConductance G_max = 60.0 "Peak convective conductance to active bath";
  parameter Real k_gate = 6.0 "Smooth crank-angle valve steepness";

  final parameter SI.MolarHeatCapacity C_v = R / (gamma - 1.0);
  final parameter SI.Position s_tdc = l_rod - r_crank "Slider position at TDC (V = V_min)";
  final parameter SI.Position x0_open = r_crank * cos(theta0) + sqrt(l_rod^2 - (r_crank * sin(theta0))^2)
    "Closed-form open-branch initial slider position";
  final parameter SI.Angle beta0_open = -asin((r_crank / l_rod) * sin(theta0))
    "Closed-form open-branch initial connecting-rod angle";

  inner PlanarMechanics.PlanarWorld planarWorld(
    constantGravity = {0.0, 0.0},
    enableAnimation = false);

  PlanarMechanics.Parts.Fixed crankPivot(r = {0.0, 0.0}, phi = 0.0);
  PlanarMechanics.Joints.Revolute crank(
    useFlange = true,
    animate = false,
    phi(start = theta0, fixed = true),
    w(start = omega0, fixed = true),
    stateSelect = StateSelect.always);
  PlanarMechanics.Parts.FixedTranslation crankArm(r = {r_crank, 0.0}, animate = false);
  PlanarMechanics.Joints.Revolute crankPin(
    animate = false,
    phi(start = beta0_open - theta0, fixed = false));
  PlanarMechanics.Parts.FixedTranslation conRod(r = {l_rod, 0.0}, animate = false);
  PlanarMechanics.Joints.Revolute wristPin(
    animate = false,
    phi(start = -beta0_open, fixed = false));
  PlanarMechanics.Parts.Body slider(
    m = m_slider,
    I = 1e-4,
    animate = false,
    r(start = {x0_open, 0.0}, each fixed = false),
    phi(start = 0.0, fixed = false));
  PlanarMechanics.Parts.Fixed railBase(r = {0.0, 0.0}, phi = 0.0);
  PlanarMechanics.Joints.Prismatic rail(
    r = {1.0, 0.0},
    useFlange = true,
    animate = false,
    s(start = x0_open, fixed = false));

  Modelica.Mechanics.Rotational.Components.Inertia flywheel(J = J_fly);
  Modelica.Mechanics.Rotational.Components.Damper load(d = d_load, useHeatPort = false);

  Modelica.Mechanics.Translational.Components.Fixed cylBase(s0 = 0.0);
  Sollab.Thermo.IdealGasCylinder gas(
    n = n, C_v = C_v, R = R, A = A, V_0 = V_min, s_0 = s_tdc,
    e = 1, p_amb = p_amb, T(start = T0, fixed = true));

  Modelica.Thermal.HeatTransfer.Components.Convection hotConv;
  Modelica.Thermal.HeatTransfer.Components.Convection coldConv;
  Modelica.Thermal.HeatTransfer.Sources.FixedTemperature hotBath(T = T_h);
  Modelica.Thermal.HeatTransfer.Sources.FixedTemperature coldBath(T = T_c);

equation
  connect(crankPivot.frame, crank.frame_a);
  connect(crank.frame_b, crankArm.frame_a);
  connect(crankArm.frame_b, crankPin.frame_a);
  connect(crankPin.frame_b, conRod.frame_a);
  connect(conRod.frame_b, wristPin.frame_a);
  connect(wristPin.frame_b, slider.frame_a);
  connect(railBase.frame, rail.frame_a);
  connect(rail.frame_b, slider.frame_a);

  connect(crank.flange_a, flywheel.flange_a);
  connect(flywheel.flange_b, load.flange_a);
  connect(load.flange_b, crank.support);

  connect(cylBase.flange, gas.flange_a);
  connect(gas.flange_b, rail.flange_a);

  connect(gas.heatPort, hotConv.solid);
  connect(hotConv.fluid, hotBath.port);
  connect(gas.heatPort, coldConv.solid);
  connect(coldConv.fluid, coldBath.port);

equation
  hotConv.Gc = 0.5 * G_max * (1.0 - tanh(k_gate * sin(crank.phi)));
  coldConv.Gc = 0.5 * G_max * (1.0 + tanh(k_gate * sin(crank.phi)));
  assert(rail.s > r_crank * cos(crank.phi), "Slider-crank left the open assembly branch");
end GasEngine;
