model ConstantPowerFrictionDrive
  "Block pulled across a rough horizontal floor by a constant-power motor (with traction cap F_max) up to terminal speed v_max = P/(mu*m*g)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational;
  import Heat = Modelica.Thermal.HeatTransfer.Components;

  parameter SI.Mass m = 2.0 "Block mass";
  parameter Real mu = 0.40 "Floor kinetic/static friction coefficient";
  parameter SI.Power P_motor = 24.0 "Constant motor power rating (W)";
  parameter SI.Force F_max = 20.0 "Low-speed traction/force cap regularizing v = 0 start (N)";
  parameter SI.Acceleration g = 9.81 "Gravitational acceleration";
  parameter SI.Length blockLength = 0.75 "Block visual length";
  parameter SI.Length blockHeight = 0.48 "Block visual height";
  parameter SI.HeatCapacity C_th = 1.0 "Calorimeter heat capacity";
  parameter SI.Temperature T0 = 300.0 "Calorimeter initial temperature";
  parameter Boolean animate = true annotation(Evaluate = true);

  final parameter SI.Velocity v_cap = P_motor / F_max "Crossover speed from F_max cap to constant-power regime";
  final parameter SI.Velocity v_max_exact = P_motor / (mu * m * g) "Asymptotic terminal velocity";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0.0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Pure-component translational drive + power sensor + load-dependent floor friction + calorimeter
  PM.Parts.Fixed floorBase(r = {0.0, blockHeight / 2.0}, phi = 0.0);
  PM.Joints.Prismatic rail(
    r = {1.0, 0.0},
    useFlange = true,
    stateSelect = StateSelect.always,
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = true),
    animate = false);
  PM.Parts.Body blockBody(m = m, I = 0.0, animate = false);

  Trans.Sources.Force motorDrive(useSupport = false);
  Trans.Sensors.PowerSensor motorSensor;
  Trans.Components.Brake floorFriction(
    mu_pos = [0.0, mu; 1.0, mu],
    peak = 1.0,
    cgeo = 1.0,
    fn_max = m * g,
    useSupport = false,
    useHeatPort = true);
  Heat.HeatCapacitor calorimeter(C = C_th, T(start = T0, fixed = true));

  // Zero-load 3D visualizers (track sized for default 8 s approach to terminal velocity)
  Sollab.Visualizers.BoxView floorVis(
    length = 25.0,
    height = 0.16,
    depth = 0.90,
    centerLocal = {11.5, -0.08, 0.0},
    color = {182, 190, 200},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView blockVis(
    length = blockLength,
    height = blockHeight,
    depth = 0.56,
    centerLocal = {0.0, 0.0, 0.0},
    color = {58, 124, 186},
    x = blockBody.frame_a.x,
    y = blockBody.frame_a.y,
    phi = blockBody.frame_a.phi) if animate;
  Sollab.Visualizers.RodView towLineVis(
    radius = 0.045,
    color = {216, 114, 48},
    A = {blockBody.frame_a.x + blockLength / 2.0, blockBody.frame_a.y, 0.0},
    B = {blockBody.frame_a.x + blockLength / 2.0 + 0.10 * motorDrive.f, blockBody.frame_a.y, 0.0}) if animate;

  // Power & energy teaching observables
  SI.Position x_pos = rail.s "Block horizontal position";
  SI.Velocity v_x = rail.v "Block horizontal speed";
  SI.Acceleration a_x = rail.a "Block horizontal acceleration";
  SI.Force F_drive = motorDrive.f "Instantaneous motor pulling force";
  SI.Force N_floor = -rail.frame_b.fy "Floor normal reaction";
  SI.Force f_fric = -floorFriction.f "Signed friction force on block (-x)";
  SI.Power P_supplied = motorSensor.power "Instantaneous mechanical power delivered by motor (W)";
  SI.Power P_fric_loss = floorFriction.lossPower "Instantaneous power dissipated by friction (W)";
  SI.Power P_kinetic = m * rail.v * rail.a "Rate of kinetic energy gain dK/dt (W)";
  SI.Energy K_trans = 0.5 * m * rail.v * rail.v "Block kinetic energy (J)";
  SI.Energy Q_heat = C_th * (calorimeter.T - T0) "Cumulative friction heat (J)";

initial algorithm
  assert(m > 0.0 and mu > 0.0 and P_motor > 0.0, "Mass, mu, and P_motor must be positive");
  assert(F_max > mu * m * g, "Traction cap F_max must exceed breakaway friction mu*m*g");

equation
  connect(floorBase.frame, rail.frame_a);
  connect(rail.frame_b, blockBody.frame_a);
  connect(motorDrive.flange, motorSensor.flange_a);
  connect(motorSensor.flange_b, rail.flange_a);
  connect(rail.flange_a, floorFriction.flange_a);
  connect(floorFriction.heatPort, calorimeter.port);

equation
  motorDrive.f = if rail.v > v_cap then P_motor / rail.v else F_max;
  floorFriction.f_normalized = N_floor / (m * g);
  assert(N_floor > 0.0, "Floor normal force must remain positive");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 8.0, Interval = 0.002, Tolerance = 1e-10));
end ConstantPowerFrictionDrive;
