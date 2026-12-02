model TwinStringCutRodPost
  "Uniform horizontal rod suspended by twin symmetric strings, immediately after the right string is cut (exact post-cut phase)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Math = Modelica.Math;

  parameter SI.Mass m = 2.4 "Rod mass";
  parameter SI.Length L_rod = 1.60 "Full rod length (2*l)";
  parameter SI.Angle alpha = 60.0 * Modelica.Constants.pi / 180.0 "Initial string elevation angle above horizontal";
  parameter SI.Acceleration g = 9.81 "Gravitational acceleration";
  parameter Boolean stopOnRefusal = true annotation(Evaluate = true);
  parameter Boolean animate = true annotation(Evaluate = true);

  final parameter SI.Length l_half = L_rod / 2.0 "Half rod length";
  final parameter SI.Length L_str = l_half / Math.cos(alpha) "String length OA = OB";
  final parameter SI.Inertia I_rod = m * L_rod * L_rod / 12.0 "Centroidal moment of inertia of uniform rod";
  final parameter SI.Force T_pre_exact = m * g / (2.0 * Math.sin(alpha)) "Pre-cut equilibrium tension in each string";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0.0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Pure-component double-pendulum chain for the remaining taut string OA + uniform rod AB
  PM.Parts.Fixed ceilingO(r = {0.0, 0.0}, phi = 0.0);
  PM.Joints.Revolute pivotO(
    stateSelect = StateSelect.always,
    phi(start = alpha - Modelica.Constants.pi, fixed = true),
    w(start = 0.0, fixed = true),
    animate = false);
  PM.Parts.FixedTranslation stringOA(r = {L_str, 0.0}, animate = false);
  PM.Joints.Revolute hingeA(
    stateSelect = StateSelect.always,
    phi(start = Modelica.Constants.pi - alpha, fixed = true),
    w(start = 0.0, fixed = true),
    animate = false);
  PM.Parts.FixedTranslation leftHalf(r = {l_half, 0.0}, animate = false);
  PM.Parts.Body rodBody(m = m, I = I_rod, animate = false);
  PM.Parts.FixedTranslation rightHalf(r = {l_half, 0.0}, animate = false);
  PM.Parts.Body endB(m = 0.0, I = 0.0, animate = false);

  // Zero-load 3D visualizers
  Sollab.Visualizers.BoxView ceilingVis(
    length = 2.0,
    height = 0.08,
    depth = 0.25,
    centerLocal = {0.0, 0.04, 0.0},
    color = {110, 122, 136},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.RodView stringOAVis(
    radius = 0.010,
    color = {40, 48, 56},
    A = {0.0, 0.0, 0.0},
    B = {hingeA.frame_a.x, hingeA.frame_a.y, 0.0}) if animate;
  Sollab.Visualizers.BoxView rodVis(
    length = L_rod,
    height = 0.06,
    depth = 0.12,
    centerLocal = {0.0, 0.0, 0.0},
    color = {196, 86, 52},
    x = rodBody.frame_a.x,
    y = rodBody.frame_a.y,
    phi = rodBody.frame_a.phi) if animate;
  Sollab.Visualizers.DiskView pinOVis(
    radius = 0.035,
    thickness = 0.14,
    color = {60, 72, 86},
    showSpoke = false,
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;

  // Diagnostic observables: axial tension in OA (positive when pulling rod toward O)
  SI.Force T_OA = (-pivotO.frame_b.fx) * (-Math.cos(pivotO.phi)) + (-pivotO.frame_b.fy) * (-Math.sin(pivotO.phi)) "Tension in remaining string OA";
  Real tensionRatio = T_OA / T_pre_exact "Instantaneous T_OA / T_pre";
  SI.AngularAcceleration alpha_rod = pivotO.z + hingeA.z "Rod angular acceleration (+CCW)";
  SI.Acceleration a_cm_x = rodBody.a[1] "Rod COM horizontal acceleration";
  SI.Acceleration a_cm_y = rodBody.a[2] "Rod COM vertical acceleration";

  discrete Boolean refusedSlack(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

initial algorithm
  assert(m > 0.0 and L_rod > 0.0, "Mass and length must be positive");
  assert(alpha > 0.10 and alpha < 1.50, "String angle alpha must be in (0, pi/2)");

equation
  connect(ceilingO.frame, pivotO.frame_a);
  connect(pivotO.frame_b, stringOA.frame_a);
  connect(stringOA.frame_b, hingeA.frame_a);
  connect(hingeA.frame_b, leftHalf.frame_a);
  connect(leftHalf.frame_b, rodBody.frame_a);
  connect(rodBody.frame_a, rightHalf.frame_a);
  connect(rightHalf.frame_b, endB.frame_a);

equation
  when T_OA <= 0.0 then
    refusedSlack = true;
    if stopOnRefusal then
      terminate("Remaining string OA went slack");
    end if;
  end when;

  when T_OA <= 0.0 then
    t_refusal = if pre(t_refusal) < 0.0 then time else pre(t_refusal);
  end when;

  assert(stopOnRefusal or not refusedSlack, "Remaining string OA went slack");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 0.8, Interval = 0.001, Tolerance = 1e-10));
end TwinStringCutRodPost;
