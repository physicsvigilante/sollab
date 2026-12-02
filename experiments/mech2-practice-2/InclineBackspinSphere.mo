model InclineBackspinSphere
  "Solid sphere launched uphill on a rough incline with opposing CCW backspin (slip -> reversal -> pure rolling)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Rot = Modelica.Mechanics.Rotational.Components;
  import Trans = Modelica.Mechanics.Translational.Components;
  import Heat = Modelica.Thermal.HeatTransfer.Components;
  import Math = Modelica.Math;

  parameter SI.Mass m = 2.0 "Sphere mass";
  parameter SI.Length R = 0.25 "Sphere radius";
  parameter SI.Angle theta = 45.0 * Modelica.Constants.pi / 180.0 "Incline angle";
  parameter Real mu = 0.50 "Coefficient of friction (kinetic = static)";
  parameter SI.AngularVelocity w0 = 16.0 "Initial opposing CCW spin (rad/s)";
  parameter SI.Velocity v0 = R * w0 "Initial uphill centre speed";
  parameter SI.Position s0 = 4.0 "Initial station along incline";
  parameter SI.Length L_incline = 10.0 "Total finite incline length";
  parameter SI.Acceleration g = 9.81 "Gravitational acceleration";
  parameter SI.HeatCapacity C_th = 1.0 "Calorimeter heat capacity";
  parameter SI.Temperature T0 = 300.0 "Calorimeter initial temperature";
  parameter Boolean stopOnRefusal = true annotation(Evaluate = true);
  parameter Boolean animate = true annotation(Evaluate = true);

  final parameter SI.Inertia I_sphere = 0.4 * m * R * R "Solid sphere moment of inertia (2/5 m R^2)";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0.0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Pure-component rotated incline frame tree -> sphere axle -> spin revolute -> body
  PM.Parts.Fixed inclineBase(r = {0.0, 0.0}, phi = theta);
  PM.Joints.Prismatic inclineRail(
    r = {1.0, 0.0},
    useFlange = true,
    stateSelect = StateSelect.always,
    s(start = s0, fixed = true),
    v(start = v0, fixed = true),
    animate = false);
  PM.Parts.FixedTranslation axleLift(r = {0.0, R}, animate = false);
  PM.Joints.Revolute spin(
    useFlange = true,
    stateSelect = StateSelect.always,
    phi(start = 0.0, fixed = true),
    w(start = w0, fixed = true),
    animate = false);
  PM.Parts.Body sphere(m = m, I = I_sphere, animate = false);

  // 1-D contact slip chain: flangeT.s = s + R*phi, v_slip = v + R*w
  Rot.IdealGearR2T contactMap(ratio = 1.0 / R, useSupportT = true);
  Trans.Brake contact(
    mu_pos = [0.0, mu; 1.0, mu],
    peak = 1.0,
    cgeo = 1.0,
    fn_max = m * g,
    useSupport = false,
    useHeatPort = true);
  Heat.HeatCapacitor calorimeter(C = C_th, T(start = T0, fixed = true));

  // Zero-load 3D visualizers
  Sollab.Visualizers.BoxView inclineVis(
    length = L_incline,
    height = 0.12,
    depth = 0.42,
    centerLocal = {L_incline / 2.0, -0.06, 0.0},
    color = {112, 126, 142},
    x = 0.0,
    y = 0.0,
    phi = theta) if animate;
  Sollab.Visualizers.DiskView sphereVis(
    radius = R,
    thickness = 0.22,
    color = {206, 92, 52},
    spokeColor = {245, 240, 225},
    showSpoke = true,
    x = sphere.frame_a.x,
    y = sphere.frame_a.y,
    phi = sphere.frame_a.phi) if animate;

  // Diagnostic observables
  SI.Position s_pos = inclineRail.s "Sphere station along incline";
  SI.Velocity v_cm = inclineRail.v "Sphere centre velocity along incline (+uphill)";
  SI.AngularVelocity omega = spin.w "Sphere angular velocity (+CCW)";
  SI.Velocity v_slip = inclineRail.v + R * spin.w "Contact point slip velocity (+uphill)";
  SI.Force N_incline = (-inclineRail.frame_b.fx) * (-Math.sin(theta)) + (-inclineRail.frame_b.fy) * Math.cos(theta) "Normal reaction from incline";
  SI.Force f_friction = -contact.f "Signed friction force on sphere (+uphill)";
  SI.Power P_loss = contact.lossPower "Instantaneous friction dissipation rate";
  SI.Energy Q_heat = C_th * (calorimeter.T - T0) "Cumulative friction heat";
  Integer contactMode = contact.mode "Brake friction mode (0=rolling/stuck, +/-1=slipping)";

  discrete SI.Time t_vzero(start = -1.0, fixed = true) "Time when linear velocity first crosses zero";
  discrete SI.AngularVelocity w_at_vzero(start = 0.0, fixed = true) "Spin when linear velocity crosses zero";
  discrete SI.Time t_roll(start = -1.0, fixed = true) "Time when contact first locks into pure rolling";
  discrete Boolean refusedEdge(start = false, fixed = true);
  discrete Boolean refusedNormal(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

initial algorithm
  assert(m > 0.0 and R > 0.0 and mu > 0.0, "Mass, radius, and mu must be positive");
  assert(theta > 0.0 and theta < 1.50, "Incline angle must be in (0, pi/2)");
  assert(s0 > 0.0 and s0 < L_incline, "Initial station must lie inside finite incline");

equation
  connect(inclineBase.frame, inclineRail.frame_a);
  connect(inclineRail.frame_b, axleLift.frame_a);
  connect(axleLift.frame_b, spin.frame_a);
  connect(spin.frame_b, sphere.frame_a);
  connect(spin.flange_a, contactMap.flangeR);
  connect(inclineRail.flange_a, contactMap.supportT);
  connect(contactMap.flangeT, contact.flange_a);
  connect(contact.heatPort, calorimeter.port);

equation
  contact.f_normalized = N_incline / (m * g);

  when inclineRail.v <= 0.0 then
    t_vzero = if pre(t_vzero) < 0.0 then time else pre(t_vzero);
    w_at_vzero = if pre(t_vzero) < 0.0 then spin.w else pre(w_at_vzero);
  end when;

  when contact.mode == 0 then
    t_roll = if pre(t_roll) < 0.0 then time else pre(t_roll);
  end when;

  when {inclineRail.s <= 0.0, inclineRail.s >= L_incline} then
    refusedEdge = true;
    if stopOnRefusal then
      terminate("Sphere reached end of finite incline");
    end if;
  end when;

  when N_incline <= 0.0 then
    refusedNormal = true;
    if stopOnRefusal then
      terminate("Normal force vanished");
    end if;
  end when;

  when {inclineRail.s <= 0.0, inclineRail.s >= L_incline, N_incline <= 0.0} then
    t_refusal = if pre(t_refusal) < 0.0 then time else pre(t_refusal);
  end when;

  assert(stopOnRefusal or not refusedEdge, "Sphere exited finite incline");
  assert(stopOnRefusal or not refusedNormal, "Normal force became non-positive");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 1.8, Interval = 0.001, Tolerance = 1e-10));
end InclineBackspinSphere;
