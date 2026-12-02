model MassivePulleySpringDrop
  "Horizontal spring coupled by a no-slip rope over a massive disc pulley to a hanging block"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;
  import R = Modelica.Mechanics.Rotational;
  import Rope = Sollab.Ropes.PlanarRope;

  parameter SI.Mass m_block = 3.0 "Hanging block mass";
  parameter SI.Mass M_pulley = 6.0 "Uniform disc pulley mass";
  parameter SI.TranslationalSpringConstant k = 42.0 "Horizontal spring stiffness";
  parameter SI.Radius R_p = 0.25 "Pulley radius";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter SI.Length L_spring0 = 1.20 "Relaxed horizontal spring length";
  parameter SI.Position x_pulley = 4.00 "Pulley centre x coordinate";
  parameter SI.Length drop0 = 0.70 "Initial vertical rope length below pulley centre";
  parameter Boolean checkTaut = false "Default false because T_left = k*x = 0 at unstretched release (x = 0)" annotation(Evaluate = true);
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  final parameter SI.Inertia J_pulley = 0.5 * M_pulley * R_p^2 "Uniform disc pulley inertia";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Horizontal spring axis aligned with top tangent of pulley at y = R_p
  PM.Parts.Fixed springBase(r = {L_spring0, R_p});
  PM.Parts.Fixed pulleyHub(r = {x_pulley, 0.0});
  PM.Parts.Fixed dropBase(r = {x_pulley + R_p, -drop0});

  PM.Joints.Prismatic springSlide(
    r = {1, 0},
    useFlange = true,
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = false),
    animate = false);
  Trans.Spring springK(c = k, s_rel0 = 0.0);

  PM.Joints.Revolute shaft(useFlange = true, animate = false);
  PM.Parts.Body pulleyBody(m = M_pulley, I = J_pulley, animate = false);
  R.Components.IdealGearR2T gear(ratio = -1.0 / R_p);

  PM.Joints.Prismatic drop(
    r = {0, -1},
    useFlange = true,
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.Body blockBody(m = m_block, I = 0.0, animate = false);

  Rope rope(
    nPulleys = 1,
    s = {-1},
    R = {R_p},
    checkTaut = checkTaut,
    ropeRadius = 0.015,
    sheaveThickness = 0.06,
    animate = animate,
    animateKinematicSpin = false);

  // Two-sided tensions across massive sheave (Cookbook section 11)
  SI.Force T_left = rope.T "Horizontal tension on spring side";
  SI.Force T_right = rope.T + gear.flangeT.f "Vertical tension supporting hanging block";
  SI.Power ropePower = T_left * springSlide.v - T_right * drop.v - R_p * (T_right - T_left) * shaft.w
    "Assembled physical rope power (must vanish)";
  SI.Length springClearance = x_pulley - (L_spring0 + springSlide.s) "Horizontal span before spring eye hits pulley";

  // Native 3D visualizers
  Sollab.Visualizers.BoxView wallVis(
    length = 0.14,
    height = 0.90,
    depth = 0.40,
    centerLocal = {-0.07, 0.45, 0.0},
    color = {104, 112, 124},
    x = 0.0,
    y = -0.10,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView tableTop(
    length = x_pulley - R_p - 0.05,
    height = 0.12,
    depth = 0.40,
    centerLocal = {(x_pulley - R_p - 0.05) / 2.0, -0.06, 0.0},
    color = {132, 140, 150},
    x = 0.0,
    y = -0.10,
    phi = 0.0) if animate;
  Sollab.Visualizers.SpringView springVis(
    coilRadius = 0.06,
    wireRadius = 0.013,
    windings = 9,
    color = {46, 138, 92},
    A = {0.0, R_p, 0.0},
    B = {springSlide.frame_b.x, R_p, 0.0}) if animate;
  Sollab.Visualizers.DiskView pulleyDiskVis(
    radius = R_p * 0.94,
    thickness = 0.12,
    zOffset = 0.0,
    color = {78, 118, 158},
    x = pulleyHub.frame.x,
    y = pulleyHub.frame.y,
    phi = shaft.phi) if animate;
  Sollab.Visualizers.WeightView blockVis(
    width = 0.36,
    height = 0.36,
    depth = 0.24,
    color = {196, 86, 58},
    x = blockBody.frame_a.x,
    yTop = blockBody.frame_a.y) if animate;

equation
  connect(springBase.frame, springSlide.frame_a);
  connect(springSlide.support, springK.flange_a);
  connect(springSlide.flange_a, springK.flange_b);

  connect(pulleyHub.frame, shaft.frame_a);
  connect(shaft.frame_b, pulleyBody.frame_a);

  connect(dropBase.frame, drop.frame_a);
  connect(drop.frame_b, blockBody.frame_a);
  connect(drop.flange_a, gear.flangeT);
  connect(gear.flangeR, shaft.flange_a);

  connect(springSlide.frame_b, rope.frame_start);
  connect(pulleyHub.frame, rope.frame_pulley[1]);
  connect(drop.frame_b, rope.frame_end);

equation
  assert(T_left >= -1e-6, "Spring-side span went compressive");
  assert(T_right > 0.0, "Hanging span went slack");
  assert(springClearance > rope.minLegLength, "Spring eye reached pulley");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.001, Tolerance = 1e-10));
end MassivePulleySpringDrop;
