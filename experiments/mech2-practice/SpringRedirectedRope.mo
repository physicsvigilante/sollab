model SpringRedirectedRope
  "Horizontal spring-restrained block coupled by a taut rope over a fixed edge pulley to a hanging block"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;
  import Rope = Sollab.Ropes.PlanarRope;
  import Modelica.Constants.pi;

  parameter SI.Mass m_A = 1.5 "Horizontal block A mass";
  parameter SI.Mass m_B = 3.0 "Hanging block B mass";
  parameter SI.TranslationalSpringConstant k = 30.0 "Horizontal spring stiffness";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter SI.Length L_spring0 = 1.20 "Relaxed horizontal spring length";
  parameter SI.Length blockLength = 0.40 "Horizontal block A length";
  parameter SI.Length blockHeight = 0.30 "Horizontal block A height";
  parameter SI.Radius R_p = 0.18 "Fixed edge pulley radius";
  parameter SI.Position x_pulley = 5.50 "Fixed edge pulley centre x coordinate";
  parameter SI.Length drop0 = 0.80 "Initial vertical rope span below pulley centre at x = 0";
  parameter SI.Position x0 = 0.0 "Initial spring extension of block A";
  parameter SI.Velocity v0 = 0.0 "Initial rightward velocity of block A";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Table datum at y = 0; block A centre at y = blockHeight/2
  PM.Parts.Fixed railABase(r = {L_spring0 + blockLength / 2.0, blockHeight / 2.0});
  PM.Parts.Fixed pulleyHub(r = {x_pulley, blockHeight / 2.0 - R_p});
  PM.Parts.Fixed railBBase(r = {x_pulley + R_p, blockHeight / 2.0 - R_p - drop0});

  PM.Joints.Prismatic railA(
    r = {1, 0},
    useFlange = true,
    s(start = x0, fixed = true),
    v(start = v0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.Body bodyA(m = m_A, I = 0.0, animate = false);
  PM.Parts.FixedTranslation eyeA(r = {blockLength / 2.0, 0.0}, animate = false);

  PM.Joints.Prismatic railB(
    r = {0, -1},
    s(start = x0, fixed = true),
    v(start = v0, fixed = false),
    animate = false);
  PM.Parts.Body bodyB(m = m_B, I = 0.0, animate = false);

  Trans.Spring springK(c = k, s_rel0 = 0.0);

  Rope rope(
    nPulleys = 1,
    s = {-1},
    R = {R_p},
    ropeRadius = 0.015,
    sheaveThickness = 0.08,
    animate = animate,
    animateKinematicSpin = false);

  // Physical diagnostics
  SI.Position x = railA.s "Spring extension (rightward displacement of block A)";
  SI.Position y_drop = railB.s "Downward displacement of hanging block B";
  SI.Force F_spring = k * railA.s "Restoring spring force magnitude";
  SI.Force F_net_pair = m_B * g - k * railA.s "Generalized net driving force on the coupled pair";
  SI.Force F_net_B = m_B * g - rope.T "Net downward force on hanging block B alone";
  SI.Force N_table = -railA.frame_b.fy "Upward table normal reaction on block A";
  SI.Length pulleyClearance = x_pulley - (eyeA.frame_b.x + R_p) "Horizontal clearance from block A eye to pulley";

  // Native 3D visualizers
  Sollab.Visualizers.BoxView wallVis(
    length = 0.14,
    height = 0.90,
    depth = 0.44,
    centerLocal = {-0.07, 0.45, 0.0},
    color = {104, 112, 124},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView tableTop(
    length = x_pulley - R_p,
    height = 0.14,
    depth = 0.44,
    centerLocal = {(x_pulley - R_p) / 2.0, -0.07, 0.0},
    color = {132, 140, 150},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView tableWall(
    length = 0.14,
    height = 3.8,
    depth = 0.44,
    centerLocal = {-0.07, -1.9, 0.0},
    color = {112, 120, 130},
    x = x_pulley - R_p,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.SpringView springVis(
    coilRadius = 0.065,
    wireRadius = 0.014,
    windings = 9,
    color = {46, 138, 92},
    A = {0.0, blockHeight / 2.0, 0.0},
    B = {bodyA.frame_a.x - blockLength / 2.0, blockHeight / 2.0, 0.0}) if animate;
  Sollab.Visualizers.BoxView blockAVis(
    length = blockLength,
    height = blockHeight,
    depth = 0.26,
    centerLocal = {0.0, 0.0, 0.0},
    color = {76, 124, 178},
    x = bodyA.frame_a.x,
    y = bodyA.frame_a.y,
    phi = 0.0) if animate;
  Sollab.Visualizers.WeightView blockBVis(
    width = 0.36,
    height = 0.36,
    depth = 0.26,
    color = {196, 86, 58},
    x = bodyB.frame_a.x,
    yTop = bodyB.frame_a.y) if animate;

initial algorithm
  assert(pulleyClearance > rope.minLegLength, "Initial block A position collides with edge pulley");
  assert(N_table > 0.0, "Initial table normal force must be positive");

equation
  connect(railABase.frame, railA.frame_a);
  connect(railA.frame_b, bodyA.frame_a);
  connect(bodyA.frame_a, eyeA.frame_a);
  connect(railA.support, springK.flange_a);
  connect(railA.flange_a, springK.flange_b);

  connect(railBBase.frame, railB.frame_a);
  connect(railB.frame_b, bodyB.frame_a);

  connect(eyeA.frame_b, rope.frame_start);
  connect(pulleyHub.frame, rope.frame_pulley[1]);
  connect(bodyB.frame_a, rope.frame_end);

  assert(pulleyClearance > rope.minLegLength, "Block A reached edge pulley");
  assert(N_table > 0.0, "Block A lost table contact");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 3.0, Interval = 0.002, Tolerance = 1e-10));
end SpringRedirectedRope;
