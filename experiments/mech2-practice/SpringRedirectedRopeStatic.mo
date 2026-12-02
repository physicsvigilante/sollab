model SpringRedirectedRopeStatic
  "Static equilibrium and linearization variant of SpringRedirectedRope (Recipe A/B)"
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
  parameter SI.Length drop0 = 0.80 "Vertical rope span at x = 0";
  parameter SI.Position x_guess = 1.0 "Equilibrium pose seed";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = false);

  PM.Parts.Fixed railABase(r = {L_spring0 + blockLength / 2.0, blockHeight / 2.0});
  PM.Parts.Fixed pulleyHub(r = {x_pulley, blockHeight / 2.0 - R_p});
  PM.Parts.Fixed railBBase(r = {x_pulley + R_p, blockHeight / 2.0 - R_p - drop0});

  PM.Joints.Prismatic railA(
    r = {1, 0},
    useFlange = true,
    s(start = x_guess, fixed = false),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.Body bodyA(m = m_A, I = 0.0, animate = false);
  PM.Parts.FixedTranslation eyeA(r = {blockLength / 2.0, 0.0}, animate = false);

  PM.Joints.Prismatic railB(
    r = {0, -1},
    s(start = x_guess, fixed = false),
    v(start = 0.0, fixed = false),
    animate = false);
  PM.Parts.Body bodyB(m = m_B, I = 0.0, animate = false);

  Trans.Spring springK(c = k, s_rel0 = 0.0);

  Rope rope(
    useInitialLength = false,
    L_fixed = (x_pulley - (L_spring0 + blockLength)) + R_p * pi / 2.0 + drop0,
    nPulleys = 1,
    s = {-1},
    R = {R_p},
    animate = false,
    animateKinematicSpin = false);

  SI.Force N_table = -railA.frame_b.fy;

initial equation
  der(railA.v) = 0.0;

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

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")));
end SpringRedirectedRopeStatic;
