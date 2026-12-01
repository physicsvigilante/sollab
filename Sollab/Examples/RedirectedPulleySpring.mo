within Sollab.Examples;
model RedirectedPulleySpring
  "Redirected movable pulley with spring (mech_sb benchmark: equilibrium (1, 1/2, 20), w^2 = 20/11)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;

  parameter SI.Mass m_A = 2.0 "Mass of hanging body A";
  parameter SI.Mass m_B = 3.0 "Mass of movable pulley carrier B";
  parameter SI.TranslationalSpringConstant k = 20.0 "Vertical spring stiffness";
  parameter SI.Length L0_spring = 6.0 "Spring natural length";
  parameter SI.Acceleration g = 10.0 "Gravity magnitude";
  parameter SI.Position qA0 = 1.5 "Initial downward displacement of A from y=6 (1 + 1/2 for pure mode)";
  parameter SI.Position qB0 = 0.75 "Initial upward displacement of B from y=6 (1/2 + 1/4 for pure mode)";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false);

  PM.Parts.Fixed anchorF(r = {-1.0, 12.0});
  PM.Parts.Fixed fixPulleyR(r = {2.0, 12.0});
  PM.Parts.Fixed railABase(r = {3.0, 6.0});
  PM.Parts.Fixed railBBase(r = {0.0, 0.0});

  // Body A moves downward along (0, -1) from (3, 6): y_A = 6 - q_A
  PM.Joints.Prismatic railA(
    r = {0, -1},
    s(start = qA0, fixed = true),
    v(start = 0, fixed = false),
    animate = animate);
  // Body B moves upward along (0, +1) from (0, 0): y_B = 6 + q_B = s_B
  PM.Joints.Prismatic railB(
    r = {0, 1},
    useFlange = true,
    s(start = 6.0 + qB0, fixed = true),
    v(start = 0, fixed = true),
    stateSelect = StateSelect.always,
    animate = animate);

  Trans.Spring springK(c = k, s_rel0 = L0_spring);
  PM.Parts.Body bodyA(m = m_A, I = 0, animate = false);
  PM.Parts.Body bodyB(m = m_B, I = 0, animate = false);

  Sollab.Ropes.PlanarRope rope(
    nPulleys = 2,
    R = {1.0, 1.0},
    s = {1, -1},
    ropeRadius = 0.05,
    sheaveThickness = 0.16,
    animate = animate);

  Sollab.Visualizers.WeightView weightA(
    width = 0.9, height = 0.7, depth = 0.5,
    color = {191, 93, 58},
    x = bodyA.frame_a.x,
    yTop = bodyA.frame_a.y) if animate;
  Sollab.Visualizers.RodView springVis(
    radius = 0.07, color = {68, 152, 92},
    A = {0.0, 0.0, 0.0},
    B = {bodyB.frame_a.x, bodyB.frame_a.y, 0.0}) if animate;

  // Generalized coordinates matching mech_sb test_redirected_movable_pulley_spring.py
  SI.Position q_A = railA.s;
  SI.Position q_B = railB.s - 6.0;

equation
  connect(railABase.frame, railA.frame_a);
  connect(railA.frame_b, bodyA.frame_a);
  connect(railBBase.frame, railB.frame_a);
  connect(railB.frame_b, bodyB.frame_a);
  connect(railB.support, springK.flange_a);
  connect(railB.flange_a, springK.flange_b);

  connect(anchorF.frame, rope.frame_start);
  connect(bodyB.frame_a, rope.frame_pulley[1]);
  connect(fixPulleyR.frame, rope.frame_pulley[2]);
  connect(bodyA.frame_a, rope.frame_end);

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 5.0, Interval = 0.01, Tolerance = 1e-10),
    Documentation(info = "<html>
<p>Composed PlanarMechanics reproduction of the <code>mech_sb</code> redirected movable-pulley
spring benchmark (<code>test_redirected_movable_pulley_spring.py</code>). Exact equilibrium
is <code>(q_A, q_B, T) = (1, 1/2, 20)</code>, and from the default initial condition the
exact harmonic solution is <code>q_A(t) = 1 + cos(w*t)/2</code>,
<code>q_B(t) = 1/2 + cos(w*t)/4</code>, <code>T(t) = 20 + (20/11)*cos(w*t)</code> with
<code>w = sqrt(20/11) rad/s</code>.</p>
</html>"));
end RedirectedPulleySpring;
