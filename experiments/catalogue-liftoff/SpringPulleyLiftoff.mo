// Block A on a smooth table, tied by a taut line over a fixed pulley to a hanging block B, and held by a spring
// anchored on a support above A's start point (spring vertical and unstretched at release, natural length = support height).
// Run ends when the table normal force on A reaches zero (lift-off); the model does not describe the subsequent flight.
// Composition: PlanarMechanics Prismatic/Body/Fixed, rotating radial spring (cookbook section 2: Revolute + Prismatic(useFlange) + Revolute + MSL Spring),
// Sollab.Ropes.PlanarRope over the pulley (as SpringRedirectedRope), Sollab zero-load visualizers. No authored equations of motion.
// Generic description; own parameter values.
model SpringPulleyLiftoff
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;
  parameter SI.Mass m_A = 0.40;
  parameter SI.Mass m_B = 0.35;
  parameter SI.TranslationalSpringConstant k = 45.0;
  parameter SI.Length L = 0.45;
  parameter SI.Acceleration g = 9.81;
  parameter SI.Length blockLength = 0.20;
  parameter SI.Length blockHeight = 0.12;
  parameter SI.Radius R_p = 0.06;
  parameter SI.Position x_pulley = 1.20;
  parameter SI.Length drop0 = 0.80;
  parameter Boolean animate = true annotation(Evaluate = true);
  final parameter Boolean liftOffPossible = k * L > m_A * g;
  final parameter Real cosThetaStar = if liftOffPossible then 1.0 - m_A * g / (k * L) else 1.0;
  final parameter SI.Length xStar = L * sqrt(max(0.0, 1.0 / cosThetaStar ^ 2 - 1.0));
  final parameter SI.Length dLStar = L * (1.0 / cosThetaStar - 1.0);
  final parameter SI.Mass m_B_reach = if liftOffPossible then k * dLStar ^ 2 / (2.0 * g * xStar) else 0.0;
  final parameter Real vStar2 = (2.0 * m_B * g * xStar - k * dLStar ^ 2) / (m_A + m_B);

  inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = animate, animateWorld = false, animateGravity = false);
  PM.Parts.Fixed railABase(r = {0.0, blockHeight / 2.0});
  PM.Parts.Fixed springSupport(r = {0.0, blockHeight / 2.0 + L});
  PM.Parts.Fixed pulleyHub(r = {x_pulley, blockHeight / 2.0 - R_p});
  PM.Parts.Fixed railBBase(r = {x_pulley + R_p, blockHeight / 2.0 - R_p - drop0});
  PM.Joints.Prismatic railA(r = {1, 0}, useFlange = true, s(start = 0.0, fixed = true), v(start = 0.0, fixed = true), stateSelect = StateSelect.always, animate = false);
  PM.Parts.Body bodyA(m = m_A, I = 0.0, animate = false);
  PM.Parts.FixedTranslation eyeA(r = {blockLength / 2.0, 0.0}, animate = false);
  PM.Joints.Prismatic railB(r = {0, -1}, s(start = 0.0, fixed = true), v(start = 0.0, fixed = false), animate = false);
  PM.Parts.Body bodyB(m = m_B, I = 0.0, animate = false);
  PM.Joints.Revolute springPivot(phi(start = -Modelica.Constants.pi / 2.0, fixed = false), animate = false);
  PM.Joints.Prismatic springRail(r = {1, 0}, useFlange = true, s(start = L, fixed = false), animate = false);
  PM.Joints.Revolute springPin(phi(start = Modelica.Constants.pi / 2.0, fixed = false), animate = false);
  Trans.Spring springK(c = k, s_rel0 = L);
  Sollab.Ropes.PlanarRope rope(nPulleys = 1, R = {R_p}, s = {-1}, ropeRadius = 0.01, sheaveThickness = 0.05, animate = animate, animateKinematicSpin = false);

  SI.Position x = railA.s;
  SI.Velocity v = railA.v;
  SI.Length dL = springRail.s - L;
  Real cosTheta = L / springRail.s;
  SI.Force N_table = -railA.frame_b.fy;
  SI.Force F_spring = k * dL;
  SI.Force T_line = rope.T;
  SI.Energy E_kin = 0.5 * m_A * v ^ 2 + 0.5 * m_B * railB.v ^ 2;
  SI.Energy E_pot = -m_B * g * railB.s;
  SI.Energy E_spring = 0.5 * k * dL ^ 2;
  SI.Energy E_tot = E_kin + E_pot + E_spring;
  SI.Length pulleyClearance = x_pulley - (eyeA.frame_b.x + R_p);

  Sollab.Visualizers.BoxView tableTop(length = x_pulley - R_p, height = 0.10, depth = 0.40, centerLocal = {(x_pulley - R_p) / 2.0, -0.05, 0.0}, color = {132, 140, 150}, x = 0.0, y = 0.0, phi = 0.0) if animate;
  Sollab.Visualizers.BoxView tableWall(length = 0.10, height = 1.2, depth = 0.40, centerLocal = {-0.05, -0.6, 0.0}, color = {112, 120, 130}, x = x_pulley - R_p, y = 0.0, phi = 0.0) if animate;
  Sollab.Visualizers.RodView ceilingVis(radius = 0.02, color = {104, 112, 124}, A = {-0.25, blockHeight / 2.0 + L, 0.0}, B = {0.25, blockHeight / 2.0 + L, 0.0}) if animate;
  Sollab.Visualizers.SpringView springVis(coilRadius = 0.035, wireRadius = 0.008, windings = 9, color = {46, 138, 92}, fallbackDir = {0.0, -1.0, 0.0}, A = {0.0, blockHeight / 2.0 + L, 0.0}, B = {bodyA.frame_a.x, bodyA.frame_a.y, 0.0}) if animate;
  Sollab.Visualizers.BoxView blockAVis(length = blockLength, height = blockHeight, depth = 0.22, centerLocal = {0.0, 0.0, 0.0}, color = {76, 124, 178}, x = bodyA.frame_a.x, y = bodyA.frame_a.y, phi = 0.0) if animate;
  Sollab.Visualizers.WeightView blockBVis(width = 0.20, height = 0.16, depth = 0.22, color = {196, 86, 58}, x = bodyB.frame_a.x, yTop = bodyB.frame_a.y) if animate;
initial equation
  assert(N_table > 0.0, "block A must start on the table");
equation
  assert(pulleyClearance > rope.minLegLength, "block A reached the pulley");
  when N_table <= 0.0 then
    terminate("block A lifted off the table (N = 0)");
  end when;
  connect(railABase.frame, railA.frame_a);
  connect(railA.frame_b, bodyA.frame_a);
  connect(bodyA.frame_a, eyeA.frame_a);
  connect(springSupport.frame, springPivot.frame_a);
  connect(springPivot.frame_b, springRail.frame_a);
  connect(springRail.frame_b, springPin.frame_a);
  connect(springPin.frame_b, bodyA.frame_a);
  connect(springRail.support, springK.flange_a);
  connect(springRail.flange_a, springK.flange_b);
  connect(railBBase.frame, railB.frame_a);
  connect(railB.frame_b, bodyB.frame_a);
  connect(eyeA.frame_b, rope.frame_start);
  connect(pulleyHub.frame, rope.frame_pulley[1]);
  connect(bodyB.frame_a, rope.frame_end);
  annotation(uses(Sollab(version = "0.1.0"), PlanarMechanics(version = "1.7.0"), Modelica(version = "4.1.0")), experiment(StartTime = 0, StopTime = 2.0, Interval = 0.001, Tolerance = 1e-10));
end SpringPulleyLiftoff;
