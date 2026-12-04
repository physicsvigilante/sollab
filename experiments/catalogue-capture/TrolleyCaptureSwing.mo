// Phase 2: shell + ball (captured, common mass) swing on a thread/rod from a freely moving trolley.
// Initial velocities are the post-impact values from horizontal momentum conservation
// (the vertical thread can carry no horizontal impulse, so the trolley is untouched by the impact).
model TrolleyCaptureSwing
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  parameter SI.Mass m_s = 0.8;
  parameter SI.Mass m_b = 1.2;
  parameter SI.Mass M = 15.0;
  parameter SI.Velocity u0 = 22.0;
  parameter SI.Angle alpha = 0.9599310885968813;
  parameter SI.Length L = 1.1;
  parameter SI.Acceleration g = 9.81;
  parameter Boolean thread = true;
  parameter Boolean animate = true annotation(Evaluate = true);
  final parameter SI.Mass mC = m_s + m_b;
  final parameter SI.Velocity vApex = u0 * cos(alpha);
  final parameter SI.Velocity vCommon = m_s * vApex / mC;
  final parameter SI.Velocity vJoint = mC * vCommon / (M + mC);
  final parameter SI.Energy dE_impact = 0.5 * m_s * vApex ^ 2 - 0.5 * mC * vCommon ^ 2;
  final parameter Real cosThetaMax = 1 - M * vCommon ^ 2 / (2 * g * L * (M + mC));

  inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = animate, animateWorld = false, animateGravity = false);
  PM.Parts.Fixed origin(r = {0.0, 0.0});
  PM.Joints.Prismatic trolleyRail(r = {1, 0}, s(start = 0.0, fixed = true), v(start = 0.0, fixed = true), animate = false);
  PM.Parts.Body trolley(m = M, I = 0, animate = false);
  PM.Joints.Revolute pivot(phi(start = 0.0, fixed = true), w(start = vCommon / L, fixed = true), animate = false);
  PM.Parts.FixedTranslation rod(r = {0.0, -L}, animate = false);
  PM.Parts.Body bob(m = mC, I = 0, animate = false);

  Sollab.Visualizers.BoxView trolleyVis(length = 1.4, height = 0.2, depth = 0.5, centerLocal = {0.0, 0.1, 0.0}, color = {72, 126, 176}, x = trolleyRail.frame_b.x, y = trolleyRail.frame_b.y, phi = 0.0) if animate;
  Sollab.Visualizers.RodView threadVis(radius = 0.01, color = {235, 235, 235}, A = {trolleyRail.frame_b.x, trolleyRail.frame_b.y, 0.0}, B = {bob.frame_a.x, bob.frame_a.y, 0.0}) if animate;
  Sollab.Visualizers.DiskView bobVis(radius = 0.08, thickness = 0.1, zOffset = 0.0, color = {186, 104, 62}, showSpoke = false, x = bob.frame_a.x, y = bob.frame_a.y, phi = 0.0) if animate;

  SI.Angle theta = pivot.phi;
  SI.Velocity V_trolley = trolleyRail.v;
  SI.Velocity v_bob_x = bob.v[1];
  SI.Velocity u_rel = L * pivot.w;
  Real cosTheta = cos(pivot.phi);
  SI.Force T_thread = bob.frame_a.fx * (-sin(pivot.phi)) + bob.frame_a.fy * cos(pivot.phi);
  SI.Momentum Px = M * trolleyRail.v + mC * bob.v[1];
  SI.Energy E_kin = 0.5 * M * trolleyRail.v ^ 2 + 0.5 * mC * (bob.v[1] ^ 2 + bob.v[2] ^ 2);
  SI.Energy E_pot = mC * g * bob.r[2];
  SI.Energy E_tot = E_kin + E_pot;
equation
  connect(origin.frame, trolleyRail.frame_a);
  connect(trolleyRail.frame_b, trolley.frame_a);
  connect(trolleyRail.frame_b, pivot.frame_a);
  connect(pivot.frame_b, rod.frame_a);
  connect(rod.frame_b, bob.frame_a);
  when thread and T_thread <= 0.0 then
    terminate("thread went slack (T = 0): rigid-link model no longer valid");
  end when;
  annotation(experiment(StartTime = 0, StopTime = 1.2, Interval = 0.002, Tolerance = 1e-10));
end TrolleyCaptureSwing;
