// Stepped spool on a free plank on an incline; the line is wound on the inner radius and anchored uphill.
// Composition: PlanarMechanics (Prismatic/Revolute/Body, FixedRotation incline frame) + MSL (IdealGearR2T x2, SupportFriction, HeatCapacitor)
// + Sollab zero-load visualizers. No authored equations of motion and no friction-switching law.
//   winding gear   (ratio 1/r):  x_c = s0 - r*phi        line payout at the inner radius, tangent parallel to the incline
//   contact gear   (ratio 1/Ro): slip coordinate x_c + Ro*phi - x_p carried by native SupportFriction on the plank
// Coordinates: x down-slope along the plank, phi counter-clockwise. Plank-incline contact is frictionless.
// Generic description; own parameter values.
model SpoolOnPlank
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;
  import Rot = Modelica.Mechanics.Rotational.Components;
  parameter SI.Angle theta = 0.5235987755982988;
  parameter SI.Mass m = 2.0;
  parameter SI.Mass M = 1.5;
  parameter SI.Inertia J = 0.045;
  parameter SI.Radius r = 0.15;
  parameter SI.Radius Ro = 0.30;
  parameter Real mu_s(min = 1e-6) = 0.60;
  parameter Real mu_k(min = 1e-6) = 0.50;
  parameter SI.Acceleration g = 9.81;
  parameter SI.Length plankLength = 2.4;
  parameter SI.Length plankThickness = 0.06;
  parameter SI.Position xp0 = 0.6;
  parameter SI.Position xc0 = 1.7;
  parameter Boolean animate = true annotation(Evaluate = true);
  final parameter SI.Force Nc = m * g * cos(theta);
  final parameter Real D = J + m * r ^ 2 + M * (Ro - r) ^ 2;
  final parameter Real alpha_roll = g * sin(theta) * (m * r - M * (Ro - r)) / D;
  final parameter Real alpha_slip = (r * m * g * sin(theta) - mu_k * Nc * (Ro - r)) / (J + m * r ^ 2);
  final parameter Real mu_min = (M / m) * tan(theta) * (J + m * r * Ro) / D;

  inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = animate, animateWorld = false, animateGravity = false);
  PM.Parts.Fixed origin(r = {0.0, 0.0});
  PM.Parts.FixedRotation inclineRot(alpha = -theta, animate = false);
  PM.Joints.Prismatic plankRail(r = {1, 0}, useFlange = true, s(start = xp0, fixed = true), v(start = 0.0, fixed = true), animate = false);
  PM.Parts.FixedTranslation plankCom(r = {plankLength / 2.0, plankThickness / 2.0}, animate = false);
  PM.Parts.Body plank(m = M, I = 0, animate = false);
  PM.Parts.FixedTranslation spoolMount(r = {0.0, plankThickness + Ro}, animate = false);
  PM.Joints.Prismatic spoolRail(r = {1, 0}, useFlange = true, s(start = xc0), v(fixed = false), animate = false);
  PM.Joints.Revolute spoolSpin(useFlange = true, phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true), animate = false);
  PM.Parts.Body spool(m = m, I = J, animate = false);
  Rot.IdealGearR2T winding(ratio = 1.0 / r, useSupportT = true);
  Trans.Fixed anchor(s0 = xc0);
  Rot.IdealGearR2T contactMap(ratio = 1.0 / Ro, useSupportT = true);
  Trans.SupportFriction contact(f_pos = [0.0, mu_k * Nc; 1.0, mu_k * Nc], peak = mu_s / mu_k, useSupport = true, useHeatPort = true);
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor calorimeter(C = 1.0, T(start = 300, fixed = true));

  Sollab.Visualizers.BoxView slopeVis(length = xp0 + plankLength + 0.8, height = 0.06, depth = 0.34, centerLocal = {(xp0 + plankLength + 0.8) / 2.0, -0.03, -0.02}, color = {95, 110, 128}, x = 0.0, y = 0.0, phi = -theta) if animate;
  Sollab.Visualizers.BoxView wallVis(length = 0.06, height = 0.34 + Ro, depth = 0.30, centerLocal = {-0.03, 0.17 + Ro / 2.0, 0.0}, color = {95, 110, 128}, x = 0.0, y = 0.0, phi = -theta) if animate;
  Sollab.Visualizers.BoxView plankVis(length = plankLength, height = plankThickness, depth = 0.26, centerLocal = {plankLength / 2.0, plankThickness / 2.0, 0.0}, color = {72, 126, 176}, x = plankRail.frame_b.x, y = plankRail.frame_b.y, phi = plankRail.frame_b.phi) if animate;
  Sollab.Visualizers.DiskView outerBack(radius = Ro, thickness = 0.05, zOffset = -0.08, color = {186, 104, 62}, x = spoolRail.frame_b.x, y = spoolRail.frame_b.y, phi = spoolSpin.frame_b.phi) if animate;
  Sollab.Visualizers.DiskView outerFront(radius = Ro, thickness = 0.05, zOffset = 0.08, color = {186, 104, 62}, x = spoolRail.frame_b.x, y = spoolRail.frame_b.y, phi = spoolSpin.frame_b.phi) if animate;
  Sollab.Visualizers.DiskView core(radius = r, thickness = 0.12, zOffset = 0.0, color = {230, 190, 70}, showSpoke = false, x = spoolRail.frame_b.x, y = spoolRail.frame_b.y, phi = spoolSpin.frame_b.phi) if animate;
  Sollab.Visualizers.RodView lineVis(radius = 0.008, color = {235, 235, 235}, A = Sollab.Geometry.framePoint(0.0, 0.0, -theta, {0.0, plankThickness + Ro - r, 0.0}), B = Sollab.Geometry.framePoint(0.0, 0.0, -theta, {spoolRail.s, plankThickness + Ro - r, 0.0})) if animate;

  SI.Position x_c = spoolRail.s;
  SI.Position x_p = plankRail.s;
  SI.Velocity v_c = spoolRail.v;
  SI.Velocity v_p = plankRail.v;
  SI.AngularVelocity omega = spoolSpin.w;
  SI.Acceleration a_c = spoolRail.a;
  SI.Acceleration a_p = plankRail.a;
  Real alpha_sim = der(spoolSpin.w);
  SI.Position onPlank = x_c - x_p;
  SI.Velocity slipRate = contact.v;
  Integer frictionMode = contact.mode;
  SI.Force f_plank = contact.f;
  SI.Force T_line = -winding.flangeT.f;
  SI.Force N_spool = (spool.frame_a.fx * sin(theta) + spool.frame_a.fy * cos(theta));
  SI.Energy E_kin = 0.5 * m * (spool.v[1] ^ 2 + spool.v[2] ^ 2) + 0.5 * J * spoolSpin.w ^ 2 + 0.5 * M * (plank.v[1] ^ 2 + plank.v[2] ^ 2);
  SI.Energy E_pot = g * (m * spool.r[2] + M * plank.r[2]);
  SI.Energy E_diss = calorimeter.C * (calorimeter.T - 300);
  SI.Energy E_tot = E_kin + E_pot + E_diss;
initial equation
  assert(onPlank > 0 and onPlank < plankLength, "spool must start on the plank");
  assert(Ro > r, "outer radius must exceed the winding radius");
equation
  assert(onPlank > 0.02 and onPlank < plankLength - 0.02, "spool left the plank (finite plank, model ends)");
  assert(T_line > 0, "line went slack (T <= 0): model invalid");
  assert(x_c > Ro + 0.05, "spool reached the anchor wall");
  connect(origin.frame, inclineRot.frame_a);
  connect(inclineRot.frame_b, plankRail.frame_a);
  connect(plankRail.frame_b, plankCom.frame_a);
  connect(plankCom.frame_b, plank.frame_a);
  connect(inclineRot.frame_b, spoolMount.frame_a);
  connect(spoolMount.frame_b, spoolRail.frame_a);
  connect(spoolRail.frame_b, spoolSpin.frame_a);
  connect(spoolSpin.frame_b, spool.frame_a);
  connect(spoolRail.flange_a, winding.supportT);
  connect(spoolSpin.flange_a, winding.flangeR);
  connect(winding.flangeT, anchor.flange);
  connect(spoolRail.flange_a, contactMap.supportT);
  connect(spoolSpin.flange_a, contactMap.flangeR);
  connect(contactMap.flangeT, contact.flange_a);
  connect(contact.support, plankRail.flange_a);
  connect(contact.heatPort, calorimeter.port);
  annotation(uses(Sollab(version = "0.1.0"), PlanarMechanics(version = "1.7.0"), Modelica(version = "4.1.0")), experiment(StartTime = 0, StopTime = 0.8, Interval = 0.002, Tolerance = 1e-10));
end SpoolOnPlank;
