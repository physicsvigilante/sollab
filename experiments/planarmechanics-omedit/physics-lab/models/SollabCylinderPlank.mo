model SollabCylinderPlank
  parameter Modelica.Units.SI.Mass M_plank = 2.0 "Mass of freely moving plank";
  parameter Modelica.Units.SI.Mass m_cyl = 1.5 "Mass of solid uniform cylinder";
  parameter Modelica.Units.SI.Length R = 0.35 "Cylinder radius";
  parameter Modelica.Units.SI.Length L_plank = 40.0 "Plank length";
  parameter Modelica.Units.SI.Force F_plank = 4.0 "Horizontal pull force on plank";
  parameter Modelica.Units.SI.Position x_rel0 = 39.5 "Initial cylinder position on plank";
  parameter Modelica.Units.SI.Velocity v_plank0 = 0.0 "Initial plank velocity";

  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = true, animateGravity = false);
  PlanarMechanics.Parts.Fixed support(r = {0, 0});

  // Freely moving horizontal plank
  PlanarMechanics.Joints.Prismatic plankRail(useFlange = true, r = {1, 0}, s.start = 0.5, s.fixed = true, v.start = v_plank0, v.fixed = true, animate = false);
  Modelica.Mechanics.Translational.Sources.ConstantForce pullForce(f_constant = F_plank);
  PlanarMechanics.Parts.FixedTranslation plankBar(r = {L_plank, 0}, width = 0.08, color = {100, 116, 139});
  PlanarMechanics.Parts.FixedTranslation plankCom(r = {L_plank / 2, 0}, animate = false);
  PlanarMechanics.Parts.Body plankBody(m = M_plank, I = 0, animate = false);
  PlanarMechanics.Parts.Body plankEnd(m = 0, I = 0, sphereDiameter = 0.08, sphereColor = {100, 116, 139});

  // Rolling cylinder on top of plank (no-slip via IdealGearR2T: phi = -s_rel / R)
  PlanarMechanics.Parts.FixedTranslation cylHeight(r = {0, R + 0.04}, animate = false);
  PlanarMechanics.Joints.Prismatic cylRail(useFlange = true, r = {1, 0}, s.start = x_rel0, s.fixed = true, v.start = 0, v.fixed = true, animate = false);
  PlanarMechanics.Joints.Revolute cylSpin(useFlange = true, phi.start = -x_rel0 / R, w.start = 0, cylinderDiameter = 2 * R, cylinderLength = 0.22, cylinderColor = {210, 80, 55}, extraLine = true);
  Modelica.Mechanics.Rotational.Components.IdealGearR2T noSlip(ratio = -1 / R);
  PlanarMechanics.Parts.Body cylBody(m = m_cyl, I = 0.5 * m_cyl * R * R, sphereDiameter = 0.12, sphereColor = {240, 240, 240});
  PlanarMechanics.Parts.FixedTranslation spoke(r = {R, 0}, width = 0.04, zPosition = 0.12, color = {245, 245, 245});
  PlanarMechanics.Parts.Body spokeTip(m = 0, I = 0, sphereDiameter = 0.07, zPosition = 0.12, sphereColor = {245, 245, 245});

equation
  connect(support.frame, plankRail.frame_a);
  connect(plankRail.flange_a, pullForce.flange);
  connect(plankRail.frame_b, plankBar.frame_a);
  connect(plankBar.frame_b, plankEnd.frame_a);
  connect(plankRail.frame_b, plankCom.frame_a);
  connect(plankCom.frame_b, plankBody.frame_a);

  connect(plankRail.frame_b, cylHeight.frame_a);
  connect(cylHeight.frame_b, cylRail.frame_a);
  connect(cylRail.frame_b, cylSpin.frame_a);
  connect(cylSpin.flange_a, noSlip.flangeR);
  connect(cylRail.flange_a, noSlip.flangeT);
  connect(cylSpin.frame_b, cylBody.frame_a);
  connect(cylSpin.frame_b, spoke.frame_a);
  connect(spoke.frame_b, spokeTip.frame_a);

  annotation(
    uses(PlanarMechanics(version = "1.7.0"), Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 30, Interval = 0.02, Tolerance = 1e-08));
end SollabCylinderPlank;
