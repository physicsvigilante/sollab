model SollabFourBarSprings
  parameter Modelica.Units.SI.Mass m_coupler = 1.2 "Coupler mass";
  parameter Modelica.Units.SI.Mass m_rocker = 1.0 "Rocker mass";
  parameter Modelica.Units.SI.TranslationalSpringConstant k_lin = 12.0 "Coupler spring stiffness";
  parameter Modelica.Units.SI.RotationalSpringConstant k_rot = 8.0 "Rocker torsional spring stiffness";
  parameter Modelica.Units.SI.RotationalDampingConstant d_rot = 0.15 "Rocker torsional damping";
  parameter Modelica.Units.SI.AngularVelocity w_crank0 = 4.5 "Initial crank angular velocity";

  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = true, animateGravity = false);
  PlanarMechanics.Parts.Fixed pivotA(r = {0, 0});
  PlanarMechanics.Parts.Fixed pivotD(r = {2.0, 0});
  PlanarMechanics.Parts.Fixed springPost(r = {1.5, 2.6});

  // Crank AB (L = 0.8 m)
  PlanarMechanics.Joints.Revolute jointA(phi.start = Modelica.Constants.pi / 2, phi.fixed = true, w.start = w_crank0, w.fixed = true, stateSelect = StateSelect.always, extraLine = true);
  PlanarMechanics.Parts.FixedTranslation crank(r = {0.8, 0}, width = 0.05, color = {220, 90, 50});

  // Coupler BC (L = 2.2 m) + midpoint mass + zero-rest-length isotropic spring to springPost
  PlanarMechanics.Joints.Revolute jointB(phi.start = -0.8);
  PlanarMechanics.Parts.FixedTranslation coupler(r = {2.2, 0}, width = 0.05, color = {70, 130, 180});
  PlanarMechanics.Parts.FixedTranslation couplerCom(r = {1.1, 0}, animate = false);
  PlanarMechanics.Parts.Body couplerBody(m = m_coupler, I = 0.15, sphereDiameter = 0.18, sphereColor = {70, 130, 180});
  PlanarMechanics.Parts.Spring couplerSpring(c_x = k_lin, c_y = k_lin, c_phi = 0, s_relx0 = 0, s_rely0 = 0, numberOfWindings = 7, width = 0.10);

  // Rocker DC (L = 1.8 m) + torsional spring-damper at pivot D
  PlanarMechanics.Joints.Revolute jointD(useFlange = true, phi.start = 0.3, extraLine = true);
  Modelica.Mechanics.Rotational.Components.SpringDamper rockerSpring(c = k_rot, d = d_rot, phi_rel0 = 0);
  Modelica.Mechanics.Rotational.Components.Fixed rotGround;
  PlanarMechanics.Parts.FixedTranslation rocker(r = {0, 1.8}, width = 0.05, color = {50, 160, 110});
  PlanarMechanics.Parts.FixedTranslation rockerCom(r = {0, 0.9}, animate = false);
  PlanarMechanics.Parts.Body rockerBody(m = m_rocker, I = 0.15, sphereDiameter = 0.16, sphereColor = {50, 160, 110});
  PlanarMechanics.Joints.Revolute jointC(phi.start = -1.5);

equation
  // Closed 4-bar loop: A -> crank -> B -> coupler -> C -> rocker -> D
  connect(pivotA.frame, jointA.frame_a);
  connect(jointA.frame_b, crank.frame_a);
  connect(crank.frame_b, jointB.frame_a);
  connect(jointB.frame_b, coupler.frame_a);
  connect(coupler.frame_b, jointC.frame_a);
  connect(jointC.frame_b, rocker.frame_b);
  connect(rocker.frame_a, jointD.frame_b);
  connect(pivotD.frame, jointD.frame_a);

  // Coupler mass & spring
  connect(jointB.frame_b, couplerCom.frame_a);
  connect(couplerCom.frame_b, couplerBody.frame_a);
  connect(couplerCom.frame_b, couplerSpring.frame_a);
  connect(springPost.frame, couplerSpring.frame_b);

  // Rocker mass & torsional spring-damper
  connect(jointD.frame_b, rockerCom.frame_a);
  connect(rockerCom.frame_b, rockerBody.frame_a);
  connect(jointD.flange_a, rockerSpring.flange_b);
  connect(rotGround.flange, rockerSpring.flange_a);

  annotation(
    uses(PlanarMechanics(version = "1.7.0"), Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 10, Interval = 0.01, Tolerance = 1e-08));
end SollabFourBarSprings;
