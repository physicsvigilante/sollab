model SollabDoubleElasticPendulum
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = true, animateGravity = false);
  PlanarMechanics.Parts.Fixed pivot(r = {0, 0});

  PlanarMechanics.Joints.Revolute hinge1(phi.start = 0.7, phi.fixed = true, w.start = 0, w.fixed = true);
  PlanarMechanics.Joints.Prismatic elastic1(useFlange = true, r = {0, -1}, s.start = 1.15, s.fixed = true, v.start = 0, v.fixed = true, boxWidth = 0.05);
  Modelica.Mechanics.Translational.Components.Spring spring1(c = 35, s_rel0 = 0.9);
  PlanarMechanics.Parts.Body bob1(m = 1.0, I = 0, sphereDiameter = 0.22, sphereColor = {70, 130, 180});

  PlanarMechanics.Joints.Revolute hinge2(phi.start = -0.5, phi.fixed = true, w.start = 1.5, w.fixed = true);
  PlanarMechanics.Joints.Prismatic elastic2(useFlange = true, r = {0, -1}, s.start = 1.0, s.fixed = true, v.start = 0, v.fixed = true, boxWidth = 0.04);
  Modelica.Mechanics.Translational.Components.Spring spring2(c = 25, s_rel0 = 0.8);
  PlanarMechanics.Parts.Body bob2(m = 0.8, I = 0, sphereDiameter = 0.18, sphereColor = {220, 90, 50});

equation
  connect(pivot.frame, hinge1.frame_a);
  connect(hinge1.frame_b, elastic1.frame_a);
  connect(elastic1.support, spring1.flange_a);
  connect(elastic1.flange_a, spring1.flange_b);
  connect(elastic1.frame_b, bob1.frame_a);

  connect(elastic1.frame_b, hinge2.frame_a);
  connect(hinge2.frame_b, elastic2.frame_a);
  connect(elastic2.support, spring2.flange_a);
  connect(elastic2.flange_a, spring2.flange_b);
  connect(elastic2.frame_b, bob2.frame_a);

  annotation(
    uses(PlanarMechanics(version = "1.7.0"), Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 10, Interval = 0.01, Tolerance = 1e-09));
end SollabDoubleElasticPendulum;
