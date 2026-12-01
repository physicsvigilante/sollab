model SollabCoupledCartPendulums
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = true, animateGravity = false) annotation(Placement(transformation(origin = {-100, 80}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Fixed support(r = {0, 0}) annotation(Placement(transformation(origin = {-100, 10}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Prismatic rail1(r = {1, 0}, s.start = 0.4, s.fixed = true, v.start = 0, v.fixed = true, boxWidth = 0.04) annotation(Placement(transformation(origin = {-60, 40}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Prismatic rail2(r = {1, 0}, s.start = 1.6, s.fixed = true, v.start = 0, v.fixed = true, boxWidth = 0.04) annotation(Placement(transformation(origin = {-60, -20}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body cart1(m = 2.0, I = 0, sphereDiameter = 0.22, sphereColor = {70, 130, 180}) annotation(Placement(transformation(origin = {-20, 70}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body cart2(m = 2.0, I = 0, sphereDiameter = 0.22, sphereColor = {70, 130, 180}) annotation(Placement(transformation(origin = {-20, -50}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Spring cartSpring(c_x = 12.0, c_y = 0, c_phi = 0, s_relx0 = 1.2, s_rely0 = 0, numberOfWindings = 8, width = 0.12) annotation(Placement(transformation(origin = {-20, 10}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Revolute hinge1(phi.start = 0.25, phi.fixed = true, w.start = 0, w.fixed = true) annotation(Placement(transformation(origin = {20, 40}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Revolute hinge2(phi.start = 0.0, phi.fixed = true, w.start = 0, w.fixed = true) annotation(Placement(transformation(origin = {20, -20}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation rod1(r = {0, -1.0}, width = 0.04, color = {100, 116, 139}) annotation(Placement(transformation(origin = {60, 40}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation rod2(r = {0, -1.0}, width = 0.04, color = {100, 116, 139}) annotation(Placement(transformation(origin = {60, -20}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body bob1(m = 1.0, I = 0, sphereDiameter = 0.18, sphereColor = {220, 90, 50}) annotation(Placement(transformation(origin = {100, 40}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body bob2(m = 1.0, I = 0, sphereDiameter = 0.18, sphereColor = {220, 90, 50}) annotation(Placement(transformation(origin = {100, -20}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Spring bobSpring(c_x = 6.0, c_y = 0, c_phi = 0, s_relx0 = 1.2, s_rely0 = 0, numberOfWindings = 8, width = 0.10) annotation(Placement(transformation(origin = {100, 10}, extent = {{-10, -10}, {10, 10}})));
equation
  connect(support.frame, rail1.frame_a);
  connect(support.frame, rail2.frame_a);
  connect(rail1.frame_b, cart1.frame_a);
  connect(rail2.frame_b, cart2.frame_a);
  connect(rail1.frame_b, cartSpring.frame_a);
  connect(rail2.frame_b, cartSpring.frame_b);
  connect(rail1.frame_b, hinge1.frame_a);
  connect(rail2.frame_b, hinge2.frame_a);
  connect(hinge1.frame_b, rod1.frame_a);
  connect(hinge2.frame_b, rod2.frame_a);
  connect(rod1.frame_b, bob1.frame_a);
  connect(rod2.frame_b, bob2.frame_a);
  connect(bob1.frame_a, bobSpring.frame_a);
  connect(bob2.frame_a, bobSpring.frame_b);
  annotation(
    uses(PlanarMechanics(version = "1.7.0")),
    experiment(StartTime = 0, StopTime = 12, Interval = 0.005, Tolerance = 1e-09));
end SollabCoupledCartPendulums;
