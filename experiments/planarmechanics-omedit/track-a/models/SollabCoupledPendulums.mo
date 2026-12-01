model SollabCoupledPendulums
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = false) annotation(
    Placement(transformation(origin = {-100, 60}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Fixed support1(r = {0, 0}) annotation(
    Placement(transformation(origin = {-100, 20}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Fixed support2(r = {0.6, 0}) annotation(
    Placement(transformation(origin = {-100, -30}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Revolute hinge1(phi.start = 0.1, phi.fixed = true, w.start = 0, w.fixed = true) annotation(
    Placement(transformation(origin = {-60, 20}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Revolute hinge2(phi.start = 0, phi.fixed = true, w.start = 0, w.fixed = true) annotation(
    Placement(transformation(origin = {-60, -30}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation rod1(r = {0, -0.8}) annotation(
    Placement(transformation(origin = {-20, 20}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation rod2(r = {0, -0.8}) annotation(
    Placement(transformation(origin = {-20, -30}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body bob1(m = 1, I = 0) annotation(
    Placement(transformation(origin = {20, 20}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body bob2(m = 1, I = 0) annotation(
    Placement(transformation(origin = {20, -30}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Spring spring(c_x = 8, c_y = 0, c_phi = 0, s_relx0 = 0.6, s_rely0 = 0) annotation(
    Placement(transformation(origin = {60, -4}, extent = {{-10, -10}, {10, 10}})));
equation
  connect(support1.frame, hinge1.frame_a) annotation(
    Line(points = {{-110, 20}, {-70, 20}}, color = {95, 95, 95}));
  connect(hinge1.frame_b, rod1.frame_a) annotation(
    Line(points = {{-50, 20}, {-30, 20}}, color = {95, 95, 95}));
  connect(rod1.frame_b, bob1.frame_a) annotation(
    Line(points = {{-10, 20}, {10, 20}}, color = {95, 95, 95}));
  connect(support2.frame, hinge2.frame_a) annotation(
    Line(points = {{-110, -30}, {-70, -30}}, color = {95, 95, 95}));
  connect(hinge2.frame_b, rod2.frame_a) annotation(
    Line(points = {{-50, -30}, {-30, -30}}, color = {95, 95, 95}));
  connect(rod2.frame_b, bob2.frame_a) annotation(
    Line(points = {{-10, -30}, {10, -30}}, color = {95, 95, 95}));
  connect(bob1.frame_a, spring.frame_a) annotation(
    Line(points = {{10, 20}, {10, -4}, {50, -4}}, color = {95, 95, 95}));
  connect(bob2.frame_a, spring.frame_b) annotation(
    Line(points = {{10, -30}, {10, -4}, {70, -4}}, color = {95, 95, 95}));
  annotation(
    uses(PlanarMechanics(version = "1.7.0")),
    experiment(StartTime = 0, StopTime = 8, Interval = 0.01, Tolerance = 1e-09));

end SollabCoupledPendulums;
