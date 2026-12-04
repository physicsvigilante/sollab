model CompareOne
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = false) annotation(
    Placement(transformation(origin = {-100, 60}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Fixed support annotation(
    Placement(transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Prismatic rail(r = {1, 0}, s.start = 1.25, s.fixed = true, v.start = 0, v.fixed = true) annotation(
    Placement(transformation(origin = {-60, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body cart(m = 2, I = 0) annotation(
    Placement(transformation(origin = {-20, 30}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Revolute hinge(phi.start = 0.35, phi.fixed = true, w.start = 0, w.fixed = true) annotation(
    Placement(transformation(origin = {-20, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation rod(r = {0, -0.8}) annotation(
    Placement(transformation(origin = {20, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body bob(m = 0.5, I = 0) annotation(
    Placement(transformation(origin = {60, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Spring spring(c_x=24, c_y=0, c_phi=0, s_relx0=1)
    annotation(Placement(transformation(origin={-70,-30}, extent={{-10,-10},{10,10}})));
equation
  connect(support.frame, spring.frame_a);
  connect(spring.frame_b, cart.frame_a);
  connect(support.frame, rail.frame_a) annotation(
    Line(points = {{-110, 0}, {-70, 0}}, color = {95, 95, 95}));
  connect(rail.frame_b, cart.frame_a) annotation(
    Line(points = {{-50, 0}, {-50, 30}, {-30, 30}}, color = {95, 95, 95}));
  connect(rail.frame_b, hinge.frame_a) annotation(
    Line(points = {{-50, 0}, {-30, 0}}, color = {95, 95, 95}));
  connect(hinge.frame_b, rod.frame_a) annotation(
    Line(points = {{-10, 0}, {10, 0}}, color = {95, 95, 95}));
  connect(rod.frame_b, bob.frame_a) annotation(
    Line(points = {{30, 0}, {50, 0}}, color = {95, 95, 95}));
  annotation(
    uses(PlanarMechanics(version = "1.7.0")),
    experiment(StartTime = 0, StopTime = 10, Interval = 0.002, Tolerance = 1e-10));

end CompareOne;


