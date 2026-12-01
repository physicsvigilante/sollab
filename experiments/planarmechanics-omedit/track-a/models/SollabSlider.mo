model SollabSlider
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = false) annotation(
    Placement(transformation(origin = {-90, 50}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Fixed support annotation(
    Placement(transformation(origin = {-90, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Prismatic slider(r = {1, 0}, s.start = 0.5, s.fixed = true, v.start = 0, v.fixed = true) annotation(
    Placement(transformation(origin = {-40, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body cart(m = 1.5, I = 0) annotation(
    Placement(transformation(origin = {10, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.SpringDamper spring(c_x = 20, c_y = 0, c_phi = 0, d_x = 0.6, d_y = 0, d_phi = 0) annotation(
    Placement(transformation(origin = {-40, -40}, extent = {{-10, -10}, {10, 10}})));
equation
  connect(support.frame, slider.frame_a) annotation(
    Line(points = {{-100, 0}, {-50, 0}}, color = {95, 95, 95}));
  connect(slider.frame_b, cart.frame_a) annotation(
    Line(points = {{-30, 0}, {0, 0}}, color = {95, 95, 95}));
  connect(support.frame, spring.frame_a) annotation(
    Line(points = {{-100, 0}, {-100, -40}, {-50, -40}}, color = {95, 95, 95}));
  connect(slider.frame_b, spring.frame_b) annotation(
    Line(points = {{-30, 0}, {-30, -40}}, color = {95, 95, 95}));
  annotation(
    uses(PlanarMechanics(version = "1.7.0")),
    experiment(StartTime = 0, StopTime = 6, Interval = 0.01, Tolerance = 1e-09));

end SollabSlider;
