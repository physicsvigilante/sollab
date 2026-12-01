model SollabMCPPendulumProbe
  inner PlanarMechanics.PlanarWorld planarWorld annotation(
    Placement(transformation(origin = {-70, 60}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Fixed support annotation(
    Placement(transformation(origin = {-70, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Revolute pivot(phi.start = 0.5, phi.fixed = true, w.start = 0, w.fixed = true)  annotation(
    Placement(transformation(origin = {-30, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation rod(r = {0, -0.9})  annotation(
    Placement(transformation(origin = {10, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body bob(m = 1.7, I = 0.05)  annotation(
    Placement(transformation(origin = {56, 0}, extent = {{-10, -10}, {10, 10}})));
equation
  connect(support.frame, pivot.frame_a) annotation(
    Line(points = {{-80, 0}, {-40, 0}}, color = {95, 95, 95}));
  connect(pivot.frame_b, rod.frame_a) annotation(
    Line(points = {{-20, 0}, {0, 0}}, color = {95, 95, 95}));
  connect(rod.frame_b, bob.frame_a) annotation(
    Line(points = {{20, 0}, {46, 0}}, color = {95, 95, 95}));

annotation(
    uses(PlanarMechanics(version = "1.7.0")));
end SollabMCPPendulumProbe;
