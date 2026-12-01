model SollabRotatingRodMass
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = true, animateGravity = false);
  PlanarMechanics.Parts.Fixed pivot(r = {0, 0});
  PlanarMechanics.Joints.Revolute hub(phi.start = 0, phi.fixed = true, w.start = 6.0, w.fixed = true);
  PlanarMechanics.Parts.FixedTranslation rod(r = {5.0, 0}, width = 0.04, color = {100, 116, 139});
  PlanarMechanics.Parts.Body rodTip(m = 0, I = 0.2, sphereDiameter = 0.08, sphereColor = {100, 116, 139});
  PlanarMechanics.Joints.Prismatic slider(useFlange = true, r = {1, 0}, s.start = 1.3, s.fixed = true, v.start = 0, v.fixed = true, boxWidth = 0.04);
  Modelica.Mechanics.Translational.Components.Spring spring(c = 45, s_rel0 = 1.0);
  PlanarMechanics.Parts.Body mass(m = 1.0, I = 0, sphereDiameter = 0.22, sphereColor = {220, 90, 50});
equation
  connect(pivot.frame, hub.frame_a);
  connect(hub.frame_b, rod.frame_a);
  connect(rod.frame_b, rodTip.frame_a);
  connect(hub.frame_b, slider.frame_a);
  connect(slider.support, spring.flange_a);
  connect(slider.flange_a, spring.flange_b);
  connect(slider.frame_b, mass.frame_a);
  annotation(
    uses(PlanarMechanics(version = "1.7.0"), Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 10, Interval = 0.01, Tolerance = 1e-08));
end SollabRotatingRodMass;
