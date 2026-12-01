model SollabInteractiveSpringMass
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = true, animateGravity = false);
  PlanarMechanics.Parts.Fixed support(r = {0, 0});
  PlanarMechanics.Joints.Prismatic slider(r = {1, 0}, s.start = 1.3, s.fixed = true, v.start = 0, v.fixed = true, boxWidth = 0.05);
  PlanarMechanics.Parts.Body mass(m = 1.5, I = 0, sphereDiameter = 0.24, sphereColor = {70, 130, 180});
  PlanarMechanics.Parts.SpringDamper spring(c_x = 20, c_y = 0, c_phi = 0, d_x = 0.15, d_y = 0, d_phi = 0, s_relx0 = 0.8, s_rely0 = 0, numberOfWindings = 7, width = 0.12);
equation
  connect(support.frame, slider.frame_a);
  connect(slider.frame_b, mass.frame_a);
  connect(support.frame, spring.frame_a);
  connect(slider.frame_b, spring.frame_b);
  annotation(
    uses(PlanarMechanics(version = "1.7.0")),
    experiment(StartTime = 0, StopTime = 60, Interval = 0.02, Tolerance = 1e-06));
end SollabInteractiveSpringMass;
