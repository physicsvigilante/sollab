model SollabMovingWedgesSprings
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = true, animateGravity = false);
  PlanarMechanics.Parts.Fixed leftWall(r = {0, 0});
  PlanarMechanics.Parts.Fixed rightWall(r = {8.330127018922193, 0});

  // Left wedge (M1 = 3 kg), slopes down-right at 30 deg (length 2.5 m)
  PlanarMechanics.Joints.Prismatic track1(r = {1, 0}, s.start = 1.0, s.fixed = true, v.start = 0, v.fixed = true, boxWidth = 0.05);
  PlanarMechanics.Parts.FixedTranslation wedge1Base(r = {2.1650635094610964, 0}, width = 0.07, color = {100, 116, 139});
  PlanarMechanics.Parts.FixedTranslation wedge1Back(r = {0, 1.25}, width = 0.07, color = {100, 116, 139});
  PlanarMechanics.Parts.FixedTranslation wedge1Slope(r = {2.1650635094610964, -1.25}, width = 0.07, color = {100, 116, 139});
  PlanarMechanics.Parts.FixedTranslation wedge1Com(r = {0.7216878364870322, 0.4166666666666667}, animate = false);
  PlanarMechanics.Parts.Body wedge1Body(m = 3.0, I = 0, sphereDiameter = 0.26, sphereColor = {70, 130, 180});
  PlanarMechanics.Parts.Body wedge1Toe(m = 0, I = 0, sphereDiameter = 0.08, sphereColor = {100, 116, 139});
  PlanarMechanics.Parts.Body wedge1SlopeTip(m = 0, I = 0, animate = false);

  PlanarMechanics.Joints.Prismatic slide1(r = {0.8660254037844386, -0.5}, s.start = 0.4, s.fixed = true, v.start = 0, v.fixed = true, animate = false);
  PlanarMechanics.Parts.Body block1(m = 1.2, I = 0, sphereDiameter = 0.20, sphereColor = {220, 90, 50});
  PlanarMechanics.Parts.Spring inclineSpring1(c_x = 20, c_y = 20, c_phi = 0, s_relx0 = 0.34641016151377546, s_rely0 = -0.2, numberOfWindings = 6, width = 0.09);

  // Right wedge (M2 = 3 kg), mirror image sloping down-left at 30 deg
  PlanarMechanics.Joints.Prismatic track2(r = {1, 0}, s.start = 5.165063509461096, s.fixed = true, v.start = 0, v.fixed = true, animate = false);
  PlanarMechanics.Parts.FixedTranslation wedge2Base(r = {2.1650635094610964, 0}, width = 0.07, color = {100, 116, 139});
  PlanarMechanics.Parts.FixedTranslation wedge2Back(r = {0, 1.25}, width = 0.07, color = {100, 116, 139});
  PlanarMechanics.Parts.FixedTranslation wedge2Slope(r = {-2.1650635094610964, -1.25}, width = 0.07, color = {100, 116, 139});
  PlanarMechanics.Parts.FixedTranslation wedge2Com(r = {1.4433756729740643, 0.4166666666666667}, animate = false);
  PlanarMechanics.Parts.Body wedge2Body(m = 3.0, I = 0, sphereDiameter = 0.26, sphereColor = {70, 130, 180});
  PlanarMechanics.Parts.Body wedge2Toe(m = 0, I = 0, sphereDiameter = 0.08, sphereColor = {100, 116, 139});
  PlanarMechanics.Parts.Body wedge2SlopeTip(m = 0, I = 0, animate = false);

  PlanarMechanics.Joints.Prismatic slide2(r = {-0.8660254037844386, -0.5}, s.start = 1.2, s.fixed = true, v.start = 0, v.fixed = true, animate = false);
  PlanarMechanics.Parts.Body block2(m = 1.2, I = 0, sphereDiameter = 0.20, sphereColor = {50, 160, 110});
  PlanarMechanics.Parts.Spring inclineSpring2(c_x = 20, c_y = 20, c_phi = 0, s_relx0 = -0.34641016151377546, s_rely0 = -0.2, numberOfWindings = 6, width = 0.09);

  // Horizontal springs: left wall <-> wedge1 <-> wedge2 <-> right wall
  PlanarMechanics.Parts.Spring wallSpring1(c_x = 18, c_y = 0, c_phi = 0, s_relx0 = 1.0, s_rely0 = 0, numberOfWindings = 6, width = 0.10);
  PlanarMechanics.Parts.Spring wedgeCoupler(c_x = 15, c_y = 0, c_phi = 0, s_relx0 = 2.0, s_rely0 = 0, numberOfWindings = 8, width = 0.12);
  PlanarMechanics.Parts.Spring wallSpring2(c_x = 18, c_y = 0, c_phi = 0, s_relx0 = 1.0, s_rely0 = 0, numberOfWindings = 6, width = 0.10);

equation
  // Wedge 1 tree
  connect(leftWall.frame, track1.frame_a);
  connect(track1.frame_b, wedge1Base.frame_a);
  connect(wedge1Base.frame_b, wedge1Toe.frame_a);
  connect(track1.frame_b, wedge1Back.frame_a);
  connect(track1.frame_b, wedge1Com.frame_a);
  connect(wedge1Com.frame_b, wedge1Body.frame_a);
  connect(wedge1Back.frame_b, wedge1Slope.frame_a);
  connect(wedge1Slope.frame_b, wedge1SlopeTip.frame_a);
  connect(wedge1Back.frame_b, slide1.frame_a);
  connect(slide1.frame_b, block1.frame_a);
  connect(wedge1Back.frame_b, inclineSpring1.frame_a);
  connect(block1.frame_a, inclineSpring1.frame_b);

  // Wedge 2 tree
  connect(leftWall.frame, track2.frame_a);
  connect(track2.frame_b, wedge2Base.frame_a);
  connect(wedge2Base.frame_b, wedge2Toe.frame_a);
  connect(wedge2Base.frame_b, wedge2Back.frame_a);
  connect(track2.frame_b, wedge2Com.frame_a);
  connect(wedge2Com.frame_b, wedge2Body.frame_a);
  connect(wedge2Back.frame_b, wedge2Slope.frame_a);
  connect(wedge2Slope.frame_b, wedge2SlopeTip.frame_a);
  connect(wedge2Back.frame_b, slide2.frame_a);
  connect(slide2.frame_b, block2.frame_a);
  connect(wedge2Back.frame_b, inclineSpring2.frame_a);
  connect(block2.frame_a, inclineSpring2.frame_b);

  // Horizontal springs
  connect(leftWall.frame, wallSpring1.frame_a);
  connect(track1.frame_b, wallSpring1.frame_b);
  connect(wedge1Toe.frame_a, wedgeCoupler.frame_a);
  connect(track2.frame_b, wedgeCoupler.frame_b);
  connect(wedge2Toe.frame_a, wallSpring2.frame_a);
  connect(rightWall.frame, wallSpring2.frame_b);

  annotation(
    uses(PlanarMechanics(version = "1.7.0")),
    experiment(StartTime = 0, StopTime = 8, Interval = 0.01, Tolerance = 1e-09));
end SollabMovingWedgesSprings;
