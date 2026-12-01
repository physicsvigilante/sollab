model SollabMovingWedgeSource
  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = true, animateGravity = false) annotation(Placement(transformation(origin = {-100, 60}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Fixed support(r = {0, 0}) annotation(Placement(transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Prismatic floorTrack(r = {1, 0}, s.start = 1.0, s.fixed = true, v.start = 0, v.fixed = true, boxWidth = 0.06) annotation(Placement(transformation(origin = {-60, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation wedgeBase(r = {3.4641016151377544, 0}, width = 0.08, color = {100, 116, 139}) annotation(Placement(transformation(origin = {-20, -40}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation wedgeBack(r = {0, 2.0}, width = 0.08, color = {100, 116, 139}) annotation(Placement(transformation(origin = {-20, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation wedgeSlope(r = {3.4641016151377544, -2.0}, width = 0.08, color = {100, 116, 139}) annotation(Placement(transformation(origin = {20, 40}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.FixedTranslation wedgeComOffset(r = {1.1547005383792515, 0.6666666666666666}, animate = false) annotation(Placement(transformation(origin = {-20, 40}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body wedgeBody(m = 4, I = 0, sphereDiameter = 0.30, sphereColor = {70, 130, 180}) annotation(Placement(transformation(origin = {20, 80}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Joints.Prismatic slideJoint(r = {0.8660254037844386, -0.5}, s.start = 0.3, s.fixed = true, v.start = 0, v.fixed = true, animate = false) annotation(Placement(transformation(origin = {20, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body blockBody(m = 1, I = 0, sphereDiameter = 0.22, sphereColor = {220, 90, 50}) annotation(Placement(transformation(origin = {60, 0}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body wedgeToe(m = 0, I = 0, sphereDiameter = 0.09, sphereColor = {100, 116, 139}) annotation(Placement(transformation(origin = {20, -40}, extent = {{-10, -10}, {10, 10}})));
  PlanarMechanics.Parts.Body wedgeSlopeTip(m = 0, I = 0, animate = false) annotation(Placement(transformation(origin = {60, 40}, extent = {{-10, -10}, {10, 10}})));
equation
  connect(support.frame, floorTrack.frame_a);
  connect(floorTrack.frame_b, wedgeBase.frame_a);
  connect(floorTrack.frame_b, wedgeBack.frame_a);
  connect(floorTrack.frame_b, wedgeComOffset.frame_a);
  connect(wedgeComOffset.frame_b, wedgeBody.frame_a);
  connect(wedgeBack.frame_b, wedgeSlope.frame_a);
  connect(wedgeBack.frame_b, slideJoint.frame_a);
  connect(slideJoint.frame_b, blockBody.frame_a);
  connect(wedgeBase.frame_b, wedgeToe.frame_a);
  connect(wedgeSlope.frame_b, wedgeSlopeTip.frame_a);
  annotation(
    uses(PlanarMechanics(version = "1.7.0")),
    experiment(StartTime = 0, StopTime = 1.1, Interval = 0.005, Tolerance = 1e-09));
end SollabMovingWedgeSource;
