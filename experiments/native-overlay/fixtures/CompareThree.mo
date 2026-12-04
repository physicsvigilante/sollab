model CompareThree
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
  PlanarMechanics.Parts.FixedTranslation secondPivot(r = {0.9, 0}, width = 0.04)
    annotation(Placement(transformation(origin = {-20, -45}, extent = {{-10,-10},{10,10}})));
  PlanarMechanics.Joints.Revolute hinge2(phi.start = 0, phi.fixed = true, w.start = 0, w.fixed = true)
    annotation(Placement(transformation(origin = {20,-45}, extent = {{-10,-10},{10,10}})));
  PlanarMechanics.Parts.FixedTranslation rod2(r = {0,-0.53}, width = 0.04)
    annotation(Placement(transformation(origin = {60,-45}, extent = {{-10,-10},{10,10}})));
  PlanarMechanics.Parts.Body bob2(m = 0.4, I = 0, sphereDiameter = 0.12, sphereColor = {215,95,30})
    annotation(Placement(transformation(origin = {100,-45}, extent = {{-10,-10},{10,10}})));
  model PlanarEndpoint
    PlanarMechanics.Interfaces.Frame_a planar;
    Modelica.Mechanics.MultiBody.Interfaces.Frame_b spatial;
  equation
    Connections.root(spatial.R);
    spatial.R = Modelica.Mechanics.MultiBody.Frames.nullRotation();
    spatial.r_0 = {planar.x, planar.y, 0};
    planar.fx = -spatial.f[1];
    planar.fy = -spatial.f[2];
    planar.t = -spatial.t[3];
  end PlanarEndpoint;
  model CentralSpring
    extends PlanarMechanics.Interfaces.PartialTwoFrames;
    parameter Modelica.Units.SI.Length L0;
    parameter Modelica.Units.SI.TranslationalSpringConstant k = 5;
    inner Modelica.Mechanics.MultiBody.World world(animateWorld=false, animateGravity=false, animateGround=false);
    PlanarEndpoint a, b;
    Modelica.Mechanics.MultiBody.Forces.Spring line(c=k, s_unstretched=L0,
      m=0, width=0.055, numberOfWindings=7, color={125,55,185});
  equation
    connect(frame_a, a.planar);
    connect(frame_b, b.planar);
    connect(a.spatial, line.frame_a);
    connect(b.spatial, line.frame_b);
  end CentralSpring;
  CentralSpring bobLink(L0=sqrt((0.9-0.8*sin(0.35))^2+(0.8*cos(0.35)-0.53)^2));
equation
  connect(bob.frame_a, bobLink.frame_a);
  connect(bob2.frame_a, bobLink.frame_b);
  connect(cart.frame_a, secondPivot.frame_a);
  connect(secondPivot.frame_b, hinge2.frame_a);
  connect(hinge2.frame_b, rod2.frame_a);
  connect(rod2.frame_b, bob2.frame_a);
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

end CompareThree;



