package ForceProvenance
  import PM = PlanarMechanics;
  import SI = Modelica.Units.SI;
  import Tr = Modelica.Mechanics.Translational.Components;

  model SpringMass
    parameter Real m=2;
    parameter Real k=12;
    parameter Real d=0.8;
    Tr.Fixed wall;
    Tr.Mass body(m=m,s(start=0.2,fixed=true),v(start=0,fixed=true));
    Tr.Spring spring(c=k,s_rel0=0);
    Tr.Damper damper(d=d);
  equation
    connect(wall.flange,spring.flange_a);
    connect(wall.flange,damper.flange_a);
    connect(body.flange_a,spring.flange_b);
    connect(body.flange_a,damper.flange_b);
  end SpringMass;

  model CartPendulum
    parameter Boolean mounted=false;
    parameter Real M=2;
    parameter Real m=0.5;
    parameter Real L=0.8;
    parameter Real k=12;
    inner PM.PlanarWorld planarWorld(enableAnimation=false, constantGravity={0,-9.81});
    PM.Parts.Fixed ground;
    PM.Joints.Prismatic rail(r={1,0},useFlange=mounted,animate=false,
      s(start=0.15,fixed=true),v(start=0,fixed=true));
    PM.Parts.Body cart(m=M,I=0,animate=false);
    PM.Joints.Revolute hinge(animate=false,phi(start=0.45,fixed=true),w(start=0,fixed=true));
    PM.Parts.FixedTranslation rod(r={0,-L},animate=false);
    PM.Parts.Body bob(m=m,I=0,animate=false);
    Tr.Spring cartSpring(c=k,s_rel0=0) if mounted;
  equation
    connect(ground.frame,rail.frame_a);
    connect(rail.frame_b,cart.frame_a);
    connect(rail.frame_b,hinge.frame_a);
    connect(hinge.frame_b,rod.frame_a);
    connect(rod.frame_b,bob.frame_a);
    connect(rail.support,cartSpring.flange_a);
    connect(rail.flange_a,cartSpring.flange_b);
  end CartPendulum;
  model SpringCartPendulum
    extends CartPendulum(final mounted=true);
  end SpringCartPendulum;
  model MovingWedgeGF
    parameter SI.Angle theta = 0.60;
    parameter Real mu_s = 0.30;
    parameter Real mu_k = 0.20;
    parameter SI.Mass M_wedge = 4.0;
    parameter SI.Mass m_block = 1.5;
    parameter SI.Acceleration g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g}, enableAnimation=false);
    PM.Parts.Fixed ground(r = {0.0, 0.0}, phi = 0.0);
    PM.Joints.Prismatic wedgeRail(
      r = {1.0, 0.0}, animate = false,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body wedgeBody(m = M_wedge, I = 0.0, animate=false);
    PM.Parts.FixedRotation slopeRot(alpha = -theta, animate = false);
    Sollab.Mechanics.GuideFriction slopeGuide(
      r = {1.0, 0.0}, supportSide = 1, mu_s = mu_s, mu_k = mu_k,
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    PM.Parts.Body blockBody(m = m_block, I = 0.0, animate=false);
  equation
    connect(ground.frame, wedgeRail.frame_a);
    connect(wedgeRail.frame_b, wedgeBody.frame_a);
    connect(wedgeRail.frame_b, slopeRot.frame_a);
    connect(slopeRot.frame_b, slopeGuide.frame_a);
    connect(slopeGuide.frame_b, blockBody.frame_a);
  end MovingWedgeGF;
end ForceProvenance;

