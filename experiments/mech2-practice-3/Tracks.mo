package Tracks
  import P = PlanarMechanics;
  import R = Modelica.Mechanics.Rotational.Components;
  import T = Modelica.Mechanics.Translational.Components;
  import SI = Modelica.Units.SI;

  model TautSwing
    parameter SI.Length L = 1.35;
    parameter SI.Mass m = 1.7;
    parameter SI.Angle q0 = 0.35;
    parameter SI.AngularVelocity w0 = 4;
    parameter SI.Time checkpoint = 0.12;
    parameter Boolean capture = false;
    inner P.PlanarWorld planarWorld(constantGravity={0,-9.81}, enableAnimation=false);
    P.Parts.Fixed pivot;
    P.Joints.Revolute swing(phi(start=q0,fixed=true),w(start=w0,fixed=true));
    P.Parts.FixedTranslation tether(r={0,-L});
    P.Joints.Revolute bearing;
    P.Parts.Body bob(m=m,I=0.02,phi(start=0,fixed=true),w(start=0,fixed=true));
    SI.Force tension = {-sin(swing.phi),cos(swing.phi)}*bob.f;
  initial equation
    assert(tension > 0, "Taut swing requires positive initial tension");
  equation
    connect(pivot.frame,swing.frame_a);
    connect(swing.frame_b,tether.frame_a);
    connect(tether.frame_b,bearing.frame_a);
    connect(bearing.frame_b,bob.frame_a);
    when tension <= 0 then
      terminate("tether slack");
    end when;
    when capture and time >= checkpoint then
      terminate("taut successor checkpoint");
    end when;
  end TautSwing;

  model SlackFlight
    parameter SI.Length L = 1.35;
    parameter SI.Mass m = 1.7;
    parameter SI.Position x0 = 1.341958322967, y0 = 0.147132115524;
    parameter SI.Velocity vx0 = -0.130936869805, vy0 = 1.194245196521;
    parameter SI.Angle phi0 = 0;
    parameter SI.AngularVelocity w0 = 0;
    inner P.PlanarWorld planarWorld(constantGravity={0,-9.81}, enableAnimation=false);
    P.Parts.Body bob(m=m,I=0.02,r(start={x0,y0},each fixed=true),
      v(start={vx0,vy0},each fixed=true),phi(start=phi0,fixed=true),w(start=w0,fixed=true));
    SI.Length radius = sqrt(bob.r*bob.r);
    SI.Velocity radialRate = bob.r*bob.v/radius;
    discrete Boolean armed(start=false,fixed=true);
  initial equation
    assert(abs(radius-L) < 1e-7 and abs(radialRate) < 1e-7 and vy0 > 0,
      "Slack flight requires a tangent upward departure at full extension");
  equation
    when radius < L - 1e-5 then
      armed = true;
    end when;
    when armed and radius >= L then
      assert(radialRate > 0, "Full extension requires outward motion");
      terminate("tether full extension");
    end when;
  end SlackFlight;

  model RoughArc
    parameter SI.Length L = 1.82;
    parameter SI.Mass m = 1.15;
    parameter Real mu = 0.17;
    parameter SI.Angle q0 = -1.19;
    parameter SI.AngularVelocity w0 = 0.55;
    inner P.PlanarWorld planarWorld(constantGravity={0,-9.81}, enableAnimation=false);
    P.Parts.Fixed center(r={0,L});
    P.Joints.Revolute orbit(useFlange=true,phi(start=q0,fixed=true),w(start=w0,fixed=true));
    P.Parts.FixedTranslation arm(r={0,-L});
    P.Parts.Body bead(m=m,I=0);
    R.Brake brake(mu_pos=[0,mu;10,mu],cgeo=L,fn_max=m*9.81);
    SI.Force normal = {-sin(orbit.phi),cos(orbit.phi)}*bead.f;
  initial equation
    assert(q0 < 0 and w0 > 0 and normal > 0, "Arc requires forward loaded entry");
  equation
    connect(center.frame,orbit.frame_a);
    connect(orbit.frame_b,arm.frame_a);
    connect(arm.frame_b,bead.frame_a);
    connect(orbit.flange_a,brake.flange_a);
    brake.f_normalized = max(normal,0)/brake.fn_max;
    when orbit.phi >= 0 then
      terminate("arc tangent exit");
    end when;
    when normal <= 0 or orbit.w <= 0 then
      terminate("arc lost forward contact");
    end when;
  end RoughArc;

  model RoughFlat
    parameter SI.Mass m = 1.15;
    parameter Real mu = 0.24;
    parameter SI.Position x0 = 0;
    parameter SI.Velocity u0 = 3;
    parameter SI.Time checkpoint = 2.5;
    inner P.PlanarWorld planarWorld(constantGravity={0,-9.81}, enableAnimation=false);
    P.Parts.Fixed floor;
    P.Joints.Prismatic rail(useFlange=true,r={1,0},s(start=x0,fixed=true),v(start=u0,fixed=true));
    P.Parts.Body bead(m=m,I=0);
    T.SupportFriction friction(f_pos=[0,mu*m*9.81;10,mu*m*9.81]);
  initial equation
    assert(u0 > 0 and mu > 0, "Flat requires forward entry and positive friction");
  equation
    connect(floor.frame,rail.frame_a);
    connect(rail.frame_b,bead.frame_a);
    connect(rail.flange_a,friction.flange_a);
    when time >= checkpoint then
      terminate("flat dwell checkpoint");
    end when;
  end RoughFlat;
end Tracks;
