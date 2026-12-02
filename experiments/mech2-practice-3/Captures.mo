package Captures
  import P = PlanarMechanics;
  import T = Modelica.Mechanics.Translational.Components;
  import SI = Modelica.Units.SI;

  model RidgeApproach
    parameter SI.Length a = 0.42, b = 0.57, setback = 0.48;
    parameter SI.Mass m = 2.8;
    parameter SI.Inertia I = m*(a^2+b^2)/3;
    parameter SI.Velocity u0 = 3.6;
    inner P.PlanarWorld planarWorld(constantGravity={0,-9.81}, enableAnimation=false);
    P.Parts.Fixed base(r={-a-setback,b});
    P.Joints.Prismatic slide(r={1,0}, s(start=0,fixed=true), v(start=u0,fixed=true));
    P.Parts.Body payload(m=m, I=I);
    SI.Position cornerX = payload.r[1]+a;
  initial equation
    assert(u0 > 0 and setback > 0, "Ridge requires an approaching corner");
  equation
    connect(base.frame,slide.frame_a);
    connect(slide.frame_b,payload.frame_a);
    when cornerX >= 0 then
      terminate("ridge impact");
    end when;
  end RidgeApproach;

  model RidgePivot
    parameter SI.Length a = 0.42, b = 0.57;
    parameter SI.Mass m = 2.8;
    parameter SI.Inertia I = m*(a^2+b^2)/3;
    parameter SI.Angle q0 = 0;
    parameter SI.AngularVelocity w0 = -3.07;
    inner P.PlanarWorld planarWorld(constantGravity={0,-9.81}, enableAnimation=false);
    P.Parts.Fixed ridge;
    P.Joints.Revolute hinge(phi(start=q0,fixed=true), w(start=w0,fixed=true));
    P.Parts.FixedTranslation arm(r={-a,b});
    P.Parts.Body payload(m=m, I=I);
  initial equation
    assert(w0 < 0, "Ridge pivot requires outgoing clockwise spin");
    assert(payload.f[2] > 0, "Ridge pivot would pull on support at entry");
  equation
    connect(ridge.frame,hinge.frame_a);
    connect(hinge.frame_b,arm.frame_a);
    connect(arm.frame_b,payload.frame_a);
    when hinge.phi <= -0.18 then
      terminate("ridge pivot checkpoint");
    end when;
    when payload.f[2] <= 0 then
      terminate("ridge pivot lost normal support");
    end when;
  end RidgePivot;

  model OpposedApproach
    parameter SI.Mass mBar = 3.2, mA = 0.65, mB = 1.1;
    parameter SI.Inertia IA = 0.02, IB = 0.02;
    parameter SI.Length L = 1.7, xA = -0.51, xB = 0.32;
    parameter SI.Time delay = 0.21, delayB = 0.21;
    parameter SI.Velocity uA = 2.3, uB = 1.6;
    inner P.PlanarWorld planarWorld(constantGravity={0,0}, enableAnimation=false);
    P.Parts.Body bar(m=mBar,I=mBar*L^2/12,r(start={0,0},each fixed=true),
      v(start={0,0},each fixed=true),phi(start=0,fixed=true),w(start=0,fixed=true));
    P.Parts.Body left(m=mA,I=IA,r(start={xA,-uA*delay},each fixed=true),
      v(start={0,uA},each fixed=true),phi(start=0,fixed=true),w(start=0,fixed=true));
    P.Parts.Body right(m=mB,I=IB,r(start={xB,uB*delayB},each fixed=true),
      v(start={0,-uB},each fixed=true),phi(start=0,fixed=true),w(start=0,fixed=true));
    discrete Boolean asyncArrival(start=false, fixed=true);
  initial equation
    assert(uA > 0 and uB > 0 and delay > 0 and delayB > 0,
      "Opposed capture requires two positive arrival times");
  algorithm
    when left.r[2] >= 0 or right.r[2] <= 0 then
      if abs(left.r[2]-bar.r[2]) >= 1e-7 or abs(right.r[2]-bar.r[2]) >= 1e-7 then
        asyncArrival := true;
      else
        terminate("opposed capture");
      end if;
    end when;
  equation
    assert(not asyncArrival, "Opposed arrivals are asynchronous");
  end OpposedApproach;

  model OpposedRigidProbe
    "Independent mass-property check: three rigid bodies on FixedTranslation mounts under a 1 N.m couple."
    parameter SI.Mass mBar = 3.2, mA = 0.65, mB = 1.1;
    parameter SI.Inertia IA = 0.02, IB = 0.02;
    parameter SI.Length L = 1.7, xA = -0.51, xB = 0.32;
    parameter SI.Torque tau = 1.0;
    inner P.PlanarWorld planarWorld(constantGravity={0,0}, enableAnimation=false);
    P.Parts.Body bar(m=mBar,I=mBar*L^2/12,r(start={0,0},each fixed=true),
      v(start={0,0},each fixed=true),phi(start=0,fixed=true),w(start=0,fixed=true));
    P.Parts.FixedTranslation mountA(r={xA,0}), mountB(r={xB,0});
    P.Parts.Body left(m=mA,I=IA), right(m=mB,I=IB);
    P.Sources.WorldForce couple(resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
  equation
    connect(bar.frame_a, mountA.frame_a);
    connect(mountA.frame_b, left.frame_a);
    connect(bar.frame_a, mountB.frame_a);
    connect(mountB.frame_b, right.frame_a);
    connect(bar.frame_a, couple.frame_b);
    couple.force = {0, 0, tau};
    when time >= 0.02 then
      terminate("rigid probe checkpoint");
    end when;
  end OpposedRigidProbe;

  model OpposedComposite
    parameter SI.Mass m = 4.95;
    parameter SI.Inertia I = 1.0922867676767677;
    parameter SI.Position x0 = 0, y0 = 0;
    parameter SI.Velocity vx0 = 0, vy0 = 0;
    parameter SI.Angle phi0 = 0;
    parameter SI.AngularVelocity w0 = -1;
    parameter SI.Length armA = -0.51, armB = 0.32;
    inner P.PlanarWorld planarWorld(constantGravity={0,0}, enableAnimation=false);
    P.Parts.Body merged(m=m,I=I,r(start={x0,y0},each fixed=true),
      v(start={vx0,vy0},each fixed=true),phi(start=phi0,fixed=true),w(start=w0,fixed=true));
    SI.Position left[2] = merged.r + armA*{cos(merged.phi),sin(merged.phi)};
    SI.Position right[2] = merged.r + armB*{cos(merged.phi),sin(merged.phi)};
  equation
    when merged.phi <= phi0 - 0.32 then
      terminate("composite rotation checkpoint");
    end when;
  end OpposedComposite;

  model CascadeApproach
    parameter SI.Mass m = 1.3, targetMass = 0.8;
    parameter SI.Position x0 = -0.2, targetX = 0.1;
    parameter SI.Velocity v0 = 5.2;
    T.Mass incoming(m=m,s(start=x0,fixed=true),v(start=v0,fixed=true));
    T.Mass target(m=targetMass,s(start=targetX,fixed=true),v(start=0,fixed=true));
  initial equation
    assert(targetX > x0 and v0 > 0, "Cascade requires separated, closing masses");
  equation
    when incoming.s >= target.s then
      terminate("cascade contact");
    end when;
  end CascadeApproach;

  model CascadeCoast
    parameter SI.Mass m = 7;
    parameter SI.Position x0 = 1;
    parameter SI.Velocity v0 = 1;
    T.Mass joined(m=m,s(start=x0,fixed=true),v(start=v0,fixed=true));
  equation
    when joined.s >= x0 + 0.25 then
      terminate("cascade coast checkpoint");
    end when;
  end CascadeCoast;
end Captures;
