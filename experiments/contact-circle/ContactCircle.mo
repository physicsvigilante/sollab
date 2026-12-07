package ContactCircle "CircleCirclePort qualification: internal rolling on a recoiling carrier, external spin-up on a loaded axle, rough two-disk impact"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import SM = Sollab.Mechanics;

  model RecessRoll "Cylinder released at the rim of a semicircular recess cut in a block that slides freely on a smooth floor"
    parameter SI.Mass M = 2 "Block mass";
    parameter SI.Mass m = 1 "Cylinder mass";
    parameter SI.Radius Ra = 0.5 "Recess radius";
    parameter SI.Radius Rb = 0.1 "Cylinder radius";
    parameter Real muRoll = 1e4 "Cylinder-recess friction coefficient (large: ideal rolling)";
    parameter SI.Velocity v0 = 0 "Initial downward speed of the cylinder (rolling)";
    parameter SI.Acceleration g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Joints.Prismatic slide(r = {1, 0}, s(start = 0, fixed = true), v(start = 0, fixed = true), animate = false);
    PM.Parts.Body carrier(m = M, I = 1, animate = false);
    PM.Parts.Body cyl(m = m, I = m*Rb^2/2, r(start = {-(Ra - Rb), 0}, each fixed = true), v(start = {0, -v0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = -v0/Rb, fixed = true), animate = false);
    SM.CircleCirclePort recess(Ra = Ra, Rb = Rb, inside = true, thetaMid = -Modelica.Constants.pi/2,
      halfSpan = Modelica.Constants.pi/2 + 1e-3) "lower half circle, with a 1 mrad lip so the start is on the arc";
    SM.UnilateralStop1D law(contactStart = true, useAvailable = true);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = muRoll, peak = 1, fn_max = 1);
    SI.Energy heat(start = 0, fixed = true) "Energy dissipated by slip";
    SI.Energy E = 0.5*M*carrier.v*carrier.v + 0.5*m*cyl.v*cyl.v + 0.5*cyl.I*cyl.w^2 + m*g*cyl.r[2] "Mechanical energy";
    SI.Position xRel = cyl.r[1] - carrier.r[1];
    SI.Position yRel = cyl.r[2] - carrier.r[2];
    SI.Force floorLoad = (M + m)*g + m*cyl.a[2] "Floor reaction on the block";
    Real px = M*carrier.v[1] + m*cyl.v[1];
  equation
    der(heat) = brake.lossPower;
    connect(ground.frame, slide.frame_a);
    connect(slide.frame_b, carrier.frame_a);
    connect(carrier.frame_a, recess.circle);
    connect(recess.disk, cyl.frame_a);
    connect(recess.normal, law.flange);
    connect(recess.onSurface, law.available);
    connect(recess.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    annotation(experiment(StopTime = 0.8, Interval = 1e-4, Tolerance = 1e-10), __OpenModelica_commandLineOptions = "-d=visxml");
  end RecessRoll;

  model AxleSpinUp "A spinning cylinder on a fixed axle drags a smaller one pressed against it on a sliding axle until slip stops; 1-D MSL oracle alongside"
    parameter SI.Radius Ra = 0.4;
    parameter SI.Radius Rb = 0.2;
    parameter SI.Inertia IA = 0.16;
    parameter SI.Inertia IB = 0.01;
    parameter SI.AngularVelocity w0 = 10;
    parameter SI.Force Fp = 20 "Force pressing the small axle against the large cylinder";
    parameter Real mu = 0.3;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Joints.Revolute axleA(phi(start = 0, fixed = true), w(start = w0, fixed = true), animate = false);
    PM.Parts.Body bodyA(m = 2, I = IA, animate = false);
    PM.Parts.FixedTranslation offset(r = {Ra + Rb, 0}, animate = false);
    PM.Joints.Prismatic guide(r = {1, 0}, useFlange = true, s(start = 0, fixed = true), v(start = 0, fixed = true), animate = false);
    PM.Joints.Revolute axleB(phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PM.Parts.Body bodyB(m = 1, I = IB, animate = false);
    T.Sources.Force push;
    Modelica.Blocks.Sources.Constant pushForce(k = -Fp);
    SM.CircleCirclePort contact(Ra = Ra, Rb = Rb, inside = false, animate = false);
    SM.UnilateralStop1D law(contactStart = true);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    SI.Energy heat(start = 0, fixed = true);
    // 1-D oracle: the same two inertias coupled through rim speeds (opposite sense: a -1 gear) and the same brake
    Modelica.Mechanics.Rotational.Components.Inertia JA(J = IA, w(start = w0, fixed = true), phi(start = 0, fixed = true));
    Modelica.Mechanics.Rotational.Components.Inertia JB(J = IB, w(start = 0, fixed = true), phi(start = 0, fixed = true));
    Modelica.Mechanics.Rotational.Components.IdealRollingWheel rimA(radius = Ra);
    Modelica.Mechanics.Rotational.Components.IdealRollingWheel rimB(radius = Rb);
    Modelica.Mechanics.Rotational.Components.IdealGear reverse(ratio = -1);
    T.Components.Brake brake1D(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1, useSupport = true) "rim A on the housing: friction acts on the relative rim speed";
    Modelica.Blocks.Sources.Constant load1D(k = Fp);
    SI.Energy heat1D(start = 0, fixed = true);
  equation
    der(heat) = brake.lossPower;
    der(heat1D) = brake1D.lossPower;
    connect(ground.frame, axleA.frame_a);
    connect(axleA.frame_b, bodyA.frame_a);
    connect(ground.frame, offset.frame_a);
    connect(offset.frame_b, guide.frame_a);
    connect(guide.frame_b, axleB.frame_a);
    connect(axleB.frame_b, bodyB.frame_a);
    connect(pushForce.y, push.f);
    connect(push.flange, guide.flange_a);
    connect(bodyA.frame_a, contact.circle);
    connect(contact.disk, bodyB.frame_a);
    connect(contact.normal, law.flange);
    connect(contact.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    connect(JA.flange_b, rimA.flangeR);
    connect(JB.flange_b, reverse.flange_a);
    connect(reverse.flange_b, rimB.flangeR);
    connect(rimA.flangeT, brake1D.support);
    connect(rimB.flangeT, brake1D.flange_a);
    connect(load1D.y, brake1D.f_normalized);
    annotation(experiment(StopTime = 1, Interval = 1e-3, Tolerance = 1e-10));
  end AxleSpinUp;

  model DiscImpact "Two free spinning disks in a rough oblique impact (outside), or a disk striking the inside of a free hoop (inside)"
    parameter Boolean inside = false;
    parameter SI.Radius Ra = 0.3;
    parameter SI.Radius Rb = 0.2;
    parameter SI.Mass mA = 2;
    parameter SI.Inertia IA = 0.09;
    parameter SI.Mass mB = 1;
    parameter SI.Inertia IB = 0.02;
    parameter SI.Position xB0 = -0.8;
    parameter SI.Position yB0 = 0.25;
    parameter SI.Velocity vxB0 = 2;
    parameter SI.Velocity vyB0 = 0;
    parameter SI.AngularVelocity wA0 = -3;
    parameter SI.AngularVelocity wB0 = 5;
    parameter Real e = 0.5;
    parameter Real mu = 0.4;
    parameter SI.Time tau = 1e-5;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, enableAnimation = false);
    PM.Parts.Body A(m = mA, I = IA, r(start = {0, 0}, each fixed = true), v(start = {0, 0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = wA0, fixed = true), animate = false);
    PM.Parts.Body B(m = mB, I = IB, r(start = {xB0, yB0}, each fixed = true), v(start = {vxB0, vyB0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = wB0, fixed = true), animate = false);
    SM.CircleCirclePort contact(Ra = Ra, Rb = Rb, inside = inside, animate = false);
    SM.UnilateralStop1D law(e = e, tau = tau, frictionInImpact = true);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    SI.Energy heat(start = 0, fixed = true);
    SI.Energy K = 0.5*mA*A.v*A.v + 0.5*IA*A.w^2 + 0.5*mB*B.v*B.v + 0.5*IB*B.w^2;
    Real P[2] = mA*A.v + mB*B.v;
    Real Lz = mA*(A.r[1]*A.v[2] - A.r[2]*A.v[1]) + IA*A.w + mB*(B.r[1]*B.v[2] - B.r[2]*B.v[1]) + IB*B.w;
  equation
    der(heat) = brake.lossPower;
    connect(A.frame_a, contact.circle);
    connect(contact.disk, B.frame_a);
    connect(contact.normal, law.flange);
    connect(contact.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    annotation(experiment(StopTime = 0.6, Interval = 1e-4, Tolerance = 1e-10));
  end DiscImpact;
  model BallsInHoop "Three free balls inside a free hoop, every pair able to collide: closed contact loops (cycle rank 3)"
    parameter SI.Radius R = 1.5 "Hoop inner radius";
    parameter SI.Radius r = 0.2 "Ball radius";
    parameter SI.Mass M = 3;
    parameter SI.Mass m = 1;
    parameter Real e = 1;
    parameter SI.Time tau = 1e-5;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, 0}, enableAnimation = false);
    PM.Parts.Body hoop(m = M, I = M*R^2, r(start = {0, 0}, each fixed = true), v(start = {0, 0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PM.Parts.Body b1(m = m, I = 0.4*m*r^2, r(start = {0.6687, 0.2069}, each fixed = true), v(start = {0.8776, 0.4794}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PM.Parts.Body b2(m = m, I = 0.4*m*r^2, r(start = {-0.5135, 0.4757}, each fixed = true), v(start = {-0.0292, 0.9996}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PM.Parts.Body b3(m = m, I = 0.4*m*r^2, r(start = {-0.1552, -0.6826}, each fixed = true), v(start = {-0.9041, 0.4274}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    SM.CircleCirclePort w1(Ra = R, Rb = r, inside = true, animate = false);
    SM.UnilateralStop1D lw1(e = e, tau = tau);
    SM.CircleCirclePort w2(Ra = R, Rb = r, inside = true, animate = false);
    SM.UnilateralStop1D lw2(e = e, tau = tau);
    SM.CircleCirclePort w3(Ra = R, Rb = r, inside = true, animate = false);
    SM.UnilateralStop1D lw3(e = e, tau = tau);
    SM.CircleCirclePort p12(Ra = r, Rb = r, inside = false, animate = false);
    SM.UnilateralStop1D lp12(e = e, tau = tau);
    SM.CircleCirclePort p13(Ra = r, Rb = r, inside = false, animate = false);
    SM.UnilateralStop1D lp13(e = e, tau = tau);
    SM.CircleCirclePort p23(Ra = r, Rb = r, inside = false, animate = false);
    SM.UnilateralStop1D lp23(e = e, tau = tau);
    Real P[2] = M*hoop.v + m*(b1.v + b2.v + b3.v);
    Real Lz = M*(hoop.r[1]*hoop.v[2] - hoop.r[2]*hoop.v[1]) + M*R^2*hoop.w + m*(b1.r[1]*b1.v[2] - b1.r[2]*b1.v[1] + b2.r[1]*b2.v[2] - b2.r[2]*b2.v[1] + b3.r[1]*b3.v[2] - b3.r[2]*b3.v[1]) + 0.4*m*r^2*(b1.w + b2.w + b3.w);
    SI.Energy K = 0.5*M*hoop.v*hoop.v + 0.5*M*R^2*hoop.w^2 + 0.5*m*(b1.v*b1.v + b2.v*b2.v + b3.v*b3.v) + 0.2*m*r^2*(b1.w^2 + b2.w^2 + b3.w^2);
    Integer wallHits = lw1.nImpacts + lw2.nImpacts + lw3.nImpacts;
    Integer pairHits = lp12.nImpacts + lp13.nImpacts + lp23.nImpacts;
  equation
    connect(hoop.frame_a, w1.circle);
    connect(b1.frame_a, w1.disk);
    connect(w1.normal, lw1.flange);
    connect(hoop.frame_a, w2.circle);
    connect(b2.frame_a, w2.disk);
    connect(w2.normal, lw2.flange);
    connect(hoop.frame_a, w3.circle);
    connect(b3.frame_a, w3.disk);
    connect(w3.normal, lw3.flange);
    connect(b1.frame_a, p12.circle);
    connect(b2.frame_a, p12.disk);
    connect(p12.normal, lp12.flange);
    connect(b1.frame_a, p13.circle);
    connect(b3.frame_a, p13.disk);
    connect(p13.normal, lp13.flange);
    connect(b2.frame_a, p23.circle);
    connect(b3.frame_a, p23.disk);
    connect(p23.normal, lp23.flange);
    annotation(experiment(StopTime = 8, Interval = 1e-3, Tolerance = 1e-10));
  end BallsInHoop;
  model Drawing "Visual export check: a full-circle CircleCirclePort and a PointCirclePort, both drawn"
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Parts.Body disc(m = 1, I = 0.005, r(start = {0, -0.9}, each fixed = true), v(start = {1, 0}, each fixed = true), phi(fixed = true), w(start = -10, fixed = true), animate = false);
    PM.Parts.Body bead(m = 1, I = 0.01, r(start = {0, 1.2}, each fixed = true), v(start = {0.5, 0}, each fixed = true), phi(fixed = true), w(fixed = true), animate = false);
    SM.CircleCirclePort hoop(Ra = 1, Rb = 0.1, inside = true);
    SM.PointCirclePort dome(R = 1.2, inside = false);
    SM.UnilateralStop1D law1(contactStart = true), law2(contactStart = true);
  equation
    connect(ground.frame, hoop.circle); connect(hoop.disk, disc.frame_a); connect(hoop.normal, law1.flange);
    connect(ground.frame, dome.circle); connect(dome.point, bead.frame_a); connect(dome.normal, law2.flange);
    annotation(experiment(StopTime = 0.1), __OpenModelica_commandLineOptions = "-d=visxml");
  end Drawing;
end ContactCircle;
