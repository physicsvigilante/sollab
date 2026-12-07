package ContactGrazing "Qualification models for grazing-return capture in UnilateralStop1D"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  import T = Modelica.Mechanics.Translational;

  model FreeBowlBottom "Catalogue 09 free bowl launched from the bottom: tangential grazing return at the vertical rim"
    parameter SI.Mass M = 8 "Block mass";
    parameter SI.Mass m = 0.3 "Cylinder mass";
    parameter SI.Radius Ra = 0.7 "Recess radius";
    parameter SI.Radius Rb = 0.1 "Cylinder radius";
    parameter Real muRoll = 0.715 "Contact friction coefficient";
    parameter SI.Velocity v0 = 7.5 "Initial horizontal speed of the cylinder";
    parameter SI.Time tau = 1e-4 "Impact regularisation time";
    parameter SI.Acceleration g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Joints.Prismatic slide(r = {1, 0}, s(start = 0, fixed = true), v(start = 0, fixed = true), animate = false);
    PM.Parts.Body carrier(m = M, I = 1, animate = false);
    PM.Parts.Body cyl(m = m, I = m*Rb^2/2, r(start = {0, -(Ra - Rb)}, each fixed = true), v(start = {v0, 0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = -v0/Rb, fixed = true), animate = false);
    SM.CircleCirclePort recess(Ra = Ra, Rb = Rb, inside = true, thetaMid = -Modelica.Constants.pi/2,
      halfSpan = Modelica.Constants.pi/2, animate = false);
    SM.UnilateralStop1D law(contactStart = true, useAvailable = true, e = 1, tau = tau);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = muRoll, peak = 1, fn_max = 1);
    SI.Energy heat(start = 0, fixed = true);
    SI.Energy E = 0.5*M*carrier.v*carrier.v + 0.5*m*cyl.v*cyl.v + 0.5*cyl.I*cyl.w^2 + m*g*cyl.r[2];
    SI.Velocity slip = der(recess.slip);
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
    annotation(experiment(StopTime = 8, Interval = 1e-4, Tolerance = 1e-10));
  end FreeBowlBottom;

  model BounceBall "Point/disk bouncing vertically on a fixed floor under gravity (or zero-g)"
    parameter SI.Length h0 = 1.0 "Initial clearance above floor";
    parameter SI.Velocity vy0 = 0.0 "Initial vertical velocity";
    parameter SI.Acceleration g = 9.81 "Gravity magnitude (0 for zero-g)";
    parameter Real e = 0.9 "Restitution";
    parameter SI.Time tau = 1e-4 "Impact regularisation time";
    parameter SI.Velocity vRest = 1e-3 "Static capture threshold";
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body ball(m = 1, I = 0.01, r(start = {0, h0 + 0.1}, each fixed = true), v(start = {0, vy0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    SM.CircleLinePort port(R = 0.1, animate = false);
    SM.UnilateralStop1D law(e = e, tau = tau, vRest = vRest);
    SI.Energy E = 0.5*ball.m*(ball.v*ball.v) + ball.m*g*(ball.r[2] - 0.1);
  equation
    connect(floor.frame, port.line);
    connect(ball.frame_a, port.disk);
    connect(port.normal, law.flange);
    annotation(experiment(StopTime = 10, Interval = 1e-4, Tolerance = 1e-10));
  end BounceBall;

  model CurvedImpact "Disk impacting a fixed concave arc (inside = true) or convex cylinder (inside = false) at angle alpha to wall tangent"
    parameter SI.Radius Ra = 0.7;
    parameter SI.Radius Rb = 0.1;
    parameter Boolean inside = true annotation(Evaluate = true);
    parameter SI.Velocity speed = 6.86 "Launch speed";
    parameter SI.Angle alphaDeg = 0.04 "Incidence angle to the circle tangent (degrees)";
    parameter Real e = 1.0 "Restitution";
    parameter SI.Time tau = 1e-4;
    parameter SI.Acceleration g = 0.0;
    final parameter Real sigma = if inside then -1 else 1;
    final parameter SI.Length Reff = Ra + sigma*Rb;
    final parameter SI.Angle alpha = alphaDeg*Modelica.Constants.pi/180;
    // Exact chord launch:
    //   inside = true: launch from (Reff - 1e-12, 0) inward at angle alpha -> flies chord of length 2*Reff*sin(alpha), impacts at exact angle alpha
    //   inside = false: launch along incoming ray to (Reff, 0) from distance L0 = 0.01 m -> impacts at exact angle alpha
    final parameter SI.Length L0 = 0.01;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed wall;
    PM.Parts.Body disk(m = 1, I = 0.005,
      r(start = if inside then {Reff - 1e-12, 0} else {Reff + L0*sin(alpha), L0*cos(alpha)}, each fixed = true),
      v(start = {-speed*sin(alpha), -speed*cos(alpha)}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    SM.CircleCirclePort port(Ra = Ra, Rb = Rb, inside = inside, animate = false);
    SM.UnilateralStop1D law(e = e, tau = tau);
  equation
    connect(wall.frame, port.circle);
    connect(disk.frame_a, port.disk);
    connect(port.normal, law.flange);
    annotation(experiment(StopTime = 0.05, Interval = 5e-5, Tolerance = 1e-10));
  end CurvedImpact;

  model ConvexImpact = CurvedImpact(inside = false, Ra = 0.5, speed = 5.0, e = 0.9);
end ContactGrazing;
