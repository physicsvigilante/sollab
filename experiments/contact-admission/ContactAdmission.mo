package ContactAdmission "Finite surfaces are one-sided: contact only from the free side; exact arc ends"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;

  model FlatFace "A disk and a finite flat face (top at y = 0, s in [0, 1]); the start, gravity and the law's surface switch are parameters"
    parameter SI.Position x0 = -0.5;
    parameter SI.Position y0 = 0.25;
    parameter SI.Velocity vx0 = 1;
    parameter SI.Velocity vy0 = -0.6;
    parameter SI.Acceleration gx = 0;
    parameter SI.Acceleration gy = 0;
    parameter Real e = 0.5;
    parameter Boolean contactStart = false;
    parameter SI.Angle facePhi = 0 "Face tilt";
    parameter Boolean finite = true "false: the control, an unbounded face with useAvailable = false" annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {gx, gy}, enableAnimation = false);
    PM.Parts.Fixed face(r = {0, 0}, phi = facePhi);
    PM.Parts.Body disk(m = 1, I = 0.005, r(start = {x0, y0}, each fixed = true), v(start = {vx0, vy0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    SM.CircleLinePort port(R = 0.1, sMin = if finite then 0 else -Modelica.Constants.inf, sMax = if finite then 1 else Modelica.Constants.inf, animate = false);
    SM.UnilateralStop1D law(useAvailable = finite, blockNegativeEntry = finite, e = e, tau = 1e-5, contactStart = contactStart);
  equation
    connect(face.frame, port.line);
    connect(disk.frame_a, port.disk);
    connect(port.normal, law.flange);
    if finite then
      connect(port.onSurface, law.available);
    end if;
    annotation(experiment(StopTime = 1.5, Interval = 1e-4));
  end FlatFace;

  model Unbounded = FlatFace(finite = false) "Control: unbounded face, useAvailable = false";

  model Bowl "Catalogue 09 free bowl: semicircular recess in a block on a frictionless floor, cylinder released at the left rim"
    parameter SI.Mass M = 8;
    parameter SI.Mass m = 0.3;
    parameter SI.Radius Ra = 0.7;
    parameter SI.Radius Rb = 0.1;
    parameter Real mu = 1.5;
    parameter SI.Velocity v0 = 2.5;
    parameter SI.Angle lip = 0 "Arc extension above the horizontal at the right end (0: the vertical rim of the real recess)" annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Joints.Prismatic slide(r = {1, 0}, s(start = 0, fixed = true), v(start = 0, fixed = true), animate = false);
    PM.Parts.Body carrier(m = M, I = 1, animate = false);
    PM.Parts.Body cyl(m = m, I = m*Rb^2/2, r(start = {-(Ra - Rb), 0}, each fixed = true), v(start = {0, -v0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = -v0/Rb, fixed = true), animate = false);
    SM.CircleCirclePort recess(Ra = Ra, Rb = Rb, inside = true, thetaMid = -Modelica.Constants.pi/2 + lip/2,
      halfSpan = Modelica.Constants.pi/2 + lip/2, animate = false) "left end exactly at the start pose (the real rim)";
    SM.UnilateralStop1D law(contactStart = true, useAvailable = true, blockNegativeEntry = (lip > 0), e = 1, tau = 1e-4);
    Modelica.Mechanics.Translational.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    SI.Position xRel = cyl.r[1] - carrier.r[1];
    SI.Velocity vxRel = cyl.v[1] - carrier.v[1];
  equation
    connect(ground.frame, slide.frame_a);
    connect(slide.frame_b, carrier.frame_a);
    connect(carrier.frame_a, recess.circle);
    connect(recess.disk, cyl.frame_a);
    connect(recess.normal, law.flange);
    connect(recess.onSurface, law.available);
    connect(recess.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    annotation(experiment(StopTime = 8, Interval = 1e-4, Tolerance = 1e-10));
  end Bowl;

  model LippedBowl = Bowl(lip = 1e-3) "The former experiment geometry: the right end extended 1 mrad above the rim";
end ContactAdmission;
