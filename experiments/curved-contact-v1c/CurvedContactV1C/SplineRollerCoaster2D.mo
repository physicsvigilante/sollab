within CurvedContactV1C;
model SplineRollerCoaster2D
  "Two rolling disks on a C^2 CubicSpline2D ski-jump ramp and physically separated Circle2D catch bowl on a recoiling cart"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import SM = Sollab.Mechanics;
  import G = Sollab.Mechanics.Geometry;
  import V = Sollab.Visualizers;

  parameter SI.Velocity vLaunch(min = 0.0, max = 3.0) = 1.2 "Initial tangential launch speed of ball 1";
  parameter Real mu(min = 0.02, max = 0.8) = 0.25 "Coulomb rolling/sliding friction coefficient on the track";
  parameter SI.Mass mCart(min = 1.0, max = 20.0) = 6.0 "Mass of the horizontally free recoiling track cart";
  parameter SI.Mass mBall(min = 0.2, max = 5.0) = 1.0 "Mass of each rolling disk";
  parameter Real cNorm(unit = "N/m", min = 1e4, max = 2e5) = 5e4 "Normal contact stiffness";
  parameter Real dNorm(unit = "N.s/m", min = 5.0, max = 200.0) = 45.0 "Normal contact damping";
  parameter SI.Radius R = 0.08 "Disk radius [m]";
  parameter Boolean animate = true "= true: draw spline STL, catch arc, recoiling cart, and spinning disks" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, animateGravity = false, enableAnimation = false);
  PM.Parts.Fixed ground(r = {0, 0});
  PM.Joints.Prismatic rail(r = {1, 0}, s(start = 0.0, fixed = true), v(start = 0.0, fixed = true), animate = false);
  PM.Parts.Body cart(m = mCart, I = 1.0, animate = false);

  // Exact C^2 2-span CubicSpline2D ski-jump ramp (x in [0, 1.8], upward lip at (1.8, 0.48)) physically separated
  // by a >0.45 m open-air drop gap from the Circle2D catch bowl (left rim at (2.22, 0.15), bottom at (2.55, 0.08)).
  // Unique feature ownership: zero overlapping same-material joins; ball 1 flies force-free across the gap!
  final parameter G.CubicSpline2D.Spec splineSpec = G.CubicSpline2D.Spec(
    nSpans = 2,
    uKnots = {0.0, 0.9, 1.8},
    Bx = {{0.0, 0.3, 0.6, 0.9}, {0.9, 1.2, 1.5, 1.8}},
    By = {{1.25, 0.72, 0.45, 0.36}, {0.36, 0.27, 0.36, 0.48}},
    side = 1.0);
  final parameter G.Circle2D.Spec catchSpec = G.Circle2D.Spec(
    center = {2.55, 0.88},
    radius = 0.8,
    uMin = -2.0,
    uMax = 0.65,
    side = 1.0,
    periodic = false);

  // Ball 1 starts near top of spline ramp; Ball 2 starts inside the separated catch bowl (collides with Ball 1 after landing)
  PM.Parts.Body ball1(
    m = mBall, I = 0.5*mBall*R^2,
    r(start = {0.18, 1.14}, each fixed = true),
    v(start = {vLaunch, 0.0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true), animate = false);
  PM.Parts.Body ball2(
    m = mBall, I = 0.5*mBall*R^2,
    r(start = {2.75, 0.22}, each fixed = true),
    v(start = {0.0, 0.0}, each fixed = true),
    phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true), animate = false);

  // Multi-feature contact network with strict default gEntry = 0.0 and blockNegativeEntry = false (unique feature ownership).
  SM.PlanarCurvePort b1Spline(redeclare package Geom = G.CubicSpline2D, spec = splineSpec, R = R);
  SM.PlanarCurvePort b1Catch(redeclare package Geom = G.Circle2D, spec = catchSpec, R = R);
  SM.PlanarCurvePort b2Spline(redeclare package Geom = G.CubicSpline2D, spec = splineSpec, R = R);
  SM.PlanarCurvePort b2Catch(redeclare package Geom = G.Circle2D, spec = catchSpec, R = R);

  SM.CompliantStop1D s1Spline(c = cNorm, d = dNorm, useAvailable = true);
  SM.CompliantStop1D s1Catch(c = cNorm, d = dNorm, useAvailable = true);
  SM.CompliantStop1D s2Spline(c = cNorm, d = dNorm, useAvailable = true);
  SM.CompliantStop1D s2Catch(c = cNorm, d = dNorm, useAvailable = true);

  T.Components.Brake f1Spline(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1.0, fn_max = 1.0);
  T.Components.Brake f1Catch(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1.0, fn_max = 1.0);
  T.Components.Brake f2Spline(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1.0, fn_max = 1.0);
  T.Components.Brake f2Catch(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1.0, fn_max = 1.0);

  // Ball-ball collision via shipped CircleCirclePort + CompliantStop1D (closed contact loop!)
  SM.CircleCirclePort pair12(Ra = R, Rb = R, inside = false, animate = false);
  SM.CompliantStop1D sPair12(c = cNorm, d = dNorm);

  // Visualizers (zero-load, bit-identical to animate=false)
  V.TrackMeshView splineView(
    stlUri = "modelica://CurvedContactV1C/meshes/spline_s_track.stl",
    x = cart.r[1], y = cart.r[2], phi = cart.phi,
    color = {145, 160, 180}) if animate;
  V.ArcSurfaceView catchView(
    R = 0.8, inside = true, span = 2.65,
    thickness = 0.06, depth = 0.36, color = {130, 150, 175},
    center = {cart.r[1] + 2.55, cart.r[2] + 0.88},
    startAngle = cart.phi - 2.0) if animate;
  V.BoxView cartDeck(
    x = cart.r[1], y = cart.r[2], phi = cart.phi,
    length = 3.6, height = 0.08, depth = 0.42,
    centerLocal = {1.70, -0.04, 0.0}, color = {95, 105, 120}) if animate;
  V.DiskView disk1View(x = ball1.r[1], y = ball1.r[2], phi = ball1.phi, radius = R, thickness = 0.34, color = {65, 120, 195}) if animate;
  V.DiskView disk2View(x = ball2.r[1], y = ball2.r[2], phi = ball2.phi, radius = R, thickness = 0.34, color = {215, 95, 65}) if animate;

  // Conservation & camera-follow observables
  SI.Position com[2] = (mCart*cart.r + mBall*ball1.r + mBall*ball2.r)/(mCart + 2*mBall) "System centre of mass";
  SI.Momentum Px_tot = mCart*cart.v[1] + mBall*ball1.v[1] + mBall*ball2.v[1] "Conserved total horizontal momentum";
  SI.Energy brakeHeat(start = 0.0, fixed = true) "Accumulated track rolling/sliding friction heat";
  SI.Energy E_mech = 0.5*mCart*(cart.v*cart.v)
                   + 0.5*mBall*(ball1.v*ball1.v + ball2.v*ball2.v)
                   + 0.25*mBall*R^2*(ball1.w^2 + ball2.w^2)
                   + mBall*9.81*(ball1.r[2] + ball2.r[2]);
  SI.Energy E_tot = E_mech
                  + s1Spline.storedEnergy + s1Catch.storedEnergy + s2Spline.storedEnergy + s2Catch.storedEnergy + sPair12.storedEnergy
                  + s1Spline.heat + s1Catch.heat + s2Spline.heat + s2Catch.heat + sPair12.heat
                  + s1Spline.exitEnergyLost + s1Catch.exitEnergyLost + s2Spline.exitEnergyLost + s2Catch.exitEnergyLost
                  + brakeHeat;
equation
  der(brakeHeat) = f1Spline.lossPower + f1Catch.lossPower + f2Spline.lossPower + f2Catch.lossPower;

  connect(ground.frame, rail.frame_a);
  connect(rail.frame_b, cart.frame_a);

  connect(cart.frame_a, b1Spline.track); connect(ball1.frame_a, b1Spline.disk);
  connect(b1Spline.normal, s1Spline.flange); connect(b1Spline.available, s1Spline.available);
  connect(b1Spline.tangent, f1Spline.flange_a); connect(s1Spline.fn, f1Spline.f_normalized);

  connect(cart.frame_a, b1Catch.track); connect(ball1.frame_a, b1Catch.disk);
  connect(b1Catch.normal, s1Catch.flange); connect(b1Catch.available, s1Catch.available);
  connect(b1Catch.tangent, f1Catch.flange_a); connect(s1Catch.fn, f1Catch.f_normalized);

  connect(cart.frame_a, b2Spline.track); connect(ball2.frame_a, b2Spline.disk);
  connect(b2Spline.normal, s2Spline.flange); connect(b2Spline.available, s2Spline.available);
  connect(b2Spline.tangent, f2Spline.flange_a); connect(s2Spline.fn, f2Spline.f_normalized);

  connect(cart.frame_a, b2Catch.track); connect(ball2.frame_a, b2Catch.disk);
  connect(b2Catch.normal, s2Catch.flange); connect(b2Catch.available, s2Catch.available);
  connect(b2Catch.tangent, f2Catch.flange_a); connect(s2Catch.fn, f2Catch.f_normalized);

  connect(ball1.frame_a, pair12.circle); connect(ball2.frame_a, pair12.disk);
  connect(pair12.normal, sPair12.flange);

  annotation(
    experiment(StartTime = 0, StopTime = 2.0, Tolerance = 1e-8, Interval = 0.004),
    __OpenModelica_commandLineOptions = "-d=visxml");
end SplineRollerCoaster2D;
