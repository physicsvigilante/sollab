within CurvedContactV1C;
model SpinningParaboloidBowl3D
  "3-D rolling sphere in a spinning non-axisymmetric elliptic paraboloid bowl with live affine-scaled ParaboloidView"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Rot = Modelica.Mechanics.Rotational;
  import SM = Sollab.Mechanics;
  import G = Sollab.Mechanics.Geometry;
  import V = Sollab.Visualizers;

  parameter Real aCurv(unit = "1/m", min = 0.25, max = 1.5) = 0.45 "x^2 bowl curvature coefficient (reshapes physics & 3-D mesh live)";
  parameter Real bCurv(unit = "1/m", min = 0.25, max = 1.5) = 0.85 "y^2 bowl curvature coefficient (reshapes physics & 3-D mesh live)";
  parameter SI.Length heightScale(min = 0.35, max = 1.0) = 0.55 "Axis-edge rim height H (corners reach 2*H on the rectangular Paraboloid3D chart; reshapes physics & 3-D mesh live)";
  parameter SI.AngularVelocity omegaBowl(min = -5.0, max = 5.0) = 2.0 "Constant bowl spin rate about +z";
  parameter Real mu(min = 0.0, max = 0.8) = 0.25 "Isotropic 2-D tangent-plane Coulomb friction coefficient";
  parameter SI.Radius R = 0.08 "Sphere radius [m]";
  parameter Boolean animate = true "= true: draw live-scaled ParaboloidView and rolling SphereView" annotation(Evaluate = true);

  inner MB.World world(g = 9.81, n = {0, 0, -1}, enableAnimation = false);
  MB.Parts.Fixed fixed(r = {0, 0, 0});
  MB.Joints.Revolute rev(n = {0, 0, 1}, useAxisFlange = true, animation = false);
  Rot.Sources.ConstantSpeed drive(w_fixed = omegaBowl);

  // Start inside the bowl at (0.35, 0.22) comfortably above the paraboloid surface for all slider settings
  final parameter SI.Length zStart = max(0.45, aCurv*0.35^2 + bCurv*0.22^2 + 0.16);
  MB.Parts.Body sphere(
    m = 1.0, I_11 = 0.4*R^2, I_22 = 0.4*R^2, I_33 = 0.4*R^2,
    r_0(start = {0.35, 0.22, zStart}, each fixed = true),
    v_0(start = {0.0, 0.0, 0.0}, each fixed = true),
    angles_fixed = true, w_0_fixed = true, enforceStates = true, animation = false);

  // Physics and ParaboloidView share the exact same (aCurv, bCurv, heightScale) rectangular chart knobs,
  // and spatial Coulomb friction uses the explicit law-governed fn wire (useFnInput = true).
  SM.SphereSurfacePort port(
    redeclare package Geom = G.Paraboloid3D,
    spec = G.Paraboloid3D.Spec(
      a = aCurv, b = bCurv,
      uMin = -sqrt(heightScale/aCurv), uMax = sqrt(heightScale/aCurv),
      vMin = -sqrt(heightScale/bCurv), vMax = sqrt(heightScale/bCurv)),
    R = R, mu = mu, vReg = 1e-3, useFnInput = true);
  SM.CompliantStop1D stop(c = 6e4, d = 60.0, useAvailable = true);

  V.ParaboloidView bowlView(a = aCurv, b = bCurv, heightScale = heightScale) if animate;
  V.SphereView sphereView(R = R) if animate;

  // Camera-follow & exact energy-ledger observables
  SI.Angle bowlAngle = rev.phi "Bowl spin angle for co-rotating camera follow";
  SI.Energy E_sphere = 0.5*sphere.m*(sphere.v_0*sphere.v_0)
                     + 0.5*(0.4*R^2)*(sphere.w_a*sphere.w_a)
                     + sphere.m*9.81*sphere.r_0[3];
  SI.Energy W_drive(start = 0.0, fixed = true) "Mechanical work supplied by the bowl rotation drive";
  SI.Energy E_balance = E_sphere + stop.storedEnergy + stop.heat + port.heat + stop.exitEnergyLost - W_drive;
equation
  der(W_drive) = -drive.flange.tau * omegaBowl;
  connect(fixed.frame_b, rev.frame_a);
  connect(drive.flange, rev.axis);
  connect(rev.frame_b, port.surface);
  connect(sphere.frame_a, port.sphere);
  connect(port.normal, stop.flange);
  connect(port.available, stop.available);
  connect(stop.fn, port.fn);
  connect(rev.frame_b, bowlView.frame_a);
  connect(sphere.frame_a, sphereView.frame_a);

  annotation(
    experiment(StartTime = 0, StopTime = 2.0, Tolerance = 1e-8, Interval = 0.004),
    __OpenModelica_commandLineOptions = "-d=visxml");
end SpinningParaboloidBowl3D;
