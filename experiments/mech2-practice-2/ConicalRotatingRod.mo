model ConicalRotatingRod
  "Uniform slender rod hinged to a steadily rotating vertical shaft (3D MultiBody steady conical rotation and pitchfork bifurcation)"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Rot = Modelica.Mechanics.Rotational;
  import Math = Modelica.Math;

  parameter SI.Mass m = 2.0 "Rod mass";
  parameter SI.Length L_rod = 1.20 "Rod length";
  parameter SI.AngularVelocity omega = 5.0 "Steady shaft angular speed about vertical axis";
  parameter SI.Angle theta0 = 0.90 "Initial rod tilt angle from downward vertical";
  parameter SI.AngularVelocity w_theta0 = 0.0 "Initial tilt angular velocity";
  parameter SI.Acceleration g = 9.81 "Gravitational acceleration";
  parameter Boolean animate = true annotation(Evaluate = true);

  final parameter SI.Inertia I_cm = m * L_rod * L_rod / 12.0 "Centroidal transverse inertia of slender rod";
  final parameter SI.AngularVelocity omega_crit = sqrt(1.5 * g / L_rod) "Critical bifurcation speed sqrt(3g/(2L))";

  inner MB.World world(
    g = g,
    n = {0.0, -1.0, 0.0},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Pure 3D MultiBody composition: vertical driven shaft -> tilt hinge -> slender rod
  MB.Joints.Revolute shaftSpin(
    n = {0.0, 1.0, 0.0},
    useAxisFlange = true,
    phi(start = 0.0, fixed = true),
    w(start = omega, fixed = false),
    animation = animate);
  Rot.Sources.ConstantSpeed shaftDrive(w_fixed = omega, useSupport = false);
  MB.Joints.Revolute tiltHinge(
    n = {0.0, 0.0, 1.0},
    stateSelect = StateSelect.always,
    phi(start = theta0, fixed = true),
    w(start = w_theta0, fixed = true),
    animation = animate);
  MB.Parts.BodyShape rod(
    r = {0.0, -L_rod, 0.0},
    r_CM = {0.0, -L_rod / 2.0, 0.0},
    m = m,
    I_11 = I_cm,
    I_22 = 1e-9,
    I_33 = I_cm,
    shapeType = "cylinder",
    width = 0.045,
    color = {206, 92, 52},
    animation = animate,
    animateSphere = false);

  // Visual vertical shaft reference column (zero physical load)
  MB.Visualizers.Advanced.Shape shaftVis(
    shapeType = "cylinder",
    r = {0.0, -1.15 * L_rod, 0.0},
    lengthDirection = {0.0, 1.0, 0.0},
    length = 1.35 * L_rod,
    width = 0.05,
    color = {96, 112, 128}) if animate;

  // Diagnostic observables (resolved in rotating meridian frame tiltHinge.frame_a)
  SI.Angle theta = tiltHinge.phi "Rod tilt angle from downward vertical";
  SI.AngularVelocity thetaDot = tiltHinge.w "Tilt angular velocity";
  SI.Force F_V = tiltHinge.frame_a.f[2] "Vertical upward pivot reaction on rod";
  SI.Force F_H = -tiltHinge.frame_a.f[1] "Horizontal inward centripetal pivot reaction on rod";
  SI.Torque tau_shaft = -shaftSpin.axis.tau "Shaft motor torque required to maintain constant omega";
  SI.Torque tau_gyro_cm = F_V * (L_rod / 2.0) * Math.sin(theta) - F_H * (L_rod / 2.0) * Math.cos(theta) "Net torque about COM in meridian plane (balances dL_cm/dt)";

initial algorithm
  assert(m > 0.0 and L_rod > 0.0, "Mass and rod length must be positive");

equation
  connect(world.frame_b, shaftSpin.frame_a);
  connect(shaftDrive.flange, shaftSpin.axis);
  connect(shaftSpin.frame_b, tiltHinge.frame_a);
  connect(tiltHinge.frame_b, rod.frame_a);

  annotation(
    uses(Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.5, Interval = 0.002, Tolerance = 1e-10));
end ConicalRotatingRod;
