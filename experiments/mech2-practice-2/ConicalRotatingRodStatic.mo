model ConicalRotatingRodStatic
  "Relative-equilibrium and nutation-mode variant of ConicalRotatingRod for Milestone 3 operating_point/spectrum sweeps"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Rot = Modelica.Mechanics.Rotational;
  import Math = Modelica.Math;

  parameter SI.Mass m = 2.0 "Rod mass";
  parameter SI.Length L_rod = 1.20 "Rod length";
  parameter SI.AngularVelocity omega = 5.0 "Steady shaft angular speed";
  parameter SI.Angle theta_guess = 0.90 "Initial guess for equilibrium tilt angle";
  parameter SI.Acceleration g = 9.81 "Gravitational acceleration";

  final parameter SI.Inertia I_cm = m * L_rod * L_rod / 12.0;

  inner MB.World world(
    g = g,
    n = {0.0, -1.0, 0.0},
    enableAnimation = false);

  MB.Joints.Revolute shaftSpin(
    n = {0.0, 1.0, 0.0},
    useAxisFlange = true,
    phi(start = 0.0, fixed = true),
    w(start = omega, fixed = false),
    animation = false);
  Rot.Sources.ConstantSpeed shaftDrive(w_fixed = omega, useSupport = false);
  MB.Joints.Revolute tiltHinge(
    n = {0.0, 0.0, 1.0},
    stateSelect = StateSelect.always,
    phi(start = theta_guess, fixed = false),
    w(start = 0.0, fixed = true),
    animation = false);
  MB.Parts.BodyShape rod(
    r = {0.0, -L_rod, 0.0},
    r_CM = {0.0, -L_rod / 2.0, 0.0},
    m = m,
    I_11 = I_cm,
    I_22 = 1e-9,
    I_33 = I_cm,
    animation = false);

  SI.Angle theta = tiltHinge.phi;
  SI.AngularVelocity thetaDot = tiltHinge.w;
  SI.AngularAcceleration thetaDDot = tiltHinge.a;
  SI.Force F_V = tiltHinge.frame_a.f[2];
  SI.Force F_H = -tiltHinge.frame_a.f[1];
  SI.Torque tau_shaft = -shaftSpin.axis.tau;
  SI.Torque tau_gyro_cm = F_V * (L_rod / 2.0) * Math.sin(theta) - F_H * (L_rod / 2.0) * Math.cos(theta);

initial equation
  der(tiltHinge.w) = 0.0;

equation
  connect(world.frame_b, shaftSpin.frame_a);
  connect(shaftDrive.flange, shaftSpin.axis);
  connect(shaftSpin.frame_b, tiltHinge.frame_a);
  connect(tiltHinge.frame_b, rod.frame_a);

  annotation(
    uses(Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 0.1, Interval = 0.001, Tolerance = 1e-10));
end ConicalRotatingRodStatic;
