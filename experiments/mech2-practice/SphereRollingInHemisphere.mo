model SphereRollingInHemisphere
  "Solid sphere rolling without slipping inside a fixed vertical hemispherical bowl"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import R = Modelica.Mechanics.Rotational;
  import Modelica.Constants.pi;

  parameter SI.Mass m = 1.5 "Solid sphere mass";
  parameter SI.Radius R_bowl = 1.20 "Inner radius of hemispherical bowl";
  parameter SI.Radius r_ball = 0.15 "Radius of rolling solid sphere (r_ball < R_bowl)";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter SI.Angle theta0 = -pi / 2.0 "Initial angular position from lowest point (-pi/2 = left rim)";
  parameter Real mu_bowl = 0.6 "Available static friction coefficient for traction check";
  parameter Boolean checkTraction = false "Enforce finite-friction rolling check (note: theta0=-pi/2 has N=0 at t=0)" annotation(Evaluate = true);
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  final parameter SI.Radius R_center = R_bowl - r_ball "Orbital radius of sphere centre";
  final parameter SI.Inertia I_sphere = 0.4 * m * r_ball^2 "Solid sphere moment of inertia (2/5)*m*r^2";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Bowl centre at (0, R_bowl) so lowest bowl point sits at y = 0
  PM.Parts.Fixed bowlCenter(r = {0.0, R_bowl});
  PM.Joints.Revolute orbit(
    useFlange = true,
    phi(start = theta0, fixed = true),
    w(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.FixedTranslation centerArm(r = {0.0, -R_center}, animate = false);
  PM.Joints.Revolute spinRel(useFlange = true, animate = false);
  PM.Parts.Body sphere(m = m, I = I_sphere, animate = false);

  // Pure curved rolling: v_contact = R_bowl * orbit.w + r_ball * spinRel.w = 0 => spinRel.phi = -(R_bowl/r_ball)*orbit.phi
  R.Components.IdealGear rollingGear(ratio = -R_bowl / r_ball);

  // Physical diagnostics and observables
  SI.Angle theta = orbit.phi "Orbital angle from lowest point (rad)";
  SI.Velocity v_cm = R_center * orbit.w "Signed tangential speed of sphere centre";
  SI.AngularVelocity w_abs = sphere.w "Absolute angular velocity of sphere (CCW)";
  SI.Velocity v_slip = R_bowl * orbit.w + r_ball * spinRel.w "Contact point slip velocity (must vanish)";
  // Inward radial normal reaction from bowl on sphere (along -e_r = (-sin(theta), cos(theta)))
  SI.Force normalForce = -sphere.frame_a.fx * sin(theta) + sphere.frame_a.fy * cos(theta)
    "Inward radial normal force exerted by bowl on sphere";
  // Tangential static friction force on sphere along +e_theta = (cos(theta), sin(theta))
  SI.Force frictionForce = sphere.frame_a.fx * cos(theta) + sphere.frame_a.fy * sin(theta)
    "Signed tangential static friction force on sphere (+e_theta)";
  SI.Force frictionFromTorque = spinRel.flange_a.tau / r_ball
    "Cross-check of friction from spin gear torque";
  Real requiredMu = if noEvent(normalForce > 1e-9) then abs(frictionForce) / normalForce else 1e6
    "Instantaneous required static friction coefficient |f|/N";
  SI.Energy K_trans = 0.5 * m * (sphere.v[1]^2 + sphere.v[2]^2) "Translational kinetic energy";
  SI.Energy K_rot = 0.5 * I_sphere * sphere.w^2 "Rotational kinetic energy";
  SI.Energy K_total = K_trans + K_rot "Total kinetic energy";

  // Native 3D visualizers: open lower hemispherical bowl via ArcWrapView + rolling sphere with spin spoke
  Sollab.Visualizers.ArcWrapView bowlVis(
    R = R_bowl + 0.025,
    s = 1,
    nArc = 36,
    ropeRadius = 0.025,
    color = {96, 110, 128},
    zOffset = 0.0,
    center = {0.0, R_bowl},
    thetaIn = pi,
    wrap = pi) if animate;
  Sollab.Visualizers.DiskView sphereVis(
    radius = r_ball,
    thickness = 0.16,
    zOffset = 0.0,
    color = {196, 98, 56},
    x = sphere.frame_a.x,
    y = sphere.frame_a.y,
    phi = sphere.frame_a.phi) if animate;

initial algorithm
  assert(r_ball > 0.0 and r_ball < R_bowl, "Require 0 < r_ball < R_bowl");

equation
  connect(bowlCenter.frame, orbit.frame_a);
  connect(orbit.frame_b, centerArm.frame_a);
  connect(centerArm.frame_b, spinRel.frame_a);
  connect(spinRel.frame_b, sphere.frame_a);
  connect(spinRel.flange_a, rollingGear.flange_a);
  connect(orbit.flange_a, rollingGear.flange_b);

equation
  assert(not checkTraction or (normalForce > 0.0 and abs(frictionForce) <= mu_bowl * normalForce),
    "Rolling traction limit exceeded or contact lost");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.001, Tolerance = 1e-10));
end SphereRollingInHemisphere;
