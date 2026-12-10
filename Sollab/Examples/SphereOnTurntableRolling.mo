within Sollab.Examples;
model SphereOnTurntableRolling
  "Solid sphere rolling without slip on a motor-driven round turntable (exact 3-D nonholonomic orbit via SpherePlaneRollingPort)"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import V = Sollab.Visualizers;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;
  import Roll = Sollab.Mechanics.SpherePlaneRollingPort;

  parameter SI.AngularVelocity turnRate = 3.2 "Turntable angular speed (+CCW from above) [rad/s]";
  parameter SI.Position releaseRadius(min = 0.01) = 0.58 "Initial sphere radial offset from turntable center [m]";
  parameter SI.Velocity initialTangentialSpeed = 0.53
    "Initial sphere center tangential velocity in lab frame (0.5303 m/s gives concentric circle at releaseRadius) [m/s]";
  parameter SI.AngularVelocity initialNormalSpin = 0.0
    "Initial absolute sphere spin about +z normal (constant of motion on horizontal turntable) [rad/s]";
  parameter Real mu(min = 0) = 0.35 "Static friction coefficient for traction feasibility check";
  parameter Boolean checkTraction = true "= true: stop on incipient slip; = false: ideal unlimited-traction orbit" annotation(Evaluate = false);
  parameter SI.Radius deckRadius(min = 0.1) = 1.6 "Circular turntable deck radius [m]";
  parameter SI.Radius ballRadius(min = 0.01) = 0.12 "Solid sphere radius [m]";
  parameter SI.Mass ballMass(min = 1e-4) = 0.45 "Solid sphere mass [kg]";
  parameter Boolean animate = true "Enable 3-D visualization" annotation(Evaluate = true);

  constant SI.Length thickness = 0.10;
  constant Real pi = Modelica.Constants.pi;
  final parameter SI.AngularVelocity w0Compat[3] = Roll.compatibleSpin(
    {0.0, initialTangentialSpeed, 0.0},
    {0.0, turnRate*releaseRadius, 0.0},
    {0.0, 0.0, 1.0},
    ballRadius,
    initialNormalSpin);
  final parameter SI.AngularVelocity omegaOrbit = (2.0/7.0)*turnRate
    "Exact analytical lab-frame circular orbit frequency (2/7)*Omega for a solid sphere";
  final parameter SI.Position orbitRadius = if abs(omegaOrbit) > 1e-12 then initialTangentialSpeed / omegaOrbit else 0.0
    "Signed analytical lab-frame orbit radius v0y / ((2/7)*Omega)";

  inner MB.World world(n = {0, 0, -1}, animateWorld = false, animateGravity = false);
  MB.Joints.Revolute bearing(n = {0, 0, 1}, useAxisFlange = true, animation = false,
    phi(start = 0.0, fixed = true));
  Modelica.Mechanics.Rotational.Sources.Speed motor(exact = true);
  Modelica.Blocks.Sources.Constant speedCommand(k = turnRate);

  MB.Parts.Body sphere(
    m = ballMass,
    I_11 = 0.4*ballMass*ballRadius^2,
    I_22 = 0.4*ballMass*ballRadius^2,
    I_33 = 0.4*ballMass*ballRadius^2,
    r_0(start = {releaseRadius, 0.0, ballRadius}, each fixed = true),
    v_0(start = {0.0, initialTangentialSpeed, 0.0}, each fixed = true),
    angles_fixed = true,
    w_0_start = w0Compat,
    w_0_fixed = true,
    animation = false);

  Roll contact(
    spec = Plane.Spec(uMin = -deckRadius, uMax = deckRadius, vMin = -deckRadius, vMax = deckRadius),
    R = ballRadius,
    mu = mu,
    checkTraction = checkTraction,
    useCircularPatch = true,
    patchRadius = deckRadius);

  V.SphereView ball(R = ballRadius, color = {251, 163, 54}, bandColor = {251, 235, 181}) if animate;
  V.DiskView deck(x = 0.0, y = 0.0, phi = bearing.phi, radius = deckRadius,
    thickness = thickness, zOffset = -thickness/2.0, showSpoke = false, color = {59, 113, 141}) if animate;
  V.DiskView base(x = 0.0, y = 0.0, radius = 0.35*deckRadius, thickness = 0.25, zOffset = -0.225,
    showSpoke = false, color = {48, 64, 84}) if animate;
  V.RodView markers[8](
    A = {{0.15*deckRadius*cos(bearing.phi + i*pi/4.0), 0.15*deckRadius*sin(bearing.phi + i*pi/4.0), 0.002} for i in 1:8},
    B = {{(deckRadius - 0.06)*cos(bearing.phi + i*pi/4.0), (deckRadius - 0.06)*sin(bearing.phi + i*pi/4.0), 0.002} for i in 1:8},
    each radius = 0.009,
    color = {{if i == 8 then 238 else 120, if i == 8 then 218 else 173, if i == 8 then 167 else 186} for i in 1:8}) if animate;

  // Cancellation-free analytical orbit & signed world tangential force observables
  // (accurate for arbitrary turnRate including small non-zero rates and turnRate = 0)
  function sinc
    input Real x;
    output Real y;
  protected
    Real x2;
  algorithm
    if abs(x) < 1e-4 then
      x2 := x*x;
      y := 1.0 - x2*(1.0/6.0 - x2/120.0);
    else
      y := sin(x)/x;
    end if;
  end sinc;

  Real halfTheta = 0.5*omegaOrbit*time;
  SI.Position xExact = releaseRadius - initialTangentialSpeed*time*sin(halfTheta)*sinc(halfTheta);
  SI.Position yExact = initialTangentialSpeed*time*sinc(omegaOrbit*time);
  SI.Position orbitError = sqrt((sphere.r_0[1] - xExact)^2 + (sphere.r_0[2] - yExact)^2);
  SI.Force FtExact_0[3] = {
    -ballMass*omegaOrbit*initialTangentialSpeed*cos(omegaOrbit*time),
    -ballMass*omegaOrbit*initialTangentialSpeed*sin(omegaOrbit*time),
    0.0};
  SI.Force forceError = sqrt((contact.Ft_0 - FtExact_0)*(contact.Ft_0 - FtExact_0));
  SI.AngularVelocity wSphere_0[3] = MB.Frames.angularVelocity1(sphere.frame_a.R);

initial equation
  assert(releaseRadius < deckRadius, "SphereOnTurntableRolling: releaseRadius must be inside deckRadius");

equation
  connect(world.frame_b, bearing.frame_a);
  connect(speedCommand.y, motor.w_ref);
  connect(motor.flange, bearing.axis);
  connect(bearing.frame_b, contact.surface);
  connect(sphere.frame_a, contact.sphere);
  connect(sphere.frame_a, ball.frame_a);

  annotation(
    experiment(StopTime = 30.0, Interval = 0.02, Tolerance = 1e-9),
    __OpenModelica_commandLineOptions = "-d=visxml",
    Documentation(info = "<html>
<p>Canonical 3-D exact pure-rolling benchmark: a uniform solid sphere rolling without slip on
a motor-driven horizontal circular turntable via <code>Sollab.Mechanics.SpherePlaneRollingPort</code>.
The sphere center executes an exact closed circle in the lab frame at angular frequency
<code>omegaOrbit = (2/7)*turnRate</code> with zero regularized-friction creep pumping, constant
normal spin <code>wSphere_0[3] = initialNormalSpin</code>, and monitored Coulomb traction reserve.</p>
</html>"));
end SphereOnTurntableRolling;
