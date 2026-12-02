model VerticalHoopReaction
  "Particle constrained on a smooth vertical circular hoop launched from the lowest point"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Modelica.Constants.pi;

  parameter SI.Mass m = 1.2 "Particle mass";
  parameter SI.Radius R = 0.80 "Circular hoop radius";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter Real launchFactor = 1.0 "Ratio of launch speed v0 to critical top-reaching speed sqrt(4*g*R)";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  final parameter SI.Velocity v0 = launchFactor * sqrt(4.0 * g * R) "Initial tangential speed at lowest point";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Hoop centre at (0, R) so lowest point sits at (0, 0)
  PM.Parts.Fixed hoopCenter(r = {0.0, R});
  // phi = 0 at lowest point, increasing CCW
  PM.Joints.Revolute orbit(
    phi(start = 0.0, fixed = true),
    w(start = v0 / R, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.FixedTranslation radiusArm(r = {0.0, -R}, animate = false);
  PM.Parts.Body particle(m = m, I = 0.0, animate = false);

  // Observables: angle above horizontal, speed, signed inward normal reaction on particle
  SI.Angle alpha = orbit.phi "Angle measured CCW from lowest point (rad)";
  SI.Angle thetaAboveHoriz = orbit.phi - pi / 2.0 "Angle above horizontal centreline (rad)";
  SI.Velocity speed = abs(R * orbit.w) "Particle tangential speed";
  // Frame_a cut force is applied BY radiusArm ON particle in world frame.
  // Inward radial unit vector from particle to centre is (-sin(alpha), cos(alpha)).
  SI.Force normalInward = -particle.frame_a.fx * sin(alpha) + particle.frame_a.fy * cos(alpha)
    "Signed inward radial reaction exerted by hoop on particle (>0 pushes toward centre)";
  SI.Force tangentialCheck = particle.frame_a.fx * cos(alpha) + particle.frame_a.fy * sin(alpha)
    "Tangential constraint force (must vanish on smooth hoop)";

  discrete SI.Time t_zeroNormal(start = -1.0, fixed = true) "First instant when inward reaction crosses zero";
  discrete SI.Angle alpha_zeroNormal(start = 0.0, fixed = true) "Angle from bottom at first zero-reaction crossing";

  // Native 3D visualizers: hollow circular hoop via ArcWrapView + moving particle
  Sollab.Visualizers.ArcWrapView hoopVis(
    R = R,
    s = 1,
    nArc = 48,
    ropeRadius = 0.022,
    color = {96, 110, 128},
    zOffset = -0.04,
    center = {0.0, R},
    thetaIn = 0.0,
    wrap = 2.0 * pi) if animate;
  Sollab.Visualizers.DiskView particleVis(
    radius = 0.065,
    thickness = 0.12,
    zOffset = 0.0,
    color = {204, 82, 54},
    hubColor = {204, 82, 54},
    spokeColor = {245, 245, 245},
    x = particle.frame_a.x,
    y = particle.frame_a.y,
    phi = alpha) if animate;
  Sollab.Visualizers.RodView radialLineVis(
    radius = 0.010,
    color = {130, 148, 172},
    A = {0.0, R, -0.05},
    B = {particle.frame_a.x, particle.frame_a.y, -0.05}) if animate;

equation
  connect(hoopCenter.frame, orbit.frame_a);
  connect(orbit.frame_b, radiusArm.frame_a);
  connect(radiusArm.frame_b, particle.frame_a);

equation
  when normalInward <= 0.0 then
    t_zeroNormal = if pre(t_zeroNormal) < 0.0 then time else pre(t_zeroNormal);
    alpha_zeroNormal = if pre(t_zeroNormal) < 0.0 then alpha else pre(alpha_zeroNormal);
  end when;

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 1.2, Interval = 0.001, Tolerance = 1e-10));
end VerticalHoopReaction;
