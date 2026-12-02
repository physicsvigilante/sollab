within Sollab.Examples;
model KeplerianBurnOrbit
  "Planar two-body Keplerian orbit with impulsive tangential burn and zero-event ConicOrbitView"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;

  parameter Real mu(unit = "m3/s2", min = 1e-9) = 20.0 "Central gravitational parameter GM";
  parameter SI.Mass m(min = 1e-6) = 1.0 "Orbiter mass";
  parameter SI.Radius R_central(min = 1e-6) = 0.8 "Central body surface radius";
  parameter SI.Radius r0(min = 1e-6) = 2.5 "Initial circular orbit radius (r0 > R_central)";
  parameter Real speedFactor(min = 0.05) = 1.25
    "Post-burn tangential speed multiplier (1.25=ellipse, sqrt(2)=parabola, 1.6=hyperbola)";
  parameter SI.Time t_burn(min = 0.0) = 1.5 "Burn time";
  parameter Boolean stopOnSurfaceImpact = true "Terminate if r <= R_central"
    annotation(Evaluate = true);
  parameter Boolean animate = true "Enable 3D visualization"
    annotation(Evaluate = true);

  final parameter SI.Velocity v_c = sqrt(mu / r0) "Initial circular orbital speed";

  inner MB.World world(
    gravityType = MB.Types.GravityTypes.PointGravity,
    mu = mu,
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = animate,
    gravitySphereDiameter = 2.0 * R_central,
    gravitySphereColor = {65, 130, 195},
    nominalLength = r0);

  MB.Parts.PointMass sat(
    m = m,
    stateSelect = StateSelect.always,
    animation = animate,
    sphereDiameter = 0.30 * R_central,
    sphereColor = {230, 75, 45},
    r_0(start = {r0, 0.0, 0.0}, each fixed = true),
    v_0(start = {0.0, v_c, 0.0}, each fixed = true));

  Sollab.Visualizers.ConicOrbitView orbitView(
    mu = mu,
    nSeg = 72,
    lineRadius = 0.025 * R_central,
    center = {0.0, 0.0},
    r_xy = {sat.r_0[1], sat.r_0[2]},
    v_xy = {sat.v_0[1], sat.v_0[2]}) if animate;

  SI.Radius r "Radial distance from attracting centre";
  SI.Velocity speed "Orbital speed";
  Real eps(unit = "J/kg") "Specific mechanical energy v^2/2 - mu/r";
  Real h_z(unit = "m2/s") "Specific z-angular momentum";
  SI.Energy E_total "Total mechanical energy m * eps";
  discrete Boolean burned(start = false, fixed = true);
  discrete Boolean impacted(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

protected
  SI.Velocity vx_post;
  SI.Velocity vy_post;

initial algorithm
  assert(r0 > R_central, "KeplerianBurnOrbit: initial radius r0 must strictly exceed R_central.");

equation
  r = sqrt(sat.r_0[1]^2 + sat.r_0[2]^2 + sat.r_0[3]^2);
  speed = sqrt(sat.v_0[1]^2 + sat.v_0[2]^2 + sat.v_0[3]^2);
  eps = 0.5 * speed^2 - mu / r;
  h_z = sat.r_0[1] * sat.v_0[2] - sat.r_0[2] * sat.v_0[1];
  E_total = m * eps;

  vx_post = speedFactor * sat.v_0[1];
  vy_post = speedFactor * sat.v_0[2];

  when time >= t_burn and not pre(burned) then
    burned = true;
    reinit(sat.v_0[1], vx_post);
    reinit(sat.v_0[2], vy_post);
  end when;

  when r <= R_central and not pre(impacted) then
    impacted = true;
    t_refusal = time;
    if stopOnSurfaceImpact then
      terminate("KeplerianBurnOrbit: orbiter intersected central body surface (r <= R_central).");
    end if;
  end when;

  assert(stopOnSurfaceImpact or not impacted, "KeplerianBurnOrbit: orbiter intersected central body surface.");

  annotation(
    experiment(StopTime = 12.0, Tolerance = 1e-10, Interval = 0.02),
    Documentation(info = "<html>
<p>Generic planar two-body Keplerian orbit using native MSL <code>MultiBody.World(PointGravity)</code>,
<code>PointMass</code>, and <code>Sollab.Visualizers.ConicOrbitView</code>. Sweeping
<code>speedFactor</code> exercises bound elliptical (<code>1.25</code>), parabolic (<code>sqrt(2)</code>),
hyperbolic (<code>1.6</code>), and near-radial plunging regimes without events in the visualizer.</p>
</html>"));
end KeplerianBurnOrbit;
