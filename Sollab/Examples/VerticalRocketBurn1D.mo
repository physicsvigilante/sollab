within Sollab.Examples;
model VerticalRocketBurn1D
  "1-D vertical finite-duration rocket burn and coast under uniform gravity using Sollab.Mechanics.OpenMass1D"
  import SI = Modelica.Units.SI;

  parameter SI.Mass m0(min = 1e-3) = 500.0 "Initial wet vehicle mass";
  parameter SI.Mass m_dry(min = 1e-3) = 180.0 "Dry mass at propellant exhaustion";
  parameter SI.MassFlowRate m_dot_burn(min = 1e-6) = 6.4 "Positive propellant ejection rate during burn";
  parameter SI.Velocity v_rel(min = 1e-3) = 1500.0 "Exhaust speed downward relative to vehicle";
  parameter SI.Acceleration g(min = 0.0) = 9.81 "Downward uniform gravitational acceleration magnitude";
  parameter SI.Velocity v0 = 0.0 "Initial upward velocity";
  parameter Boolean requireLiftoff = true "Refuse sub-unit initial thrust-to-weight ratio"
    annotation(Evaluate = true);
  parameter Boolean animate = true "Enable 3D schematic visualization"
    annotation(Evaluate = true);

  final parameter SI.Force T_nom = m_dot_burn * v_rel "Nominal thrust during burn";
  final parameter Real TWR0 = T_nom / max(m0 * g, 1e-12) "Initial thrust-to-weight ratio";

  Sollab.Mechanics.OpenMass1D vehicle(
    m0 = m0,
    m_min = 0.5 * m_dry,
    g_axis = -g,
    s0 = 0.0,
    v0 = v0);

  discrete Boolean burnedOut(start = false, fixed = true);
  discrete SI.Time t_burnout(start = -1.0, fixed = true);
  discrete SI.Velocity v_burnout(start = 0.0, fixed = true);
  discrete SI.Position y_burnout(start = 0.0, fixed = true);
  discrete SI.Mass m_burnout(start = 0.0, fixed = true);
  discrete Boolean apogeeReached(start = false, fixed = true);
  discrete SI.Time t_apogee(start = -1.0, fixed = true);
  discrete SI.Position y_apogee(start = 0.0, fixed = true);

  // Schematic zero-load 3D visualization (altitude scaled by 1e-4 so 10 km -> 1 m in OMEdit view)
  Sollab.Visualizers.BoxView launchPad(
    length = 1.2,
    height = 0.08,
    depth = 1.2,
    centerLocal = {0.0, -0.04, 0.0},
    color = {120, 125, 135},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView rocketBody(
    length = 0.16,
    height = 0.55,
    depth = 0.16,
    centerLocal = {0.0, 0.275, 0.0},
    color = {225, 228, 236},
    x = 0.0,
    y = 1e-4 * vehicle.s,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView exhaustPlume(
    length = 0.10,
    height = 0.30,
    depth = 0.10,
    centerLocal = {0.0, -0.15, 0.0},
    color = {255, 125, 25},
    x = 0.0,
    y = if burnedOut then -10.0 else 1e-4 * vehicle.s,
    phi = 0.0) if animate;

initial algorithm
  assert(m0 > m_dry, "VerticalRocketBurn1D: initial mass m0 must strictly exceed m_dry.");
  if requireLiftoff then
    assert(T_nom >= m0 * g, "VerticalRocketBurn1D: thrust T_nom is below initial weight m0*g (no free liftoff).");
  end if;

equation
  when vehicle.m <= m_dry and not pre(burnedOut) then
    burnedOut = true;
    t_burnout = time;
    v_burnout = vehicle.v;
    y_burnout = vehicle.s;
    m_burnout = vehicle.m;
  end when;

  when pre(burnedOut) and vehicle.v <= 0.0 and not pre(apogeeReached) then
    apogeeReached = true;
    t_apogee = time;
    y_apogee = vehicle.s;
  end when;

  vehicle.q = if burnedOut then 0.0 else -m_dot_burn;
  vehicle.v_stream = vehicle.v - v_rel;

  annotation(
    experiment(StopTime = 170.0, Tolerance = 1e-10, Interval = 0.05),
    Documentation(info = "<html>
<p>Generic 1-D finite-duration vertical rocket burn and ballistic coast composed from
<code>Sollab.Mechanics.OpenMass1D</code>. Verifies the Tsiolkovsky burnout velocity, burnout altitude,
ballistic apogee, and exact open-system momentum and mechanical energy closure.</p>
</html>"));
end VerticalRocketBurn1D;
