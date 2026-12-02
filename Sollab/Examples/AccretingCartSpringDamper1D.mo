within Sollab.Examples;
model AccretingCartSpringDamper1D
  "1-D swept-mass accretion composed with native MSL Spring and Damper via OpenMass1D flanges"
  import SI = Modelica.Units.SI;
  import Trans = Modelica.Mechanics.Translational;

  parameter SI.Mass m0(min = 1e-6) = 3.0 "Initial collector cart mass";
  parameter SI.Area A(min = 1e-9) = 0.08 "Frontal collection area";
  parameter SI.Density rho(min = 0.0) = 0.5 "Ambient medium mass density";
  parameter SI.Velocity v0 = 12.0 "Initial cart velocity along +s";
  parameter SI.Velocity v_medium = 0.0 "Inertial velocity of ambient medium along +s";
  parameter SI.TranslationalSpringConstant c(min = 0.0) = 1.5 "Restoring spring stiffness (0 = free collector)";
  parameter SI.TranslationalDampingConstant d(min = 0.0) = 0.4 "Viscous drag coefficient (0 = undamped)";
  parameter Boolean stopOnReverse = true "Terminate if relative sweeping speed becomes negative"
    annotation(Evaluate = true);
  parameter Boolean animate = true "Enable 3D schematic visualization"
    annotation(Evaluate = true);

  Sollab.Mechanics.OpenMass1D collector(
    m0 = m0,
    m_min = 0.5 * m0,
    g_axis = 0.0,
    s0 = 0.0,
    v0 = v0);

  Trans.Components.Fixed wall(s0 = 0.0);
  Trans.Components.Spring spring(c = c, s_rel0 = 0.0);
  Trans.Components.Damper damper(d = d);

  SI.Velocity v_rel_sweep "Forward sweeping speed relative to ambient medium (v - v_medium)";
  SI.Energy Q_mixing "Cumulative kinetic energy dissipated by inelastic accretion (-E_int)";
  discrete Boolean reversed(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

  // Schematic zero-load 3D visualization (10 m -> 1 m display scale)
  Sollab.Visualizers.BoxView track(
    length = 3.0,
    height = 0.06,
    depth = 0.6,
    centerLocal = {1.5, -0.03, 0.0},
    color = {155, 162, 174},
    x = -0.3,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView cartBody(
    length = 0.32,
    height = 0.22,
    depth = 0.24,
    centerLocal = {0.0, 0.11, 0.0},
    color = {45, 130, 210},
    x = 0.1 * collector.s,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.SpringView springVis(
    coilRadius = 0.045,
    wireRadius = 0.01,
    windings = 8,
    A = {-0.25, 0.11, 0.0},
    B = {0.1 * collector.s - 0.16, 0.11, 0.0}) if animate;

initial algorithm
  assert(v0 >= v_medium, "AccretingCartSpringDamper1D: initial velocity v0 must be at least v_medium.");

equation
  connect(wall.flange, spring.flange_a);
  connect(spring.flange_b, collector.flange_a);
  connect(wall.flange, damper.flange_a);
  connect(damper.flange_b, collector.flange_b);

  v_rel_sweep = collector.v - v_medium;
  collector.q = rho * A * max(v_rel_sweep, 0.0);
  collector.v_stream = v_medium;
  Q_mixing = -collector.E_int;

  when v_rel_sweep < -1e-9 and not pre(reversed) then
    reversed = true;
    t_refusal = time;
    if stopOnReverse then
      terminate("AccretingCartSpringDamper1D: collector reversed relative to ambient medium.");
    end if;
  end when;

  assert(stopOnReverse or not reversed, "AccretingCartSpringDamper1D: collector reversed relative to ambient medium.");

  annotation(
    experiment(StopTime = 1.5, Tolerance = 1e-10, Interval = 0.005),
    Documentation(info = "<html>
<p>Generic 1-D open-system accretion example composing <code>Sollab.Mechanics.OpenMass1D</code> with
native MSL <code>Translational.Components.Spring</code> and <code>Damper</code> via standard
<code>flange_a</code> / <code>flange_b</code> connectors. Setting <code>c = 0, d = 0</code> recovers
the exact closed-form Galilean-invariant swept-accretion trajectory for stationary or moving ambient media.</p>
</html>"));
end AccretingCartSpringDamper1D;
