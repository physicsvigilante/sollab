within Sollab.Mechanics;
model OpenMass1D
  "1-D translational control-volume body with signed mass/momentum flux, m_min guard, and open-system energy ledger"
  import SI = Modelica.Units.SI;
  import Trans = Modelica.Mechanics.Translational;

  extends Trans.Interfaces.PartialRigid(
    L = 0.0,
    s(start = s0, fixed = true, stateSelect = StateSelect.always));

  parameter SI.Mass m0(min = 1e-9) = 1.0 "Initial control-volume mass at t = 0";
  parameter SI.Mass m_min(min = 1e-9) = 1e-6 "Strict positive mass floor (asserted at init and runtime)";
  parameter SI.Acceleration g_axis = 0.0
    "Constant signed uniform gravitational acceleration along +s (e.g., -9.81 for upward +s)";
  parameter SI.Position s0 = 0.0 "Initial inertial position along +s";
  parameter SI.Velocity v0 = 0.0 "Initial inertial velocity along +s";

  Modelica.Blocks.Interfaces.RealInput q(unit = "kg/s")
    "Signed mass inflow rate dm/dt into the control volume (> 0 accretion, < 0 ejection)";
  Modelica.Blocks.Interfaces.RealInput v_stream(unit = "m/s")
    "Inertial-frame velocity along +s of the mass stream crossing the control boundary";

  // Control-volume kinematic and dynamic states/observables
  SI.Mass m(start = m0, fixed = true, stateSelect = StateSelect.always)
    "Instantaneous control-volume mass";
  SI.Momentum p(start = m0 * v0, fixed = true, stateSelect = StateSelect.always)
    "Instantaneous control-volume linear momentum m * v";
  SI.Velocity v(start = v0, fixed = false) "Inertial velocity der(s) along +s";
  SI.Acceleration a "Inertial acceleration along +s";
  SI.Force F_flange "Net external force from translational flanges (flange_a.f + flange_b.f)";
  SI.Force F_grav "Gravitational body force m * g_axis along +s";
  SI.Force F_thrust "Apparent open-system thrust/drag force q * (v_stream - v)";

  // Instantaneous energy-flux rates
  SI.Power P_conv "Instantaneous mechanical energy convected into CV: q * (0.5 * v_stream^2 - g_axis * s)";
  SI.Power P_int "Instantaneous internal/mixing power: -0.5 * q * (v_stream - v)^2 (>0 propulsive release for q<0; <0 mixing loss for q>0)";
  SI.Power P_flange "Instantaneous mechanical power supplied through flanges: F_flange * v";

  // Cumulative linear momentum ledger
  SI.Impulse P_stream(start = 0.0, fixed = true) "Cumulative momentum convected across control boundary";
  SI.Impulse J_grav(start = 0.0, fixed = true) "Cumulative gravitational impulse";
  SI.Impulse J_flange(start = 0.0, fixed = true) "Cumulative external flange impulse";
  SI.Momentum momentumResidual "Linear momentum-balance residual (must vanish identically)";

  // Cumulative open-system mechanical energy ledger
  SI.Energy K "Control-volume kinetic energy 0.5 * m * v^2";
  SI.Energy U_grav "Control-volume gravitational potential -m * g_axis * s";
  SI.Energy E_sys "Total control-volume mechanical energy K + U_grav";
  SI.Energy E_conv(start = 0.0, fixed = true) "Cumulative mechanical energy convected across control boundary";
  SI.Energy E_int(start = 0.0, fixed = true)
    "Cumulative internal/mixing energy (>0 propulsive work released for q<0; <0 inelastic mixing dissipation for q>0)";
  SI.Energy W_flange(start = 0.0, fixed = true) "Cumulative mechanical work supplied through flanges";
  SI.Energy energyResidual "Open-system mechanical energy-balance residual (must vanish identically)";

initial algorithm
  assert(m_min > 0.0, "OpenMass1D: positive mass floor m_min must be strictly positive.");
  assert(m0 >= m_min, "OpenMass1D: initial mass m0 must be at least m_min.");

equation
  // 1-D control-volume mass and linear momentum balance
  v = der(s);
  der(m) = q;
  p = m * v;
  F_flange = flange_a.f + flange_b.f;
  F_grav = m * g_axis;
  F_thrust = q * (v_stream - v);
  der(p) = F_flange + F_grav + q * v_stream;
  a = (F_flange + F_grav + F_thrust) / noEvent(max(m, 0.5 * m_min));

  // Cumulative momentum balance ledger
  der(P_stream) = q * v_stream;
  der(J_grav) = F_grav;
  der(J_flange) = F_flange;
  momentumResidual = (p - m0 * v0) - (P_stream + J_grav + J_flange);

  // Unified open-system mechanical energy ledger
  K = 0.5 * m * v^2;
  U_grav = -m * g_axis * s;
  E_sys = K + U_grav;
  P_conv = q * (0.5 * v_stream^2 - g_axis * s);
  P_int = -0.5 * q * (v_stream - v)^2;
  P_flange = F_flange * v;
  der(E_conv) = P_conv;
  der(E_int) = P_int;
  der(W_flange) = P_flange;
  energyResidual = (E_sys - (0.5 * m0 * v0^2 - m0 * g_axis * s0)) - (E_conv + E_int + W_flange);

  // Fail-closed strict positive mass floor guard (outside when for 1.27.1 + 1.28-dev safety)
  assert(m >= m_min, "OpenMass1D: control-volume mass m dropped below positive floor m_min.");

  annotation(
    Documentation(info = "<html>
<p><b>OpenMass1D</b> models a 1-D translational open control-volume body whose mass varies via a
signed boundary mass-flow rate <code>q = dm/dt</code> entering or leaving at an explicitly specified
inertial-frame stream velocity <code>v_stream</code>.</p>
<h4>Explicit Domain &amp; Modeling Assumptions</h4>
<ul>
  <li><b>1-D translational motion:</b> All velocities, forces, gravity (<code>g_axis</code>), and
      stream momentum fluxes act collinearly along the <code>+s</code> axis; rotational and
      multi-dimensional cross-terms are excluded.</li>
  <li><b>Signed mass rate convention:</b> <code>q &lt; 0</code> represents <b>ejection</b> (mass
      leaving the control volume, e.g., rocket exhaust); <code>q &gt; 0</code> represents
      <b>accretion</b> (mass entering the control volume, e.g., sweeping ambient dust or rain).</li>
  <li><b>Explicit inertial stream velocity:</b> <code>v_stream</code> is always the velocity of
      the boundary-crossing mass in the <b>inertial frame</b> along <code>+s</code>.
      For a rocket ejecting exhaust at relative speed <code>v_rel &gt; 0</code> in the <code>-s</code>
      direction, set <code>q = -m_dot &lt; 0</code> and <code>v_stream = v - v_rel</code>
      (producing positive thrust <code>F_thrust = q*(v_stream - v) = +m_dot*v_rel</code>).
      For ejecting in the <code>+s</code> direction, set <code>v_stream = v + v_rel</code>
      (producing braking thrust <code>-m_dot*v_rel</code>).
      For forward accretion from a medium moving at <code>v_medium</code>, set
      <code>q &gt; 0</code> and <code>v_stream = v_medium</code>.</li>
  <li><b>Control-volume balance laws:</b>
      <pre>
      dm/dt = q
      d(m*v)/dt = F_flange + m*g_axis + q*v_stream
      d(K + U_grav)/dt = P_conv + P_int + P_flange
      </pre>
      where <code>K = 0.5*m*v^2</code>, <code>U_grav = -m*g_axis*s</code>,
      <code>P_conv = q*(0.5*v_stream^2 - g_axis*s)</code> is mechanical energy convected across the
      boundary, <code>P_int = -0.5*q*(v_stream - v)^2</code> is internal/mixing power
      (<code>&gt; 0</code> propulsive release for <code>q &lt; 0</code>;
      <code>&lt; 0</code> inelastic mixing dissipation for <code>q &gt; 0</code>), and
      <code>P_flange = (flange_a.f + flange_b.f)*v</code> is external mechanical flange power.</li>
  <li><b>Positive mass floor guard:</b> <code>m_min &gt; 0</code> and <code>m0 &gt;= m_min</code>
      are asserted at initialization; <code>m &gt;= m_min</code> is enforced fail-closed at runtime.</li>
  <li><b>Standard MSL flanges:</b> Extends <code>Modelica.Mechanics.Translational.Interfaces.PartialRigid</code>
      (<code>L = 0</code>), providing standard <code>flange_a</code> and <code>flange_b</code> connectors
      for direct composition with MSL <code>Damper</code>, <code>Spring</code>, <code>Force</code>,
      <code>Mass</code>, and <code>Fixed</code> components.</li>
</ul>
</html>"));
end OpenMass1D;
