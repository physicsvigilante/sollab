// Cart that collects sand from a stationary hopper and/or leaks sand; built on Sollab.Mechanics.OpenMass1D.
// OpenMass1D carries the net mass rate q = qin - qout with stream speed = cart speed (flux q*v).
// The remaining momentum flux (inflow at vIn, outflow at v + vOutRel) is applied as a flange force F_flux.
model SandCart
  import SI = Modelica.Units.SI;
  import Trans = Modelica.Mechanics.Translational;
  parameter SI.Mass M0(min = 1e-3) = 3.0;
  parameter Real mu(unit = "kg/s", min = 0) = 0.6 "inflow rate from the hopper";
  parameter Real qLeak(unit = "kg/s", min = 0) = 0.6 "leak rate";
  parameter SI.Force F = 5.0 "applied force while tForceEnd not reached";
  parameter SI.Time tFillEnd = 3.0 "hopper stops (2 t0 in the default phase plan)";
  parameter SI.Time tLeakStart = 1.5 "leak starts (t0 in the default phase plan)";
  parameter SI.Time tLeakEnd = 3.0;
  parameter SI.Time tForceEnd = 3.0;
  parameter SI.Time tHold = 1.0e9 "from this time the agent holds constant speed (F = required force)";
  parameter SI.Velocity v0 = 0.0;
  parameter SI.Velocity vIn = 0.0 "hopper sand speed (inertial)";
  parameter SI.Velocity vOutRel = 0.0 "leaving-sand speed relative to the cart (0 = passive leak)";
  parameter Boolean animate = true annotation(Evaluate = true);

  Sollab.Mechanics.OpenMass1D cart(m0 = M0, m_min = 1e-3, g_axis = 0.0, s0 = 0.0, v0 = v0);
  Trans.Sources.Force agent;

  Real qin = if time < tFillEnd then mu else 0.0;
  Real qout = if time >= tLeakStart and time < tLeakEnd then qLeak else 0.0;
  SI.Force F_cmd = if time >= tHold then qin * (cart.v - vIn) + qout * vOutRel else (if time < tForceEnd then F else 0.0);
  SI.Force F_flux = qin * (vIn - cart.v) - qout * vOutRel;
  Real lvl = min(0.14, max(0.0, 0.08 * (cart.m - M0))) "display height of the sand pile";
  SI.Velocity v = cart.v;
  SI.Mass m = cart.m;
  SI.Power P_agent = F_cmd * cart.v;
  SI.Energy W_agent(start = 0.0, fixed = true);
  SI.Energy E_in(start = 0.0, fixed = true);
  SI.Energy E_out(start = 0.0, fixed = true);
  SI.Energy Q_mix(start = 0.0, fixed = true) "independent: integral of 0.5*qin*(vIn-v)^2 - 0.5*qout*vOutRel^2 (negative part = energy released by a pushed-out leak)";
  SI.Energy E_closure = 0.5 * M0 * v0 ^ 2 + W_agent + E_in - cart.K - E_out - Q_mix "energy audit, must vanish";
  SI.Momentum P_check = cart.p - M0 * v0 - (J_agent + J_flux) "momentum audit, must vanish";
  SI.Impulse J_agent(start = 0.0, fixed = true);
  SI.Impulse J_flux(start = 0.0, fixed = true) "cumulative momentum carried by the streams";

  Sollab.Visualizers.BoxView track(length = 4.2, height = 0.05, depth = 0.7, centerLocal = {1.6, -0.025, 0.0}, color = {155, 162, 174}, x = -0.5, y = 0.0, phi = 0.0) if animate;
  Sollab.Visualizers.BoxView cartBody(length = 2.4, height = 0.15, depth = 0.5, centerLocal = {0.0, 0.1, 0.0}, color = {45, 130, 210}, x = 0.1 * cart.s, y = 0.0, phi = 0.0) if animate;
  Sollab.Visualizers.BoxView load(length = 2.3, height = 0.15, depth = 0.46, centerLocal = {0.0, 0.1, 0.0}, color = {214, 178, 96}, x = 0.1 * cart.s, y = lvl, phi = 0.0) if animate;
  Sollab.Visualizers.BoxView hopper(length = 0.3, height = 0.25, depth = 0.4, centerLocal = {0.0, 0.95, 0.0}, color = {120, 120, 130}, x = 0.3, y = 0.0, phi = 0.0) if animate;
  Sollab.Visualizers.RodView fillStream(radius = 0.03, color = {214, 178, 96}, A = {0.3, if qin > 0 then 0.82 else 0.95, 0.0}, B = {0.3, if qin > 0 then 0.175 + lvl else 0.96, 0.0}) if animate;
  Sollab.Visualizers.RodView leakStream(radius = 0.03, color = {214, 178, 96}, A = {0.1 * cart.s, if qout > 0 then 0.1 else 0.05, 0.0}, B = {0.1 * cart.s, if qout > 0 then 0.0 else 0.06, 0.0}) if animate;
equation
  cart.q = qin - qout;
  cart.v_stream = cart.v;
  agent.f = F_cmd + F_flux;
  connect(agent.flange, cart.flange_b);
  der(W_agent) = P_agent;
  der(E_in) = qin * 0.5 * vIn ^ 2;
  der(E_out) = qout * 0.5 * (cart.v + vOutRel) ^ 2;
  der(Q_mix) = 0.5 * qin * (vIn - cart.v) ^ 2 - 0.5 * qout * vOutRel ^ 2;
  der(J_agent) = F_cmd;
  der(J_flux) = qin * vIn - qout * (cart.v + vOutRel);
  annotation(experiment(StartTime = 0, StopTime = 6, Interval = 0.002, Tolerance = 1e-10));
end SandCart;
