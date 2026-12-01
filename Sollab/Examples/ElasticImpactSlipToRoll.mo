within Sollab.Examples;
model ElasticImpactSlipToRoll
  "Bounded line-of-centers impact between two planar rolling/slipping disks followed by independent slip-to-roll (M07)"
  import SI = Modelica.Units.SI;
  import Trans = Modelica.Mechanics.Translational.Components;
  import TransSrc = Modelica.Mechanics.Translational.Sources;
  import Rot = Modelica.Mechanics.Rotational.Components;

  // --- Runtime-editable physical & geometric controls (isValueChangeable = true for -override / resimulate) ---
  parameter SI.Mass mA(min = 1e-3) = 2.0 "Striker disk A mass";
  parameter SI.Mass mB(min = 1e-3) = 2.0 "Target disk B mass";
  parameter SI.Radius R(min = 0.05) = 0.30 "Common radius of disks A and B";
  parameter Real inertiaFactor(min = 1e-3) = 0.5
    "Dimensionless inertia J/(m*R^2): 0.5=solid disk/cylinder, 0.4=solid sphere, 1.0=thin hoop";
  parameter Real e(min = 0.0, max = 1.0) = 1.0
    "Coefficient of restitution for frictionless line-of-centers impact (1.0 = elastic)";
  parameter Real mu(min = 1e-4) = 0.20 "Floor Coulomb friction coefficient";
  parameter SI.Acceleration g(min = 1e-3) = 9.81 "Gravity magnitude";

  parameter SI.Position xA0 = 0.0 "Initial center x of striker A";
  parameter SI.Position xB0 = 1.8 "Initial center x of target B (must satisfy xB0 > xA0 + 2*R)";
  parameter SI.Velocity vA0 = 3.0 "Initial translational velocity of striker A (+x right)";
  parameter SI.AngularVelocity omegaA_slipOffset = 0.0
    "Extra initial CCW spin of striker A beyond pure rolling (-vA0/R); 0 = pure rolling approach";
  parameter SI.Velocity vB0 = 0.0 "Initial translational velocity of target B";
  parameter SI.AngularVelocity omegaB0 = 0.0 "Initial CCW angular velocity of target B";
  parameter SI.Length floorThickness(min = 0.04) = 0.12 "Visual floor thickness";

  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  final parameter SI.AngularVelocity omegaA0 = -vA0 / R + omegaA_slipOffset
    "Initial CCW angular velocity of striker A (auto-tracks -vA0/R when omegaA_slipOffset = 0)";

  // --- Native MSL translational + rotational bodies & contact-velocity transmission (no imposed no-slip) ---
  Trans.Mass massA(
    m = mA,
    s(start = xA0, fixed = true),
    v(start = vA0, fixed = true, stateSelect = StateSelect.always));
  Rot.Inertia spinA(
    J = inertiaFactor * mA * R * R,
    phi(start = 0.0, fixed = true),
    w(start = omegaA0, fixed = true, stateSelect = StateSelect.always));
  Rot.IdealGearR2T contactMapA(ratio = 1.0 / R, useSupportT = true);
  TransSrc.Force frictionDriveA(useSupport = false);

  Trans.Mass massB(
    m = mB,
    s(start = xB0, fixed = true),
    v(start = vB0, fixed = true, stateSelect = StateSelect.always));
  Rot.Inertia spinB(
    J = inertiaFactor * mB * R * R,
    phi(start = 0.0, fixed = true),
    w(start = omegaB0, fixed = true, stateSelect = StateSelect.always));
  Rot.IdealGearR2T contactMapB(ratio = 1.0 / R, useSupportT = true);
  TransSrc.Force frictionDriveB(useSupport = false);

  // --- Zero-load native 3D visualizers (floor top face at y = 0; disks seated flush at y = R) ---
  Sollab.Visualizers.BoxView floorVis(
    length = 12.0,
    height = floorThickness,
    depth = 0.55,
    centerLocal = {4.2, -floorThickness / 2.0, -0.02},
    color = {188, 196, 206},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.DiskView diskAVis(
    radius = R,
    thickness = 0.24,
    color = {196, 102, 58},
    spokeColor = {246, 248, 252},
    x = massA.s,
    y = R,
    phi = spinA.phi) if animate;
  Sollab.Visualizers.DiskView diskBVis(
    radius = R,
    thickness = 0.24,
    color = {56, 122, 184},
    spokeColor = {246, 248, 252},
    x = massB.s,
    y = R,
    phi = spinB.phi) if animate;

  // --- Physical observables, discrete impact & slip-to-roll states, conservation ledgers ---
  SI.Position xA = massA.s;
  SI.Position xB = massB.s;
  SI.Position gap = massB.s - massA.s - 2.0 * R "Surface-to-surface gap between disks (>= 0)";
  SI.Velocity vA = massA.v;
  SI.Velocity vB = massB.v;
  SI.AngularVelocity omegaA = spinA.w;
  SI.AngularVelocity omegaB = spinB.w;
  SI.Velocity slipA = massA.v + R * spinA.w "Bottom contact slip velocity of disk A";
  SI.Velocity slipB = massB.v + R * spinB.w "Bottom contact slip velocity of disk B";

  // Explicit 3-mode floor Coulomb friction state (-1: backward slip, 0: pure rolling/rest, +1: forward slip).
  // Used here because MSL PartialFriction stays locked if reinit() jumps v_relfric while mode == Stuck.
  discrete Integer slipDirA(start = 0, fixed = false);
  discrete Integer slipDirB(start = 0, fixed = false);
  discrete Integer impactCount(start = 0, fixed = true);
  discrete SI.Time t_impact(start = -1.0, fixed = true);
  discrete SI.Time t_rollA(start = -1.0, fixed = true);
  discrete SI.Time t_rollB(start = -1.0, fixed = true);
  discrete SI.Energy impactEnergyLoss(start = 0.0, fixed = true);

  SI.Force N_A = mA * g;
  SI.Force N_B = mB * g;
  SI.Force f_fricA = -slipDirA * mu * N_A "Floor friction force acting on disk A (+x)";
  SI.Force f_fricB = -slipDirB * mu * N_B "Floor friction force acting on disk B (+x)";
  SI.Force frictionReserveA = mu * N_A - abs(f_fricA);
  SI.Force frictionReserveB = mu * N_B - abs(f_fricB);

  SI.Energy heatA(start = 0.0, fixed = true) "Cumulative friction heat dissipated by disk A";
  SI.Energy heatB(start = 0.0, fixed = true) "Cumulative friction heat dissipated by disk B";
  SI.Energy kineticA = 0.5 * mA * vA ^ 2 + 0.5 * spinA.J * omegaA ^ 2;
  SI.Energy kineticB = 0.5 * mB * vB ^ 2 + 0.5 * spinB.J * omegaB ^ 2;
  SI.Energy energyBudget = kineticA + kineticB + heatA + heatB + impactEnergyLoss;

  // Angular momentum of each disk about any fixed floor contact line (conserved across its post-impact slip phase)
  SI.AngularMomentum LA_floor = spinA.J * omegaA - mA * R * vA;
  SI.AngularMomentum LB_floor = spinB.J * omegaB - mB * R * vB;

protected
  // Continuous algebraic candidates evaluated from pre-event (vA, vB) before reinit executes
  SI.Velocity vA_post_cand;
  SI.Velocity vB_post_cand;
  SI.Velocity dv_imp_cand;

initial equation
  assert(xB0 > xA0 + 2.0 * R,
    "ElasticImpactSlipToRoll: initial disk separation must satisfy xB0 > xA0 + 2*R");
  assert(N_A > 0.0 and N_B > 0.0,
    "ElasticImpactSlipToRoll: normal contact loads must be strictly positive");
  slipDirA = if (vA0 + R * omegaA0) > 1e-12 then 1 else if (vA0 + R * omegaA0) < -1e-12 then -1 else 0;
  slipDirB = if (vB0 + R * omegaB0) > 1e-12 then 1 else if (vB0 + R * omegaB0) < -1e-12 then -1 else 0;

equation
  // Native MSL mechanical connections
  connect(spinA.flange_a, contactMapA.flangeR);
  connect(massA.flange_a, contactMapA.supportT);
  connect(frictionDriveA.flange, contactMapA.flangeT);
  frictionDriveA.f = f_fricA;

  connect(spinB.flange_a, contactMapB.flangeR);
  connect(massB.flange_a, contactMapB.supportT);
  connect(frictionDriveB.flange, contactMapB.flangeT);
  frictionDriveB.f = f_fricB;

  // Exact friction dissipation ledger (>= 0)
  der(heatA) = -f_fricA * slipA;
  der(heatB) = -f_fricB * slipB;

  dv_imp_cand = massA.v - massB.v;
  vA_post_cand = (mA * massA.v + mB * massB.v - e * mB * dv_imp_cand) / (mA + mB);
  vB_post_cand = (mA * massA.v + mB * massB.v + e * mA * dv_imp_cand) / (mA + mB);

  // Bounded frictionless line-of-centers impact reset & exact zero-slip pure-rolling lock-in
  when gap <= 0.0 and dv_imp_cand > 0.0 then
    reinit(massA.v, vA_post_cand);
    slipDirA =
      if (vA_post_cand + R * spinA.w) > 1e-12 then 1
      else if (vA_post_cand + R * spinA.w) < -1e-12 then -1
      else 0;
    t_rollA = pre(t_rollA);
  elsewhen (pre(slipDirA) == 1 and slipA <= 0.0) or (pre(slipDirA) == -1 and slipA >= 0.0) then
    slipDirA = 0;
    reinit(massA.v, -R * spinA.w);
    t_rollA = time;
  end when;

  when gap <= 0.0 and dv_imp_cand > 0.0 then
    reinit(massB.v, vB_post_cand);
    slipDirB =
      if (vB_post_cand + R * spinB.w) > 1e-12 then 1
      else if (vB_post_cand + R * spinB.w) < -1e-12 then -1
      else 0;
    t_rollB = pre(t_rollB);
  elsewhen (pre(slipDirB) == 1 and slipB <= 0.0) or (pre(slipDirB) == -1 and slipB >= 0.0) then
    slipDirB = 0;
    reinit(massB.v, -R * spinB.w);
    t_rollB = time;
  end when;

  when gap <= 0.0 and dv_imp_cand > 0.0 then
    impactCount = pre(impactCount) + 1;
    t_impact = time;
    impactEnergyLoss = pre(impactEnergyLoss)
      + 0.5 * (mA * mB / (mA + mB)) * (1.0 - e * e) * dv_imp_cand ^ 2;
  end when;

  // Domain admissibility guards
  assert(gap >= -1e-3,
    "ElasticImpactSlipToRoll: excessive interpenetration between disks A and B");
  assert(N_A > 0.0 and N_B > 0.0,
    "ElasticImpactSlipToRoll: normal contact load lost");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.005, Tolerance = 1e-08),
    Documentation(info = "<html>
<p>Bounded investigation of a frictionless line-of-centers collision between two planar
disks on a rough horizontal floor followed by independent slip-to-roll transitions
(JEE archetype M07).</p>
<p>By default, solid disk A approaches in pure rolling (<code>vA0 = 3.0 m/s</code>,
<code>omegaA0 = -vA0/R</code>) and hits stationary identical disk B elastically
(<code>e = 1.0</code>) at <code>t = 0.40 s</code>. Across the frictionless impact,
translational velocities swap (<code>vA+ = 0</code>, <code>vB+ = vA0</code>) while spins
are preserved. Floor friction then drives disk A forward and slows/spins up disk B until
both enter pure rolling at the exact same post-impact duration
<code>dt_roll = (k/(1+k)) * vA0 / (mu*g)</code> with final rolling speeds
<code>vA_inf = (k/(1+k))*vA0</code> and <code>vB_inf = (1/(1+k))*vA0</code>.</p>
<p>Uses native MSL <code>Mass</code>, <code>Inertia</code>, and
<code>IdealGearR2T(ratio = +1/R, useSupportT = true)</code> with an explicit 3-mode
floor friction state because MSL <code>PartialFriction</code> remains stuck when
<code>reinit()</code> instantaneously jumps relative velocity out of <code>Stuck</code>
mode. Animated via <code>BoxView</code> and <code>DiskView</code>.</p>
</html>"));
end ElasticImpactSlipToRoll;
