within Sollab.Examples;
model ElasticImpactSlipToRoll
  "Single isolated separating line-of-centers impact between two planar disks followed by independent floor slip-to-roll (M07)"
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
  parameter Real e(min = 1e-6, max = 1.0) = 1.0
    "Coefficient of restitution in (0, 1] for one isolated separating impact (e=0 sustained contact excluded)";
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
  // Valid for unforced independently rolling disks on a horizontal floor (f=0 when slipDir==0);
  // used because MSL PartialFriction stays locked if reinit() jumps v_relfric out of Stuck mode.
  discrete Integer slipDirA(start = 0, fixed = false);
  discrete Integer slipDirB(start = 0, fixed = false);
  discrete Integer impactCount(start = 0, fixed = true);
  discrete Boolean nonSeparatingImpact(start = false, fixed = true);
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
  // Continuous algebraic candidates centralizing the single-impact reset formulas
  // (reinit() applies the reset values at the end of the current event-iteration step per MLS 8.3.6)
  SI.Velocity vA_post_cand;
  SI.Velocity vB_post_cand;
  SI.Velocity dv_imp_cand;

initial equation
  assert(e > 0.0 and e <= 1.0,
    "ElasticImpactSlipToRoll: restitution e must lie in (0, 1] for a single separating impact (e=0 sustained contact is outside model scope)");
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

  // Single isolated separating line-of-centers impact reset & exact zero-slip pure-rolling lock-in
  when gap <= 0.0 and dv_imp_cand > 0.0 then
    reinit(massA.v, vA_post_cand);
    slipDirA =
      if (vA_post_cand + R * spinA.w) > 1e-12 then 1
      else if (vA_post_cand + R * spinA.w) < -1e-12 then -1
      else 0;
    t_rollA = if abs(vA_post_cand + R * spinA.w) <= 1e-12 then time else -1.0;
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
    t_rollB = if abs(vB_post_cand + R * spinB.w) <= 1e-12 then time else -1.0;
  elsewhen (pre(slipDirB) == 1 and slipB <= 0.0) or (pre(slipDirB) == -1 and slipB >= 0.0) then
    slipDirB = 0;
    reinit(massB.v, -R * spinB.w);
    t_rollB = time;
  end when;

  when gap <= 0.0 and dv_imp_cand > 0.0 then
    impactCount = pre(impactCount) + 1;
    nonSeparatingImpact = pre(nonSeparatingImpact) or (vB_post_cand - vA_post_cand <= 1e-9);
    t_impact = time;
    impactEnergyLoss = pre(impactEnergyLoss)
      + 0.5 * (mA * mB / (mA + mB)) * (1.0 - e * e) * dv_imp_cand ^ 2;
  end when;

  // Persistent outside-when domain admissibility guards (single isolated separating impact scope)
  assert(not nonSeparatingImpact,
    "ElasticImpactSlipToRoll: impact produced non-positive outgoing separation (sustained contact is outside single-separating-impact scope)");
  assert(impactCount <= 1,
    "ElasticImpactSlipToRoll: secondary recontact detected (impactCount > 1); repeated collisions and sustained contact are outside single-separating-impact scope");
  assert(gap >= -1e-5,
    "ElasticImpactSlipToRoll: disk interpenetration detected (gap < -1e-5 m)");
  assert(N_A > 0.0 and N_B > 0.0,
    "ElasticImpactSlipToRoll: normal contact load lost");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.005, Tolerance = 1e-08),
    Documentation(info = "<html>
<p>Single isolated separating line-of-centers collision between two planar disks on a
rough horizontal floor followed by independent slip-to-roll transitions (JEE archetype
M07). Intentionally scoped to one separating impact (<code>0 &lt; e &lt;= 1</code>,
<code>impactCount &lt;= 1</code>); zero-restitution sustained contact and secondary
recontact/Zeno collisions are persistently refused rather than silently penetrating.</p>
<p>By default, solid disk A approaches in pure rolling (<code>vA0 = 3.0 m/s</code>,
<code>omegaA0 = -vA0/R</code>) and hits stationary identical disk B elastically
(<code>e = 1.0</code>) at <code>t = 0.40 s</code>. Across the frictionless impact,
translational velocities swap (<code>vA+ = 0</code>, <code>vB+ = vA0</code>) while spins
are preserved. Floor friction then drives disk A forward and slows/spins up disk B until
both enter pure rolling at the exact same post-impact duration
<code>dt_roll = (k/(1+k)) * vA0 / (mu*g)</code> with final rolling speeds
<code>vA_inf = (k/(1+k))*vA0</code> and <code>vB_inf = (1/(1+k))*vA0</code>. If a disk
emerges from the impact directly at zero slip, its rolling timestamp is recorded at
<code>t_impact</code>.</p>
<p>Uses native MSL <code>Mass</code>, <code>Inertia</code>, and
<code>IdealGearR2T(ratio = +1/R, useSupportT = true)</code> with an explicit 3-mode
unforced floor-friction state (valid for unforced independently rolling disks where pure
rolling requires <code>f = 0</code>) because MSL <code>PartialFriction</code> remains
stuck when <code>reinit()</code> instantaneously jumps relative velocity out of
<code>Stuck</code> mode. Animated via <code>BoxView</code> and <code>DiskView</code>.</p>
</html>"));
end ElasticImpactSlipToRoll;
