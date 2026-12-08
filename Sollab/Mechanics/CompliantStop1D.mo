within Sollab.Mechanics;
model CompliantStop1D
  "Passive non-adhesive 1-D Kelvin-Voigt unilateral contact law with zero-energy ordinary acquisition, explicit negative-entry policy, and exact energy/heat bookkeeping"
  import SI = Modelica.Units.SI;

  Modelica.Mechanics.Translational.Interfaces.Flange_a flange "Connect to any Sollab contact port's normal flange (s = gap)";
  parameter Real c(unit = "N/m", min = 0) = 1e5 "Normal contact stiffness";
  parameter Real d(unit = "N.s/m", min = 0) = 50.0 "Normal contact damping";
  parameter Boolean useAvailable = false "= true: enable the available input (e.g. from a finite surface port)" annotation(Evaluate = true);
  parameter Boolean blockNegativeEntry = false "= false (default): refuse negative acquisition (gap + gEntry < 0) except declared initial preload; = true (requires useAvailable = true): explicit one-sided-sheet policy (block until gap + gEntry >= 0 while available)";
  parameter Boolean contactStart = false "= true: admit a declared initial preload (gap(0) + gEntry < 0 while available) with initial elastic energy U0 = 0.5*c*(gap(0) + gEntry)^2; not a runtime entry exception";
  parameter SI.Length gEntry(min = 0) = 0.0 "Fixed clearance deadband epsilon (>= 0): contact onset shifted uniformly to h = gap + gEntry < 0 so every ordinary acquisition at h >= 0 creates zero elastic energy (U_before = U_after = 0)";
  parameter SI.Length maxPenetration(min = 0) = 0.0 "Optional immutable penetration budget (> 0 asserts -h <= maxPenetration while active)";
  Modelica.Blocks.Interfaces.BooleanInput available if useAvailable "false: beyond a physical opening; releases load and books any pre-exit stored energy into nonnegative exitEnergyLost";

  SI.Position gap = flange.s;
  SI.Position h = gap + gEntry "Shifted clearance used consistently for acquisition, preload, force, storage, and open-lip exit (equals gap when gEntry = 0)";
  SI.Velocity gapRate = der(gap);
  SI.Force N "Compressive normal force on the body (>= 0)";
  Modelica.Blocks.Interfaces.RealOutput fn(unit = "N") = N "Compressive normal load for a friction element (e.g. MSL Brake or SphereSurfacePort.fn)";
  SI.Energy storedEnergy "Instantaneous elastic compression energy U = 0.5*c*delta^2 (>= 0)";
  SI.Power lossPower "Instantaneous normal damper dissipation rate (c*delta - N)*gapRate (>= 0, including clipped unloading)";
  SI.Energy heat(start = 0, fixed = true) "Accumulated normal damper heat dissipation (>= 0)";
  SI.Energy work(start = 0, fixed = true) "Work done by the normal contact force on the bodies (work + (storedEnergy - U0) + heat + exitEnergyLost == 0)";
  discrete SI.Energy exitEnergyLost(start = 0, fixed = false) "Nonnegative elastic energy discarded on compressed open-lip exits (+0.5*c*h^2 booked once per exit; never compensates entries)";
  Integer blockedEntries(start = 0) "Times negative acquisition (h < 0) was blocked under explicit blockNegativeEntry = true";
  Boolean active "True when the surface is available and armed";
protected
  Modelica.Blocks.Interfaces.BooleanInput avail "available, or true when unused";
  discrete Boolean armed(fixed = false) "Finite-surface arming state (preserved continuously across smooth periodic seams)";
  discrete Boolean refusedNegativeEntry(fixed = false) "Latched refusal flag when h < 0 occurs on acquisition under default blockNegativeEntry = false";
  SI.Length delta "Nonnegative elastic compression max(0, -h) when active";
initial equation
  if useAvailable then
    armed = avail and (contactStart or h >= 0.0);
    blockedEntries = 0;
    refusedNegativeEntry = avail and not contactStart and h < 0.0 and not blockNegativeEntry;
  end if;
  exitEnergyLost = 0.0;
  assert(useAvailable or not blockNegativeEntry,
    "CompliantStop1D: blockNegativeEntry = true requires useAvailable = true (one-sided-sheet policy applies only to finite surfaces)");
  assert(not contactStart or avail,
    "CompliantStop1D: contactStart = true, but the surface is not available at the start pose");
  assert(contactStart or not avail or h >= 0.0 or (useAvailable and blockNegativeEntry),
    "CompliantStop1D: negative acquisition (gap + gEntry < 0) at initialization refused by default policy (set contactStart = true for a declared preload, adjust pose/gEntry, or use useAvailable = true with blockNegativeEntry = true for a one-sided sheet)");
equation
  connect(available, avail);
  if not useAvailable then
    avail = true;
  end if;

  // Admission & open-lip exit state machine:
  // - Ordinary inactive-to-active acquisition requires h = gap + gEntry >= 0, so U_before = U_after = 0 identically.
  // - Negative acquisition (h < 0) fails closed by default (blockNegativeEntry = false), or blocks until h >= 0 when
  //   the author explicitly selects the one-sided-sheet policy (blockNegativeEntry = true).
  // - Compressed open-lip exit books pre-exit elastic energy +0.5*c*h^2 (>= 0) once into exitEnergyLost.
  // - Smooth periodic seams keep avail == true continuously so armed and storedEnergy are never disrupted.
  if useAvailable then
    when {avail, not avail, avail and not pre(armed) and not (h < 0.0)} then
      armed = avail and h >= 0.0;
      blockedEntries = if avail and not pre(avail) and h < 0.0 and blockNegativeEntry then
        pre(blockedEntries) + 1 else pre(blockedEntries);
      refusedNegativeEntry = pre(refusedNegativeEntry)
        or (avail and not pre(avail) and h < 0.0 and not blockNegativeEntry);
      exitEnergyLost = if not avail and pre(avail) and pre(armed) and h < 0.0 then
        pre(exitEnergyLost) + 0.5*c*h*h else pre(exitEnergyLost);
    end when;
  else
    armed = true;
    blockedEntries = 0;
    refusedNegativeEntry = false;
    when false then
      exitEnergyLost = 0.0;
    end when;
  end if;

  assert(not refusedNegativeEntry,
    "CompliantStop1D: negative acquisition (gap + gEntry < 0) refused by default policy (do not mask unmatched overlap or drift; refine pose/tolerances, use one continuous feature, or explicitly select blockNegativeEntry = true for a one-sided sheet)");

  active = avail and armed;
  delta = if active and h < 0.0 then -h else 0.0;
  N = if active and h < 0.0 then max(0.0, c*delta - d*gapRate) else 0.0;
  flange.f = -N;
  storedEnergy = 0.5*c*delta*delta;
  // Exact clipped-damper heat rate: equals d*gapRate^2 while N > 0 and c*delta*gapRate > 0 during clipped unloading (N == 0, gapRate > 0)
  lossPower = if active and h < 0.0 then (c*delta - N)*gapRate else 0.0;
  der(heat) = lossPower;
  der(work) = N*gapRate;

  assert(maxPenetration <= 0.0 or not active or delta <= maxPenetration,
    "CompliantStop1D: active penetration exceeded immutable maxPenetration budget");

  annotation(
    Documentation(info = "<html>
<p>Passive non-adhesive 1-D Kelvin-Voigt compliant unilateral contact law on any Sollab contact port's
<code>normal</code> flange. Uses a single fixed clearance deadband <code>gEntry &gt;= 0</code>
(<code>h = gap + gEntry</code>; strict <code>gEntry = 0</code> by default) consistently across
acquisition, initial preload, compression, force, elastic storage, and open-lip exit so every ordinary
inactive-to-active acquisition satisfies <code>U_before = U_after = 0</code> identically.</p>
<p>Negative acquisitions (<code>h &lt; 0</code>) are <b>refused fail-closed by default</b>
(<code>blockNegativeEntry = false</code>, including at initialization unless <code>contactStart = true</code>
declares an explicit initial preload <code>U0 = 0.5*c*h(0)^2</code>). Setting
<code>blockNegativeEntry = true</code> selects an explicit one-sided-sheet policy that blocks contact
until <code>h &gt;= 0</code> while available and counts <code>blockedEntries</code>; it is an
author-selected modeling policy, not an automatic topological proof of backside motion.</p>
<p>Exact continuous-phase and open-lip energy ledger:
<code>work + (storedEnergy - U0) + heat + exitEnergyLost == 0</code>, with
<code>exitEnergyLost &gt;= 0</code> recording only discarded pre-exit elastic energy on compressed
open-lip exits (an explicit instantaneous dissipation approximation, never compensating entries).</p>
</html>"));
end CompliantStop1D;
