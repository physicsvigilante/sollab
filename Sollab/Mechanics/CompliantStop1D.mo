within Sollab.Mechanics;
model CompliantStop1D
  "Non-adhesive 1-D compliant unilateral contact law with finite-face free-side admission and exact energy/heat bookkeeping"
  import SI = Modelica.Units.SI;

  Modelica.Mechanics.Translational.Interfaces.Flange_a flange "Connect to any Sollab contact port's normal flange (s = gap)";
  parameter Real c(unit = "N/m", min = 0) = 1e5 "Normal contact stiffness";
  parameter Real d(unit = "N.s/m", min = 0) = 50.0 "Normal contact damping";
  parameter Boolean useAvailable = false "= true: enable the available input (e.g. from a finite surface port)" annotation(Evaluate = true);
  parameter Boolean contactStart = false "= true: admit a preloaded start (gap < 0 while available) with initial elastic energy U0 = 0.5*c*gap(0)^2";
  parameter SI.Length gEntry = 1e-6 "Finite surface: coming over the span less than gEntry behind the face counts as on its free side";
  parameter SI.Length maxPenetration(min = 0) = 0.0 "Optional fail-closed penetration bound (> 0 asserts -gap <= maxPenetration while armed and compressed)";
  Modelica.Blocks.Interfaces.BooleanInput available if useAvailable "false: beyond a physical opening; releases load and books any pre-exit stored energy into exitEnergyLost";

  SI.Position gap = flange.s;
  SI.Velocity gapRate = der(gap);
  SI.Force N "Compressive normal force on the body (>= 0)";
  Modelica.Blocks.Interfaces.RealOutput fn(unit = "N") = N "Compressive normal load for a friction element (e.g. MSL Brake with fn_max = 1)";
  SI.Energy storedEnergy "Instantaneous elastic compression energy U = 0.5*c*delta^2 (>= 0)";
  SI.Power lossPower "Instantaneous normal damper dissipation rate (c*delta - N)*gapRate (>= 0, including clipped unloading)";
  SI.Energy heat(start = 0, fixed = true) "Accumulated normal damper heat dissipation (>= 0)";
  SI.Energy work(start = 0, fixed = true) "Work done by the normal contact force on the bodies (work + (storedEnergy - U0) + heat + exitEnergyLost == 0)";
  discrete SI.Energy exitEnergyLost(start = 0, fixed = false) "Net elastic energy lost across availability transitions (+0.5*c*gap^2 on compressed exit, -0.5*c*gap^2 on armed compressed handoff entry)";
  Integer blockedEntries(start = 0) "Times the body entered the finite span from behind it (gap < -gEntry): no contact admitted";
  Boolean active "True when the finite surface is available and armed on its free side";
protected
  Modelica.Blocks.Interfaces.BooleanInput avail "available, or true when unused";
  discrete Boolean armed(fixed = false) "One-sided finite-surface arming state (preserved continuously across smooth periodic seams)";
  SI.Length delta "Nonnegative elastic compression when active";
initial equation
  if useAvailable then
    armed = avail and (contactStart or gap >= -gEntry);
    blockedEntries = 0;
  end if;
  exitEnergyLost = 0.0;
  assert(not contactStart or avail,
    "CompliantStop1D: contactStart = true, but the surface is not available at the start pose");
equation
  connect(available, avail);
  if not useAvailable then
    avail = true;
  end if;

  // Shared finite-face free-side admission state machine (mirrors UnilateralStop1D):
  // - Entering availability behind the surface (gap < -gEntry) does NOT arm and increments blockedEntries.
  // - Clearing to the front side (gap >= 0) while available arms the contact.
  // - Exiting availability releases load and books pre-exit elastic energy 0.5*c*gap^2 once into exitEnergyLost.
  // - Smooth periodic seams keep avail == true continuously so armed and storedEnergy are never disrupted.
  if useAvailable then
    when {avail, not avail, avail and not pre(armed) and not (gap < 0)} then
      armed = avail and gap >= -gEntry;
      blockedEntries = if avail and not pre(avail) and gap < -gEntry then pre(blockedEntries) + 1 else pre(blockedEntries);
      exitEnergyLost = if not avail and pre(avail) and pre(armed) and gap < 0 then
        pre(exitEnergyLost) + 0.5*c*gap*gap
      elseif avail and not pre(avail) and gap >= -gEntry and gap < 0 then
        pre(exitEnergyLost) - 0.5*c*gap*gap
      else pre(exitEnergyLost);
    end when;
  else
    armed = true;
    blockedEntries = 0;
    when false then
      exitEnergyLost = 0.0;
    end when;
  end if;

  active = avail and armed;
  delta = if active and gap < 0 then -gap else 0.0;
  N = if active and gap < 0 then max(0.0, c*delta - d*gapRate) else 0.0;
  flange.f = -N;
  storedEnergy = 0.5*c*delta*delta;
  // Exact clipped-damper heat rate: equals d*gapRate^2 while N > 0 and c*delta*gapRate > 0 during clipped unloading (N == 0, gapRate > 0)
  lossPower = if active and gap < 0 then (c*delta - N)*gapRate else 0.0;
  der(heat) = lossPower;
  der(work) = N*gapRate;

  assert(maxPenetration <= 0.0 or not active or delta <= maxPenetration,
    "CompliantStop1D: armed penetration exceeded maxPenetration");

  annotation(
    Documentation(info = "<html>
<p>Non-adhesive 1-D Kelvin-Voigt compliant unilateral contact law on any Sollab contact port's
<code>normal</code> flange, sharing <code>UnilateralStop1D</code>'s finite-face free-side admission
semantics (<code>useAvailable</code>, <code>available</code>, <code>contactStart</code>,
<code>blockedEntries</code>). Exact energy ledger:
<code>work + (storedEnergy - storedEnergy(0)) + heat + exitEnergyLost == 0</code>,
including clipped unloading and open-lip exits.</p>
</html>"));
end CompliantStop1D;
