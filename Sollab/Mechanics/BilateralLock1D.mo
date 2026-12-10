within Sollab.Mechanics;
model BilateralLock1D
  "Acceleration-level bilateral capture, hold, and release law for a 1-D translational flange"
  import SI = Modelica.Units.SI;

  parameter SI.Time tau = 1e-5
    "Nominal constant-acceleration arrest pulse duration (> 0; verify O(tau) convergence via tau/10)";
  parameter SI.AngularFrequency w0 = 100.0
    "Baumgarte positional drift stabilization frequency in Hold mode (> 0)";
  parameter Boolean lockStart = false
    "= true: start in Hold mode (requires consistent zero initial relative velocity)"
    annotation(Evaluate = true);
  parameter Boolean useEngage = not lockStart
    "= true: expose external boolean engage input"
    annotation(Evaluate = true);
  parameter Boolean useRelease = false
    "= true: expose external boolean release input"
    annotation(Evaluate = true);
  parameter SI.Force maxForce = 0.0
    "If > 0, release automatically in Hold mode when |F| > maxForce (excluded during Arrest pulse)";
  parameter Boolean allowRecapture = false
    "= true: allow re-engaging after release once engage clears (hysteretic re-arm)";
  parameter SI.Time rearmDelay = 0.0
    "Optional minimum dwell time after release before re-arming (>= 0, when allowRecapture = true)";
  parameter SI.Velocity vInitTol = 1e-6
    "Maximum allowed initial |v| when lockStart = true (> 0)";
  parameter SI.Velocity vExitTol = 1e-4
    "Fail-closed maximum allowed residual |v| at Arrest pulse exit before entering Hold (> 0)";
  parameter SI.Length maxArrestDisp = 0.0
    "If > 0, fail-closed bound on displacement |s_exit - s_onset| during Arrest pulse";

  Modelica.Mechanics.Translational.Interfaces.Flange_a flange
    "1-D translational flange (connect to Prismatic.flange_a, PlanarRope.slackPort, PointLinePort.normal, etc.)";
  Modelica.Blocks.Interfaces.BooleanInput engage if useEngage
    "Engagement request (rising/active when Free and re-armed)";
  Modelica.Blocks.Interfaces.BooleanInput release if useRelease
    "Release request (acts only in Hold mode; takes priority over engage)";

  SI.Position s = flange.s "Flange position";
  SI.Velocity v = der(s) "Flange velocity";
  SI.Acceleration a = der(v) "Flange acceleration";
  SI.Force F = -flange.f "Signed bilateral reaction force exerted by lock on connected port";
  SI.Energy work(start = 0.0, fixed = true)
    "Mechanical work done by lock on port (negative = plastic dissipation)";
  SI.Momentum impulse(start = 0.0, fixed = true)
    "Cumulative signed reaction impulse integral(F dt)";

  // State machine: 0 = Free, 1 = Hold (bilateral), 2 = Arrest pulse
  discrete Integer mode(start = if lockStart then 1 else 0, fixed = true)
    "0 = Free, 1 = Hold, 2 = Arrest";
  discrete SI.Time tCapture(start = if lockStart then 0.0 else -1.0, fixed = true)
    "Timestamp of most recent arrest onset";
  discrete SI.Time tPulseEnd(start = -1.0, fixed = true)
    "Scheduled arrest pulse completion timestamp";
  discrete SI.Time tRelease(start = -1.0, fixed = true)
    "Timestamp of most recent release";
  discrete SI.Acceleration aImp(start = 0.0, fixed = true)
    "Constant arrest acceleration sampled once at onset (-v(t0)/tau)";
  discrete SI.Position sOnset(start = 0.0, fixed = not lockStart)
    "Position recorded at arrest onset (intended capture pose)";
  discrete SI.Position sRef(start = 0.0, fixed = not lockStart)
    "Reference position latched at Hold entry";
  discrete SI.Length onsetOffset(start = 0.0, fixed = true)
    "Signed displacement s_exit - s_onset accumulated during most recent arrest pulse";
  discrete SI.Velocity exitVelError(start = 0.0, fixed = true)
    "Residual |v| measured at Arrest pulse exit before Baumgarte Hold";
  discrete Integer nLocks(start = if lockStart then 1 else 0, fixed = true)
    "Count of completed Hold entries";
  discrete Integer nReleases(start = 0, fixed = true)
    "Count of releases";
  discrete Integer releaseReason(start = 0, fixed = true)
    "0 = none, 1 = external release trigger, 2 = maxForce exceeded";
  discrete Boolean rearmReady(start = not lockStart, fixed = true)
    "True when Free and eligible to engage";
  discrete Boolean exitUnresolved(start = false, fixed = true)
    "Latched fail-closed flag if |v(t0+tau)| > vExitTol at Arrest exit";
  discrete Boolean sweepExceeded(start = false, fixed = true)
    "Latched fail-closed flag if |s_exit - s_onset| > maxArrestDisp at Arrest exit";
  discrete Boolean pulseUnrepresentable(start = false, fixed = true)
    "Latched fail-closed flag if time + tau is not strictly representable above time";

  Boolean locked = pre(mode) == 1 "True while enforcing bilateral Hold constraint";
  Boolean capturing = pre(mode) == 2 "True during Arrest pulse (for assembly-level overlap monitoring)";
  SI.Length trackError = if pre(mode) == 1 then abs(s - pre(sRef)) else 0.0
    "Positional tracking error around latched Hold reference";

protected
  Boolean engSig;
  Boolean relSig;
  Boolean loadBreak = maxForce > 0.0 and pre(mode) == 1 and abs(F) > maxForce;
  Boolean doRelease = pre(mode) == 1 and (relSig or loadBreak);
  Boolean pulseDone = pre(mode) == 2 and time >= pre(tPulseEnd);
  Boolean doRearm = allowRecapture and pre(mode) == 0 and not pre(rearmReady)
    and not engSig and (rearmDelay <= 0.0 or time >= pre(tRelease) + rearmDelay);
  Boolean dispExcursion = pre(mode) == 2 and maxArrestDisp > 0.0 and abs(s - pre(sOnset)) > maxArrestDisp;
  Boolean doEngage = pre(mode) == 0 and pre(rearmReady) and engSig and not relSig;

initial equation
  assert(tau > 0.0 and w0 > 0.0, "BilateralLock1D: tau and w0 must be positive");
  assert(vInitTol > 0.0 and vExitTol > 0.0, "BilateralLock1D: vInitTol and vExitTol must be positive");
  assert(maxForce >= 0.0 and rearmDelay >= 0.0 and maxArrestDisp >= 0.0,
    "BilateralLock1D: maxForce, rearmDelay, and maxArrestDisp must be nonnegative");
  if lockStart then
    sOnset = s;
    sRef = s;
    assert(abs(v) <= vInitTol,
      "BilateralLock1D: lockStart = true requires consistent zero initial relative velocity (|v| <= vInitTol)");
    assert(not relSig,
      "BilateralLock1D: lockStart = true is inconsistent with release = true at t = 0 (start free with lockStart = false)");
    assert(maxForce <= 0.0 or abs(F) <= maxForce,
      "BilateralLock1D: lockStart = true violates initial load limit (|F(0)| > maxForce; start free or increase maxForce)");
  else
    assert(not (engSig and not relSig),
      "BilateralLock1D: engage = true at t = 0 with lockStart = false is refused (start with lockStart = true or outside capture boundary)");
  end if;

equation
  if useEngage then
    engSig = engage;
  else
    engSig = false;
  end if;
  if useRelease then
    relSig = release;
  else
    relSig = false;
  end if;

  // Fixed-equation-count acceleration-level switching (zero DAE index change)
  0 = if pre(mode) == 1 then a + 2*w0*v + w0^2*(s - pre(sRef))
      elseif pre(mode) == 2 then a - pre(aImp)
      else F;

  der(work) = F*v;
  der(impulse) = F;

  assert(not pulseUnrepresentable,
    "BilateralLock1D: arrest pulse interval (time + tau > time) is not representable in floating-point precision - increase tau");
  assert(not exitUnresolved,
    "BilateralLock1D: Arrest pulse exited with unresolved residual velocity (|v| > vExitTol) - coincident external impulse or singular mobility");
  assert(pre(mode) <> 1 or abs(v) <= vExitTol,
    "BilateralLock1D: Hold mode violated residual velocity bound (|v| > vExitTol) - external velocity jump at or after pulse exit");
  assert(not sweepExceeded and (pre(mode) <> 2 or maxArrestDisp <= 0.0 or abs(s - pre(sOnset)) <= maxArrestDisp),
    "BilateralLock1D: Arrest displacement exceeded maxArrestDisp - reduce tau or inspect mechanism speed");

  when {doRelease, pulseDone, doEngage, doRearm, dispExcursion} then
    if doRelease then
      mode = 0;
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = time;
      aImp = 0.0;
      sOnset = pre(sOnset);
      sRef = pre(sRef);
      onsetOffset = pre(onsetOffset);
      exitVelError = pre(exitVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases) + 1;
      releaseReason = if relSig then 1 else 2;
      rearmReady = false;
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = pre(sweepExceeded);
      pulseUnrepresentable = pre(pulseUnrepresentable);
    elseif pulseDone then
      mode = 1;
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = pre(tRelease);
      aImp = 0.0;
      sOnset = pre(sOnset);
      sRef = s;
      onsetOffset = s - pre(sOnset);
      exitVelError = abs(v);
      nLocks = pre(nLocks) + 1;
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = pre(rearmReady);
      exitUnresolved = pre(exitUnresolved) or (abs(v) > vExitTol);
      sweepExceeded = pre(sweepExceeded) or (maxArrestDisp > 0.0 and abs(s - pre(sOnset)) > maxArrestDisp);
      pulseUnrepresentable = pre(pulseUnrepresentable);
    elseif doEngage then
      mode = 2;
      tCapture = time;
      tPulseEnd = time + tau;
      tRelease = pre(tRelease);
      aImp = -v / tau;
      sOnset = s;
      sRef = pre(sRef);
      onsetOffset = pre(onsetOffset);
      exitVelError = pre(exitVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = false;
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = pre(sweepExceeded);
      pulseUnrepresentable = pre(pulseUnrepresentable) or not (time + tau > time);
    elseif doRearm then
      mode = pre(mode);
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = pre(tRelease);
      aImp = pre(aImp);
      sOnset = pre(sOnset);
      sRef = pre(sRef);
      onsetOffset = pre(onsetOffset);
      exitVelError = pre(exitVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = true;
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = pre(sweepExceeded);
      pulseUnrepresentable = pre(pulseUnrepresentable);
    else
      // dispExcursion during Arrest
      mode = pre(mode);
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = pre(tRelease);
      aImp = pre(aImp);
      sOnset = pre(sOnset);
      sRef = pre(sRef);
      onsetOffset = pre(onsetOffset);
      exitVelError = pre(exitVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = pre(rearmReady);
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = true;
      pulseUnrepresentable = pre(pulseUnrepresentable);
    end if;
  end when;

  annotation(
    Icon(graphics = {
      Rectangle(extent = {{-35, 35}, {35, -35}}, lineColor = {40, 80, 140}, fillColor = {225, 238, 252}, fillPattern = FillPattern.Solid),
      Line(points = {{-90, 0}, {-35, 0}}, color = {0, 127, 0}, thickness = 0.5),
      Text(extent = {{-30, 18}, {30, -18}}, textString = "LOCK", textColor = {25, 60, 120}),
      Text(extent = {{-140, 85}, {140, 48}}, textString = "%name", textColor = {0, 0, 255})}),
    Documentation(info = "<html>
<p>Reusable acceleration-level bilateral capture, hold, and release law on a 1-D translational flange
(<code>Prismatic(useFlange = true)</code>, <code>PlanarRope(useLengthPort = true)</code>,
<code>PointLinePort.normal</code> for sliding capture on a line, or any 1-D translational axis).</p>
<ul>
<li><b>Free (<code>mode = 0</code>):</b> zero force (<code>F = 0</code>).</li>
<li><b>Arrest (<code>mode = 2</code>):</b> samples incoming velocity <code>v(t0)</code> once at onset and imposes
constant deceleration <code>a = -v(t0)/tau</code> for <code>tau</code> seconds. Because the arrest law is kinematic
(not force-prescribed), OpenModelica's DAE solver automatically resolves coupled constrained mobility across connected
mechanisms without manual effective-mass derivations.</li>
<li><b>Hold (<code>mode = 1</code>):</b> enforces bilateral Baumgarte stabilization
<code>a + 2*w0*v + w0^2*(s - sRef) = 0</code> carrying both compression and tension.</li>
<li><b>Fail-closed exit check:</b> before entering Hold, residual speed <code>|v(t0 + tau)|</code> is checked against
<code>vExitTol</code> to catch coincident external impulses or singular mobility before Baumgarte hold can mask them.</li>
<li><b>Release:</b> takes priority at events, is irreversible within one event instant, and requires a cleared
<code>engage</code> signal (plus optional <code>rearmDelay</code>) before recapture when <code>allowRecapture = true</code>.
Load breakaway (<code>maxForce &gt; 0</code>) applies strictly in Hold mode (not during the <code>1/tau</code> arrest pulse).</li>
</ul>
<p><b>Scope &amp; limits:</b> qualified for isolated or explicitly coordinated full-rank perfectly plastic captures
(verify convergence via <code>tau/10</code>). Statically indeterminate/redundant active sets can split reactions
arbitrarily; verify rank offline with <code>tools/unilateral_impact.py</code> and <code>mech_sb</code> before relying
on individual reaction forces or load-triggered breakaway.</p>
</html>"));
end BilateralLock1D;
