within Sollab.Mechanics;
model RotationalLock1D
  "Acceleration-level bilateral capture, hold, and release law for a 1-D rotational flange"
  import SI = Modelica.Units.SI;

  parameter SI.Time tau = 1e-5
    "Nominal constant-angular-acceleration arrest pulse duration (> 0; verify O(tau) convergence via tau/10)";
  parameter SI.AngularFrequency w0 = 100.0
    "Baumgarte angular drift stabilization frequency in Hold mode (> 0)";
  parameter Boolean lockStart = false
    "= true: start in Hold mode (requires consistent zero initial relative angular velocity)"
    annotation(Evaluate = true);
  parameter Boolean useEngage = not lockStart
    "= true: expose external boolean engage input"
    annotation(Evaluate = true);
  parameter Boolean useRelease = false
    "= true: expose external boolean release input"
    annotation(Evaluate = true);
  parameter SI.Torque maxTorque = 0.0
    "If > 0, release automatically in Hold mode when |T| > maxTorque (excluded during Arrest pulse)";
  parameter Boolean allowRecapture = false
    "= true: allow re-engaging after release once engage clears (hysteretic re-arm)";
  parameter SI.Time rearmDelay = 0.0
    "Optional minimum dwell time after release before re-arming (>= 0, when allowRecapture = true)";
  parameter SI.AngularVelocity wInitTol = 1e-6
    "Maximum allowed initial |w| when lockStart = true (> 0)";
  parameter SI.AngularVelocity wExitTol = 1e-4
    "Fail-closed maximum allowed residual |w| at Arrest pulse exit before entering Hold (> 0)";
  parameter SI.Angle maxArrestAngle = 0.0
    "If > 0, fail-closed bound on angular sweep |phi_exit - phi_onset| during Arrest pulse";

  Modelica.Mechanics.Rotational.Interfaces.Flange_a flange
    "1-D rotational flange (connect to PlanarMechanics.Joints.Revolute.flange_a with useFlange = true, shafts, pulleys)";
  Modelica.Blocks.Interfaces.BooleanInput engage if useEngage
    "Engagement request (rising/active when Free and re-armed)";
  Modelica.Blocks.Interfaces.BooleanInput release if useRelease
    "Release request (acts only in Hold mode; takes priority over engage)";

  SI.Angle phi = flange.phi "Flange angle";
  SI.AngularVelocity w = der(phi) "Flange angular velocity";
  SI.AngularAcceleration alpha = der(w) "Flange angular acceleration";
  SI.Torque T = -flange.tau "Signed bilateral reaction torque exerted by lock on connected port";
  SI.Energy work(start = 0.0, fixed = true)
    "Mechanical work done by lock on port (negative = plastic dissipation)";
  SI.AngularMomentum angularImpulse(start = 0.0, fixed = true)
    "Cumulative signed reaction angular impulse integral(T dt)";

  // State machine: 0 = Free, 1 = Hold (bilateral), 2 = Arrest pulse
  discrete Integer mode(start = if lockStart then 1 else 0, fixed = true)
    "0 = Free, 1 = Hold, 2 = Arrest";
  discrete SI.Time tCapture(start = if lockStart then 0.0 else -1.0, fixed = true)
    "Timestamp of most recent arrest onset";
  discrete SI.Time tPulseEnd(start = -1.0, fixed = true)
    "Scheduled arrest pulse completion timestamp";
  discrete SI.Time tRelease(start = -1.0, fixed = true)
    "Timestamp of most recent release";
  discrete SI.AngularAcceleration alphaImp(start = 0.0, fixed = true)
    "Constant arrest angular acceleration sampled once at onset (-w(t0)/tau)";
  discrete SI.Angle phiOnset(start = 0.0, fixed = not lockStart)
    "Angle recorded at arrest onset (intended lock angle)";
  discrete SI.Angle phiRef(start = 0.0, fixed = not lockStart)
    "Reference angle latched at Hold entry";
  discrete SI.Angle onsetAngleOffset(start = 0.0, fixed = true)
    "Signed angle phi_exit - phi_onset swept during most recent arrest pulse";
  discrete SI.AngularVelocity exitAngVelError(start = 0.0, fixed = true)
    "Residual |w| measured at Arrest pulse exit before Baumgarte Hold";
  discrete Integer nLocks(start = if lockStart then 1 else 0, fixed = true)
    "Count of completed Hold entries";
  discrete Integer nReleases(start = 0, fixed = true)
    "Count of releases";
  discrete Integer releaseReason(start = 0, fixed = true)
    "0 = none, 1 = external release trigger, 3 = maxTorque exceeded";
  discrete Boolean rearmReady(start = not lockStart, fixed = true)
    "True when Free and eligible to engage";
  discrete Boolean exitUnresolved(start = false, fixed = true)
    "Latched fail-closed flag if |w(t0+tau)| > wExitTol at Arrest exit";
  discrete Boolean sweepExceeded(start = false, fixed = true)
    "Latched fail-closed flag if |phi_exit - phi_onset| > maxArrestAngle at Arrest exit";
  discrete Boolean pulseUnrepresentable(start = false, fixed = true)
    "Latched fail-closed flag if time + tau is not strictly representable above time";

  Boolean locked = pre(mode) == 1 "True while enforcing bilateral Hold constraint";
  Boolean capturing = pre(mode) == 2 "True during Arrest pulse (for assembly-level overlap monitoring)";
  SI.Angle trackError = if pre(mode) == 1 then abs(phi - pre(phiRef)) else 0.0
    "Angular tracking error around latched Hold reference";

protected
  Boolean engSig;
  Boolean relSig;
  Boolean loadBreak = maxTorque > 0.0 and pre(mode) == 1 and abs(T) > maxTorque;
  Boolean doRelease = pre(mode) == 1 and (relSig or loadBreak);
  Boolean pulseDone = pre(mode) == 2 and time >= pre(tPulseEnd);
  Boolean doRearm = allowRecapture and pre(mode) == 0 and not pre(rearmReady)
    and not engSig and (rearmDelay <= 0.0 or time >= pre(tRelease) + rearmDelay);
  Boolean angExcursion = pre(mode) == 2 and maxArrestAngle > 0.0 and abs(phi - pre(phiOnset)) > maxArrestAngle;
  Boolean doEngage = pre(mode) == 0 and pre(rearmReady) and engSig and not relSig;

initial equation
  assert(tau > 0.0 and w0 > 0.0, "RotationalLock1D: tau and w0 must be positive");
  assert(wInitTol > 0.0 and wExitTol > 0.0, "RotationalLock1D: wInitTol and wExitTol must be positive");
  assert(maxTorque >= 0.0 and rearmDelay >= 0.0 and maxArrestAngle >= 0.0,
    "RotationalLock1D: maxTorque, rearmDelay, and maxArrestAngle must be nonnegative");
  if lockStart then
    phiOnset = phi;
    phiRef = phi;
    assert(abs(w) <= wInitTol,
      "RotationalLock1D: lockStart = true requires consistent zero initial relative angular velocity (|w| <= wInitTol)");
    assert(not relSig,
      "RotationalLock1D: lockStart = true is inconsistent with release = true at t = 0 (start free with lockStart = false)");
    assert(maxTorque <= 0.0 or abs(T) <= maxTorque,
      "RotationalLock1D: lockStart = true violates initial torque limit (|T(0)| > maxTorque; start free or increase maxTorque)");
  else
    assert(not (engSig and not relSig),
      "RotationalLock1D: engage = true at t = 0 with lockStart = false is refused (start with lockStart = true or outside capture boundary)");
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
  0 = if pre(mode) == 1 then alpha + 2*w0*w + w0^2*(phi - pre(phiRef))
      elseif pre(mode) == 2 then alpha - pre(alphaImp)
      else T;

  der(work) = T*w;
  der(angularImpulse) = T;

  assert(not pulseUnrepresentable,
    "RotationalLock1D: arrest pulse interval (time + tau > time) is not representable in floating-point precision - increase tau");
  assert(not exitUnresolved,
    "RotationalLock1D: Arrest pulse exited with unresolved residual angular velocity (|w| > wExitTol) - coincident external impulse or singular mobility");
  assert(pre(mode) <> 1 or abs(w) <= wExitTol,
    "RotationalLock1D: Hold mode violated residual angular velocity bound (|w| > wExitTol) - external angular velocity jump at or after pulse exit");
  assert(not sweepExceeded and (pre(mode) <> 2 or maxArrestAngle <= 0.0 or abs(phi - pre(phiOnset)) <= maxArrestAngle),
    "RotationalLock1D: Arrest angular sweep exceeded maxArrestAngle - reduce tau or inspect joint angular speed");

  when {doRelease, pulseDone, doEngage, doRearm, angExcursion} then
    if doRelease then
      mode = 0;
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = time;
      alphaImp = 0.0;
      phiOnset = pre(phiOnset);
      phiRef = pre(phiRef);
      onsetAngleOffset = pre(onsetAngleOffset);
      exitAngVelError = pre(exitAngVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases) + 1;
      releaseReason = if relSig then 1 else 3;
      rearmReady = false;
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = pre(sweepExceeded);
      pulseUnrepresentable = pre(pulseUnrepresentable);
    elseif pulseDone then
      mode = 1;
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = pre(tRelease);
      alphaImp = 0.0;
      phiOnset = pre(phiOnset);
      phiRef = phi;
      onsetAngleOffset = phi - pre(phiOnset);
      exitAngVelError = abs(w);
      nLocks = pre(nLocks) + 1;
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = pre(rearmReady);
      exitUnresolved = pre(exitUnresolved) or (abs(w) > wExitTol);
      sweepExceeded = pre(sweepExceeded) or (maxArrestAngle > 0.0 and abs(phi - pre(phiOnset)) > maxArrestAngle);
      pulseUnrepresentable = pre(pulseUnrepresentable);
    elseif doEngage then
      mode = 2;
      tCapture = time;
      tPulseEnd = time + tau;
      tRelease = pre(tRelease);
      alphaImp = -w / tau;
      phiOnset = phi;
      phiRef = pre(phiRef);
      onsetAngleOffset = pre(onsetAngleOffset);
      exitAngVelError = pre(exitAngVelError);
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
      alphaImp = pre(alphaImp);
      phiOnset = pre(phiOnset);
      phiRef = pre(phiRef);
      onsetAngleOffset = pre(onsetAngleOffset);
      exitAngVelError = pre(exitAngVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = true;
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = pre(sweepExceeded);
      pulseUnrepresentable = pre(pulseUnrepresentable);
    else
      // angExcursion during Arrest
      mode = pre(mode);
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = pre(tRelease);
      alphaImp = pre(alphaImp);
      phiOnset = pre(phiOnset);
      phiRef = pre(phiRef);
      onsetAngleOffset = pre(onsetAngleOffset);
      exitAngVelError = pre(exitAngVelError);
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
      Ellipse(extent = {{-38, 38}, {38, -38}}, lineColor = {40, 80, 140}, fillColor = {225, 238, 252}, fillPattern = FillPattern.Solid),
      Line(points = {{-90, 0}, {-38, 0}}, color = {0, 0, 0}, thickness = 0.5),
      Text(extent = {{-32, 16}, {32, -16}}, textString = "RLK", textColor = {25, 60, 120}),
      Text(extent = {{-140, 85}, {140, 48}}, textString = "%name", textColor = {0, 0, 255})}),
    Documentation(info = "<html>
<p>Reusable acceleration-level bilateral capture, hold, and release law on a 1-D rotational flange
(e.g., <code>PlanarMechanics.Joints.Revolute(useFlange = true)</code>, <code>Modelica.Mechanics.MultiBody.Joints.Revolute(useAxisFlange = true)</code>,
or 1-D rotational shafts/pulleys).</p>
<p>Shares the exact same <code>Free / Arrest / Hold</code> mathematical contract, fail-closed exit-velocity guard
(<code>wExitTol</code>), hysteretic recapture policy, and Hold-only load breakaway (<code>maxTorque</code>) as
<code>BilateralLock1D</code> and <code>FrameLock2D</code>.</p>
</html>"));
end RotationalLock1D;
