within Sollab.Mechanics;
model FrameLock2D
  "Geometry-agnostic planar bilateral Pin or Rigid-Weld lock and release between any two PlanarMechanics frames"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;

  parameter Boolean weld = false
    "= false: Pin joint (locks 2 translational DOFs at frame_b origin, free relative spin); = true: Rigid Weld (locks x, y, and relative angle)"
    annotation(Evaluate = true);
  parameter Boolean lockStart = false
    "= true: start in Hold mode (for release-only / separation scenarios; requires consistent zero initial relative velocity)"
    annotation(Evaluate = true);
  parameter SI.Time tau = 1e-5
    "Nominal simultaneous constant-acceleration arrest pulse duration (> 0; verify O(tau) convergence via tau/10)";
  parameter SI.AngularFrequency w0 = 100.0
    "Baumgarte drift stabilization frequency in Hold mode (> 0)";
  parameter Boolean useEngage = not lockStart
    "= true: expose external boolean engage input (wire to PointLinePort/CircleCirclePort trigger or kinematic condition)"
    annotation(Evaluate = true);
  parameter Boolean useRelease = false
    "= true: expose external boolean release input"
    annotation(Evaluate = true);
  parameter SI.Force maxForce = 0.0
    "If > 0, release automatically in Hold mode when resultant |F| > maxForce (excluded during Arrest pulse)";
  parameter SI.Torque maxTorque = 0.0
    "If > 0 and weld = true, release automatically in Hold mode when |tauWeld| about frame_b origin > maxTorque (excluded during Arrest pulse)";
  parameter Boolean allowRecapture = false
    "= true: allow re-engaging after release once engage clears (hysteretic re-arm)";
  parameter SI.Time rearmDelay = 0.0
    "Optional minimum dwell time after release before re-arming (>= 0, when allowRecapture = true)";
  parameter SI.Velocity vInitTol = 1e-6
    "Maximum allowed initial translational relative speed when lockStart = true (> 0)";
  parameter SI.AngularVelocity wInitTol = 1e-6
    "Maximum allowed initial |wRel| when lockStart = true and weld = true (> 0)";
  parameter SI.Velocity vExitTol = 1e-4
    "Fail-closed maximum allowed translational residual speed at Arrest exit before Hold (> 0)";
  parameter SI.AngularVelocity wExitTol = 1e-4
    "Fail-closed maximum allowed |wRel| at Arrest exit before Hold when weld = true (> 0)";
  parameter SI.Length maxArrestDisp = 0.0
    "If > 0, fail-closed bound on translational offset hypot(dx, dy) swept during Arrest pulse";
  parameter SI.Angle maxArrestAngle = 0.0
    "If > 0 and weld = true, fail-closed bound on |phiRel_exit - phiRel_onset| swept during Arrest pulse";
  parameter SI.Angle maxFrameRotation = 0.05
    "Fail-closed bound on |w_frame_a| * tau rotation of frame_a basis during Arrest pulse (0 disables; > 0 recommended)";

  PM.Interfaces.Frame_a frame_a
    "Carrier / receiving body frame (reaction force transferred to frame_a with exact moment arm r_b - r_a)";
  PM.Interfaces.Frame_b frame_b
    "Attached body anchor frame (pin pivot & weld torque reference point; use FixedTranslation for eccentric rim/tip anchors)";
  Modelica.Blocks.Interfaces.BooleanInput engage if useEngage
    "Engagement trigger (determines WHEN to lock; frame_b origin determines WHERE the reaction acts)";
  Modelica.Blocks.Interfaces.BooleanInput release if useRelease
    "Release trigger (acts only in Hold mode; takes priority over engage)";

  // Local coordinates of frame_b origin in frame_a's rotating basis (inlined differences for multi-loop Pantelides hygiene)
  Real nx = -sin(frame_a.phi) "frame_a local +y unit vector x-component";
  Real ny = cos(frame_a.phi) "frame_a local +y unit vector y-component";
  SI.Position xLoc = ny*(frame_b.x - frame_a.x) - nx*(frame_b.y - frame_a.y)
    "frame_b origin x-coordinate in frame_a rotating basis";
  SI.Position yLoc = nx*(frame_b.x - frame_a.x) + ny*(frame_b.y - frame_a.y)
    "frame_b origin y-coordinate in frame_a rotating basis";
  SI.Angle phiRel = frame_b.phi - frame_a.phi
    "Unwrapped relative orientation of frame_b relative to frame_a";

  SI.Velocity vxLoc = der(xLoc) "Relative anchor velocity along frame_a local +x (includes frame transport)";
  SI.Velocity vyLoc = der(yLoc) "Relative anchor velocity along frame_a local +y (includes frame transport)";
  SI.AngularVelocity wRel = der(phiRel) "Relative angular velocity of frame_b relative to frame_a";
  SI.AngularVelocity wFrameA = der(frame_a.phi) "Angular velocity of frame_a basis";
  SI.Acceleration axLoc = der(vxLoc) "Relative anchor acceleration along frame_a local +x";
  SI.Acceleration ayLoc = der(vyLoc) "Relative anchor acceleration along frame_a local +y";
  SI.AngularAcceleration alphaRel = der(wRel) "Relative angular acceleration";

  SI.Force Fx "Reaction force on frame_b along frame_a local +x";
  SI.Force Fy "Reaction force on frame_b along frame_a local +y";
  SI.Torque tauWeld "Weld reaction torque on frame_b about frame_b origin (0 when weld = false or Free)";
  SI.Force Fmag = sqrt(Fx^2 + Fy^2) "Resultant translational attachment force magnitude";
  SI.Energy work(start = 0.0, fixed = true)
    "Mechanical work done by lock on connected bodies (negative = plastic dissipation)";
  SI.Momentum impulseX(start = 0.0, fixed = true)
    "Cumulative world-x reaction impulse exerted on frame_b";
  SI.Momentum impulseY(start = 0.0, fixed = true)
    "Cumulative world-y reaction impulse exerted on frame_b";
  SI.AngularMomentum angularImpulse(start = 0.0, fixed = true)
    "Cumulative weld reaction angular impulse about frame_b origin";

  // State machine: 0 = Free, 1 = Hold, 2 = Arrest pulse
  discrete Integer mode(start = if lockStart then 1 else 0, fixed = true)
    "0 = Free, 1 = Hold, 2 = Arrest";
  discrete SI.Time tCapture(start = if lockStart then 0.0 else -1.0, fixed = true)
    "Timestamp of most recent arrest onset";
  discrete SI.Time tPulseEnd(start = -1.0, fixed = true)
    "Scheduled arrest pulse completion timestamp";
  discrete SI.Time tRelease(start = -1.0, fixed = true)
    "Timestamp of most recent release";
  discrete SI.Acceleration aImpX(start = 0.0, fixed = true)
    "Constant xLoc arrest acceleration sampled once at onset (-vxLoc(t0)/tau)";
  discrete SI.Acceleration aImpY(start = 0.0, fixed = true)
    "Constant yLoc arrest acceleration sampled once at onset (-vyLoc(t0)/tau)";
  discrete SI.AngularAcceleration alphaImp(start = 0.0, fixed = true)
    "Constant phiRel arrest angular acceleration sampled once at onset (-wRel(t0)/tau)";
  discrete SI.Position xOnset(start = 0.0, fixed = not lockStart)
    "xLoc recorded at arrest onset (intended capture pose)";
  discrete SI.Position yOnset(start = 0.0, fixed = not lockStart)
    "yLoc recorded at arrest onset (intended capture pose)";
  discrete SI.Angle phiOnset(start = 0.0, fixed = not lockStart)
    "phiRel recorded at arrest onset";
  discrete SI.Angle phiFrameAOnset(start = 0.0, fixed = not lockStart)
    "frame_a.phi recorded at arrest onset (to measure actual basis rotation during pulse)";
  discrete SI.Angle frameRotationSweep(start = 0.0, fixed = true)
    "Actual |frame_a.phi_exit - frame_a.phi_onset| basis rotation during most recent arrest pulse";
  discrete Boolean pulseUnrepresentable(start = false, fixed = true)
    "Latched fail-closed flag if time + tau is not strictly representable above time";
  discrete SI.Position xRef(start = 0.0, fixed = not lockStart)
    "xLoc reference latched at Hold entry";
  discrete SI.Position yRef(start = 0.0, fixed = not lockStart)
    "yLoc reference latched at Hold entry";
  discrete SI.Angle phiRef(start = 0.0, fixed = not lockStart)
    "phiRel reference latched at Hold entry";
  discrete SI.Length onsetOffset(start = 0.0, fixed = true)
    "Translational offset hypot(x_exit - x_onset, y_exit - y_onset) accumulated during Arrest pulse";
  discrete SI.Angle onsetAngleOffset(start = 0.0, fixed = true)
    "Signed angular offset phi_exit - phi_onset accumulated during Arrest pulse";
  discrete SI.Velocity exitVelError(start = 0.0, fixed = true)
    "Residual translational relative speed hypot(vxLoc, vyLoc) at Arrest exit before Hold";
  discrete SI.AngularVelocity exitAngVelError(start = 0.0, fixed = true)
    "Residual |wRel| at Arrest exit before Hold (0 when weld = false)";
  discrete Integer nLocks(start = if lockStart then 1 else 0, fixed = true)
    "Count of completed Hold entries";
  discrete Integer nReleases(start = 0, fixed = true)
    "Count of releases";
  discrete Integer releaseReason(start = 0, fixed = true)
    "0 = none, 1 = external release trigger, 2 = maxForce exceeded, 3 = maxTorque exceeded";
  discrete Boolean rearmReady(start = not lockStart, fixed = true)
    "True when Free and eligible to engage";
  discrete Boolean exitUnresolved(start = false, fixed = true)
    "Latched fail-closed flag if residual exit velocity exceeds vExitTol or wExitTol";
  discrete Boolean sweepExceeded(start = false, fixed = true)
    "Latched fail-closed flag if arrest displacement, angle sweep, or frame_a rotation bound exceeded";

  Boolean locked = pre(mode) == 1 "True while enforcing bilateral Hold constraint";
  Boolean capturing = pre(mode) == 2 "True during Arrest pulse (for assembly-level overlap monitoring)";
  SI.Length trackError = if pre(mode) == 1 then sqrt((xLoc - pre(xRef))^2 + (yLoc - pre(yRef))^2) else 0.0
    "Translational tracking error around latched Hold reference";
  SI.Angle angleTrackError = if weld and pre(mode) == 1 then abs(phiRel - pre(phiRef)) else 0.0
    "Angular tracking error around latched Hold reference (0 when weld = false)";

protected
  Boolean engSig;
  Boolean relSig;
  Boolean forceBreak = maxForce > 0.0 and pre(mode) == 1 and Fmag > maxForce;
  Boolean torqueBreak = weld and maxTorque > 0.0 and pre(mode) == 1 and abs(tauWeld) > maxTorque;
  Boolean doRelease = pre(mode) == 1 and (relSig or forceBreak or torqueBreak);
  Boolean pulseDone = pre(mode) == 2 and time >= pre(tPulseEnd);
  Boolean doRearm = allowRecapture and pre(mode) == 0 and not pre(rearmReady)
    and not engSig and (rearmDelay <= 0.0 or time >= pre(tRelease) + rearmDelay);
  Boolean arrestExcursion = pre(mode) == 2 and (
    (maxArrestDisp > 0.0 and sqrt((xLoc - pre(xOnset))^2 + (yLoc - pre(yOnset))^2) > maxArrestDisp)
    or (weld and maxArrestAngle > 0.0 and abs(phiRel - pre(phiOnset)) > maxArrestAngle)
    or (maxFrameRotation > 0.0 and abs(frame_a.phi - pre(phiFrameAOnset)) > maxFrameRotation));
  Boolean doEngage = pre(mode) == 0 and pre(rearmReady) and engSig and not relSig;

initial equation
  assert(tau > 0.0 and w0 > 0.0, "FrameLock2D: tau and w0 must be positive");
  assert(vInitTol > 0.0 and wInitTol > 0.0 and vExitTol > 0.0 and wExitTol > 0.0,
    "FrameLock2D: velocity tolerances must be positive");
  assert(maxForce >= 0.0 and maxTorque >= 0.0 and rearmDelay >= 0.0
    and maxArrestDisp >= 0.0 and maxArrestAngle >= 0.0 and maxFrameRotation >= 0.0,
    "FrameLock2D: thresholds and sweep bounds must be nonnegative");
  assert(weld or maxTorque <= 0.0,
    "FrameLock2D: maxTorque > 0 requires weld = true (a Pin joint carries zero torque)");
  if lockStart then
    xOnset = xLoc;
    yOnset = yLoc;
    phiOnset = phiRel;
    phiFrameAOnset = frame_a.phi;
    xRef = xLoc;
    yRef = yLoc;
    phiRef = phiRel;
    assert(sqrt(vxLoc^2 + vyLoc^2) <= vInitTol and (not weld or abs(wRel) <= wInitTol),
      "FrameLock2D: lockStart = true requires consistent zero initial relative velocity");
    assert(not relSig,
      "FrameLock2D: lockStart = true is inconsistent with release = true at t = 0 (start free with lockStart = false)");
    assert(maxForce <= 0.0 or Fmag <= maxForce,
      "FrameLock2D: lockStart = true violates initial force limit (Fmag(0) > maxForce; start free or increase maxForce)");
    assert(not weld or maxTorque <= 0.0 or abs(tauWeld) <= maxTorque,
      "FrameLock2D: lockStart = true violates initial torque limit (|tauWeld(0)| > maxTorque; start free or increase maxTorque)");
  else
    assert(not (engSig and not relSig),
      "FrameLock2D: engage = true at t = 0 with lockStart = false is refused (start with lockStart = true or outside capture boundary)");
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

  // Equal-and-opposite work-conjugate wrenches applied at frame_b's world origin
  // (total world torque about origin is identically zero even at finite separation!)
  frame_b.fx = -Fx*ny - Fy*nx;
  frame_b.fy =  Fx*nx - Fy*ny;
  frame_b.t  = -tauWeld;
  frame_a.fx = -frame_b.fx;
  frame_a.fy = -frame_b.fy;
  frame_a.t  = (frame_b.x - frame_a.x)*frame_a.fy - (frame_b.y - frame_a.y)*frame_a.fx - frame_b.t;

  // Fixed-equation-count acceleration-level switching across all modes
  0 = if pre(mode) == 1 then axLoc + 2*w0*vxLoc + w0^2*(xLoc - pre(xRef))
      elseif pre(mode) == 2 then axLoc - pre(aImpX)
      else Fx;
  0 = if pre(mode) == 1 then ayLoc + 2*w0*vyLoc + w0^2*(yLoc - pre(yRef))
      elseif pre(mode) == 2 then ayLoc - pre(aImpY)
      else Fy;
  0 = if not weld then tauWeld
      elseif pre(mode) == 1 then alphaRel + 2*w0*wRel + w0^2*(phiRel - pre(phiRef))
      elseif pre(mode) == 2 then alphaRel - pre(alphaImp)
      else tauWeld;

  der(work) = Fx*vxLoc + Fy*vyLoc + tauWeld*wRel;
  der(impulseX) = -frame_b.fx;
  der(impulseY) = -frame_b.fy;
  der(angularImpulse) = tauWeld;

  assert(not pulseUnrepresentable,
    "FrameLock2D: arrest pulse interval (time + tau > time) is not representable in floating-point precision - increase tau");
  assert(not exitUnresolved,
    "FrameLock2D: Arrest pulse exited with unresolved residual velocity (> vExitTol or wExitTol) - coincident external impulse or singular mobility");
  assert(pre(mode) <> 1 or (sqrt(vxLoc^2 + vyLoc^2) <= vExitTol and (not weld or abs(wRel) <= wExitTol)),
    "FrameLock2D: Hold mode violated residual velocity bound - external velocity jump at or after pulse exit");
  assert(not sweepExceeded
    and (pre(mode) <> 2 or maxArrestDisp <= 0.0 or sqrt((xLoc - pre(xOnset))^2 + (yLoc - pre(yOnset))^2) <= maxArrestDisp)
    and (pre(mode) <> 2 or not weld or maxArrestAngle <= 0.0 or abs(phiRel - pre(phiOnset)) <= maxArrestAngle)
    and (pre(mode) <> 2 or maxFrameRotation <= 0.0 or abs(frame_a.phi - pre(phiFrameAOnset)) <= maxFrameRotation),
    "FrameLock2D: Arrest displacement, angular sweep, or frame_a rotation (|frame_a.phi - phi_onset| or |w_frame_a|*tau) exceeded bound - reduce tau");

  when {doRelease, pulseDone, doEngage, doRearm, arrestExcursion} then
    if doRelease then
      mode = 0;
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = time;
      aImpX = 0.0;
      aImpY = 0.0;
      alphaImp = 0.0;
      xOnset = pre(xOnset);
      yOnset = pre(yOnset);
      phiOnset = pre(phiOnset);
      phiFrameAOnset = pre(phiFrameAOnset);
      frameRotationSweep = pre(frameRotationSweep);
      pulseUnrepresentable = pre(pulseUnrepresentable);
      xRef = pre(xRef);
      yRef = pre(yRef);
      phiRef = pre(phiRef);
      onsetOffset = pre(onsetOffset);
      onsetAngleOffset = pre(onsetAngleOffset);
      exitVelError = pre(exitVelError);
      exitAngVelError = pre(exitAngVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases) + 1;
      releaseReason = if relSig then 1 elseif forceBreak then 2 else 3;
      rearmReady = false;
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = pre(sweepExceeded);
    elseif pulseDone then
      mode = 1;
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = pre(tRelease);
      aImpX = 0.0;
      aImpY = 0.0;
      alphaImp = 0.0;
      xOnset = pre(xOnset);
      yOnset = pre(yOnset);
      phiOnset = pre(phiOnset);
      phiFrameAOnset = pre(phiFrameAOnset);
      frameRotationSweep = abs(frame_a.phi - pre(phiFrameAOnset));
      pulseUnrepresentable = pre(pulseUnrepresentable);
      xRef = xLoc;
      yRef = yLoc;
      phiRef = phiRel;
      onsetOffset = sqrt((xLoc - pre(xOnset))^2 + (yLoc - pre(yOnset))^2);
      onsetAngleOffset = if weld then phiRel - pre(phiOnset) else 0.0;
      exitVelError = sqrt(vxLoc^2 + vyLoc^2);
      exitAngVelError = if weld then abs(wRel) else 0.0;
      nLocks = pre(nLocks) + 1;
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = pre(rearmReady);
      exitUnresolved = pre(exitUnresolved)
        or (sqrt(vxLoc^2 + vyLoc^2) > vExitTol)
        or (weld and abs(wRel) > wExitTol);
      sweepExceeded = pre(sweepExceeded)
        or (maxArrestDisp > 0.0 and sqrt((xLoc - pre(xOnset))^2 + (yLoc - pre(yOnset))^2) > maxArrestDisp)
        or (weld and maxArrestAngle > 0.0 and abs(phiRel - pre(phiOnset)) > maxArrestAngle)
        or (maxFrameRotation > 0.0 and (abs(frame_a.phi - pre(phiFrameAOnset)) > maxFrameRotation or abs(wFrameA)*tau > maxFrameRotation));
    elseif doEngage then
      mode = 2;
      tCapture = time;
      tPulseEnd = time + tau;
      tRelease = pre(tRelease);
      aImpX = -vxLoc / tau;
      aImpY = -vyLoc / tau;
      alphaImp = if weld then -wRel / tau else 0.0;
      xOnset = xLoc;
      yOnset = yLoc;
      phiOnset = phiRel;
      phiFrameAOnset = frame_a.phi;
      frameRotationSweep = pre(frameRotationSweep);
      pulseUnrepresentable = pre(pulseUnrepresentable) or not (time + tau > time);
      xRef = pre(xRef);
      yRef = pre(yRef);
      phiRef = pre(phiRef);
      onsetOffset = pre(onsetOffset);
      onsetAngleOffset = pre(onsetAngleOffset);
      exitVelError = pre(exitVelError);
      exitAngVelError = pre(exitAngVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = false;
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = pre(sweepExceeded) or (maxFrameRotation > 0.0 and abs(wFrameA)*tau > maxFrameRotation);
    elseif doRearm then
      mode = pre(mode);
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = pre(tRelease);
      aImpX = pre(aImpX);
      aImpY = pre(aImpY);
      alphaImp = pre(alphaImp);
      xOnset = pre(xOnset);
      yOnset = pre(yOnset);
      phiOnset = pre(phiOnset);
      phiFrameAOnset = pre(phiFrameAOnset);
      frameRotationSweep = pre(frameRotationSweep);
      pulseUnrepresentable = pre(pulseUnrepresentable);
      xRef = pre(xRef);
      yRef = pre(yRef);
      phiRef = pre(phiRef);
      onsetOffset = pre(onsetOffset);
      onsetAngleOffset = pre(onsetAngleOffset);
      exitVelError = pre(exitVelError);
      exitAngVelError = pre(exitAngVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = true;
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = pre(sweepExceeded);
    else
      // arrestExcursion during Arrest
      mode = pre(mode);
      tCapture = pre(tCapture);
      tPulseEnd = pre(tPulseEnd);
      tRelease = pre(tRelease);
      aImpX = pre(aImpX);
      aImpY = pre(aImpY);
      alphaImp = pre(alphaImp);
      xOnset = pre(xOnset);
      yOnset = pre(yOnset);
      phiOnset = pre(phiOnset);
      phiFrameAOnset = pre(phiFrameAOnset);
      frameRotationSweep = pre(frameRotationSweep);
      pulseUnrepresentable = pre(pulseUnrepresentable);
      xRef = pre(xRef);
      yRef = pre(yRef);
      phiRef = pre(phiRef);
      onsetOffset = pre(onsetOffset);
      onsetAngleOffset = pre(onsetAngleOffset);
      exitVelError = pre(exitVelError);
      exitAngVelError = pre(exitAngVelError);
      nLocks = pre(nLocks);
      nReleases = pre(nReleases);
      releaseReason = pre(releaseReason);
      rearmReady = pre(rearmReady);
      exitUnresolved = pre(exitUnresolved);
      sweepExceeded = true;
    end if;
  end when;

  annotation(
    Icon(graphics = {
      Rectangle(extent = {{-45, 40}, {45, -40}}, lineColor = {40, 80, 140}, fillColor = {225, 238, 252}, fillPattern = FillPattern.Solid),
      Line(points = {{-90, 0}, {-45, 0}}, color = {95, 95, 95}, thickness = 1),
      Line(points = {{45, 0}, {90, 0}}, color = {95, 95, 95}, thickness = 1),
      Text(extent = {{-40, 22}, {40, -2}}, textString = "LOCK2D", textColor = {25, 60, 120}),
      Text(extent = {{-40, -6}, {40, -30}}, textString = "w=%weld", textColor = {60, 80, 110}),
      Text(extent = {{-140, 85}, {140, 48}}, textString = "%name", textColor = {0, 0, 255})}),
    Documentation(info = "<html>
<p>Geometry-agnostic planar bilateral Pin (<code>weld = false</code>) or Rigid Weld (<code>weld = true</code>)
capture, hold, and release between any two <code>PlanarMechanics</code> frames, with zero duplicate bodies and
zero manual composite-inertia derivations.</p>
<p><b>Trigger vs. anchor contract:</b></p>
<ul>
<li><b>When to lock (<code>engage</code>):</b> wire <code>engage</code> to any existing Sollab geometry port
(e.g., <code>PointLinePort</code>, <code>CircleLinePort</code>, <code>CircleCirclePort</code>,
<code>PointCirclePort</code>, <code>PlanarCurvePort</code> with <code>normal</code>/<code>tangent</code> left
unconnected for zero wrench) or to a kinematic/time/angle trigger.</li>
<li><b>Where the reaction acts (<code>frame_b</code> origin):</b> the pin pivot and weld reaction torque
<code>tauWeld</code> (and <code>maxTorque</code> breakaway) are measured at <code>frame_b</code>'s origin, and the
equal-and-opposite wrench is transferred to <code>frame_a</code> with exact moment arm <code>r_b - r_a</code>
(identically zero spurious world torque even at finite separation). For eccentric attachments (e.g., bar tip or
disk rim), mount <code>frame_b</code> at the desired material anchor via <code>PlanarMechanics.Parts.FixedTranslation</code>.</li>
<li><b>Start-locked separation (<code>lockStart = true</code>):</b> starts in Hold mode (requiring consistent zero
initial relative velocity) and releases cleanly on <code>release</code>, <code>maxForce</code>, or <code>maxTorque</code>.</li>
</ul>
<p><b>Safeguards &amp; scope:</b> rows are sampled atomically at onset and checked against separate linear
(<code>vExitTol</code>) and angular (<code>wExitTol</code>) residual-velocity bounds before entering Baumgarte Hold.
Release takes priority at events, is irreversible within one event instant, and requires a cleared <code>engage</code>
signal before recapture when <code>allowRecapture = true</code>. Qualified for individually qualified captures and
explicitly qualified full-rank simultaneous perfectly plastic active sets (verify via <code>tau/10</code> and offline
rank check in <code>tools/unilateral_impact.py</code> / <code>mech_sb</code>).</p>
</html>"));
end FrameLock2D;
