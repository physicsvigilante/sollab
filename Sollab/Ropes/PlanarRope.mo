within Sollab.Ropes;
model PlanarRope
  "Massless, ideal, explicitly routed planar rope composable with PlanarMechanics.Interfaces.Frame_a; taut by default, slack-capable through the experimental length port (useLengthPort)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Modelica.Constants.pi;
  import Modelica.Math.atan2;

  // --- Structural parameters (fixed at compile time for Pantelides hygiene) ---
  parameter Integer nPulleys(min = 0) = 1
    "Number of guide pulleys along the route (0 = direct taut tether)"
    annotation(Evaluate = true);
  parameter Integer s[nPulleys] = fill(-1, nPulleys)
    "Wrap sense per pulley: +1 = CCW, -1 = CW"
    annotation(Evaluate = true);
  parameter Boolean useInitialLength = true
    "true: infer inextensible length L0 from t=0 pose; false: prescribe L0 = L_fixed"
    annotation(Evaluate = true);
  parameter Boolean stopAtDomainBoundary = false
    "false: fail-closed assert(false) on boundary exit; true: controlled terminate()"
    annotation(Evaluate = true);
  parameter Boolean checkTaut = true
    "Enforce positive rope tension (T > 0)"
    annotation(Evaluate = true);
  parameter Boolean allowZeroTension = false
    "With checkTaut, allow a taut solution at zero tension while refusing T < -zeroTensionTol"
    annotation(Evaluate = true);
  parameter Boolean animate = true
    "Enable native 3D visualization of rope spans, wrap arcs, and sheaves"
    annotation(Evaluate = true);
  parameter Boolean animateSpan[nPulleys + 1] = fill(true, nPulleys + 1)
    "Per-span 3D visibility switch (set false to hide virtual tails in split-sheave or winding-drum constructions)"
    annotation(Evaluate = true);
  parameter Boolean animateSheave[nPulleys] = fill(true, nPulleys)
    "Per-pulley sheave disc visibility switch (set false when an external inertial DiskView overlays pulley k)"
    annotation(Evaluate = true);
  parameter Boolean animateKinematicSpin = false
    "Opt-in visual-only kinematic pulley marker rotation (zero physical inertia)"
    annotation(Evaluate = true);
  parameter Integer nArcSegments(min = 4) = 12
    "Chord count per pulley wrap arc visual (decoupled from exact arc physics)"
    annotation(Evaluate = true);
  parameter Integer pulleyPlane[nPulleys] = fill(1, nPulleys)
    "Axial plane ID per pulley; pulleys sharing a plane must remain disjoint and unobstructed"
    annotation(Evaluate = true);
  parameter Integer startMountPulley(min = 0, max = nPulleys) = 0
    "Optional pulley index (1..nPulleys) whose carrier hub hosts frame_start (exempts span 1 vs that pulley only)"
    annotation(Evaluate = true);
  parameter Integer endMountPulley(min = 0, max = nPulleys) = 0
    "Optional pulley index (1..nPulleys) whose carrier hub hosts frame_end (exempts last span vs that pulley only)"
    annotation(Evaluate = true);
  parameter Boolean useLengthPort = false
    "true: replace L_total = L0 by the 1-D length port slackPort.s - datum.s = L0 - L_total with T = slackPort.f (attach a length law to datum/slackPort)"
    annotation(Evaluate = true);

  // --- Runtime-editable numeric parameters (resimulate / -override safe) ---
  parameter SI.Radius R[nPulleys](each min = 1e-4) = fill(0.25, nPulleys)
    "Groove centerline radius per pulley";
  parameter SI.Length L_fixed(min = 1e-4) = 1.0
    "Prescribed total rope length when useInitialLength = false";
  parameter Boolean useInitialSlack = false
    "Length port with useInitialLength: infer L0 from slack = slack_start at t=0 (needed when the attached law leaves slackPort free, e.g. ElastoGap or an effort; leave false when grounded or geared flanges fix the slack)"
    annotation(Evaluate = true);
  parameter SI.Length slack_start = 0
    "Initial slack L0 - L_total used to infer L0 when useLengthPort, useInitialLength and useInitialSlack";
  parameter SI.Length minLegLength(min = 1e-9) = 1e-4
    "Minimum straight tangent leg length before geometric degeneracy refusal";
  parameter SI.Angle minWrap(min = 1e-9, max = 1.5) = 1e-3
    "Minimum wrap angle margin from 0 (lift-off) and 2*pi (full wrap)";
  parameter SI.Length clearanceTol(min = 0) = 1e-6
    "Geometric grazing tolerance for same-plane pulley disk separation and nonincident span clearance";
  parameter SI.Force zeroTensionTol(min = 0, max = 1e-3) = 1e-9
    "Numerical zero-tension tolerance on T >= -zeroTensionTol when allowZeroTension or useLengthPort is true (never permits physical compression)";
  parameter SI.Radius ropeRadius(min = 1e-4) = 0.015
    "Visual rope cylinder radius (visualization only)";
  parameter SI.Length sheaveThickness(min = 1e-4) = 0.06
    "Visual sheave thickness (visualization only)";
  parameter SI.Position zOffset = 0.0
    "Out-of-plane z offset for 3D visualization (visualization only)";
  parameter Real ropeColor[3] = {42, 52, 66}
    "Visual rope RGB color in [0, 255]";
  parameter Real sheaveColor[3] = {74, 108, 148}
    "Visual sheave RGB color in [0, 255]";

  // --- Standard PlanarMechanics connectors (locally balanced, zero custom connectors) ---
  PM.Interfaces.Frame_a frame_start "Start rope attachment frame";
  PM.Interfaces.Frame_a frame_end "End rope attachment frame";
  PM.Interfaces.Frame_a frame_pulley[nPulleys] "Pulley center mount frames in route order";
  // --- Optional 1-D length port (used only when useLengthPort = true; leave unconnected otherwise) ---
  Modelica.Mechanics.Translational.Interfaces.Flange_a datum
    "Length-port reference: datum.f = -T; ground it, gear it to a drum payout, or reference a length law";
  Modelica.Mechanics.Translational.Interfaces.Flange_b slackPort
    "Length-port output: slackPort.s - datum.s = L0 - L_total and slackPort.f = T";

  // --- Inextensible material length parameter (auto-solved when useInitialLength = true) ---
  parameter SI.Length L0(fixed = false) "Inextensible total rope length";

  // --- Physical observables & diagnostics ---
  SI.Force T(start = 10.0) "Uniform scalar rope tension (T > 0 when taut)";
  SI.Length L_total "Total geometric rope length (straight spans + exact circular arcs)";
  SI.Length slack "L0 - L_total (identically 0 without the length port; positive when slack)";
  SI.Velocity L_rate "Kinematic rope length rate from node velocities (~0 without the length port)";
  SI.Power totalPower "Total mechanical power delivered by rope to all frames and length-port flanges (must be ~0)";
  SI.Length L_seg[nPulleys + 1] "Straight tangent span lengths";
  Real u[nPulleys + 1, 2] "Unit tangent vectors along spans in route direction";
  SI.Position Ta[nPulleys + 1, 2] "Span start tangent contact points in world frame";
  SI.Position Tb[nPulleys + 1, 2] "Span end tangent contact points in world frame";
  Real cos_wrap[nPulleys] "Geometric cos(wrap) = u[k] . u[k+1]";
  Real sin_wrap[nPulleys] "Geometric sin(wrap) = s[k] * (u[k] x u[k+1])";
  SI.Angle wrap[nPulleys](each fixed = false, each stateSelect = StateSelect.always) "Continuous lifted pulley wrap angle in (0, 2*pi)";
  SI.Angle wrap_geom[nPulleys] "Instantaneous geometric wrap angle in [0, 2*pi] (diagnostic only)";
  Real phaseResidual[nPulleys] "Circular phase agreement |(cos(wrap), sin(wrap)) - (cos_wrap, sin_wrap)|";
  Real unitNormResidual[nPulleys] "Unit-circle norm defect |cos_wrap^2 + sin_wrap^2 - 1|";
  SI.AngularVelocity w_vis[nPulleys] "Kinematic no-slip pulley angular velocity (one-way diagnostic)";
  SI.Angle phi_vis[nPulleys](each start = 0, each fixed = true) if animate and animateKinematicSpin
    "Integrated visual-only pulley rotation angle";

protected
  function segmentPointDist2
    "Squared Euclidean distance from point C to line segment [A, A + L*u] with |u| = 1"
    input SI.Position A[2];
    input Real u[2];
    input SI.Length L;
    input SI.Position C[2];
    output Real dist2;
  protected
    Real sProj, sClamp, rx, ry;
  algorithm
    sProj := (C[1] - A[1]) * u[1] + (C[2] - A[2]) * u[2];
    sClamp := min(L, max(0.0, sProj));
    rx := C[1] - (A[1] + sClamp * u[1]);
    ry := C[2] - (A[2] + sClamp * u[2]);
    dist2 := rx * rx + ry * ry;
    annotation(Inline = true);
  end segmentPointDist2;
  SI.Position nodePos[nPulleys + 2, 2];
  SI.Velocity nodeVel[nPulleys + 2, 2];
  SI.Radius nodeR[nPulleys + 2];
  Real nodeS[nPulleys + 2];
  Real d2[nPulleys + 1], offset[nPulleys + 1], radicand[nPulleys + 1];
  SI.Velocity spanRate[nPulleys + 1];
  SI.Velocity H_feed[nPulleys];
  Real sinMinWrap;
  discrete Boolean wrapExited[nPulleys](each start = false, each fixed = true);
  discrete Boolean tensionViolated(start = false, fixed = true) if checkTaut and allowZeroTension;
  SI.Angle thetaIn[nPulleys] if animate;

  Sollab.Visualizers.RodView segVis[nPulleys + 1](
    each radius = ropeRadius,
    each color = ropeColor,
    visible = animateSpan) if animate;
  Sollab.Visualizers.SheaveView sheaveVis[nPulleys](
    R = R,
    each ropeRadius = ropeRadius,
    each nArcSegments = nArcSegments,
    each thickness = sheaveThickness,
    each color = sheaveColor,
    each showSpoke = animateKinematicSpin,
    each zOffset = zOffset,
    visible = animateSheave) if animate;
  Sollab.Visualizers.ArcWrapView arcVis[nPulleys](
    R = R,
    s = s,
    each nArc = nArcSegments,
    each ropeRadius = ropeRadius,
    each color = ropeColor,
    each zOffset = zOffset) if animate;

initial equation
  assert(minLegLength > 0, "PlanarRope: minLegLength must be positive");
  assert(minWrap > 0 and minWrap < pi / 2, "PlanarRope: minWrap must lie in (0, pi/2)");
  assert(clearanceTol >= 0, "PlanarRope: clearanceTol must be non-negative");
  for k in 1:nPulleys loop
    assert(s[k] == 1 or s[k] == -1,
      "PlanarRope: wrap sense s[" + String(k) + "] must be +1 (CCW) or -1 (CW)");
    assert(R[k] > clearanceTol,
      "PlanarRope: pulley radius R[" + String(k) + "] must exceed clearanceTol");
    // Initialize continuous angle lift once on the smooth (0, 2*pi) chart
    wrap[k] = pi + atan2(-sin_wrap[k], -cos_wrap[k]);
    assert(wrap[k] > minWrap and wrap[k] < 2 * pi - minWrap,
      "PlanarRope: initial wrap angle on pulley " + String(k)
      + " is outside (minWrap, 2*pi - minWrap)");
  end for;
  // Initial same-plane geometric admissibility (disk separation & nonincident span clearance)
  if nPulleys >= 2 then
    for j in 1:nPulleys - 1 loop
      for k in j + 1:nPulleys loop
        if pulleyPlane[j] == pulleyPlane[k] then
          assert(
            (frame_pulley[k].x - frame_pulley[j].x) ^ 2 + (frame_pulley[k].y - frame_pulley[j].y) ^ 2
              > (R[j] + R[k] - clearanceTol) ^ 2,
            "PlanarRope: initial pulley disk overlap between pulleys " + String(j) + " and " + String(k)
            + " on plane " + String(pulleyPlane[j]) + " (use distinct pulleyPlane entries for axial-groove projections)");
        end if;
      end for;
    end for;
    for i in 1:nPulleys + 1 loop
      for k in 1:nPulleys loop
        if k <> i - 1 and k <> i
           and not (i == 1 and startMountPulley == k)
           and not (i == nPulleys + 1 and endMountPulley == k)
           and (if i == 1 then (pulleyPlane[k] == pulleyPlane[1])
                elseif i == nPulleys + 1 then (pulleyPlane[k] == pulleyPlane[nPulleys])
                else (pulleyPlane[k] == pulleyPlane[max(1, i - 1)] or pulleyPlane[k] == pulleyPlane[min(nPulleys, i)])) then
          assert(
            noEvent(segmentPointDist2(Ta[i, :], u[i, :], L_seg[i], {frame_pulley[k].x, frame_pulley[k].y}))
              > (R[k] - clearanceTol) ^ 2,
            "PlanarRope: initial nonincident span " + String(i) + " penetrates pulley " + String(k)
            + " on plane " + String(pulleyPlane[k]));
        end if;
      end for;
    end for;
  end if;
  if not useInitialLength then
    assert(L_fixed > 0, "PlanarRope: L_fixed must be positive");
    L0 = L_fixed;
  elseif useLengthPort and useInitialSlack then
    slack = slack_start;
  end if;
  assert(L0 > 0, "PlanarRope: inferred or prescribed rope length L0 must be positive");
  if checkTaut then
    if useLengthPort or allowZeroTension then
      assert(zeroTensionTol >= 0 and zeroTensionTol <= 1e-3,
        "PlanarRope: zeroTensionTol must lie in [0, 1e-3] N");
    end if;
    if useLengthPort then
      assert(T >= -zeroTensionTol,
        "PlanarRope: initial length-port tension is compressive (T=" + String(T) + " N)");
    elseif allowZeroTension then
      assert(T >= -zeroTensionTol,
        "PlanarRope: initial rope tension is compressive (T=" + String(T)
        + " N < -zeroTensionTol=" + String(-zeroTensionTol) + " N)");
    else
      assert(T > 0, "PlanarRope: initial rope tension is non-positive (slack at t=0)");
    end if;
  end if;

equation
  sinMinWrap = sin(minWrap);

  // --- Assemble route node positions, velocities, radii, and wrap senses ---
  nodePos[1, 1] = frame_start.x;
  nodePos[1, 2] = frame_start.y;
  nodeVel[1, 1] = der(frame_start.x);
  nodeVel[1, 2] = der(frame_start.y);
  nodeR[1] = 0;
  nodeS[1] = 0;

  for k in 1:nPulleys loop
    nodePos[k + 1, 1] = frame_pulley[k].x;
    nodePos[k + 1, 2] = frame_pulley[k].y;
    nodeVel[k + 1, 1] = der(frame_pulley[k].x);
    nodeVel[k + 1, 2] = der(frame_pulley[k].y);
    nodeR[k + 1] = R[k];
    nodeS[k + 1] = s[k];
  end for;

  nodePos[nPulleys + 2, 1] = frame_end.x;
  nodePos[nPulleys + 2, 2] = frame_end.y;
  nodeVel[nPulleys + 2, 1] = der(frame_end.x);
  nodeVel[nPulleys + 2, 2] = der(frame_end.y);
  nodeR[nPulleys + 2] = 0;
  nodeS[nPulleys + 2] = 0;

  // --- Pure algebraic signed-radius tangent kernel (zero trig, zero opaque algorithms) ---
  for i in 1:nPulleys + 1 loop
    // Node differences are written inline: named linear intermediates trigger an OMC 1.28-dev
    // linear-elimination fault when two ropes hang from one moving frame through FixedTranslation.
    d2[i] = (nodePos[i + 1, 1] - nodePos[i, 1]) ^ 2 + (nodePos[i + 1, 2] - nodePos[i, 2]) ^ 2;
    offset[i] = nodeS[i + 1] * nodeR[i + 1] - nodeS[i] * nodeR[i];
    radicand[i] = d2[i] - offset[i] * offset[i];
    if stopAtDomainBoundary then
      assert(radicand[i] > 0,
        "PlanarRope: span " + String(i) + " became geometrically infeasible (d <= |offset|)");
      when radicand[i] <= minLegLength * minLegLength then
        terminate("PlanarRope: span " + String(i)
          + " reached minLegLength boundary (radicand=" + String(radicand[i]) + ")");
      end when;
    else
      assert(radicand[i] > minLegLength * minLegLength,
        "PlanarRope: degenerate or infeasible tangent geometry on span " + String(i)
        + " (d <= |offset| or L_seg <= minLegLength)");
    end if;
    L_seg[i] = sqrt(radicand[i]);
    u[i, 1] = (L_seg[i] * (nodePos[i + 1, 1] - nodePos[i, 1])
             + offset[i] * (nodePos[i + 1, 2] - nodePos[i, 2])) / d2[i];
    u[i, 2] = (L_seg[i] * (nodePos[i + 1, 2] - nodePos[i, 2])
             - offset[i] * (nodePos[i + 1, 1] - nodePos[i, 1])) / d2[i];
    Ta[i, 1] = nodePos[i, 1] + nodeS[i] * nodeR[i] * u[i, 2];
    Ta[i, 2] = nodePos[i, 2] - nodeS[i] * nodeR[i] * u[i, 1];
    Tb[i, 1] = nodePos[i + 1, 1] + nodeS[i + 1] * nodeR[i + 1] * u[i, 2];
    Tb[i, 2] = nodePos[i + 1, 2] - nodeS[i + 1] * nodeR[i + 1] * u[i, 1];
    spanRate[i] = u[i, 1] * (nodeVel[i + 1, 1] - nodeVel[i, 1])
                + u[i, 2] * (nodeVel[i + 1, 2] - nodeVel[i, 2]);
  end for;

  // --- Continuous angle lift + independent geometric boundary guard ---
  for k in 1:nPulleys loop
    cos_wrap[k] = u[k, 1] * u[k + 1, 1] + u[k, 2] * u[k + 1, 2];
    sin_wrap[k] = s[k] * (u[k, 1] * u[k + 1, 2] - u[k, 2] * u[k + 1, 1]);

    // Continuous angle lift: exact derivative on unit circle, zero atan2 in DAE,
    // eliminates both 2*pi branch-cut teleportation and OMC old-backend der(atan2) defect (#18553).
    der(wrap[k]) = (cos_wrap[k] * der(sin_wrap[k]) - sin_wrap[k] * der(cos_wrap[k]))
                 / (cos_wrap[k] * cos_wrap[k] + sin_wrap[k] * sin_wrap[k]);

    // Purely diagnostic observables (never enter constraints)
    wrap_geom[k] = noEvent(pi + atan2(-sin_wrap[k], -cos_wrap[k]));
    phaseResidual[k] = sqrt((cos(wrap[k]) - cos_wrap[k]) ^ 2 + (sin(wrap[k]) - sin_wrap[k]) ^ 2);
    unitNormResidual[k] = abs(cos_wrap[k] * cos_wrap[k] + sin_wrap[k] * sin_wrap[k] - 1.0);

    // Dual event-generating boundary guard with discrete latch:
    // Watches BOTH lifted wrap[k] AND independent geometric signed-sine margin near 0 and 2*pi
    // so coarse tolerances cannot lag past geometric zero wrap, and latches wrapExited[k] so
    // fail-closed assert(not wrapExited[k]) cannot be swallowed by OMC 1.27.1 event-search retries.
    if stopAtDomainBoundary then
      when {
        wrap[k] < minWrap,
        wrap[k] > 2 * pi - minWrap,
        cos_wrap[k] > 0 and wrap[k] < pi and sin_wrap[k] < sinMinWrap,
        cos_wrap[k] > 0 and wrap[k] > pi and sin_wrap[k] > -sinMinWrap
      } then
        wrapExited[k] = true;
        terminate("PlanarRope: pulley " + String(k)
          + " reached wrap domain boundary (wrap=" + String(wrap[k])
          + " rad, geom=" + String(wrap_geom[k])
          + " rad, minWrap=" + String(minWrap) + " rad)");
      end when;
    else
      when {
        wrap[k] < minWrap,
        wrap[k] > 2 * pi - minWrap,
        cos_wrap[k] > 0 and wrap[k] < pi and sin_wrap[k] < sinMinWrap,
        cos_wrap[k] > 0 and wrap[k] > pi and sin_wrap[k] > -sinMinWrap
      } then
        wrapExited[k] = true;
      end when;
      assert(not wrapExited[k],
        "PlanarRope: pulley " + String(k)
        + " exited smooth (0, 2*pi) wrap domain (wrap=" + String(wrap[k])
        + " rad, geom=" + String(wrap_geom[k])
        + " rad, minWrap=" + String(minWrap) + " rad)");
    end if;

    // One-way kinematic feed rate and no-slip visual spin diagnostic
    H_feed[k] = sum(spanRate[i] for i in 1:k);
    w_vis[k] = -s[k] * H_feed[k] / R[k];
  end for;

  if animate and animateKinematicSpin then
    for k in 1:nPulleys loop
      der(phi_vis[k]) = w_vis[k];
    end for;
  end if;

  // --- Runtime same-plane geometric admissibility (disk separation & nonincident span clearance) ---
  if nPulleys >= 2 then
    for j in 1:nPulleys - 1 loop
      for k in j + 1:nPulleys loop
        if pulleyPlane[j] == pulleyPlane[k] then
          if stopAtDomainBoundary then
            when (frame_pulley[k].x - frame_pulley[j].x) ^ 2 + (frame_pulley[k].y - frame_pulley[j].y) ^ 2
                 <= (R[j] + R[k] - clearanceTol) ^ 2 then
              terminate("PlanarRope: pulley disk overlap between pulleys " + String(j) + " and " + String(k)
                + " on plane " + String(pulleyPlane[j]));
            end when;
          else
            assert(
              (frame_pulley[k].x - frame_pulley[j].x) ^ 2 + (frame_pulley[k].y - frame_pulley[j].y) ^ 2
                > (R[j] + R[k] - clearanceTol) ^ 2,
              "PlanarRope: pulley disk overlap between pulleys " + String(j) + " and " + String(k)
              + " on plane " + String(pulleyPlane[j]) + " (use distinct pulleyPlane entries for axial-groove projections)");
          end if;
        end if;
      end for;
    end for;

    for i in 1:nPulleys + 1 loop
      for k in 1:nPulleys loop
        if k <> i - 1 and k <> i
           and not (i == 1 and startMountPulley == k)
           and not (i == nPulleys + 1 and endMountPulley == k)
           and (if i == 1 then (pulleyPlane[k] == pulleyPlane[1])
                elseif i == nPulleys + 1 then (pulleyPlane[k] == pulleyPlane[nPulleys])
                else (pulleyPlane[k] == pulleyPlane[max(1, i - 1)] or pulleyPlane[k] == pulleyPlane[min(nPulleys, i)])) then
          if stopAtDomainBoundary then
            when noEvent(segmentPointDist2(Ta[i, :], u[i, :], L_seg[i], {frame_pulley[k].x, frame_pulley[k].y}))
                 <= (R[k] - clearanceTol) ^ 2 then
              terminate("PlanarRope: nonincident span " + String(i) + " penetrated pulley " + String(k)
                + " on plane " + String(pulleyPlane[k]));
            end when;
          else
            assert(
              noEvent(segmentPointDist2(Ta[i, :], u[i, :], L_seg[i], {frame_pulley[k].x, frame_pulley[k].y}))
                > (R[k] - clearanceTol) ^ 2,
              "PlanarRope: nonincident span " + String(i) + " penetrates pulley " + String(k)
              + " on plane " + String(pulleyPlane[k]));
          end if;
        end if;
      end for;
    end for;
  end if;

  // --- Holonomic inextensibility constraint ---
  L_total = sum(L_seg) + sum(R[k] * wrap[k] for k in 1:nPulleys);
  slack = L0 - L_total;
  L_rate = sum(spanRate);
  if useLengthPort then
    // Lossless 1-D length port: power T*L_rate into the route equals -T*(der(slackPort.s) - der(datum.s)).
    // The attached law (fixed flanges, MSL ElastoGap, a drum gear, an effort probe) decides tension and slack.
    slackPort.s - datum.s = slack;
    datum.f + slackPort.f = 0;
    T = slackPort.f;
  else
    slack = 0;
    datum.s = 0;
    slackPort.s = 0;
    // Structural guard: a law attached while the port is off would otherwise sit at zero stretch and zero force.
    assert(cardinality(datum) == 0 and cardinality(slackPort) == 0,
      "PlanarRope: datum/slackPort are connected but useLengthPort = false (set useLengthPort = true to attach a length law)");
    assert(abs(datum.f) + abs(slackPort.f) <= 0,
      "PlanarRope: datum/slackPort carry force but useLengthPort = false (set useLengthPort = true to attach a length law)");
  end if;

  // The fixed-length constraint enforces a taut path and zero length rate.
  // For a regular constraint, a negative multiplier means this branch
  // requires compression and the unconstrained path would shorten.
  // With the length port, slack is decided by the attached law, so the check refuses compression only.
  if checkTaut and useLengthPort then
    if stopAtDomainBoundary then
      when T < -zeroTensionTol then
        terminate("PlanarRope: length-port tension became compressive (T=" + String(T) + " N)");
      end when;
    else
      assert(T >= -zeroTensionTol,
        "PlanarRope: length-port tension became compressive (T=" + String(T) + " N)");
    end if;
  elseif checkTaut then
    if allowZeroTension then
      if stopAtDomainBoundary then
        when T < -zeroTensionTol then
          tensionViolated = true;
          terminate("PlanarRope: rope slackened / compressive tension (T=" + String(T)
            + " N < -zeroTensionTol=" + String(-zeroTensionTol) + " N)");
        end when;
      else
        when T < -zeroTensionTol then
          tensionViolated = true;
        end when;
        assert(not tensionViolated and T >= -zeroTensionTol,
          "PlanarRope: rope slackened / compressive tension (T=" + String(T)
          + " N < -zeroTensionTol=" + String(-zeroTensionTol) + " N)");
      end if;
    else
      if stopAtDomainBoundary then
        when T <= 0 then
          terminate("PlanarRope: rope tension reached zero (slack, T=" + String(T) + " N)");
        end when;
      else
        assert(T > 0, "PlanarRope: rope tension became non-positive (slack, T=" + String(T) + " N)");
      end if;
    end if;
  end if;

  // --- Reciprocal world-resolved Frame_a forces (zero couple on massless frictionless guides) ---
  // Sign convention: connect(body.frame_a, rope.frame_x) => body.f = -rope.frame_x.f.
  // Start body is pulled along +u[1]  => frame_start.f = -T * u[1].
  // End body is pulled along -u[N+1]  => frame_end.f   = +T * u[N+1].
  // Pulley k receives T*(u[k+1]-u[k]) => frame_pulley[k].f = T * (u[k] - u[k+1]).
  frame_start.fx = -T * u[1, 1];
  frame_start.fy = -T * u[1, 2];
  frame_start.t = 0;

  frame_end.fx = T * u[nPulleys + 1, 1];
  frame_end.fy = T * u[nPulleys + 1, 2];
  frame_end.t = 0;

  for k in 1:nPulleys loop
    frame_pulley[k].fx = T * (u[k, 1] - u[k + 1, 1]);
    frame_pulley[k].fy = T * (u[k, 2] - u[k + 1, 2]);
    frame_pulley[k].t = 0;
  end for;

  // Total mechanical power delivered by rope to connected mechanism (identically 0 for ideal rope)
  totalPower = -(
      frame_start.fx * nodeVel[1, 1] + frame_start.fy * nodeVel[1, 2]
    + frame_end.fx * nodeVel[nPulleys + 2, 1] + frame_end.fy * nodeVel[nPulleys + 2, 2]
    + sum(frame_pulley[k].fx * nodeVel[k + 1, 1] + frame_pulley[k].fy * nodeVel[k + 1, 2]
          for k in 1:nPulleys)
    + (if useLengthPort then datum.f * der(datum.s) + slackPort.f * der(slackPort.s) else 0));

  // --- Pure one-way 3D visualization bindings (removed cleanly when animate = false) ---
  if animate then
    for i in 1:nPulleys + 1 loop
      segVis[i].A = {Ta[i, 1], Ta[i, 2], zOffset};
      segVis[i].B = {Tb[i, 1], Tb[i, 2], zOffset};
    end for;
    for k in 1:nPulleys loop
      thetaIn[k] = noEvent(atan2(-s[k] * u[k, 1], s[k] * u[k, 2]));
      sheaveVis[k].center = {frame_pulley[k].x, frame_pulley[k].y};
      sheaveVis[k].wrap = wrap[k];
      if animateKinematicSpin then
        sheaveVis[k].phi = phi_vis[k];
      else
        sheaveVis[k].phi = 0;
      end if;
      arcVis[k].center = {frame_pulley[k].x, frame_pulley[k].y};
      arcVis[k].thetaIn = thetaIn[k];
      arcVis[k].wrap = wrap[k];
    end for;
  end if;

  annotation(
    Documentation(info = "<html>
<p><b>PlanarRope</b> models one massless, taut, inextensible, frictionless planar rope
routed from <code>frame_start</code> around <code>nPulleys</code> explicitly ordered
circular guide pulleys (<code>frame_pulley[1:nPulleys]</code>) to <code>frame_end</code>.</p>
<p>Key mathematical and numerical properties:</p>
<ul>
  <li><b>100% standard PlanarMechanics frames:</b> Connects directly to <code>Fixed</code>,
  <code>Body</code>, <code>Prismatic</code>, <code>Revolute</code>, and eccentric
  <code>FixedTranslation</code> mounts without custom connectors or hand-derived equations of motion.</li>
  <li><b>Pure algebraic signed-radius tangent kernel:</b> Uniformly handles point-point
  (<code>nPulleys = 0</code>), point-pulley, external, and internal crossed common tangents
  without trigonometric branch cuts.</li>
  <li><b>Continuous wrap angle lift + dual geometric boundary guard:</b> Eliminates both
  <code>2*pi</code> branch-cut teleportation and OpenModelica's old-backend
  <code>der(atan2)</code> differentiation defect (OpenModelica#18553), while catching
  wrap boundary exits even at loose solver tolerances.</li>
  <li><b>Dual initialization modes:</b> Auto-infers <code>L0</code> from the initial pose
  (<code>useInitialLength = true</code>) or enforces prescribed <code>L_fixed</code>
  (<code>useInitialLength = false</code>).</li>
  <li><b>Fail-closed admissibility &amp; scope boundary:</b> Refuses slackness (<code>T &lt;= 0</code>),
  degenerate tangent geometry, wrap boundary exits, same-plane pulley disk overlap, and same-plane
  nonincident span-to-pulley penetration by default (with optional controlled <code>terminate()</code>
  via <code>stopAtDomainBoundary = true</code>). Set opt-in <code>allowZeroTension = true</code>
  (with <code>zeroTensionTol</code> in <code>[0, 1e-3] N</code>, default <code>1e-9 N</code>) for
  post-capture zero-tension taut states (<code>T = 0</code> with <code>L_total = L0</code> and
  <code>L_rate = 0</code>) while still refusing compressive forces and genuine slackening
  (<code>T &lt; -zeroTensionTol</code>). This mode requires <code>checkTaut = true</code>.
  For a regular fixed-length constraint, the sign of the multiplier distinguishes
  a force-free taut solution from a branch that would shorten if released.
  The mode does not activate a slack rope or compute a capture impulse.
  Use <code>pulleyPlane</code> to declare intentional
  offset-plane / axial-groove projections and <code>startMountPulley</code> / <code>endMountPulley</code>
  to declare a terminal attached directly to a pulley carrier hub. Unlisted solid-body contacts,
  rope-rope collisions, finite rope thickness, the loose shape of a slack rope, and automatic
  re-routing are outside this fixed-topology ideal-string model.</li>
  <li><b>Experimental length port (<code>useLengthPort = true</code>):</b> replaces
  <code>L_total = L0</code> by <code>slackPort.s - datum.s = L0 - L_total</code> with
  <code>T = slackPort.f</code>, so an unmodified MSL law on the flanges decides tension and slack.
  Ground <code>datum</code> and leave <code>slackPort</code> free for a slack phase;
  <code>ElastoGap</code> from ground to <code>slackPort</code> for compliant slack and re-engagement
  (residual restitution e &asymp; 1/(&radic;2 &beta;): refine damping as well as stiffness);
  <code>IdealGearR2T</code> on <code>datum</code> with the law from a stationary reference to
  <code>slackPort</code> for a rim-fixed drum; an input <code>Force</code> on <code>slackPort</code>
  for an event mobility probe (see <code>tools/unilateral_impact.py</code>). With the port off the
  flanges must stay unconnected. While slack, the string is assumed captive on its route.
  Scientifically verified in the rope-port experiment; a held-out authoring pilot showed no
  ease-of-authoring benefit (<code>experiments/rope-length-port/README.md</code>).</li>
</ul>
</html>"));
end PlanarRope;
