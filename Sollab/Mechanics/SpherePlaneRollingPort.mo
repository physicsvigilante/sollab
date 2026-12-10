within Sollab.Mechanics;
model SpherePlaneRollingPort
  "Exact 3-D sustained pure rolling of a spherical shell on a stationary, translating, rotating, or precessing rigid plane with traction-feasibility and contact-loss guards"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import Plane = Sollab.Mechanics.Geometry.Plane3D;

  parameter Plane.Spec spec = Plane.Spec()
    "Bounded 3-D plane patch specification in surface-carrier local metres (reuses Plane3D.Spec)";
  parameter SI.Radius R(min = 1e-12) = 0.1
    "Outer spherical shell radius (sphere connector must sit at the geometric center of the shell)";
  parameter Real mu(min = 0) = 0.35
    "Static Coulomb friction coefficient for traction-cone check |Ft| <= mu*N (active when checkTraction = true)";
  parameter Boolean checkTraction = true
    "= true: check traction feasibility |Ft| <= mu*N at initialization and runtime; = false: ideal unlimited-traction investigation" annotation(Evaluate = false);
  parameter Boolean stopOnContactLoss = true
    "= true: terminate cleanly when N < -NTol; = false: latch contactLost and continue bilateral rolling for force inspection" annotation(Evaluate = false);
  parameter Boolean stopOnSlip = true
    "= true: terminate cleanly when checkTraction and |Ft| > mu*N + FtTol; = false: latch slipTriggered and continue bilateral rolling" annotation(Evaluate = false);
  parameter Boolean stopOnExit = true
    "= true: terminate cleanly when contact point exits the plane patch; = false: latch exitedSurface and continue" annotation(Evaluate = false);
  parameter Boolean useCircularPatch = false
    "= true: additionally bound contact within an in-plane disk of radius patchRadius centered at spec.p0" annotation(Evaluate = false);
  parameter SI.Radius patchRadius(min = 1e-12) = 1.0
    "Circular patch radius around spec.p0 in the plane (used when useCircularPatch = true)";
  parameter Boolean useRegionInput = false
    "= true: enable external regionValid Boolean input for custom plane cutouts" annotation(Evaluate = true);

  parameter Real wNormal(unit = "rad/s", min = 1.0) = 100.0
    "Critically damped Baumgarte stabilization frequency for normal gap (der(normalSpeed) + 2*wNormal*normalSpeed + wNormal^2*gap = 0)";
  parameter Real kTan(unit = "1/s", min = 0.0) = 50.0
    "Tangential slip-velocity stabilization rate (der(u_i) + kTan*u_i = 0)";
  parameter SI.Position gTol(min = 0) = 1e-8
    "Initial normal-gap compatibility tolerance";
  parameter SI.Velocity vTol(min = 0) = 1e-6
    "Initial normal-speed and tangential-slip compatibility tolerance";
  parameter SI.Force NTol(min = 0) = 1e-6
    "Normal-load tolerance for tensile contact-loss detection (N < -NTol) and requiredMuValid (N > NTol)";
  parameter SI.Force FtTol(min = 0) = 1e-6
    "Tangential traction-cone tolerance (mu*max(0, N) - |Ft| < -FtTol)";
  parameter SI.Length patchTol(min = 0) = 1e-9
    "Physical perpendicular edge and circular-boundary tolerance [m]";

  MB.Interfaces.Frame_a surface "Rigid plane carrier frame (may translate, rotate, or precess freely in 3-D)";
  MB.Interfaces.Frame_b sphere "Geometric center frame of the rolling spherical shell (arbitrary body inertia / offset COM allowed)";
  Modelica.Blocks.Interfaces.BooleanInput regionValid if useRegionInput
    "Optional external region-validity flag (true while inside custom plane cutout)";
  Modelica.Blocks.Interfaces.BooleanOutput onSurface
    "True while contact projection lies inside Plane3D.Spec patch (and optional circular/external region)";

  Real c[3] "Sphere geometric center in surface frame [m]";
  Real u "Unbounded Plane3D coordinate along spec.e1";
  Real v "Unbounded Plane3D coordinate along spec.e2";
  SI.Position radialPos "In-plane distance from spec.p0 to contact projection [m]";
  SI.Position gap "Signed normal clearance (c - p0)*n_s - R [m]";
  SI.Velocity normalSpeed "Normal separation speed der(gap) [m/s]";
  SI.Velocity u1 "Material-point tangential slip velocity along unit tangent t1_s [m/s]";
  SI.Velocity u2 "Material-point tangential slip velocity along unit tangent t2_s [m/s]";
  SI.Velocity slipSpeed "Tangential slip speed sqrt(u1^2 + u2^2) [m/s]";

  SI.Force N "Normal reaction force on sphere along +n_s (positive compressive) [N]";
  SI.Force ft1 "Tangential rolling reaction force on sphere along +t1_s [N]";
  SI.Force ft2 "Tangential rolling reaction force on sphere along +t2_s [N]";
  SI.Force FtMag "Magnitude of tangential rolling reaction force sqrt(ft1^2 + ft2^2) [N]";
  SI.Force Ft_0[3] "Tangential rolling reaction force on sphere resolved in world frame [N]";
  SI.Force F_onSphere_0[3] "Total contact reaction force on sphere resolved in world frame [N]";
  SI.Force tractionMargin "Coulomb traction reserve mu*max(0, N) - FtMag (>= 0 while feasible) [N]";
  Boolean requiredMuValid "True when N > NTol so requiredMu = FtMag / N is physically well-defined";
  Real requiredMu "Required static friction coefficient FtMag / N when requiredMuValid is true (0 otherwise)";

  discrete Boolean contactLost(start = false, fixed = true)
    "Persistent latch set true on first crossing of N < -NTol";
  discrete Boolean slipTriggered(start = false, fixed = true)
    "Persistent latch set true on first crossing of tractionMargin < -FtTol (while checkTraction and N >= -NTol)";
  discrete Boolean exitedSurface(start = false, fixed = true)
    "Persistent latch set true on first exit from onSurface";
  discrete SI.Time tContactLost(start = -1.0, fixed = true)
    "Timestamp of first contact-loss crossing (-1 if never triggered)";
  discrete SI.Time tSlipTriggered(start = -1.0, fixed = true)
    "Timestamp of first traction-exhaustion crossing (-1 if never triggered)";
  discrete SI.Time tExitedSurface(start = -1.0, fixed = true)
    "Timestamp of first plane-patch exit (-1 if never triggered)";

  function compatibleSpin
    "Compute compatible world angular velocity w_0 of a sphere rolling without slip given center velocity and carrier material velocity at contact P"
    input SI.Velocity vCenter_0[3] "Sphere geometric center velocity in world frame [m/s]";
    input SI.Velocity vSurface_0[3] "Carrier material-point velocity at contact point P in world frame [m/s]";
    input Real n_0[3] "Outward plane normal direction in world frame (non-zero; normalized internally)";
    input SI.Radius radius "Sphere outer shell radius (> 0) [m]";
    input SI.AngularVelocity spinNormal = 0.0 "Desired absolute sphere spin component along +nHat [rad/s]";
    input SI.Velocity vTolCheck = 1e-6 "Tolerance for verifying compatible normal velocity [m/s]";
    output SI.AngularVelocity wSphere_0[3] "Compatible sphere world angular velocity [rad/s]";
  protected
    Real nNorm, nHat[3], dv[3], vNormErr;
  algorithm
    assert(radius > 0.0, "SpherePlaneRollingPort.compatibleSpin: radius must be strictly positive");
    nNorm := sqrt(n_0*n_0);
    assert(nNorm > 1e-12, "SpherePlaneRollingPort.compatibleSpin: normal direction n_0 must be non-zero");
    nHat := n_0 / nNorm;
    dv := vCenter_0 - vSurface_0;
    vNormErr := abs(dv*nHat);
    assert(vNormErr <= vTolCheck,
      "SpherePlaneRollingPort.compatibleSpin: normal velocity mismatch |(vCenter_0 - vSurface_0)*nHat| > vTolCheck (spin cannot cancel normal velocity)");
    wSphere_0 := spinNormal*nHat + cross(nHat, dv) / radius;
  end compatibleSpin;

  function compatibleCenterVelocity
    "Compute compatible world center velocity v_0 of a sphere rolling without slip given world spin and carrier material velocity at contact P"
    input SI.AngularVelocity wSphere_0[3] "Sphere angular velocity in world frame [rad/s]";
    input SI.Velocity vSurface_0[3] "Carrier material-point velocity at contact point P in world frame [m/s]";
    input Real n_0[3] "Outward plane normal direction in world frame (non-zero; normalized internally)";
    input SI.Radius radius "Sphere outer shell radius (> 0) [m]";
    output SI.Velocity vCenter_0[3] "Compatible sphere geometric center world velocity [m/s]";
  protected
    Real nNorm, nHat[3];
  algorithm
    assert(radius > 0.0, "SpherePlaneRollingPort.compatibleCenterVelocity: radius must be strictly positive");
    nNorm := sqrt(n_0*n_0);
    assert(nNorm > 1e-12, "SpherePlaneRollingPort.compatibleCenterVelocity: normal direction n_0 must be non-zero");
    nHat := n_0 / nNorm;
    vCenter_0 := vSurface_0 - cross(wSphere_0, -radius*nHat);
  end compatibleCenterVelocity;

protected
  function checkSpecValid
    input Plane.Spec sp;
    output Boolean ok;
  protected
    String msg;
  algorithm
    (ok, msg) := Plane.validate(sp);
    assert(ok, "SpherePlaneRollingPort: invalid Plane3D.Spec: " + msg);
  end checkSpecValid;

  final parameter Boolean specValidated = checkSpecValid(spec);
  final parameter Real cr_s[3] = cross(spec.e1, spec.e2);
  final parameter Real detG = cr_s*cr_s;
  final parameter Real crNorm = sqrt(detG);
  final parameter Real sideSign = if spec.side >= 0.0 then 1.0 else -1.0;
  final parameter Real n_s[3] = sideSign * cr_s / crNorm;
  final parameter Real e1Norm = sqrt(spec.e1*spec.e1);
  final parameter Real e2Norm = sqrt(spec.e2*spec.e2);
  final parameter Real t1_s[3] = spec.e1 / e1Norm;
  final parameter Real t2_s[3] = cross(n_s, t1_s);
  // Physical perpendicular edge margins mapped into unbounded (u, v) coordinates
  final parameter Real duTol = patchTol * e2Norm / crNorm;
  final parameter Real dvTol = patchTol * e1Norm / crNorm;

  Modelica.Blocks.Interfaces.BooleanInput regionValidInternal
    "Internal unconditional mirror of conditional regionValid connector";
  Real r0[3], rP_s[3], rP_inPlane[3], rP_0[3], rB_0[3];
  Real vP_sph_0[3], vP_surf_0[3], vRel_s[3];
  Real Ft_s[3], F_onSphere_s[3];
  Boolean inRectPatch;
  Boolean inCirclePatch;

initial equation
  assert(R > 0.0, "SpherePlaneRollingPort: R must be strictly positive");
  assert(mu >= 0.0, "SpherePlaneRollingPort: mu must be non-negative");
  assert(wNormal > 0.0, "SpherePlaneRollingPort: wNormal must be strictly positive");
  assert(kTan >= 0.0, "SpherePlaneRollingPort: kTan must be non-negative");
  assert(gTol >= 0.0 and vTol >= 0.0 and NTol >= 0.0 and FtTol >= 0.0 and patchTol >= 0.0,
    "SpherePlaneRollingPort: all tolerances must be non-negative");
  assert(not useCircularPatch or patchRadius > 0.0,
    "SpherePlaneRollingPort: patchRadius must be strictly positive when useCircularPatch = true");
  assert(abs(gap) <= gTol,
    "SpherePlaneRollingPort: initial gap incompatible with pure rolling (|gap| > gTol)");
  assert(abs(normalSpeed) <= vTol,
    "SpherePlaneRollingPort: initial normal speed incompatible with pure rolling (|normalSpeed| > vTol)");
  assert(slipSpeed <= vTol,
    "SpherePlaneRollingPort: initial tangential slip incompatible with pure rolling (slipSpeed > vTol; use compatibleSpin/compatibleCenterVelocity)");
  assert(onSurface,
    "SpherePlaneRollingPort: initial contact projection lies outside the plane patch");
  assert(N >= -NTol,
    "SpherePlaneRollingPort: initial normal load is tensile (N < -NTol)");
  assert(not checkTraction or tractionMargin >= -FtTol,
    "SpherePlaneRollingPort: initial tangential reaction exceeds Coulomb traction cone (|Ft| > mu*N + FtTol)");

equation
  connect(regionValid, regionValidInternal);
  if not useRegionInput then
    regionValidInternal = true;
  end if;

  // Sphere center and exact unbounded Plane3D projection in carrier frame
  c = Frames.resolve2(surface.R, sphere.r_0 - surface.r_0);
  r0 = c - spec.p0;
  u = (cross(r0, spec.e2)*cr_s)/detG;
  v = (cross(spec.e1, r0)*cr_s)/detG;
  gap = r0*n_s - R;
  normalSpeed = der(gap);

  // Coincident world contact point P (sphere.r_0 + rB_0 == surface.r_0 + rP_0 even at finite gap)
  rP_s = c - R*n_s;
  rP_inPlane = (rP_s - spec.p0) - ((rP_s - spec.p0)*n_s)*n_s;
  radialPos = sqrt(rP_inPlane*rP_inPlane);
  rP_0 = Frames.resolve1(surface.R, rP_s);
  rB_0 = -R*Frames.resolve1(surface.R, n_s);

  // Material-point relative velocity at P resolved in carrier frame (vRel_s*n_s == der(gap) identically)
  vP_sph_0 = der(sphere.r_0) + cross(Frames.angularVelocity1(sphere.R), rB_0);
  vP_surf_0 = der(surface.r_0) + cross(Frames.angularVelocity1(surface.R), rP_0);
  vRel_s = Frames.resolve2(surface.R, vP_sph_0 - vP_surf_0);
  u1 = vRel_s*t1_s;
  u2 = vRel_s*t2_s;
  slipSpeed = sqrt(u1*u1 + u2*u2);

  // Three acceleration-level sustained rolling constraint rows (differentiated in carrier frame)
  der(normalSpeed) + 2.0*wNormal*normalSpeed + wNormal*wNormal*gap = 0.0;
  der(u1) + kTan*u1 = 0.0;
  der(u2) + kTan*u2 = 0.0;

  // Reaction diagnostics and traction feasibility
  Ft_s = ft1*t1_s + ft2*t2_s;
  FtMag = sqrt(ft1*ft1 + ft2*ft2);
  Ft_0 = Frames.resolve1(surface.R, Ft_s);
  tractionMargin = mu*max(0.0, N) - FtMag;
  requiredMuValid = (N > NTol);
  requiredMu = if N > NTol then FtMag / N else 0.0;

  // Continuous event-generating patch-boundary relations (outside noEvent for exact localization)
  inRectPatch = (u >= spec.uMin - duTol) and (u <= spec.uMax + duTol)
            and (v >= spec.vMin - dvTol) and (v <= spec.vMax + dvTol);
  inCirclePatch = if useCircularPatch then (radialPos <= patchRadius + patchTol) else true;
  onSurface = inRectPatch and inCirclePatch and regionValidInternal;

  // Runtime validity guards: persistent first-crossing latches + optional clean termination
  when N < -NTol then
    tContactLost = if not pre(contactLost) then time else pre(tContactLost);
    contactLost = true;
    if stopOnContactLoss then
      terminate("SpherePlaneRollingPort: contact lost (N < -NTol); pure rolling ended");
    end if;
  end when;

  when checkTraction and (N >= -NTol) and (tractionMargin < -FtTol) then
    tSlipTriggered = if not pre(slipTriggered) then time else pre(tSlipTriggered);
    slipTriggered = true;
    if stopOnSlip then
      terminate("SpherePlaneRollingPort: traction exhausted (|Ft| > mu*N + FtTol); incipient slip reached");
    end if;
  end when;

  when not onSurface then
    tExitedSurface = if not pre(exitedSurface) then time else pre(tExitedSurface);
    exitedSurface = true;
    if stopOnExit then
      terminate("SpherePlaneRollingPort: sphere exited plane patch");
    end if;
  end when;

  // Equal-and-opposite work-conjugate 3-D wrenches at shared point P (zero normal spin torque)
  F_onSphere_s = N*n_s + Ft_s;
  F_onSphere_0 = Frames.resolve1(surface.R, F_onSphere_s);
  sphere.f = Frames.resolve2(sphere.R, -F_onSphere_0);
  sphere.t = Frames.resolve2(sphere.R, -cross(rB_0, F_onSphere_0));
  surface.f = F_onSphere_s;
  surface.t = cross(rP_s, F_onSphere_s);

  annotation(
    Documentation(info = "<html>
<p>Self-contained 3-D exact pure-rolling contact port between a rigid spherical outer shell
(radius <code>R</code>, centered at connector <code>sphere</code>) and a rigid plane carried by
<code>surface</code> (stationary, translating, rotating, or 3-D precessing). Designed for
<b>sustained, initially compatible pure rolling</b> without regularized-friction creep pumping.</p>
<p><b>Constraints:</b> enforces three acceleration-level rows in the carrier frame:
critically damped normal contact (<code>der(normalSpeed) + 2*wNormal*normalSpeed + wNormal^2*gap = 0</code>)
and two stabilized nonholonomic tangential rolling rows (<code>der(u1) + kTan*u1 = 0</code>,
<code>der(u2) + kTan*u2 = 0</code>). Differentiating <code>u1, u2</code> after resolving
relative material velocity in the carrier frame automatically captures carrier translation,
rotation, precession, and moving-contact transport terms. Normal pivot spin is free
(zero normal contact torque).</p>
<p><b>Guards &amp; ideal unlimited-traction mode:</b> fails closed at <code>t = 0</code> on
incompatible gap, normal speed, slip speed, off-patch placement, tensile normal load, or
excess initial traction. During runtime, monitors contact loss (<code>N &lt; -NTol</code>),
Coulomb traction feasibility (<code>mu*max(0, N) - FtMag &lt; -FtTol</code> when
<code>checkTraction = true</code>), and patch exit (<code>not onSurface</code>; physical
perpendicular edge margin <code>patchTol</code> mapped to unbounded <code>(u, v)</code>,
distinct from <code>Plane3D.project</code>'s basis-scaled tie margin). Set
<code>checkTraction = false</code> for ideal unlimited-traction investigations, or disable
individual <code>stopOn*</code> flags to inspect bilateral reaction demands past a guard
crossing (first crossing latches and timestamps remain recorded). <code>requiredMu</code> is
physically meaningful only when <code>requiredMuValid</code> (<code>N &gt; NTol</code>) is true.</p>
<p><b>Scope:</b> general 3-D stick-slip transitions and curved surfaces remain out of scope;
use <code>SphereSurfacePort</code> for sliding, impacts, or curved <code>BaseSurface3D</code>
tracks.</p>
</html>"));
end SpherePlaneRollingPort;
