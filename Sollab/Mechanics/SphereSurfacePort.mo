within Sollab.Mechanics;
model SphereSurfacePort
  "General 3-D sphere-to-surface contact port backed by a replaceable Geometry.BaseSurface3D provider with shared 1-D normal flange and optional gated isotropic 2-D regularized friction"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import T = Modelica.Mechanics.Translational;
  import G = Sollab.Mechanics.Geometry;
  import GT = Sollab.Mechanics.Geometry.Types;

  replaceable package Geom = G.Plane3D constrainedby G.BaseSurface3D
    "Spatial C^2 oriented surface geometry family (Plane3D, Paraboloid3D, CircularArcFlank3D)";
  parameter Geom.Spec spec = Geom.Spec() "Canonical surface geometry specification in carrier-local metres";
  parameter SI.Radius R(min = 0) = 0.1 "Sphere radius (0 for a point mass)";
  parameter SI.Length loadMargin(min = 0) = 0.01 "Acquisition margin added to R for loaded-contact ambiguity detection";
  parameter Real mu(min = 0) = 0.0 "Isotropic Coulomb friction coefficient in tangent plane (0 = frictionless)";
  parameter SI.Velocity vReg(min = 1e-12) = 1e-3 "Regularisation speed for isotropic 2-D tangent-plane Coulomb vector (vReg > 0; static traction fraction rho < 1 creeps at v = vReg*rho/sqrt(1 - rho^2))";
  parameter Boolean useFnInput = false "= true: drive tangent friction from external fn input (wire stop.fn so UnilateralStop1D.frictionInImpact governs impact friction); = false: automatic mode (always-on impact friction driven by actualNormalLoad)" annotation(Evaluate = true);
  parameter Boolean failOnAmbiguous = true "Retained diagnostic flag (loaded singular/ambiguous and any UNRESOLVED query always fail closed)";

  MB.Interfaces.Frame_a surface "Surface carrier frame (may translate and rotate freely in 3-D)";
  MB.Interfaces.Frame_b sphere "Sphere centre frame";
  T.Interfaces.Flange_b normal "s = gap = d - R on exact branch (positive constant on certified unloaded singular branch); force on sphere = +normal.f along outward unit normal";
  Modelica.Blocks.Interfaces.BooleanOutput available "True when the query is QUALIFIED (interior or periodic seam); connect to stop.available with useAvailable = true";
  Modelica.Blocks.Interfaces.RealInput fn(unit = "N") if useFnInput "External compressive normal load from stop.fn (must vanish in flight and not exceed actualNormalLoad)";

  GT.SurfaceQueryResult qr "Full certified surface query result (foot, normal, dist, d, tanResidual, condMargin, status)";
  Boolean exactBranch "True on QUALIFIED/OFF_SPAN exact-derivative branches; false only on certified unloaded AMBIGUOUS/DEGENERATE points";
  SI.Position gap "Signed normal clearance d - R on exactBranch, or positive inactive constant loadMargin + 1 when separated at an unloaded singularity";
  SI.Velocity normalSpeed = der(gap);
  SI.Force actualNormalLoad "Actual transmitted compressive normal load max(0, normal.f)";
  SI.Force frictionLoad "Compressive load driving tangent-plane friction (fn when useFnInput = true, else actualNormalLoad; zero on inactive branch)";
  SI.Force N = frictionLoad "Alias for frictionLoad (normal load driving tangent friction)";
  SI.Force FtMag "Magnitude of isotropic tangent-plane friction force";
  SI.Power lossPower "Instantaneous tangent friction dissipation (>= 0; zero during frictionless impacts)";
  SI.Energy heat(start = 0, fixed = true) "Accumulated tangent friction heat dissipation (>= 0; held when frictionLoad == 0)";

  function isotropicCoulomb2D "Pure isotropic 2-D tangent-plane regularized Coulomb friction law"
    input Real N_load;
    input Real vTan[3];
    input Real muCoeff;
    input Real vRegSpeed;
    output Real Ft[3];
    output Real FtNorm;
    output Real pLoss;
  protected
    Real v2, sReg;
  algorithm
    if muCoeff <= 0.0 or N_load <= 0.0 then
      Ft := {0.0, 0.0, 0.0};
      FtNorm := 0.0;
      pLoss := 0.0;
    else
      v2 := vTan*vTan;
      sReg := sqrt(v2 + vRegSpeed*vRegSpeed);
      Ft := -(muCoeff*N_load/sReg)*vTan;
      FtNorm := muCoeff*N_load*sqrt(v2)/sReg;
      pLoss := -(Ft*vTan);
    end if;
  end isotropicCoulomb2D;

protected
  Modelica.Blocks.Interfaces.RealInput fnInternal(unit = "N") "External fn when useFnInput = true, else actualNormalLoad";
  Real c[3];
  Real rP_s[3], rP_0[3], rB_0[3];
  Real vP_sphere_0[3], vP_surface_0[3], vRel_s[3], vTan[3];
  Real Ft[3], F_onSphere_s[3], F_onSphere_0[3];
  Boolean loadedInvalid;
  Boolean unresolvedQuery;
  discrete Boolean invalidInactiveTransition(start = false, fixed = true);
  Real availSign "Real +/-1 indicator so OMC/DASSL generates exact state-event zero-crossings on availability transitions";
  Real exactSign "Real +/-1 indicator for explicit state events between exact geometry and certified unloaded inactive branch";
  function statusToSign
    input GT.Status st;
    output Real s;
  algorithm
    s := if st == GT.Status.QUALIFIED then 1.0 else -1.0;
  end statusToSign;
  function statusToExactSign
    input GT.Status st;
    output Real s;
  algorithm
    s := if st == GT.Status.QUALIFIED or st == GT.Status.OFF_SPAN then 1.0 else -1.0;
  end statusToExactSign;
  function checkSpecValid
    input Geom.Spec sp;
    output Boolean ok;
  protected
    String msg;
  algorithm
    (ok, msg) := Geom.validate(sp);
    assert(ok, "SphereSurfacePort: invalid geometry specification: " + msg);
  end checkSpecValid;
  final parameter Boolean specValidated = checkSpecValid(spec);
initial equation
  assert(vReg > 0.0, "SphereSurfacePort: vReg must be strictly positive");
equation
  connect(fn, fnInternal);
  if not useFnInput then
    fnInternal = actualNormalLoad;
  end if;

  c = Frames.resolve2(surface.R, sphere.r_0 - surface.r_0);
  qr = Geom.project(spec, c, R, loadMargin);
  availSign = statusToSign(qr.status);
  available = (availSign >= 0.0);
  exactSign = statusToExactSign(qr.status);
  exactBranch = (exactSign >= 0.0);

  // UNRESOLVED never certifies separation; AMBIGUOUS/DEGENERATE fails closed unless strictly separated on the FREE side
  // (signed d > R + loadMargin, unsigned dist > R + loadMargin, secondDist > R + loadMargin) and entering from gap > 0.
  unresolvedQuery = (qr.status == GT.Status.UNRESOLVED);
  loadedInvalid = (qr.status == GT.Status.AMBIGUOUS or qr.status == GT.Status.DEGENERATE)
                  and (qr.d <= R + loadMargin or qr.dist <= R + loadMargin or qr.secondDist <= R + loadMargin);
  when not exactBranch and pre(exactBranch) then
    invalidInactiveTransition = pre(invalidInactiveTransition) or (pre(gap) <= 0.0);
  end when;
  assert(not unresolvedQuery,
    "SphereSurfacePort: UNRESOLVED geometry query (root isolation incomplete; cannot certify separation or contact)");
  assert(not loadedInvalid,
    "SphereSurfacePort: ambiguous or degenerate potentially loaded contact (split opposing flanks into separate features or verify radius/curvature)");
  assert(not invalidInactiveTransition,
    "SphereSurfacePort: refused transition from non-positive signed gap (gap <= 0) onto inactive singular/ambiguous branch");
  assert(exactBranch or abs(normal.f) <= 1e-9,
    "SphereSurfacePort: nonzero normal load on inactive singular/ambiguous branch (connect port.available to stop.available with useAvailable = true)");

  // Exact contact coordinate on QUALIFIED/OFF_SPAN; mutually consistent force-free constant (der = 0, der2 = 0)
  // on certified unloaded AMBIGUOUS/DEGENERATE points so BaseSurface3D exact derivatives are never evaluated at focal singularities.
  gap = if exactBranch then Geom.signedDist(spec, c) - R else loadMargin + 1.0;
  normal.s = gap;

  // Shared spatial contact point P = c - R*n in carrier-local frame
  rP_s = c - R*qr.n;
  rP_0 = Frames.resolve1(surface.R, rP_s);
  rB_0 = -R*Frames.resolve1(surface.R, qr.n);

  // Objective relative velocity of material points at P projected onto the tangent plane
  vP_sphere_0 = der(sphere.r_0) + cross(Frames.angularVelocity1(sphere.R), rB_0);
  vP_surface_0 = der(surface.r_0) + cross(Frames.angularVelocity1(surface.R), rP_0);
  vRel_s = Frames.resolve2(surface.R, vP_sphere_0 - vP_surface_0);
  vTan = vRel_s - (vRel_s*qr.n)*qr.n;

  actualNormalLoad = max(0.0, normal.f);
  assert(not useFnInput or (fnInternal >= -1e-6 and fnInternal <= actualNormalLoad + max(1e-6, 1e-6*actualNormalLoad)),
    "SphereSurfacePort: external fn must vanish in flight (>= 0) and must not exceed actual compressive normal load");
  frictionLoad = if exactBranch then max(0.0, fnInternal) else 0.0;
  (Ft, FtMag, lossPower) = isotropicCoulomb2D(frictionLoad, vTan, mu, vReg);
  der(heat) = lossPower;

  // Equal-and-opposite spatial wrenches at shared point P (exact 3-D linear & angular momentum conservation)
  F_onSphere_s = normal.f*qr.n + Ft;
  F_onSphere_0 = Frames.resolve1(surface.R, F_onSphere_s);
  sphere.f = Frames.resolve2(sphere.R, -F_onSphere_0);
  sphere.t = Frames.resolve2(sphere.R, -cross(rB_0, F_onSphere_0));
  surface.f = F_onSphere_s;
  surface.t = cross(rP_s, F_onSphere_s);

  annotation(
    Documentation(info = "<html>
<p>General 3-D sphere-to-surface contact port backed by any
<code>Sollab.Mechanics.Geometry.BaseSurface3D</code> family (<code>Plane3D</code>,
<code>Paraboloid3D</code>, <code>CircularArcFlank3D</code>). Shares Sollab's standard 1-D
<code>normal</code> flange via exact Weingarten second derivatives (compatible with both
<code>UnilateralStop1D</code> and <code>CompliantStop1D</code>) and includes optional isotropic
2-D regularized Coulomb friction (creeps at <code>vReg*rho/sqrt(1 - rho^2)</code>; no exact
3-D sticking branch).</p>
<p><b>Impact-friction contract:</b> set <code>useFnInput = true</code> and connect
<code>stop.fn</code> to <code>port.fn</code> whenever coupling with <code>UnilateralStop1D</code>
(and recommended for all frictional assemblies) so <code>UnilateralStop1D.frictionInImpact</code>
governs whether friction acts during impacts; <code>heat</code> is held (<code>der(heat) = 0</code>)
during frictionless impacts. Automatic mode (<code>useFnInput = false</code>) applies always-on
friction from <code>actualNormalLoad = max(0, normal.f)</code> regardless of a connected rigid
stop's <code>frictionInImpact</code> flag.</p>
<p>Unloaded certified focal/medial-axis singularities (requiring free-side signed clearance
<code>d &gt; R + loadMargin</code>, <code>dist &gt; R + loadMargin</code>,
<code>secondDist &gt; R + loadMargin</code>, and <code>pre(gap) &gt; 0</code> on transitions)
transition via explicit state events to a mutually consistent force-free inactive coordinate;
any <code>UNRESOLVED</code> or potentially loaded/compressed singular or ambiguous query fails closed.</p>
</html>"));
end SphereSurfacePort;
