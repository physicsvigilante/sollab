within Sollab.Mechanics;
model PlanarCurvePort
  "General C^2 planar curved-track contact port backed by a replaceable Geometry.BaseCurve2D provider"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import G = Sollab.Mechanics.Geometry;
  import GT = Sollab.Mechanics.Geometry.Types;

  replaceable package Geom = G.Line2D constrainedby G.BaseCurve2D
    "Planar C^2 oriented curve geometry family (Line2D, Circle2D, CubicSpline2D)";
  parameter Geom.Spec spec = Geom.Spec() "Canonical curve geometry specification in track-local metres";
  parameter SI.Radius R(min = 0) = 0.1 "Disk radius (0 for a point mass)";
  parameter SI.Length loadMargin(min = 0) = 0.01 "Acquisition margin added to R for loaded-contact ambiguity detection";
  parameter Boolean failOnAmbiguous = true "Retained diagnostic flag (loaded singular/ambiguous and any UNRESOLVED query always fail closed)";

  PM.Interfaces.Frame_a track "Track carrier frame (may translate and rotate freely)";
  PM.Interfaces.Frame_b disk "Disk centre frame";
  T.Interfaces.Flange_b normal "s = gap = d - R on exact branch (positive constant on certified unloaded singular branch); force on disk = +normal.f along outward unit normal";
  T.Interfaces.Flange_b tangent "der(s) = material slip at shared point P = c - R*n; force on disk = +tangent.f along unit tangent";
  Modelica.Blocks.Interfaces.BooleanOutput available "True when the query is QUALIFIED (interior or periodic seam); connect to stop.available with useAvailable = true";

  GT.CurveQueryResult qr "Full certified geometry query result (foot, normal, dist, d, kappa, condMargin, status)";
  Boolean exactBranch "True on QUALIFIED/OFF_SPAN exact-derivative branches; false only on certified unloaded AMBIGUOUS/DEGENERATE points";
  SI.Position gap "Signed normal clearance d - R on exactBranch, or positive inactive constant loadMargin + 1 when separated at an unloaded singularity";
  SI.Velocity normalSpeed = der(gap);
  SI.Position slip(start = 0, fixed = true) "Accumulated material-point slip along curve tangent";
  SI.Velocity slipSpeed = der(slip);
protected
  Real cphi = cos(track.phi);
  Real sphi = sin(track.phi);
  // Inline coordinate differences (preserves default-backend Pantelides compatibility on multi-loop contact graphs)
  SI.Position cx = cphi*(disk.x - track.x) + sphi*(disk.y - track.y);
  SI.Position cy = -sphi*(disk.x - track.x) + cphi*(disk.y - track.y);
  Real nWx = cphi*qr.n[1] - sphi*qr.n[2];
  Real nWy = sphi*qr.n[1] + cphi*qr.n[2];
  Real tWx = cphi*qr.t[1] - sphi*qr.t[2];
  Real tWy = sphi*qr.t[1] + cphi*qr.t[2];
  // Shared contact application point P = c - R*n in track-local coordinates
  SI.Position px = cx - R*qr.n[1];
  SI.Position py = cy - R*qr.n[2];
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
  function tangentSpeed "Exact tangential centre velocity dc.t with analytic Frenet derivative for MSL Brake index reduction"
    input Geom.Spec sp;
    input Real c[2];
    input Real dc[2];
    output Real vt;
  protected
    GT.CurveQueryResult q;
  algorithm
    q := Geom.project(sp, c, 0.0, 0.0);
    vt := q.t[1]*dc[1] + q.t[2]*dc[2];
    annotation(derivative(zeroDerivative = sp) = tangentSpeed_der);
  end tangentSpeed;
  function tangentSpeed_der "Exact first differential of dc.t: ddc.t + (kappa/(1 - kappa*d))*(t.der_c)*(n.dc)"
    input Geom.Spec sp;
    input Real c[2];
    input Real dc[2];
    input Real der_c[2];
    input Real der_dc[2];
    output Real dvt;
  protected
    GT.CurveQueryResult q;
    Real vt_c, vn_dc;
  algorithm
    q := Geom.project(sp, c, 0.0, 0.0);
    vt_c := q.t[1]*der_c[1] + q.t[2]*der_c[2];
    vn_dc := q.n[1]*dc[1] + q.n[2]*dc[2];
    if q.status == GT.Status.QUALIFIED and abs(q.condMargin) > 1e-12 then
      dvt := q.t[1]*der_dc[1] + q.t[2]*der_dc[2] + (q.kappa/q.condMargin)*vt_c*vn_dc;
    else
      dvt := q.t[1]*der_dc[1] + q.t[2]*der_dc[2];
    end if;
  end tangentSpeed_der;
  function checkSpecValid
    input Geom.Spec sp;
    output Boolean ok;
  protected
    String msg;
  algorithm
    (ok, msg) := Geom.validate(sp);
    assert(ok, "PlanarCurvePort: invalid geometry specification: " + msg);
  end checkSpecValid;
  final parameter Boolean specValidated = checkSpecValid(spec);
equation
  qr = Geom.project(spec, {cx, cy}, R, loadMargin);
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
    "PlanarCurvePort: UNRESOLVED geometry query (root isolation incomplete; cannot certify separation or contact)");
  assert(not loadedInvalid,
    "PlanarCurvePort: ambiguous or degenerate potentially loaded contact (split opposing walls into separate features or verify radius/curvature)");
  assert(not invalidInactiveTransition,
    "PlanarCurvePort: refused transition from non-positive signed gap (gap <= 0) onto inactive singular/ambiguous branch");
  assert(exactBranch or (abs(normal.f) <= 1e-9 and abs(tangent.f) <= 1e-9),
    "PlanarCurvePort: nonzero load on inactive singular/ambiguous branch (connect port.available to stop.available with useAvailable = true)");

  // Exact contact coordinate on QUALIFIED/OFF_SPAN; mutually consistent force-free constant (der = 0, der2 = 0)
  // on certified unloaded AMBIGUOUS/DEGENERATE points so BaseCurve2D exact derivatives are never evaluated at focal singularities.
  gap = if exactBranch then Geom.signedDist(spec, {cx, cy}) - R else loadMargin + 1.0;
  normal.s = gap;

  // Exact material-point slip velocity at shared contact point P = c - R*n (differentiable for MSL Brake stick/slip)
  der(slip) = if exactBranch then
    tangentSpeed(spec, {cx, cy}, {der(cx), der(cy)}) + spec.side*R*(der(disk.phi) - der(track.phi))
  else 0.0;
  tangent.s = slip;

  // Equal-and-opposite wrenches applied at shared point P (exact linear/angular momentum and zero spurious port power)
  disk.fx = -(normal.f*nWx + tangent.f*tWx);
  disk.fy = -(normal.f*nWy + tangent.f*tWy);
  disk.t = -spec.side*R*tangent.f;
  track.fx = -disk.fx;
  track.fy = -disk.fy;
  track.t = px*(normal.f*qr.n[2] + tangent.f*qr.t[2]) - py*(normal.f*qr.n[1] + tangent.f*qr.t[1]);

  annotation(
    Documentation(info = "<html>
<p>General planar C<sup>2</sup> curved-track contact port backed by any
<code>Sollab.Mechanics.Geometry.BaseCurve2D</code> family (<code>Line2D</code>,
<code>Circle2D</code>, <code>CubicSpline2D</code>). Exposes Sollab's standard 1-D
<code>normal</code> flange (compatible with <code>UnilateralStop1D</code> and
<code>CompliantStop1D</code>), differentiable <code>tangent</code> slip flange (compatible with MSL
<code>Brake</code>), and zero-crossing <code>available</code> status.</p>
<p>Unloaded certified focal/medial-axis singularities (<code>AMBIGUOUS</code>/<code>DEGENERATE</code>
with certified free-side signed clearance <code>d &gt; R + loadMargin</code>,
<code>dist &gt; R + loadMargin</code>, <code>secondDist &gt; R + loadMargin</code>, and
<code>pre(gap) &gt; 0</code> on any transition from an exact branch) transition
via explicit state events to a mutually consistent force-free inactive coordinate without invoking
singular derivatives on <code>BaseCurve2D</code>. Any <code>UNRESOLVED</code> query or potentially
loaded / compressed singular or ambiguous query fails closed.</p>
</html>"));
end PlanarCurvePort;
