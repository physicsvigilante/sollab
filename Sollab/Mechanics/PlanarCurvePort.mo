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
  parameter Boolean failOnAmbiguous = true "= true: fail closed via assert on ambiguous, degenerate, or unresolved potentially loaded contacts";

  PM.Interfaces.Frame_a track "Track carrier frame (may translate and rotate freely)";
  PM.Interfaces.Frame_b disk "Disk centre frame";
  T.Interfaces.Flange_b normal "s = gap = d - R; force on disk = +normal.f along outward unit normal";
  T.Interfaces.Flange_b tangent "der(s) = material slip at shared point P = c - R*n; force on disk = +tangent.f along unit tangent";
  Modelica.Blocks.Interfaces.BooleanOutput available "True when the query is QUALIFIED (interior or periodic seam); connect to stop.available";

  GT.CurveQueryResult qr "Full certified geometry query result (foot, normal, dist, d, kappa, condMargin, status)";
  SI.Position gap "Signed normal clearance d - R";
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
  Real availSign "Real +/-1 indicator so OMC/DASSL generates exact state-event zero-crossings on availability transitions";
  function statusToSign
    input GT.Status st;
    output Real s;
  algorithm
    s := if st == GT.Status.QUALIFIED then 1.0 else -1.0;
  end statusToSign;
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
  gap = Geom.signedDist(spec, {cx, cy}) - R;
  normal.s = gap;
  availSign = statusToSign(qr.status);
  available = (availSign >= 0.0);

  loadedInvalid = (qr.status == GT.Status.AMBIGUOUS or qr.status == GT.Status.DEGENERATE or qr.status == GT.Status.UNRESOLVED)
                  and (qr.dist <= R + loadMargin or qr.secondDist <= R + loadMargin);
  assert(not failOnAmbiguous or not loadedInvalid,
    "PlanarCurvePort: ambiguous, degenerate, or unresolved potentially loaded contact (split opposing walls into separate features or verify radius/curvature)");

  // Exact material-point slip velocity at shared contact point P = c - R*n (differentiable for MSL Brake stick/slip)
  der(slip) = tangentSpeed(spec, {cx, cy}, {der(cx), der(cy)}) + spec.side*R*(der(disk.phi) - der(track.phi));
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
<code>CompliantStop1D</code>), <code>tangent</code> slip flange (compatible with MSL
<code>Brake</code>), and fail-closed <code>available</code> status.</p>
</html>"));
end PlanarCurvePort;
