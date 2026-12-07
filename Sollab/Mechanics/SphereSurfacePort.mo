within Sollab.Mechanics;
model SphereSurfacePort
  "General 3-D sphere-to-surface contact port backed by a replaceable Geometry.BaseSurface3D provider with shared 1-D normal flange and optional isotropic 2-D regularized friction"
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
  parameter Boolean failOnAmbiguous = true "= true: fail closed via assert on ambiguous, degenerate, or unresolved potentially loaded contacts";

  MB.Interfaces.Frame_a surface "Surface carrier frame (may translate and rotate freely in 3-D)";
  MB.Interfaces.Frame_b sphere "Sphere centre frame";
  T.Interfaces.Flange_b normal "s = gap = d - R; force on sphere = +normal.f along outward unit normal (connect UnilateralStop1D or CompliantStop1D)";
  Modelica.Blocks.Interfaces.BooleanOutput available "True when the query is QUALIFIED (interior or periodic seam); connect to stop.available";

  GT.SurfaceQueryResult qr "Full certified surface query result (foot, normal, dist, d, tanResidual, condMargin, status)";
  SI.Position gap "Signed normal clearance d - R";
  SI.Velocity normalSpeed = der(gap);
  SI.Force N "Transmitted compressive normal load max(0, normal.f) driving tangent friction";
  SI.Force FtMag "Magnitude of isotropic tangent-plane friction force";
  SI.Power lossPower "Instantaneous tangent friction dissipation (>= 0)";
  SI.Energy heat(start = 0, fixed = true) "Accumulated tangent friction heat dissipation (>= 0)";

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
  Real c[3];
  Real rP_s[3], rP_0[3], rB_0[3];
  Real vP_sphere_0[3], vP_surface_0[3], vRel_s[3], vTan[3];
  Real Ft[3], F_onSphere_s[3], F_onSphere_0[3];
  Boolean loadedInvalid;
  Real availSign "Real +/-1 indicator so OMC/DASSL generates exact state-event zero-crossings on availability transitions";
  function statusToSign
    input GT.Status st;
    output Real s;
  algorithm
    s := if st == GT.Status.QUALIFIED then 1.0 else -1.0;
  end statusToSign;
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
  c = Frames.resolve2(surface.R, sphere.r_0 - surface.r_0);
  qr = Geom.project(spec, c, R, loadMargin);
  gap = Geom.signedDist(spec, c) - R;
  normal.s = gap;
  availSign = statusToSign(qr.status);
  available = (availSign >= 0.0);

  loadedInvalid = (qr.status == GT.Status.AMBIGUOUS or qr.status == GT.Status.DEGENERATE or qr.status == GT.Status.UNRESOLVED)
                  and (qr.dist <= R + loadMargin or qr.secondDist <= R + loadMargin);
  assert(not failOnAmbiguous or not loadedInvalid,
    "SphereSurfacePort: ambiguous, degenerate, or unresolved potentially loaded contact (split opposing flanks into separate features or verify radius/curvature)");

  // Shared spatial contact point P = c - R*n in carrier-local frame
  rP_s = c - R*qr.n;
  rP_0 = Frames.resolve1(surface.R, rP_s);
  rB_0 = -R*Frames.resolve1(surface.R, qr.n);

  // Objective relative velocity of material points at P projected onto the tangent plane
  vP_sphere_0 = der(sphere.r_0) + cross(Frames.angularVelocity1(sphere.R), rB_0);
  vP_surface_0 = der(surface.r_0) + cross(Frames.angularVelocity1(surface.R), rP_0);
  vRel_s = Frames.resolve2(surface.R, vP_sphere_0 - vP_surface_0);
  vTan = vRel_s - (vRel_s*qr.n)*qr.n;

  N = max(0.0, normal.f);
  (Ft, FtMag, lossPower) = isotropicCoulomb2D(N, vTan, mu, vReg);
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
2-D regularized Coulomb friction driven by the actual transmitted compressive normal load.</p>
</html>"));
end SphereSurfacePort;
