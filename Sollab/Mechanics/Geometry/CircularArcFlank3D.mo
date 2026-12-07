within Sollab.Mechanics.Geometry;
package CircularArcFlank3D
  "Exact analytic circular-arc swept V-groove flank S(u, v) = p0 + (Rc + radialSign*v*cos(alpha))*(cos(u)*e1 + sin(u)*e2) + (v*sin(alpha))*e3"
  extends BaseSurface3D;
  import T = Sollab.Mechanics.Geometry.Types;

  redeclare record Spec "Analytic circular-arc ruled flank specification in a right-handed orthonormal frame (e1, e2, e3)"
    Real p0[3] = {0.0, 0.0, 0.0} "Arc centre origin in carrier frame [m]";
    Real e1[3] = {1.0, 0.0, 0.0} "Unit vector along u = 0 meridian";
    Real e2[3] = {0.0, 1.0, 0.0} "Unit vector along u = pi/2 meridian";
    Real e3[3] = {0.0, 0.0, 1.0} "Unit revolution axis e1 x e2";
    Real Rc = 1.0 "Centreline radius (> 0) [m]";
    Real radialSign = 1.0 "+1: outer flank (rho increases with v); -1: inner flank (rho decreases with v)";
    Real alpha = 0.6 "Flank inclination angle from horizontal (-pi/2 < alpha < pi/2) [rad]";
    Real uMin = 0.0 "Start azimuth [rad]";
    Real uMax = Modelica.Constants.pi "End azimuth [rad]";
    Real vMin = 0.0 "Lower flank generator coordinate [m]";
    Real vMax = 0.5 "Upper flank generator coordinate [m]";
    Real side = 1.0 "+1: free normal aligns with +(Su x Sv); -1: -(Su x Sv)";
    Boolean periodicU = false "True when uMax - uMin == 2*pi (closed circular ring flank)";
    Boolean periodicV = false "Generator direction v is open";
    Real regTol = 1e-12;
    Real condTol = 1e-6;
    Real tieTol = 1e-9;
  end Spec;

  redeclare function validate
    input Spec spec;
    output Boolean ok;
    output String message;
  protected
    constant Real TWO_PI = 2.0*Modelica.Constants.pi;
    Real spanU = spec.uMax - spec.uMin;
    Real ca = cos(spec.alpha);
    Real rho0 = spec.Rc + spec.radialSign*spec.vMin*ca;
    Real rho1 = spec.Rc + spec.radialSign*spec.vMax*ca;
    Real e1xe2[3];
  algorithm
    e1xe2 := cross(spec.e1, spec.e2);
    if spec.periodicV then
      ok := false;
      message := "CircularArcFlank3D cannot be periodic in v";
    elseif spec.Rc <= spec.regTol then
      ok := false;
      message := "CircularArcFlank3D requires Rc > regTol";
    elseif abs(abs(spec.radialSign) - 1.0) > 1e-12 then
      ok := false;
      message := "CircularArcFlank3D requires radialSign in {-1, +1}";
    elseif abs(abs(spec.side) - 1.0) > 1e-12 then
      ok := false;
      message := "CircularArcFlank3D requires side in {-1, +1}";
    elseif abs(spec.alpha) >= 0.5*Modelica.Constants.pi - 1e-9 then
      ok := false;
      message := "CircularArcFlank3D requires |alpha| < pi/2";
    elseif spanU <= 1e-12 or spanU > TWO_PI + 1e-9 then
      ok := false;
      message := "CircularArcFlank3D requires 0 < uMax - uMin <= 2*pi";
    elseif spec.periodicU and abs(spanU - TWO_PI) > 1e-9 then
      ok := false;
      message := "CircularArcFlank3D with periodicU=true requires uMax - uMin == 2*pi";
    elseif spec.vMax <= spec.vMin then
      ok := false;
      message := "CircularArcFlank3D requires vMax > vMin";
    elseif min(rho0, rho1) <= spec.regTol then
      ok := false;
      message := "CircularArcFlank3D flank radius rho(v) <= regTol (crosses revolution axis)";
    elseif abs(spec.e1*spec.e1 - 1.0) > 1e-9 or abs(spec.e2*spec.e2 - 1.0) > 1e-9 or abs(spec.e3*spec.e3 - 1.0) > 1e-9
           or abs(spec.e1*spec.e2) > 1e-9 or sqrt((e1xe2 - spec.e3)*(e1xe2 - spec.e3)) > 1e-9 then
      ok := false;
      message := "CircularArcFlank3D requires right-handed orthonormal (e1, e2, e3)";
    else
      ok := true;
      message := "";
    end if;
  end validate;

  redeclare function eval
    input Spec spec;
    input Real u;
    input Real v;
    output Real S[3];
    output Real Su[3];
    output Real Sv[3];
    output Real Suu[3];
    output Real Suv[3];
    output Real Svv[3];
  protected
    Real ca = cos(spec.alpha);
    Real sa = sin(spec.alpha);
    Real cu = cos(u);
    Real su = sin(u);
    Real rho = spec.Rc + spec.radialSign*v*ca;
    Real er[3] = cu*spec.e1 + su*spec.e2;
    Real et[3] = -su*spec.e1 + cu*spec.e2;
  algorithm
    S := spec.p0 + rho*er + (v*sa)*spec.e3;
    Su := rho*et;
    Sv := (spec.radialSign*ca)*er + sa*spec.e3;
    Suu := -rho*er;
    Suv := (spec.radialSign*ca)*et;
    Svv := {0.0, 0.0, 0.0};
  end eval;

  redeclare function openExtension_der2
    "Exact second derivative on an open boundary of CircularArcFlank3D:
     On a clamped v-lip (v = vMin or vMax) with free azimuthal motion in u = atan2(yc, xc),
     d = (c - q).n contains side*sin(alpha)*rho_c, whose second derivative is n.c_ddot + side*sin(alpha)*v_theta^2/rho_c!
     On a clamped u-end (constant meridian normal), d_ddot = n.c_ddot."
    input Spec spec;
    input T.SurfaceQueryResult res;
    input Real c[3];
    input Real dc[3];
    input Real ddc[3];
    output Real ddd;
  protected
    Real r0[3] = c - spec.p0;
    Real xc = r0*spec.e1;
    Real yc = r0*spec.e2;
    Real rhoC = sqrt(xc*xc + yc*yc);
    Real cu, su, vTheta;
    Boolean vClamped, uInterior;
    Real angTol;
  algorithm
    vClamped := abs(res.v - spec.vMin) <= 1e-12 or abs(res.v - spec.vMax) <= 1e-12;
    angTol := 1e-9/max(spec.Rc, 1e-6);
    uInterior := spec.periodicU or (res.u > spec.uMin + angTol and res.u < spec.uMax - angTol);

    if vClamped and uInterior and rhoC > spec.regTol then
      cu := cos(res.u);
      su := sin(res.u);
      // Azimuthal velocity of c in carrier-local frame along e_theta = -sin(u)*e1 + cos(u)*e2
      vTheta := dc*(-su*spec.e1 + cu*spec.e2);
      ddd := res.n*ddc + spec.side*sin(spec.alpha)*(vTheta*vTheta)/rhoC;
    else
      // Constant-meridian open end (u = uMin or uMax) => normal n(u) is constant along the ray
      ddd := res.n*ddc;
    end if;
  end openExtension_der2;

  redeclare function project
    input Spec spec;
    input Real c[3];
    input Real R = 0.0;
    input Real loadMargin = 0.0;
    output T.SurfaceQueryResult res;
  protected
    constant Real TWO_PI = 2.0*Modelica.Constants.pi;
    Boolean ok, reg;
    String msg;
    Real r0[3], xc, yc, zc, rhoC, theta;
    Real ca = cos(spec.alpha), sa = sin(spec.alpha);
    Real uCand, vCand, vCl, cr, q[3], r[3], dist;
    Real uBest = 0.0, vBest = 0.0, bestDist = 1e300;
    Boolean bestIsInt = false, bestIsSeam = false;
    Real S[3], Su[3], Sv[3], Suu[3], Suv[3], Svv[3];
    Real nOut[3], dOut, tanRes, condM, angTol, rhoMin;
    Boolean uInRange, vInRange, isSeam;
    Real uTest[2];
  algorithm
    res := T.defaultSurfaceResult();
    (ok, msg) := validate(spec);
    if not ok then
      res.status := T.Status.DEGENERATE;
      res.boundary := T.Boundary.OPEN;
      res.condMargin := 0.0;
      return;
    end if;

    r0 := c - spec.p0;
    xc := r0*spec.e1;
    yc := r0*spec.e2;
    zc := r0*spec.e3;
    rhoC := sqrt(xc*xc + yc*yc);

    // Query point on the revolution axis: all meridians in [uMin, uMax] are equidistant!
    if rhoC <= spec.regTol then
      uBest := 0.5*(spec.uMin + spec.uMax);
      vCand := (-spec.Rc)*spec.radialSign*ca + zc*sa;
      vBest := max(spec.vMin, min(spec.vMax, vCand));
      (S, Su, Sv, Suu, Suv, Svv) := eval(spec, uBest, vBest);
      r := c - S;
      (reg, nOut, dOut, tanRes, condM) := metricDiagnostics(spec.side, r, Su, Sv, Suu, Suv, Svv, spec.regTol);
      res.u := uBest; res.v := vBest; res.q := S; res.n := nOut;
      res.dist := sqrt(r*r); res.d := dOut; res.tanResidual := tanRes; res.condMargin := condM;
      res.candidateCount := 2; res.secondDist := res.dist;
      res.boundary := if vCand >= spec.vMin - spec.tieTol and vCand <= spec.vMax + spec.tieTol then T.Boundary.INTERIOR else T.Boundary.OPEN;
      res.status := if condM <= spec.condTol then T.Status.DEGENERATE else T.Status.AMBIGUOUS;
      return;
    end if;

    rhoMin := min(spec.Rc + spec.radialSign*spec.vMin*ca, spec.Rc + spec.radialSign*spec.vMax*ca);
    angTol := spec.tieTol/max(rhoMin, 1e-6);

    // 1. Check aligned interior meridian u = atan2(yc, xc) (note: antipodal meridian u + pi is strictly an
    //    angular maximum for rhoC*rho(v) > 0, never a local distance minimum!)
    theta := atan2(yc, xc);
    uCand := theta;
    while uCand < spec.uMin loop
      uCand := uCand + TWO_PI;
    end while;
    while uCand >= spec.uMin + TWO_PI loop
      uCand := uCand - TWO_PI;
    end while;

    if spec.periodicU then
      uInRange := true;
      isSeam := abs(uCand - spec.uMin) <= angTol or abs(spec.uMax - uCand) <= angTol;
      if abs(spec.uMax - uCand) <= angTol then
        uCand := spec.uMin;
      end if;
    else
      isSeam := false;
      if spec.uMin + TWO_PI - uCand <= angTol then
        uCand := spec.uMin;
        uInRange := true;
      elseif uCand <= spec.uMax + angTol then
        uCand := min(spec.uMax, max(spec.uMin, uCand));
        uInRange := true;
      else
        uInRange := false;
      end if;
    end if;

    if uInRange then
      // Using c_r = xc*cos(u) + yc*sin(u) (+rhoC on aligned meridian)
      cr := xc*cos(uCand) + yc*sin(uCand);
      vCand := (cr - spec.Rc)*spec.radialSign*ca + zc*sa;
      vInRange := vCand >= spec.vMin - spec.tieTol and vCand <= spec.vMax + spec.tieTol;
      vCl := max(spec.vMin, min(spec.vMax, vCand));
      (S, Su, Sv, Suu, Suv, Svv) := eval(spec, uCand, vCl);
      r := c - S;
      dist := sqrt(r*r);
      bestDist := dist;
      uBest := uCand;
      vBest := vCl;
      bestIsInt := vInRange;
      bestIsSeam := vInRange and isSeam;
    end if;

    // 2. For a finite arc (not periodicU), also check both angular endpoints uMin, uMax with exact bounded v!
    if not spec.periodicU then
      uTest := {spec.uMin, spec.uMax};
      for k in 1:2 loop
        cr := xc*cos(uTest[k]) + yc*sin(uTest[k]);
        vCand := (cr - spec.Rc)*spec.radialSign*ca + zc*sa;
        vCl := max(spec.vMin, min(spec.vMax, vCand));
        (S, Su, Sv, Suu, Suv, Svv) := eval(spec, uTest[k], vCl);
        r := c - S;
        dist := sqrt(r*r);
        if dist < bestDist - spec.tieTol or (not bestIsInt and dist < bestDist) then
          bestDist := dist;
          uBest := uTest[k];
          vBest := vCl;
          bestIsInt := false;
          bestIsSeam := false;
        end if;
      end for;
    end if;

    // 3. Final frame and reparameterization-invariant metric diagnostics
    (S, Su, Sv, Suu, Suv, Svv) := eval(spec, uBest, vBest);
    r := c - S;
    (reg, nOut, dOut, tanRes, condM) := metricDiagnostics(spec.side, r, Su, Sv, Suu, Suv, Svv, spec.regTol);

    res.u := uBest;
    res.v := vBest;
    res.q := S;
    res.n := nOut;
    res.dist := sqrt(r*r);
    res.d := dOut;
    res.tanResidual := tanRes;
    res.condMargin := if bestIsInt then condM else 1.0;
    res.secondDist := 1e30;

    if bestIsInt then
      res.boundary := if bestIsSeam then T.Boundary.SEAM else T.Boundary.INTERIOR;
      if condM <= spec.condTol then
        res.status := T.Status.DEGENERATE;
        res.candidateCount := 0;
      else
        res.status := T.Status.QUALIFIED;
        res.candidateCount := 1;
      end if;
    else
      res.boundary := T.Boundary.OPEN;
      res.status := T.Status.OFF_SPAN;
      res.candidateCount := 0;
    end if;
  end project;

end CircularArcFlank3D;
