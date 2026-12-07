within Sollab.Mechanics.Geometry;
package Circle2D "Exact analytic circle or circular arc q(u) = center + radius*(cos(u), sin(u)) on [uMin, uMax]"
  extends BaseCurve2D;
  import T = Sollab.Mechanics.Geometry.Types;

  redeclare record Spec "Planar circle or circular arc specification"
    Real center[2] = {0.0, 0.0} "Circle centre [m]";
    Real radius = 1.0 "Circle radius (> 0) [m]";
    Real uMin = -Modelica.Constants.pi "Start angle [rad]";
    Real uMax = Modelica.Constants.pi "End angle [rad]";
    Real side = 1.0 "+1: free side is inside (-radial); -1: outside (+radial)";
    Boolean periodic = false "True when uMax - uMin == 2*pi (closed full circle with seamless wrap)";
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
    Real span = spec.uMax - spec.uMin;
  algorithm
    if spec.radius <= spec.regTol then
      ok := false;
      message := "Circle2D requires radius > regTol";
    elseif span <= 1e-12 or span > TWO_PI + 1e-9 then
      ok := false;
      message := "Circle2D requires 0 < uMax - uMin <= 2*pi";
    elseif spec.periodic and abs(span - TWO_PI) > 1e-9 then
      ok := false;
      message := "Circle2D with periodic=true requires uMax - uMin == 2*pi";
    elseif abs(abs(spec.side) - 1.0) > 1e-12 then
      ok := false;
      message := "Circle2D requires side in {-1, +1}";
    else
      ok := true;
      message := "";
    end if;
  end validate;

  redeclare function eval
    input Spec spec;
    input Real u;
    output Real q[2];
    output Real dq[2];
    output Real ddq[2];
  protected
    Real cu = cos(u);
    Real su = sin(u);
  algorithm
    q := {spec.center[1] + spec.radius*cu, spec.center[2] + spec.radius*su};
    dq := {-spec.radius*su, spec.radius*cu};
    ddq := {-spec.radius*cu, -spec.radius*su};
  end eval;

  redeclare function project
    input Spec spec;
    input Real c[2];
    input Real R = 0.0;
    input Real loadMargin = 0.0;
    output T.CurveQueryResult res;
  protected
    constant Real TWO_PI = 2.0*Modelica.Constants.pi;
    Boolean ok;
    String msg;
    Real rx0, ry0, rho, theta, uCand, uBest, d2Best, d2End, uEnd;
    Real qx, qy, cu, su, rx, ry, angTol, d0, d1, uAnt;
    Boolean bestIsInt, bestIsSeam, candValid, nearEnd0, nearEnd1;
    Real thresh = R + loadMargin;
    Real secondD = 1e30;
    Integer nLoad = 0;
  algorithm
    res := T.defaultCurveResult();
    (ok, msg) := validate(spec);
    if not ok then
      res.status := T.Status.DEGENERATE;
      res.boundary := T.Boundary.OPEN;
      res.condMargin := 0.0;
      return;
    end if;

    rx0 := c[1] - spec.center[1];
    ry0 := c[2] - spec.center[2];
    rho := sqrt(rx0*rx0 + ry0*ry0);

    // Centre of circle is the exact focal point: every angle is equidistant!
    if rho <= spec.regTol then
      res.u := 0.5*(spec.uMin + spec.uMax);
      cu := cos(res.u); su := sin(res.u);
      res.q := {spec.center[1] + spec.radius*cu, spec.center[2] + spec.radius*su};
      res.t := {-su, cu};
      res.n := {-spec.side*cu, -spec.side*su};
      res.dist := spec.radius;
      res.d := spec.side*spec.radius;
      res.kappa := spec.side/spec.radius;
      res.tanResidual := 0.0;
      res.condMargin := 1.0 - res.kappa*res.d; // == 0.0 when side=+1 (inside focal point)
      res.candidateCount := 2;
      res.secondDist := spec.radius;
      res.boundary := T.Boundary.INTERIOR;
      res.status := if spec.side > 0.0 then T.Status.DEGENERATE else T.Status.AMBIGUOUS;
      return;
    end if;

    // Stationarity tangential displacement at an endpoint scales with rho (not just radius):
    // require BOTH arc-angle tolerance AND physical tangential tolerance rho*|deltaTheta| <= tieTol!
    angTol := spec.tieTol/max(spec.radius, rho);
    theta := atan2(ry0, rx0);
    // Wrap theta into [uMin, uMin + 2*pi)
    uCand := theta;
    while uCand < spec.uMin loop
      uCand := uCand + TWO_PI;
    end while;
    while uCand >= spec.uMin + TWO_PI loop
      uCand := uCand - TWO_PI;
    end while;

    if spec.periodic then
      // Full closed circle: uCand is always a unique interior/seam minimum (condMargin checked below)
      uBest := uCand;
      bestIsInt := true;
      nearEnd0 := abs(uCand - spec.uMin) <= angTol;
      nearEnd1 := abs(spec.uMax - uCand) <= angTol;
      bestIsSeam := nearEnd0 or nearEnd1;
      if nearEnd1 then
        uBest := spec.uMin; // canonical seam owner
      end if;
    else
      // Open arc: check interior stationary point uCand (including wrap tolerance near uMin) and both physical endpoints
      if spec.uMin + TWO_PI - uCand <= angTol then
        uBest := spec.uMin;
        bestIsInt := true;
        bestIsSeam := false;
      elseif uCand <= spec.uMax + angTol then
        uBest := min(spec.uMax, max(spec.uMin, uCand));
        bestIsInt := true;
        bestIsSeam := false;
      else
        // Compare endpoints strictly by Euclidean distance
        uEnd := spec.uMin;
        qx := spec.center[1] + spec.radius*cos(uEnd);
        qy := spec.center[2] + spec.radius*sin(uEnd);
        d0 := sqrt((c[1] - qx)^2 + (c[2] - qy)^2);

        uEnd := spec.uMax;
        qx := spec.center[1] + spec.radius*cos(uEnd);
        qy := spec.center[2] + spec.radius*sin(uEnd);
        d1 := sqrt((c[1] - qx)^2 + (c[2] - qy)^2);

        if d0 <= d1 then
          uBest := spec.uMin;
        else
          uBest := spec.uMax;
        end if;
        bestIsInt := false;
        bestIsSeam := false;
      end if;
    end if;

    cu := cos(uBest);
    su := sin(uBest);
    res.u := uBest;
    res.q := {spec.center[1] + spec.radius*cu, spec.center[2] + spec.radius*su};
    res.t := {-su, cu};
    // Outward normal: +90 deg from t = (-su, cu) is (-cu, -su) (points inward for side=+1!)
    res.n := {-spec.side*cu, -spec.side*su};
    rx := c[1] - res.q[1];
    ry := c[2] - res.q[2];
    res.dist := sqrt(rx*rx + ry*ry);
    res.d := rx*res.n[1] + ry*res.n[2];
    res.kappa := spec.side/spec.radius;
    res.tanResidual := abs(rx*res.t[1] + ry*res.t[2]);
    res.condMargin := if bestIsInt then 1.0 - res.kappa*res.d else 1.0;

    // Note: the antipodal stationary angle theta+pi is a distance MAXIMUM (dist = rho + radius),
    // never a local minimum (its Hessian is 1 - (-1)*(rho+radius)/radius? Wait: for a circle,
    // d2(u) = rho^2 + R^2 - 2*rho*R*cos(u - theta), whose ONLY local minimum is at u = theta!).
    if bestIsInt then
      res.boundary := if bestIsSeam then T.Boundary.SEAM else T.Boundary.INTERIOR;
      if res.condMargin <= spec.condTol then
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
    res.secondDist := secondD;
  end project;

end Circle2D;
