within Sollab.Mechanics.Geometry;
package Line2D "Exact analytic bounded line segment q(u) = p0 + u*dir on [uMin, uMax]"
  extends BaseCurve2D;
  import T = Sollab.Mechanics.Geometry.Types;

  redeclare record Spec "Planar line segment specification"
    Real p0[2] = {0.0, 0.0} "Reference point at u = 0 [m]";
    Real dir[2] = {1.0, 0.0} "Direction vector dq/du (need not be unit length)";
    Real uMin = -1.0 "Lower parameter bound";
    Real uMax = 1.0 "Upper parameter bound";
    Real side = 1.0 "+1: free normal is +90 deg from dir; -1: -90 deg";
    Boolean periodic = false "Line segment is open (periodic must be false)";
    Real regTol = 1e-12;
    Real condTol = 1e-6;
    Real tieTol = 1e-9;
  end Spec;

  redeclare function validate
    input Spec spec;
    output Boolean ok;
    output String message;
  protected
    Real spd;
  algorithm
    spd := sqrt(spec.dir[1]*spec.dir[1] + spec.dir[2]*spec.dir[2]);
    if spec.periodic then
      ok := false;
      message := "Line2D cannot be periodic";
    elseif spec.uMax <= spec.uMin then
      ok := false;
      message := "Line2D requires uMax > uMin";
    elseif abs(abs(spec.side) - 1.0) > 1e-12 then
      ok := false;
      message := "Line2D requires side in {-1, +1}";
    elseif spd <= spec.regTol then
      ok := false;
      message := "Line2D direction vector norm <= regTol";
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
  algorithm
    q := {spec.p0[1] + u*spec.dir[1], spec.p0[2] + u*spec.dir[2]};
    dq := spec.dir;
    ddq := {0.0, 0.0};
  end eval;

  redeclare function project
    input Spec spec;
    input Real c[2];
    input Real R = 0.0;
    input Real loadMargin = 0.0;
    output T.CurveQueryResult res;
  protected
    Boolean ok;
    String msg;
    Real spd2, spd, invSpd, uUnb, uCl, rx, ry;
    Real tx, ty, nx, ny;
    Boolean isInt;
  algorithm
    res := T.defaultCurveResult();
    (ok, msg) := validate(spec);
    if not ok then
      res.status := T.Status.DEGENERATE;
      res.boundary := T.Boundary.OPEN;
      res.condMargin := 0.0;
      return;
    end if;

    spd2 := spec.dir[1]*spec.dir[1] + spec.dir[2]*spec.dir[2];
    spd := sqrt(spd2);
    invSpd := 1.0/spd;
    tx := spec.dir[1]*invSpd;
    ty := spec.dir[2]*invSpd;
    nx := -spec.side*ty;
    ny := spec.side*tx;

    // Exact Gram projection (invariant to non-unit ||dir||)
    uUnb := ((c[1] - spec.p0[1])*spec.dir[1] + (c[2] - spec.p0[2])*spec.dir[2])/spd2;
    uCl := max(spec.uMin, min(spec.uMax, uUnb));
    isInt := (uUnb >= spec.uMin - spec.tieTol*invSpd) and (uUnb <= spec.uMax + spec.tieTol*invSpd);

    res.u := uCl;
    res.q := {spec.p0[1] + uCl*spec.dir[1], spec.p0[2] + uCl*spec.dir[2]};
    res.t := {tx, ty};
    res.n := {nx, ny};
    rx := c[1] - res.q[1];
    ry := c[2] - res.q[2];
    res.dist := sqrt(rx*rx + ry*ry);
    res.d := rx*nx + ry*ny;
    res.kappa := 0.0;
    res.tanResidual := abs(rx*tx + ry*ty);
    res.condMargin := 1.0;
    res.secondDist := 1e30;

    if isInt then
      res.boundary := T.Boundary.INTERIOR;
      res.status := T.Status.QUALIFIED;
      res.candidateCount := 1;
    else
      res.boundary := T.Boundary.OPEN;
      res.status := T.Status.OFF_SPAN;
      res.candidateCount := 0;
    end if;
  end project;

end Line2D;
