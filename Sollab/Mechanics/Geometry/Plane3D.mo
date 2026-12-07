within Sollab.Mechanics.Geometry;
package Plane3D
  "Exact analytic bounded plane parallelogram S(u, v) = p0 + u*e1 + v*e2 with exact Gram projection and 4-edge bounded minimization"
  extends BaseSurface3D;
  import T = Sollab.Mechanics.Geometry.Types;

  redeclare record Spec "Bounded 3-D plane patch specification (e1, e2 may be non-orthonormal if linearly independent)"
    Real p0[3] = {0.0, 0.0, 0.0} "Reference point at (u, v) = (0, 0) [m]";
    Real e1[3] = {1.0, 0.0, 0.0} "First tangent basis vector";
    Real e2[3] = {0.0, 1.0, 0.0} "Second tangent basis vector";
    Real uMin = -1.0;
    Real uMax = 1.0;
    Real vMin = -1.0;
    Real vMax = 1.0;
    Real side = 1.0 "+1: free normal aligns with +(e1 x e2); -1: -(e1 x e2)";
    Boolean periodicU = false "Plane patch is open";
    Boolean periodicV = false "Plane patch is open";
    Real regTol = 1e-12;
    Real condTol = 1e-6;
    Real tieTol = 1e-9;
  end Spec;

  redeclare function validate
    input Spec spec;
    output Boolean ok;
    output String message;
  protected
    Real cr[3], nrm;
  algorithm
    cr := cross(spec.e1, spec.e2);
    nrm := sqrt(cr*cr);
    if spec.periodicU or spec.periodicV then
      ok := false;
      message := "Plane3D cannot be periodic";
    elseif spec.uMax <= spec.uMin or spec.vMax <= spec.vMin then
      ok := false;
      message := "Plane3D requires uMax > uMin and vMax > vMin";
    elseif abs(abs(spec.side) - 1.0) > 1e-12 then
      ok := false;
      message := "Plane3D requires side in {-1, +1}";
    elseif nrm <= spec.regTol then
      ok := false;
      message := "Plane3D tangent vectors e1, e2 are linearly dependent (|e1 x e2| <= regTol)";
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
  algorithm
    S := spec.p0 + u*spec.e1 + v*spec.e2;
    Su := spec.e1;
    Sv := spec.e2;
    Suu := {0.0, 0.0, 0.0};
    Suv := {0.0, 0.0, 0.0};
    Svv := {0.0, 0.0, 0.0};
  end eval;

  redeclare function project
    input Spec spec;
    input Real c[3];
    input Real R = 0.0;
    input Real loadMargin = 0.0;
    output T.SurfaceQueryResult res;
  protected
    Boolean ok, reg;
    String msg;
    Real r0[3], g11, g12, g22, detG, rhs1, rhs2, uUnb, vUnb;
    Real uTol, vTol, uBest, vBest, bestD2, uCand, vCand, d2;
    Real qCand[3], r[3], qBest[3];
    Real nOut[3], dOut, tanRes, condM;
    Boolean isInt;
  algorithm
    res := T.defaultSurfaceResult();
    (ok, msg) := validate(spec);
    if not ok then
      res.status := T.Status.DEGENERATE;
      res.boundary := T.Boundary.OPEN;
      res.condMargin := 0.0;
      return;
    end if;

    // Exact 2x2 Gram system G [u; v] = J^T (c - p0) — exact even for skew/non-unit (e1, e2)!
    r0 := c - spec.p0;
    g11 := spec.e1*spec.e1;
    g12 := spec.e1*spec.e2;
    g22 := spec.e2*spec.e2;
    detG := g11*g22 - g12*g12;
    rhs1 := r0*spec.e1;
    rhs2 := r0*spec.e2;
    uUnb := (g22*rhs1 - g12*rhs2)/detG;
    vUnb := (-g12*rhs1 + g11*rhs2)/detG;

    uTol := spec.tieTol/sqrt(g11);
    vTol := spec.tieTol/sqrt(g22);
    isInt := uUnb >= spec.uMin - uTol and uUnb <= spec.uMax + uTol
         and vUnb >= spec.vMin - vTol and vUnb <= spec.vMax + vTol;

    if isInt then
      uBest := max(spec.uMin, min(spec.uMax, uUnb));
      vBest := max(spec.vMin, min(spec.vMax, vUnb));
    else
      // Exact bounded minimization over all 4 edges (includes all 4 corners via clamping).
      // Required for skew bases where componentwise clamping of (uUnb, vUnb) selects the wrong foot!
      bestD2 := 1e300;
      uBest := spec.uMin;
      vBest := spec.vMin;

      // Edges u = uMin and u = uMax: minimize |(r0 - u*e1) - v*e2|^2 over v in [vMin, vMax]
      for k in 1:2 loop
        uCand := if k == 1 then spec.uMin else spec.uMax;
        vCand := max(spec.vMin, min(spec.vMax, ((r0 - uCand*spec.e1)*spec.e2)/g22));
        qCand := spec.p0 + uCand*spec.e1 + vCand*spec.e2;
        d2 := (c - qCand)*(c - qCand);
        if d2 < bestD2 then
          bestD2 := d2; uBest := uCand; vBest := vCand;
        end if;
      end for;

      // Edges v = vMin and v = vMax: minimize |(r0 - v*e2) - u*e1|^2 over u in [uMin, uMax]
      for k in 1:2 loop
        vCand := if k == 1 then spec.vMin else spec.vMax;
        uCand := max(spec.uMin, min(spec.uMax, ((r0 - vCand*spec.e2)*spec.e1)/g11));
        qCand := spec.p0 + uCand*spec.e1 + vCand*spec.e2;
        d2 := (c - qCand)*(c - qCand);
        if d2 < bestD2 then
          bestD2 := d2; uBest := uCand; vBest := vCand;
        end if;
      end for;
    end if;

    qBest := spec.p0 + uBest*spec.e1 + vBest*spec.e2;
    r := c - qBest;
    (reg, nOut, dOut, tanRes, condM) := metricDiagnostics(
      spec.side, r, spec.e1, spec.e2, {0, 0, 0}, {0, 0, 0}, {0, 0, 0}, spec.regTol);

    res.u := uBest;
    res.v := vBest;
    res.q := qBest;
    res.n := nOut;
    res.dist := sqrt(r*r);
    res.d := dOut;
    res.tanResidual := tanRes;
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

end Plane3D;
