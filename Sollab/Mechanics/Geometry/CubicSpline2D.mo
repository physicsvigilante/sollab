within Sollab.Mechanics.Geometry;
package CubicSpline2D
  "Certified C^2 planar piecewise cubic Bezier spline with AABB hull exclusion and quintic-Bernstein root isolation"
  extends BaseCurve2D;
  import T = Sollab.Mechanics.Geometry.Types;
  import B = Sollab.Mechanics.Geometry.Bernstein;

  redeclare record Spec "Planar C^2 piecewise cubic Bezier spline specification in global knot coordinates"
    Integer nSpans = 1 "Number of cubic Bezier spans (>= 1)";
    Real uKnots[nSpans + 1] = {0.0, 1.0} "Strictly increasing global knot vector";
    Real Bx[nSpans, 4] = {{0.0, 1.0/3.0, 2.0/3.0, 1.0}} "Per-span cubic Bezier x control points [m]";
    Real By[nSpans, 4] = {{0.0, 0.0, 0.0, 0.0}} "Per-span cubic Bezier y control points [m]";
    Real side = 1.0 "+1: free normal is +90 deg from q'(u); -1: -90 deg";
    Boolean periodic = false "True when span nSpans closes C^2 smoothly onto span 1";
    Real regTol = 1e-12 "Minimum tangent speed |q'(u)| in global u coordinates";
    Real condTol = 1e-6 "Minimum conditioning margin 1 - kappa*d";
    Real tieTol = 1e-9 "Shared deterministic tie tolerance [m]";
  end Spec;

  function checkSpanRegularity
    "Certify |B'(t)|/h > regTol everywhere on t in [0, 1] by testing endpoints and exact quadratic roots of Bx'(t)=0 and By'(t)=0"
    input Real bx[4];
    input Real by[4];
    input Real h;
    input Real regTol;
    output Boolean regular;
  protected
    Real vx0 = 3.0*(bx[2] - bx[1]);
    Real vx1 = 3.0*(bx[3] - bx[2]);
    Real vx2 = 3.0*(bx[4] - bx[3]);
    Real vy0 = 3.0*(by[2] - by[1]);
    Real vy1 = 3.0*(by[3] - by[2]);
    Real vy2 = 3.0*(by[4] - by[3]);
    Real ax, bxq, cxq, ay, byq, cyq, disc, rt, tCand;
    Real qx, qy, dqx, dqy, ddqx, ddqy, spd;
    Real tTest[6];
    Integer nTest = 2;
  algorithm
    regular := true;
    tTest := {0.0, 1.0, 0.0, 0.0, 0.0, 0.0};

    // Quadratic power coefficients of Bx'(t) = ax*t^2 + bxq*t + cxq
    ax := vx0 - 2.0*vx1 + vx2;
    bxq := 2.0*(vx1 - vx0);
    cxq := vx0;
    if abs(ax) > 1e-15*(abs(bxq) + abs(cxq) + 1.0) then
      disc := bxq*bxq - 4.0*ax*cxq;
      if disc >= 0.0 then
        rt := sqrt(disc);
        tCand := (-bxq - rt)/(2.0*ax);
        if tCand > 0.0 and tCand < 1.0 then
          nTest := nTest + 1; tTest[nTest] := tCand;
        end if;
        tCand := (-bxq + rt)/(2.0*ax);
        if tCand > 0.0 and tCand < 1.0 then
          nTest := nTest + 1; tTest[nTest] := tCand;
        end if;
      end if;
    elseif abs(bxq) > 1e-15*(abs(cxq) + 1.0) then
      tCand := -cxq/bxq;
      if tCand > 0.0 and tCand < 1.0 then
        nTest := nTest + 1; tTest[nTest] := tCand;
      end if;
    end if;

    // Quadratic power coefficients of By'(t) = ay*t^2 + byq*t + cyq
    ay := vy0 - 2.0*vy1 + vy2;
    byq := 2.0*(vy1 - vy0);
    cyq := vy0;
    if abs(ay) > 1e-15*(abs(byq) + abs(cyq) + 1.0) then
      disc := byq*byq - 4.0*ay*cyq;
      if disc >= 0.0 then
        rt := sqrt(disc);
        tCand := (-byq - rt)/(2.0*ay);
        if tCand > 0.0 and tCand < 1.0 then
          nTest := nTest + 1; tTest[nTest] := tCand;
        end if;
        tCand := (-byq + rt)/(2.0*ay);
        if tCand > 0.0 and tCand < 1.0 then
          nTest := nTest + 1; tTest[nTest] := tCand;
        end if;
      end if;
    elseif abs(byq) > 1e-15*(abs(cyq) + 1.0) then
      tCand := -cyq/byq;
      if tCand > 0.0 and tCand < 1.0 then
        nTest := nTest + 1; tTest[nTest] := tCand;
      end if;
    end if;

    for k in 1:nTest loop
      (qx, qy, dqx, dqy, ddqx, ddqy) := B.evalCubic2D(bx, by, tTest[k]);
      spd := sqrt(dqx*dqx + dqy*dqy)/h;
      if spd <= regTol then
        regular := false;
        return;
      end if;
    end for;
  end checkSpanRegularity;

  redeclare function validate
    input Spec spec;
    output Boolean ok;
    output String message;
  protected
    Real h0, h1, q0x, q0y, d0x, d0y, dd0x, dd0y, q1x, q1y, d1x, d1y, dd1x, dd1y;
    Real pScale, vScale, aScale;
    Integer nextK;
    Boolean reg;
  algorithm
    ok := true;
    message := "";
    if spec.nSpans < 1 then
      ok := false;
      message := "CubicSpline2D requires nSpans >= 1";
      return;
    end if;
    if abs(abs(spec.side) - 1.0) > 1e-12 then
      ok := false;
      message := "CubicSpline2D requires side in {-1, +1}";
      return;
    end if;
    for k in 1:spec.nSpans loop
      h0 := spec.uKnots[k + 1] - spec.uKnots[k];
      if h0 <= 1e-12 then
        ok := false;
        message := "CubicSpline2D requires strictly increasing uKnots";
        return;
      end if;
      reg := checkSpanRegularity(spec.Bx[k, :], spec.By[k, :], h0, spec.regTol);
      if not reg then
        ok := false;
        message := "CubicSpline2D span fails regularity (cusp or zero speed)";
        return;
      end if;
    end for;

    // Validate global-knot C^2 joins (position, B_t/h, B_tt/h^2)
    for k in 1:spec.nSpans loop
      if k < spec.nSpans or spec.periodic then
        nextK := if k < spec.nSpans then k + 1 else 1;
        h0 := spec.uKnots[k + 1] - spec.uKnots[k];
        h1 := spec.uKnots[nextK + 1] - spec.uKnots[nextK];
        (q0x, q0y, d0x, d0y, dd0x, dd0y) := B.evalCubic2D(spec.Bx[k, :], spec.By[k, :], 1.0);
        (q1x, q1y, d1x, d1y, dd1x, dd1y) := B.evalCubic2D(spec.Bx[nextK, :], spec.By[nextK, :], 0.0);
        d0x := d0x/h0; d0y := d0y/h0; dd0x := dd0x/(h0*h0); dd0y := dd0y/(h0*h0);
        d1x := d1x/h1; d1y := d1y/h1; dd1x := dd1x/(h1*h1); dd1y := dd1y/(h1*h1);

        pScale := max(1.0, max(abs(q0x) + abs(q0y), abs(q1x) + abs(q1y)));
        vScale := max(1.0, max(sqrt(d0x*d0x + d0y*d0y), sqrt(d1x*d1x + d1y*d1y)));
        aScale := max(1.0, max(sqrt(dd0x*dd0x + dd0y*dd0y), sqrt(dd1x*dd1x + dd1y*dd1y)));

        if sqrt((q0x - q1x)^2 + (q0y - q1y)^2) > 1e-9*pScale then
          ok := false;
          message := "CubicSpline2D C0 position discontinuity at knot join";
          return;
        elseif sqrt((d0x - d1x)^2 + (d0y - d1y)^2) > 1e-7*vScale then
          ok := false;
          message := "CubicSpline2D C1 global-knot derivative discontinuity at join";
          return;
        elseif sqrt((dd0x - dd1x)^2 + (dd0y - dd1y)^2) > 1e-5*aScale then
          ok := false;
          message := "CubicSpline2D C2 global-knot second-derivative discontinuity at join";
          return;
        end if;
      end if;
    end for;
  end validate;

  redeclare function eval
    input Spec spec;
    input Real u;
    output Real q[2];
    output Real dq[2];
    output Real ddq[2];
  protected
    Real uMin = spec.uKnots[1];
    Real uMax = spec.uKnots[spec.nSpans + 1];
    Real uSpan = uMax - uMin;
    Real uEff, h, t, qx, qy, dqx, dqy, ddqx, ddqy;
    Integer k = 1;
  algorithm
    uEff := u;
    if spec.periodic and uSpan > 0.0 then
      while uEff < uMin loop
        uEff := uEff + uSpan;
      end while;
      while uEff >= uMax loop
        uEff := uEff - uSpan;
      end while;
    else
      uEff := max(uMin, min(uMax, uEff));
    end if;

    k := spec.nSpans;
    for i in 1:spec.nSpans loop
      if uEff <= spec.uKnots[i + 1] or i == spec.nSpans then
        k := i;
        break;
      end if;
    end for;
    h := spec.uKnots[k + 1] - spec.uKnots[k];
    t := max(0.0, min(1.0, (uEff - spec.uKnots[k])/h));
    (qx, qy, dqx, dqy, ddqx, ddqy) := B.evalCubic2D(spec.Bx[k, :], spec.By[k, :], t);
    q := {qx, qy};
    dq := {dqx/h, dqy/h};
    ddq := {ddqx/(h*h), ddqy/(h*h)};
  end eval;

  redeclare function project
    input Spec spec;
    input Real c[2];
    input Real R = 0.0;
    input Real loadMargin = 0.0;
    output T.CurveQueryResult res;
  protected
    constant Integer MAX_CANDS = 64;
    Boolean ok;
    String msg;
    Real uMin, uMax, uSpan, loadThresh;
    Real ubDist = 1e300;
    Real bestDist = 1e300;
    Real bestU = 0.0;
    Boolean bestIsOpen = true;
    Boolean bestIsSeam = false;
    Boolean bestIsDegen = false;
    Real bestCond = 1.0;
    Real qOut[2], dqOut[2], ddqOut[2];

    // Admissible strict interior/seam local minima catalog
    Integer nAdm = 0;
    Real admU[MAX_CANDS];
    Real admDist[MAX_CANDS];
    Boolean admSeam[MAX_CANDS];

    // Diagnostic unresolved tracking (stores minimum AABB lower bound among unresolved spans)
    Boolean anyUnresolved = false;
    Real minUnresolvedLB = 1e300;

    Real xmin, xmax, ymin, ymax, dxBox, dyBox, lb, h, w[6], epsW;
    Real tRoots[12], tR, uR, qx, qy, dqx, dqy, ddqx, ddqy;
    Real spd, invSpd, tx, ty, nx, ny, rx, ry, dist, d, kappa, condM;
    Integer nT;
    Boolean spanRes, dup, isSeam, isOpenEnd;
    Real dEnd0, dEnd1, duWrap, secondD, pruneBound;
    Integer nLoaded = 0, nTiedBest = 0;
  algorithm
    res := T.defaultCurveResult();
    (ok, msg) := validate(spec);
    if not ok then
      res.status := T.Status.DEGENERATE;
      res.boundary := T.Boundary.OPEN;
      res.condMargin := 0.0;
      return;
    end if;

    uMin := spec.uKnots[1];
    uMax := spec.uKnots[spec.nSpans + 1];
    uSpan := uMax - uMin;
    loadThresh := max(0.0, R + loadMargin);

    // 1. Initialize global Euclidean upper bound from all knot endpoints (guarantees safe AABB pruning!)
    for k in 1:spec.nSpans loop
      dist := sqrt((c[1] - spec.Bx[k, 1])^2 + (c[2] - spec.By[k, 1])^2);
      if dist < ubDist then
        ubDist := dist;
      end if;
    end for;
    dist := sqrt((c[1] - spec.Bx[spec.nSpans, 4])^2 + (c[2] - spec.By[spec.nSpans, 4])^2);
    if dist < ubDist then
      ubDist := dist;
    end if;

    // Track open physical endpoints separately when not periodic
    if not spec.periodic then
      dEnd0 := sqrt((c[1] - spec.Bx[1, 1])^2 + (c[2] - spec.By[1, 1])^2);
      dEnd1 := sqrt((c[1] - spec.Bx[spec.nSpans, 4])^2 + (c[2] - spec.By[spec.nSpans, 4])^2);
      if dEnd0 <= dEnd1 then
        bestDist := dEnd0;
        bestU := uMin;
      else
        bestDist := dEnd1;
        bestU := uMax;
      end if;
      bestIsOpen := true;
      bestIsSeam := false;
    else
      bestDist := 1e300; // will be set by certified stationary minima (periodic curve has no open ends)
      bestIsOpen := false;
    end if;

    // 2. Scan all spans with conservative AABB convex-hull exclusion + certified quintic-Bernstein isolation
    for k in 1:spec.nSpans loop
      xmin := min(min(spec.Bx[k, 1], spec.Bx[k, 2]), min(spec.Bx[k, 3], spec.Bx[k, 4]));
      xmax := max(max(spec.Bx[k, 1], spec.Bx[k, 2]), max(spec.Bx[k, 3], spec.Bx[k, 4]));
      ymin := min(min(spec.By[k, 1], spec.By[k, 2]), min(spec.By[k, 3], spec.By[k, 4]));
      ymax := max(max(spec.By[k, 1], spec.By[k, 2]), max(spec.By[k, 3], spec.By[k, 4]));
      dxBox := max(0.0, max(xmin - c[1], c[1] - xmax));
      dyBox := max(0.0, max(ymin - c[2], c[2] - ymax));
      lb := sqrt(dxBox*dxBox + dyBox*dyBox);

      // Conservative pruning: prune ONLY if lower bound exceeds BOTH loadThresh AND current valid upper bound + tieTol
      pruneBound := max(loadThresh, min(ubDist, bestDist) + spec.tieTol) + 1e-9;
      if lb <= pruneBound then
        h := spec.uKnots[k + 1] - spec.uKnots[k];
        (w, epsW) := B.cubicStationaryQuintic(spec.Bx[k, :], spec.By[k, :], c[1], c[2]);
        (nT, tRoots, spanRes) := B.isolateRootsQuintic(w, epsW);
        if not spanRes then
          anyUnresolved := true;
          if lb < minUnresolvedLB then
            minUnresolvedLB := lb;
          end if;
        end if;

        for r in 1:nT loop
          tR := tRoots[r];
          // Canonical shared-knot ownership: interior join owned by next span t=0; periodic wrap owned by span 1 t=0
          if tR >= 1.0 - 1e-13 and (k < spec.nSpans or spec.periodic) then
            // Will be evaluated as t=0 of the adjacent span
          else
            uR := spec.uKnots[k] + tR*h;
            isSeam := spec.periodic and ((k == 1 and tR <= 1e-12) or (k == spec.nSpans and tR >= 1.0 - 1e-12));
            if isSeam then
              uR := uMin;
            end if;
            isOpenEnd := (not spec.periodic) and ((k == 1 and tR <= 1e-12) or (k == spec.nSpans and tR >= 1.0 - 1e-12));

            (qx, qy, dqx, dqy, ddqx, ddqy) := B.evalCubic2D(spec.Bx[k, :], spec.By[k, :], tR);
            dqx := dqx/h; dqy := dqy/h; ddqx := ddqx/(h*h); ddqy := ddqy/(h*h);
            spd := sqrt(dqx*dqx + dqy*dqy);
            if spd > spec.regTol then
              invSpd := 1.0/spd;
              tx := dqx*invSpd; ty := dqy*invSpd;
              nx := -spec.side*ty; ny := spec.side*tx;
              rx := c[1] - qx; ry := c[2] - qy;
              dist := sqrt(rx*rx + ry*ry);
              d := rx*nx + ry*ny;
              kappa := spec.side*(dqx*ddqy - dqy*ddqx)*invSpd*invSpd*invSpd;
              condM := 1.0 - kappa*d;

              // Deduplicate ONLY proven duplicate parameter roots (never spatial proximity!)
              dup := false;
              for j in 1:nAdm loop
                duWrap := abs(admU[j] - uR);
                if spec.periodic then
                  duWrap := min(duWrap, uSpan - duWrap);
                end if;
                if duWrap <= 1e-10*uSpan then
                  dup := true;
                end if;
              end for;

              if condM > spec.condTol then
                // Certified strict local minimum!
                if not dup and nAdm < MAX_CANDS then
                  nAdm := nAdm + 1;
                  admU[nAdm] := uR;
                  admDist[nAdm] := dist;
                  admSeam[nAdm] := isSeam;
                end if;
                // Deterministic canonical nearest-foot selection (independent of R, loadMargin!)
                if (dist < bestDist - spec.tieTol)
                   or (bestIsOpen and dist <= bestDist + spec.tieTol)
                   or ((not bestIsOpen) and abs(dist - bestDist) <= spec.tieTol and uR < bestU) then
                  bestDist := dist;
                  bestU := uR;
                  bestIsOpen := false;
                  bestIsSeam := isSeam;
                  bestIsDegen := false;
                  bestCond := condM;
                end if;
              elseif abs(condM) <= spec.condTol then
                // Flat/degenerate stationary minimum (e.g. at focal point)
                if dist < bestDist - spec.tieTol or (abs(dist - bestDist) <= spec.tieTol and bestIsOpen) then
                  bestDist := dist;
                  bestU := uR;
                  bestIsOpen := isOpenEnd;
                  bestIsSeam := isSeam;
                  bestIsDegen := true;
                  bestCond := condM;
                end if;
              end if;
            end if;
          end if;
        end for;
      end if;
    end for;

    // 3. Evaluate final geometric frame at canonical bestU
    (qOut, dqOut, ddqOut) := eval(spec, bestU);
    res.q := qOut;
    dqx := dqOut[1]; dqy := dqOut[2];
    ddqx := ddqOut[1]; ddqy := ddqOut[2];
    res.u := bestU;
    spd := sqrt(dqx*dqx + dqy*dqy);
    invSpd := 1.0/max(spd, spec.regTol);
    res.t := {dqx*invSpd, dqy*invSpd};
    res.n := {-spec.side*res.t[2], spec.side*res.t[1]};
    rx := c[1] - res.q[1];
    ry := c[2] - res.q[2];
    res.dist := sqrt(rx*rx + ry*ry);
    res.d := rx*res.n[1] + ry*res.n[2];
    res.kappa := spec.side*(dqx*ddqy - dqy*ddqx)*invSpd*invSpd*invSpd;
    res.tanResidual := abs(rx*res.t[1] + ry*res.t[2]);
    res.condMargin := if bestIsOpen then 1.0 else (1.0 - res.kappa*res.d);

    // 4. Dual-threshold candidate counting & competing distance (using Euclidean dist!)
    secondD := 1e30;
    nLoaded := 0;
    nTiedBest := 0;
    for j in 1:nAdm loop
      duWrap := abs(admU[j] - bestU);
      if spec.periodic then
        duWrap := min(duWrap, uSpan - duWrap);
      end if;
      if loadThresh > 0.0 and admDist[j] <= loadThresh then
        nLoaded := nLoaded + 1;
      end if;
      if admDist[j] <= res.dist + spec.tieTol then
        nTiedBest := nTiedBest + 1;
      end if;
      if (bestIsOpen or duWrap > 1e-10*uSpan) and admDist[j] < secondD then
        secondD := admDist[j];
      end if;
    end for;
    res.secondDist := secondD;

    if bestIsOpen then
      res.boundary := T.Boundary.OPEN;
    elseif bestIsSeam then
      res.boundary := T.Boundary.SEAM;
    else
      res.boundary := T.Boundary.INTERIOR;
    end if;

    // 5. Final qualification status
    if bestIsDegen or (not bestIsOpen and res.condMargin <= spec.condTol) then
      res.status := T.Status.DEGENERATE;
      res.candidateCount := nLoaded;
    elseif anyUnresolved and minUnresolvedLB <= max(loadThresh, res.dist + spec.tieTol) + 1e-9 then
      res.status := T.Status.UNRESOLVED;
      res.candidateCount := nLoaded;
    elseif (loadThresh > 0.0 and nLoaded >= 2)
           or (bestIsOpen and loadThresh > 0.0 and nLoaded >= 1)
           or (not bestIsOpen and nTiedBest >= 2) then
      res.status := T.Status.AMBIGUOUS;
      res.candidateCount := if loadThresh > 0.0 then max(nLoaded, nTiedBest) else nTiedBest;
    elseif bestIsOpen then
      res.status := T.Status.OFF_SPAN;
      res.candidateCount := 0;
    else
      res.status := T.Status.QUALIFIED;
      res.candidateCount := 1;
    end if;
  end project;

end CubicSpline2D;
