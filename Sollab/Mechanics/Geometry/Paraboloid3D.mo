within Sollab.Mechanics.Geometry;
package Paraboloid3D
  "Exact analytic bounded elliptic/circular/cylindrical/hyperbolic paraboloid S(u, v) = p0 + u*e1 + v*e2 + (a*u^2 + b*v^2)*e3"
  extends BaseSurface3D;
  import T = Sollab.Mechanics.Geometry.Types;
  import B = Sollab.Mechanics.Geometry.Bernstein;

  redeclare record Spec "Bounded 3-D paraboloid patch in right-handed orthonormal frame (e1, e2, e3)"
    Real p0[3] = {0.0, 0.0, 0.0} "Apex position in carrier frame [m]";
    Real e1[3] = {1.0, 0.0, 0.0} "Unit u-axis";
    Real e2[3] = {0.0, 1.0, 0.0} "Unit v-axis";
    Real e3[3] = {0.0, 0.0, 1.0} "Unit symmetry axis e1 x e2";
    Real a = 0.5 "u^2 curvature coefficient [1/m]";
    Real b = 0.5 "v^2 curvature coefficient [1/m]";
    Real uMin = -2.0;
    Real uMax = 2.0;
    Real vMin = -2.0;
    Real vMax = 2.0;
    Real side = 1.0 "+1: free normal aligns with +(Su x Sv) (+e3 at apex); -1: opposite";
    Boolean periodicU = false "Paraboloid patch is open";
    Boolean periodicV = false "Paraboloid patch is open";
    Real regTol = 1e-12;
    Real condTol = 1e-6;
    Real tieTol = 1e-9;
  end Spec;

  redeclare function validate
    input Spec spec;
    output Boolean ok;
    output String message;
  protected
    Real e1xe2[3];
  algorithm
    e1xe2 := cross(spec.e1, spec.e2);
    if spec.periodicU or spec.periodicV then
      ok := false;
      message := "Paraboloid3D cannot be periodic";
    elseif spec.uMax <= spec.uMin or spec.vMax <= spec.vMin then
      ok := false;
      message := "Paraboloid3D requires uMax > uMin and vMax > vMin";
    elseif abs(abs(spec.side) - 1.0) > 1e-12 then
      ok := false;
      message := "Paraboloid3D requires side in {-1, +1}";
    elseif abs(spec.e1*spec.e1 - 1.0) > 1e-9 or abs(spec.e2*spec.e2 - 1.0) > 1e-9 or abs(spec.e3*spec.e3 - 1.0) > 1e-9
           or abs(spec.e1*spec.e2) > 1e-9 or sqrt((e1xe2 - spec.e3)*(e1xe2 - spec.e3)) > 1e-9 then
      ok := false;
      message := "Paraboloid3D requires right-handed orthonormal (e1, e2, e3)";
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
    S := spec.p0 + u*spec.e1 + v*spec.e2 + (spec.a*u*u + spec.b*v*v)*spec.e3;
    Su := spec.e1 + (2.0*spec.a*u)*spec.e3;
    Sv := spec.e2 + (2.0*spec.b*v)*spec.e3;
    Suu := (2.0*spec.a)*spec.e3;
    Suv := {0.0, 0.0, 0.0};
    Svv := (2.0*spec.b)*spec.e3;
  end eval;

  redeclare function openExtension_der
    "Exact first derivative of d = (c - S(u, v)) . n(u, v) on a constrained paraboloid edge or fixed corner.
     On a moving 1-D edge (u clamped, v free; or v clamped, u free), r = c - S is not orthogonal to n_s,
     so d_dot = n.c_dot + (r . n_s) * s_dot! On a fixed corner, n is constant => d_dot = n.c_dot."
    input Spec spec;
    input T.SurfaceQueryResult res;
    input Real c[3];
    input Real dc[3];
    output Real dd;
  protected
    Real uTol = 1e-12*max(1.0, spec.uMax - spec.uMin);
    Real vTol = 1e-12*max(1.0, spec.vMax - spec.vMin);
    Boolean uClamped = abs(res.u - spec.uMin) <= uTol or abs(res.u - spec.uMax) <= uTol;
    Boolean vClamped = abs(res.v - spec.vMin) <= vTol or abs(res.v - spec.vMax) <= vTol;
    Real S[3], Su[3], Sv[3], Suu[3], Suv[3], Svv[3], r[3];
    Real Qs[3], Qss[3], cr[3], crs[3], m, un[3], ms, ns[3], Ae, sdot;
  algorithm
    if uClamped and (not vClamped) then
      // Moving along free v at fixed u
      (S, Su, Sv, Suu, Suv, Svv) := eval(spec, res.u, res.v);
      r := c - S;
      Qs := Sv; Qss := Svv;
      crs := cross(Su, Svv);
    elseif vClamped and (not uClamped) then
      // Moving along free u at fixed v
      (S, Su, Sv, Suu, Suv, Svv) := eval(spec, res.u, res.v);
      r := c - S;
      Qs := Su; Qss := Suu;
      crs := cross(Suu, Sv);
    else
      // Fixed corner: foot and normal are both constant
      dd := res.n*dc;
      return;
    end if;

    Ae := Qs*Qs - r*Qss;
    if abs(Ae) <= 1e-15 then
      dd := res.n*dc;
      return;
    end if;
    sdot := (dc*Qs)/Ae;
    cr := cross(Su, Sv);
    m := sqrt(cr*cr);
    un := cr/m;
    ms := crs*un;
    ns := spec.side*(crs - ms*un)/m;
    dd := res.n*dc + (r*ns)*sdot;
  end openExtension_der;

  redeclare function openExtension_der2
    "Exact second derivative of d = (c - S(u, v)) . n(u, v) on a constrained paraboloid edge or fixed corner:
     d_ddot = r_ddot.n + 2*(r_dot.n_dot) + r.n_ddot with exact edge acceleration s_ddot and cr_ss == 0."
    input Spec spec;
    input T.SurfaceQueryResult res;
    input Real c[3];
    input Real dc[3];
    input Real ddc[3];
    output Real ddd;
  protected
    Real uTol = 1e-12*max(1.0, spec.uMax - spec.uMin);
    Real vTol = 1e-12*max(1.0, spec.vMax - spec.vMin);
    Boolean uClamped = abs(res.u - spec.uMin) <= uTol or abs(res.u - spec.uMax) <= uTol;
    Boolean vClamped = abs(res.v - spec.vMin) <= vTol or abs(res.v - spec.vMax) <= vTol;
    Real S[3], Su[3], Sv[3], Suu[3], Suv[3], Svv[3], r[3];
    Real Qs[3], Qss[3], cr[3], crs[3], m, un[3], ms, mss, uns[3], unss[3], ns[3], nss[3];
    Real Ae, sdot, sddot, rdot[3], rddot[3], ndot[3], nddot[3];
  algorithm
    if uClamped and (not vClamped) then
      (S, Su, Sv, Suu, Suv, Svv) := eval(spec, res.u, res.v);
      r := c - S;
      Qs := Sv; Qss := Svv;
      crs := cross(Su, Svv);
    elseif vClamped and (not uClamped) then
      (S, Su, Sv, Suu, Suv, Svv) := eval(spec, res.u, res.v);
      r := c - S;
      Qs := Su; Qss := Suu;
      crs := cross(Suu, Sv);
    else
      // Fixed corner: foot and normal are both constant
      ddd := res.n*ddc;
      return;
    end if;

    Ae := Qs*Qs - r*Qss;
    if abs(Ae) <= 1e-15 then
      ddd := res.n*ddc;
      return;
    end if;
    sdot := (dc*Qs)/Ae;
    sddot := (ddc*Qs + 2.0*(dc*Qss)*sdot - 3.0*(Qs*Qss)*sdot*sdot)/Ae;

    cr := cross(Su, Sv);
    m := sqrt(cr*cr);
    un := cr/m;
    ms := crs*un;
    uns := (crs - ms*un)/m;
    // Since cr_ss == 0 identically on a quadratic paraboloid, m_ss = (crs.crs - ms^2)/m and u_n_ss = (-2*ms*uns - mss*un)/m
    mss := (crs*crs - ms*ms)/m;
    unss := (-2.0*ms*uns - mss*un)/m;
    ns := spec.side*uns;
    nss := spec.side*unss;

    rdot := dc - Qs*sdot;
    rddot := ddc - Qs*sddot - Qss*(sdot*sdot);
    ndot := ns*sdot;
    nddot := ns*sddot + nss*(sdot*sdot);
    ddd := rddot*res.n + 2.0*(rdot*ndot) + r*nddot;
  end openExtension_der2;

  function polishStationaryUV
    "Safeguarded 2-D Newton polish on original paraboloid stationary equations f1 = (xc - u) + 2a*u*w = 0, f2 = (yc - v) + 2b*v*w = 0"
    input Real a;
    input Real b;
    input Real xc;
    input Real yc;
    input Real zc;
    input Real u0;
    input Real v0;
    output Real u;
    output Real v;
    output Boolean converged;
  protected
    Real w, f1, f2, j11, j12, j22, det, du, dv, scale;
  algorithm
    u := u0;
    v := v0;
    converged := false;
    scale := max(1.0, abs(xc) + abs(yc) + abs(zc) + abs(u0) + abs(v0));
    for it in 1:15 loop
      w := zc - a*u*u - b*v*v;
      f1 := (xc - u) + 2.0*a*u*w;
      f2 := (yc - v) + 2.0*b*v*w;
      if abs(f1) + abs(f2) <= 1e-13*scale then
        converged := true;
        return;
      end if;
      j11 := -1.0 + 2.0*a*w - 4.0*a*a*u*u;
      j12 := -4.0*a*b*u*v;
      j22 := -1.0 + 2.0*b*w - 4.0*b*b*v*v;
      det := j11*j22 - j12*j12;
      if abs(det) <= 1e-18 then
        return;
      end if;
      du := -(j22*f1 - j12*f2)/det;
      dv := -(-j12*f1 + j11*f2)/det;
      du := max(-0.5, min(0.5, du));
      dv := max(-0.5, min(0.5, dv));
      u := u + du;
      v := v + dv;
      if abs(du) + abs(dv) <= 1e-14*(1.0 + abs(u) + abs(v)) then
        w := zc - a*u*u - b*v*v;
        f1 := (xc - u) + 2.0*a*u*w;
        f2 := (yc - v) + 2.0*b*v*w;
        converged := abs(f1) + abs(f2) <= 1e-11*scale;
        return;
      end if;
    end for;
    w := zc - a*u*u - b*v*v;
    f1 := (xc - u) + 2.0*a*u*w;
    f2 := (yc - v) + 2.0*b*v*w;
    converged := abs(f1) + abs(f2) <= 1e-11*scale;
  end polishStationaryUV;

  redeclare function project
    input Spec spec;
    input Real c[3];
    input Real R = 0.0;
    input Real loadMargin = 0.0;
    output T.SurfaceQueryResult res;
  protected
    constant Integer MAX_CANDS = 32;
    Boolean ok, reg;
    String msg;
    Real r0[3], xc, yc, zc, a, b, loadThresh;
    Real uSpan, vSpan, uMaxAbs, vMaxAbs, sagA, sagB;
    Boolean aIsZero, bIsZero, aEqB;

    Integer nRaw = 0;
    Real rawU[MAX_CANDS], rawV[MAX_CANDS];

    Integer nAdm = 0;
    Real admU[MAX_CANDS], admV[MAX_CANDS], admDist[MAX_CANDS];

    Real bestDist = 1e300;
    Real bestU = 0.0, bestV = 0.0;
    Boolean bestIsOpen = true;
    Boolean bestIsDegen = false;
    Boolean anyUnresolved = false;
    Boolean ringAmbiguous = false;
    Real ringDist = 1e30;

    Real au0, au1, bv0, bv1, auMin, auMax, bvMin, bvMax, wMin, wMax;
    Real rhoC, rhoMax, r2, ringR, r2BoxMin, r2BoxMax, r2Tol, uNear0, vNear0, uFar0, vFar0;
    Real roots6[6], tRoots[12], wPts[4], wA, wB, loW, hiW;
    Real p5[6], wBern[6], epsW, wVal, denA, denB, uCand, vCand, uPol, vPol, disc;
    Real S[3], Su[3], Sv[3], Suu[3], Suv[3], Svv[3], r[3], dist;
    Real nOut[3], dOut, tanRes, condM, edgeVal, secondD, uTol, vTol;
    Integer nR, nPts, nSegs, nLoaded, nTiedBest;
    Boolean subRes, conv, dup, poleAConv, poleBConv, segUnresA, segUnresB;
    Real qa, qb, qc, qd, qe, a2, b2, ab;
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
    a := spec.a;
    b := spec.b;
    loadThresh := max(0.0, R + loadMargin);
    uSpan := spec.uMax - spec.uMin;
    vSpan := spec.vMax - spec.vMin;
    uTol := spec.tieTol;
    vTol := spec.tieTol;

    // Span-scaled sag checks for degree reduction (never drops a=1e-16 on [-2e16, 2e16]!)
    uMaxAbs := max(abs(spec.uMin), abs(spec.uMax));
    vMaxAbs := max(abs(spec.vMin), abs(spec.vMax));
    sagA := abs(a)*uMaxAbs*uMaxAbs;
    sagB := abs(b)*vMaxAbs*vMaxAbs;
    aIsZero := (a == 0.0) or (sagA <= 1e-15*max(uSpan, 1e-300));
    bIsZero := (b == 0.0) or (sagB <= 1e-15*max(vSpan, 1e-300));
    aEqB := (not aIsZero) and (not bIsZero) and (abs(a - b) <= 1e-14*max(abs(a), abs(b)));

    // =========================================================================
    // 1. Exact global interior stationary enumeration (scale-aware degree reduction)
    // =========================================================================
    if aIsZero and bIsZero then
      nRaw := 1; rawU[1] := xc; rawV[1] := yc;

    elseif bIsZero then
      (nR, roots6, subRes) := B.solveCubicOnInterval(2.0*a*a, 0.0, 1.0 - 2.0*a*zc, -xc, spec.uMin - uTol, spec.uMax + uTol);
      if not subRes then
        anyUnresolved := true;
      end if;
      for i in 1:nR loop
        if nRaw < MAX_CANDS then
          nRaw := nRaw + 1; rawU[nRaw] := roots6[i]; rawV[nRaw] := yc;
        end if;
      end for;

    elseif aIsZero then
      (nR, roots6, subRes) := B.solveCubicOnInterval(2.0*b*b, 0.0, 1.0 - 2.0*b*zc, -yc, spec.vMin - vTol, spec.vMax + vTol);
      if not subRes then
        anyUnresolved := true;
      end if;
      for i in 1:nR loop
        if nRaw < MAX_CANDS then
          nRaw := nRaw + 1; rawU[nRaw] := xc; rawV[nRaw] := roots6[i];
        end if;
      end for;

    elseif aEqB then
      // Circular paraboloid of revolution z = a*(u^2 + v^2)
      rhoC := sqrt(xc*xc + yc*yc);
      if rhoC == 0.0 then
        nRaw := 1; rawU[1] := 0.0; rawV[1] := 0.0;
        r2 := (zc - 0.5/a)/a;
        uNear0 := max(spec.uMin, min(spec.uMax, 0.0));
        vNear0 := max(spec.vMin, min(spec.vMax, 0.0));
        uFar0 := if abs(spec.uMin) >= abs(spec.uMax) then spec.uMin else spec.uMax;
        vFar0 := if abs(spec.vMin) >= abs(spec.vMax) then spec.vMin else spec.vMax;
        r2BoxMin := uNear0*uNear0 + vNear0*vNear0;
        r2BoxMax := uFar0*uFar0 + vFar0*vFar0;
        // Scale-relative tolerance (works from a=1e-16 up to a=1e8 micro-bowls!)
        r2Tol := 1e-12*max(r2BoxMax, 1e-300);
        if r2 > r2Tol and r2 > r2BoxMin + r2Tol and r2 < r2BoxMax - r2Tol then
          ringR := sqrt(r2);
          ringDist := sqrt(r2 + 0.25/(a*a));
          ringAmbiguous := true;
          // Construct an explicit in-domain witness (u, v) on the ring inside [uMin, uMax] x [vMin, vMax]
          // Binary search along straight segment from nearest box point (r2BoxMin < r2) to farthest box corner (r2BoxMax > r2)
          // gives a guaranteed interior point on the circle u^2 + v^2 = r2!
          disc := (uFar0 - uNear0)^2 + (vFar0 - vNear0)^2;
          if disc > 0.0 then
            // Solve |(uNear0, vNear0) + t*(du, dv)|^2 = r2 for t in (0, 1)
            qa := disc;
            qb := 2.0*(uNear0*(uFar0 - uNear0) + vNear0*(vFar0 - vNear0));
            qc := r2BoxMin - r2;
            wVal := (-qb + sqrt(max(0.0, qb*qb - 4.0*qa*qc)))/(2.0*qa);
            uCand := uNear0 + wVal*(uFar0 - uNear0);
            vCand := vNear0 + wVal*(vFar0 - vNear0);
            if nRaw < MAX_CANDS then
              nRaw := nRaw + 1; rawU[nRaw] := uCand; rawV[nRaw] := vCand;
            end if;
          end if;
        end if;
      else
        rhoMax := sqrt(uMaxAbs*uMaxAbs + vMaxAbs*vMaxAbs) + max(uTol, vTol);
        (nR, roots6, subRes) := B.solveCubicOnInterval(2.0*a*a, 0.0, 1.0 - 2.0*a*zc, -rhoC, -rhoMax, rhoMax);
        if not subRes then
          anyUnresolved := true;
        end if;
        for i in 1:nR loop
          if nRaw < MAX_CANDS then
            nRaw := nRaw + 1;
            rawU[nRaw] := roots6[i]*(xc/rhoC);
            rawV[nRaw] := roots6[i]*(yc/rhoC);
          end if;
        end for;
      end if;

    elseif yc == 0.0 then
      // Exact y = 0 symmetry plane of an elliptic/hyperbolic paraboloid (a != 0, b != 0, a != b):
      // factors out the spurious (1 - 2*b*w)^2 pole cleanly into two exact branches:
      //   (1) v = 0: exact planar cubic 2*a^2*u^3 + (1 - 2*a*zc)*u - xc = 0
      //   (2) w = 1/(2b) (v != 0): u = xc/(1 - a/b), v = +-sqrt((zc - 1/(2b) - a*u^2)/b)
      (nR, roots6, subRes) := B.solveCubicOnInterval(2.0*a*a, 0.0, 1.0 - 2.0*a*zc, -xc, spec.uMin, spec.uMax);
      if not subRes then
        anyUnresolved := true;
      end if;
      for i in 1:nR loop
        if nRaw < MAX_CANDS then
          nRaw := nRaw + 1; rawU[nRaw] := roots6[i]; rawV[nRaw] := 0.0;
        end if;
      end for;
      uCand := xc/(1.0 - a/b);
      disc := (zc - 0.5/b - a*uCand*uCand)/b;
      if disc > 1e-12 then
        vCand := sqrt(disc);
        if nRaw + 2 <= MAX_CANDS then
          nRaw := nRaw + 1; rawU[nRaw] := uCand; rawV[nRaw] := vCand;
          nRaw := nRaw + 1; rawU[nRaw] := uCand; rawV[nRaw] := -vCand;
        end if;
      elseif disc >= -1e-12 then
        if nRaw < MAX_CANDS then
          nRaw := nRaw + 1; rawU[nRaw] := uCand; rawV[nRaw] := 0.0;
        end if;
      end if;

    elseif xc == 0.0 then
      // Exact x = 0 symmetry plane (a != 0, b != 0, a != b, yc != 0):
      // factors out the spurious (1 - 2*a*w)^2 pole cleanly into two exact branches:
      //   (1) u = 0: exact planar cubic 2*b^2*v^3 + (1 - 2*b*zc)*v - yc = 0
      //   (2) w = 1/(2a) (u != 0): v = yc/(1 - b/a), u = +-sqrt((zc - 1/(2a) - b*v^2)/a)
      (nR, roots6, subRes) := B.solveCubicOnInterval(2.0*b*b, 0.0, 1.0 - 2.0*b*zc, -yc, spec.vMin, spec.vMax);
      if not subRes then
        anyUnresolved := true;
      end if;
      for i in 1:nR loop
        if nRaw < MAX_CANDS then
          nRaw := nRaw + 1; rawU[nRaw] := 0.0; rawV[nRaw] := roots6[i];
        end if;
      end for;
      vCand := yc/(1.0 - b/a);
      disc := (zc - 0.5/a - b*vCand*vCand)/a;
      if disc > 1e-12 then
        uCand := sqrt(disc);
        if nRaw + 2 <= MAX_CANDS then
          nRaw := nRaw + 1; rawU[nRaw] := uCand; rawV[nRaw] := vCand;
          nRaw := nRaw + 1; rawU[nRaw] := -uCand; rawV[nRaw] := vCand;
        end if;
      elseif disc >= -1e-12 then
        if nRaw < MAX_CANDS then
          nRaw := nRaw + 1; rawU[nRaw] := 0.0; rawV[nRaw] := vCand;
        end if;
      end if;

    else
      // General elliptic / hyperbolic paraboloid (a != 0, b != 0, a != b, xc != 0, yc != 0)
      au0 := a*spec.uMin*spec.uMin; au1 := a*spec.uMax*spec.uMax;
      auMin := min(au0, au1); auMax := max(au0, au1);
      if spec.uMin <= 0.0 and spec.uMax >= 0.0 then
        auMin := min(auMin, 0.0); auMax := max(auMax, 0.0);
      end if;
      bv0 := b*spec.vMin*spec.vMin; bv1 := b*spec.vMax*spec.vMax;
      bvMin := min(bv0, bv1); bvMax := max(bv0, bv1);
      if spec.vMin <= 0.0 and spec.vMax >= 0.0 then
        bvMin := min(bvMin, 0.0); bvMax := max(bvMax, 0.0);
      end if;
      wMin := zc - (auMax + bvMax) - 1e-6*max(1.0, abs(auMax) + abs(bvMax));
      wMax := zc - (auMin + bvMin) + 1e-6*max(1.0, abs(auMin) + abs(bvMin));

      a2 := a*a; b2 := b*b; ab := a*b;
      qa := 1.0;
      qb := -4.0*(a + b);
      qc := 4.0*(a2 + 4.0*ab + b2);
      qd := -16.0*ab*(a + b);
      qe := 16.0*a2*b2;
      p5[1] := -zc*qa + a*xc*xc + b*yc*yc;
      p5[2] := qa - zc*qb - 4.0*b*a*xc*xc - 4.0*a*b*yc*yc;
      p5[3] := qb - zc*qc + 4.0*a*b2*xc*xc + 4.0*b*a2*yc*yc;
      p5[4] := qc - zc*qd;
      p5[5] := qd - zc*qe;
      p5[6] := qe;

      wA := 0.5/a;
      wB := 0.5/b;
      wPts[1] := wMin;
      nPts := 1;
      if wA > wMin + 1e-12 and wA < wMax - 1e-12 and wB > wMin + 1e-12 and wB < wMax - 1e-12 then
        wPts[2] := min(wA, wB);
        wPts[3] := max(wA, wB);
        wPts[4] := wMax;
        nPts := 4;
      elseif wA > wMin + 1e-12 and wA < wMax - 1e-12 then
        wPts[2] := wA;
        wPts[3] := wMax;
        nPts := 3;
      elseif wB > wMin + 1e-12 and wB < wMax - 1e-12 then
        wPts[2] := wB;
        wPts[3] := wMax;
        nPts := 3;
      else
        wPts[2] := wMax;
        nPts := 2;
      end if;

      // Exact pole / near-pole recovery FIRST in the well-conditioned original (u, v) coordinates
      poleAConv := false;
      poleBConv := false;
      if wA >= wMin - 1e-9 and wA <= wMax + 1e-9 then
        vCand := yc/(1.0 - b/a);
        disc := (zc - wA - b*vCand*vCand)/a;
        if disc >= -1e-12 then
          uCand := sqrt(max(0.0, disc));
          poleAConv := true;
          for sgn in 1:2 loop
            (uPol, vPol, conv) := polishStationaryUV(a, b, xc, yc, zc, if sgn == 1 then uCand else -uCand, vCand);
            if conv and nRaw < MAX_CANDS then
              nRaw := nRaw + 1; rawU[nRaw] := uPol; rawV[nRaw] := vPol;
            else
              poleAConv := false;
            end if;
          end for;
        end if;
      end if;

      if wB >= wMin - 1e-9 and wB <= wMax + 1e-9 then
        uCand := xc/(1.0 - a/b);
        disc := (zc - wB - a*uCand*uCand)/b;
        if disc >= -1e-12 then
          vCand := sqrt(max(0.0, disc));
          poleBConv := true;
          for sgn in 1:2 loop
            (uPol, vPol, conv) := polishStationaryUV(a, b, xc, yc, zc, uCand, if sgn == 1 then vCand else -vCand);
            if conv and nRaw < MAX_CANDS then
              nRaw := nRaw + 1; rawU[nRaw] := uPol; rawV[nRaw] := vPol;
            else
              poleBConv := false;
            end if;
          end for;
        end if;
      end if;

      nSegs := nPts - 1;
      for seg in 1:nSegs loop
        loW := wPts[seg];
        hiW := wPts[seg + 1];
        if hiW > loW + 1e-14 then
          (wBern, epsW) := B.powerToBernstein5(p5, loW, hiW);
          (nR, tRoots, subRes) := B.isolateRootsQuintic(wBern, epsW);
          for i in 1:nR loop
            wVal := loW + tRoots[i]*(hiW - loW);
            denA := 1.0 - 2.0*a*wVal;
            denB := 1.0 - 2.0*b*wVal;
            if abs(denA) > 1e-9 and abs(denB) > 1e-9 then
              uCand := xc/denA;
              vCand := yc/denB;
              (uPol, vPol, conv) := polishStationaryUV(a, b, xc, yc, zc, uCand, vCand);
              if conv and nRaw < MAX_CANDS then
                nRaw := nRaw + 1; rawU[nRaw] := uPol; rawV[nRaw] := vPol;
              elseif not conv then
                anyUnresolved := true;
              end if;
            end if;
          end for;
          if not subRes then
            // Excuse near-pole Bernstein uncertainty ONLY if the corresponding original-equation pole pair converged!
            segUnresA := (abs(loW - wA) <= 1e-9 or abs(hiW - wA) <= 1e-9) and poleAConv and abs(xc) <= 1e-4;
            segUnresB := (abs(loW - wB) <= 1e-9 or abs(hiW - wB) <= 1e-9) and poleBConv and abs(yc) <= 1e-4;
            if (not segUnresA) and (not segUnresB) then
              anyUnresolved := true;
            end if;
          end if;
        end if;
      end for;
    end if;

    // =========================================================================
    // 2. Evaluate & filter all interior stationary candidates (Hessian + dedup)
    // =========================================================================
    for i in 1:nRaw loop
      uCand := rawU[i];
      vCand := rawV[i];
      if uCand >= spec.uMin - uTol and uCand <= spec.uMax + uTol
         and vCand >= spec.vMin - vTol and vCand <= spec.vMax + vTol then
        uCand := max(spec.uMin, min(spec.uMax, uCand));
        vCand := max(spec.vMin, min(spec.vMax, vCand));
        (S, Su, Sv, Suu, Suv, Svv) := eval(spec, uCand, vCand);
        r := c - S;
        dist := sqrt(r*r);
        (reg, nOut, dOut, tanRes, condM) := metricDiagnostics(spec.side, r, Su, Sv, Suu, Suv, Svv, spec.regTol);

        if reg and tanRes <= 1e-7*max(1.0, dist) then
          dup := false;
          for j in 1:nAdm loop
            if abs(admU[j] - uCand) <= 1e-9*max(1.0, uSpan) and abs(admV[j] - vCand) <= 1e-9*max(1.0, vSpan) then
              dup := true;
            end if;
          end for;
          if condM > spec.condTol then
            if not dup and nAdm < MAX_CANDS then
              nAdm := nAdm + 1;
              admU[nAdm] := uCand;
              admV[nAdm] := vCand;
              admDist[nAdm] := dist;
            end if;
            if (dist < bestDist - spec.tieTol)
               or (bestIsOpen and dist <= bestDist + spec.tieTol)
               or ((not bestIsOpen) and abs(dist - bestDist) <= spec.tieTol and (uCand < bestU or (abs(uCand - bestU) <= 1e-12 and vCand < bestV))) then
              bestDist := dist;
              bestU := uCand;
              bestV := vCand;
              bestIsOpen := false;
              bestIsDegen := false;
            end if;
          elseif abs(condM) <= spec.condTol then
            if dist < bestDist - spec.tieTol or (bestIsOpen and dist <= bestDist + spec.tieTol) then
              bestDist := dist;
              bestU := uCand;
              bestV := vCand;
              bestIsOpen := false;
              bestIsDegen := true;
            end if;
          end if;
        end if;
      end if;
    end for;

    // =========================================================================
    // 3. Exact bounded boundary minimization: 4 edge cubics + 4 corners (propagates subRes!)
    // =========================================================================
    for k in 1:2 loop
      edgeVal := if k == 1 then spec.uMin else spec.uMax;
      if bestIsOpen or abs(xc - edgeVal) <= bestDist + spec.tieTol then
        if not bIsZero then
          (nR, roots6, subRes) := B.solveCubicOnInterval(2.0*b*b, 0.0, 1.0 - 2.0*b*(zc - a*edgeVal*edgeVal), -yc, spec.vMin, spec.vMax);
          if not subRes then
            anyUnresolved := true;
          end if;
          for i in 1:nR loop
            (S, Su, Sv, Suu, Suv, Svv) := eval(spec, edgeVal, roots6[i]);
            dist := sqrt((c - S)*(c - S));
            if dist < bestDist - spec.tieTol or (bestIsOpen and dist < bestDist) then
              bestDist := dist; bestU := edgeVal; bestV := roots6[i]; bestIsOpen := true; bestIsDegen := false;
            end if;
          end for;
        else
          vCand := max(spec.vMin, min(spec.vMax, yc));
          (S, Su, Sv, Suu, Suv, Svv) := eval(spec, edgeVal, vCand);
          dist := sqrt((c - S)*(c - S));
          if dist < bestDist - spec.tieTol or (bestIsOpen and dist < bestDist) then
            bestDist := dist; bestU := edgeVal; bestV := vCand; bestIsOpen := true; bestIsDegen := false;
          end if;
        end if;
      end if;
    end for;

    for k in 1:2 loop
      edgeVal := if k == 1 then spec.vMin else spec.vMax;
      if bestIsOpen or abs(yc - edgeVal) <= bestDist + spec.tieTol then
        if not aIsZero then
          (nR, roots6, subRes) := B.solveCubicOnInterval(2.0*a*a, 0.0, 1.0 - 2.0*a*(zc - b*edgeVal*edgeVal), -xc, spec.uMin, spec.uMax);
          if not subRes then
            anyUnresolved := true;
          end if;
          for i in 1:nR loop
            (S, Su, Sv, Suu, Suv, Svv) := eval(spec, roots6[i], edgeVal);
            dist := sqrt((c - S)*(c - S));
            if dist < bestDist - spec.tieTol or (bestIsOpen and dist < bestDist) then
              bestDist := dist; bestU := roots6[i]; bestV := edgeVal; bestIsOpen := true; bestIsDegen := false;
            end if;
          end for;
        else
          uCand := max(spec.uMin, min(spec.uMax, xc));
          (S, Su, Sv, Suu, Suv, Svv) := eval(spec, uCand, edgeVal);
          dist := sqrt((c - S)*(c - S));
          if dist < bestDist - spec.tieTol or (bestIsOpen and dist < bestDist) then
            bestDist := dist; bestU := uCand; bestV := edgeVal; bestIsOpen := true; bestIsDegen := false;
          end if;
        end if;
      end if;
    end for;

    // 4 corners
    for ku in 1:2 loop
      uCand := if ku == 1 then spec.uMin else spec.uMax;
      for kv in 1:2 loop
        vCand := if kv == 1 then spec.vMin else spec.vMax;
        (S, Su, Sv, Suu, Suv, Svv) := eval(spec, uCand, vCand);
        dist := sqrt((c - S)*(c - S));
        if dist < bestDist - spec.tieTol or (bestIsOpen and dist < bestDist) then
          bestDist := dist; bestU := uCand; bestV := vCand; bestIsOpen := true; bestIsDegen := false;
        end if;
      end for;
    end for;

    // =========================================================================
    // 4. Final frame evaluation & dual-threshold status classification
    // =========================================================================
    (S, Su, Sv, Suu, Suv, Svv) := eval(spec, bestU, bestV);
    r := c - S;
    (reg, nOut, dOut, tanRes, condM) := metricDiagnostics(spec.side, r, Su, Sv, Suu, Suv, Svv, spec.regTol);

    res.u := bestU;
    res.v := bestV;
    res.q := S;
    res.n := nOut;
    res.dist := sqrt(r*r);
    res.d := dOut;
    res.tanResidual := tanRes;
    res.condMargin := if bestIsOpen then 1.0 else condM;

    secondD := if ringAmbiguous then ringDist else 1e30;
    nLoaded := if ringAmbiguous and loadThresh > 0.0 and ringDist <= loadThresh then 2 else 0;
    nTiedBest := if ringAmbiguous and ringDist <= res.dist + spec.tieTol then 2 else 0;

    for j in 1:nAdm loop
      if loadThresh > 0.0 and admDist[j] <= loadThresh then
        nLoaded := nLoaded + 1;
      end if;
      if admDist[j] <= res.dist + spec.tieTol then
        nTiedBest := nTiedBest + 1;
      end if;
      if (bestIsOpen or abs(admU[j] - bestU) > 1e-9*max(1.0, uSpan) or abs(admV[j] - bestV) > 1e-9*max(1.0, vSpan)) and admDist[j] < secondD then
        secondD := admDist[j];
      end if;
    end for;
    res.secondDist := secondD;

    if bestIsOpen then
      res.boundary := T.Boundary.OPEN;
    else
      res.boundary := T.Boundary.INTERIOR;
    end if;

    if bestIsDegen or (not bestIsOpen and condM <= spec.condTol) then
      res.status := T.Status.DEGENERATE;
      res.candidateCount := nLoaded;
    elseif anyUnresolved then
      res.status := T.Status.UNRESOLVED;
      res.candidateCount := nLoaded;
    elseif ringAmbiguous
           or (loadThresh > 0.0 and nLoaded >= 2)
           or (bestIsOpen and loadThresh > 0.0 and nLoaded >= 1)
           or (not bestIsOpen and nTiedBest >= 2) then
      res.status := T.Status.AMBIGUOUS;
      res.candidateCount := max(2, max(nLoaded, nTiedBest));
    elseif bestIsOpen then
      res.status := T.Status.OFF_SPAN;
      res.candidateCount := 0;
    else
      res.status := T.Status.QUALIFIED;
      res.candidateCount := 1;
    end if;
  end project;

end Paraboloid3D;
