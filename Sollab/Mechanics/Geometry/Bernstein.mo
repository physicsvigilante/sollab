within Sollab.Mechanics.Geometry;
package Bernstein
  "Certified 1-D Bernstein polynomial evaluation, variation-diminishing root isolation, and exact cubic root helpers"

  function evalCubic2D "Evaluate a 2-D cubic Bezier curve B(t), B'(t), B''(t) on t in [0, 1]"
    input Real bx[4];
    input Real by[4];
    input Real t;
    output Real qx;
    output Real qy;
    output Real dqx;
    output Real dqy;
    output Real ddqx;
    output Real ddqy;
  protected
    Real s = 1.0 - t;
    Real s2 = s*s;
    Real t2 = t*t;
    Real b0 = s2*s;
    Real b1 = 3.0*s2*t;
    Real b2 = 3.0*s*t2;
    Real b3 = t2*t;
    Real d0x = bx[2] - bx[1], d1x = bx[3] - bx[2], d2x = bx[4] - bx[3];
    Real d0y = by[2] - by[1], d1y = by[3] - by[2], d2y = by[4] - by[3];
  algorithm
    qx := b0*bx[1] + b1*bx[2] + b2*bx[3] + b3*bx[4];
    qy := b0*by[1] + b1*by[2] + b2*by[3] + b3*by[4];
    dqx := 3.0*(s2*d0x + 2.0*s*t*d1x + t2*d2x);
    dqy := 3.0*(s2*d0y + 2.0*s*t*d1y + t2*d2y);
    ddqx := 6.0*(s*(d1x - d0x) + t*(d2x - d1x));
    ddqy := 6.0*(s*(d1y - d0y) + t*(d2y - d1y));
  end evalCubic2D;

  function cubicStationaryQuintic
    "Build exact degree-5 Bernstein coefficients w[6] of g(t) = (B(t) - c) . B'(t) and a conservative roundoff bound"
    input Real bx[4];
    input Real by[4];
    input Real cx;
    input Real cy;
    output Real w[6];
    output Real errBound;
  protected
    Real dx[4], dy[4], vx[3], vy[3];
    Real dMax = 0.0, vMax = 0.0, m;
    Real p00, p01, p02, p10, p11, p12, p20, p21, p22, p30, p31, p32;
  algorithm
    for i in 1:4 loop
      dx[i] := bx[i] - cx;
      dy[i] := by[i] - cy;
      m := abs(dx[i]) + abs(dy[i]);
      if m > dMax then
        dMax := m;
      end if;
    end for;
    for j in 1:3 loop
      vx[j] := 3.0*(bx[j + 1] - bx[j]);
      vy[j] := 3.0*(by[j + 1] - by[j]);
      m := abs(vx[j]) + abs(vy[j]);
      if m > vMax then
        vMax := m;
      end if;
    end for;
    p00 := dx[1]*vx[1] + dy[1]*vy[1];
    p01 := dx[1]*vx[2] + dy[1]*vy[2];
    p02 := dx[1]*vx[3] + dy[1]*vy[3];
    p10 := dx[2]*vx[1] + dy[2]*vy[1];
    p11 := dx[2]*vx[2] + dy[2]*vy[2];
    p12 := dx[2]*vx[3] + dy[2]*vy[3];
    p20 := dx[3]*vx[1] + dy[3]*vy[1];
    p21 := dx[3]*vx[2] + dy[3]*vy[2];
    p22 := dx[3]*vx[3] + dy[3]*vy[3];
    p30 := dx[4]*vx[1] + dy[4]*vy[1];
    p31 := dx[4]*vx[2] + dy[4]*vy[2];
    p32 := dx[4]*vx[3] + dy[4]*vy[3];

    w[1] := p00;
    w[2] := 0.4*p01 + 0.6*p10;
    w[3] := 0.1*p02 + 0.6*p11 + 0.3*p20;
    w[4] := 0.3*p12 + 0.6*p21 + 0.1*p30;
    w[5] := 0.6*p22 + 0.4*p31;
    w[6] := p32;
    errBound := 64.0*2.220446049250313e-16*max(dMax*vMax, 1e-30);
  end cubicStationaryQuintic;

  function powerToBernstein5
    "Convert P(x) = sum_{j=0}^5 p[j+1]*x^j on [a, b] into degree-5 Bernstein form on [0, 1] with roundoff bound"
    input Real p[6];
    input Real a;
    input Real b;
    output Real w[6];
    output Real errBound;
  protected
    Real h = b - a;
    Real c[6] "Power coefficients of Q(t) = P(a + h*t)";
    Real hp;
    Real xMag = max(abs(a), abs(b));
    Real magSum = 0.0;
    Real xp = 1.0;
    Real a2, a3, a4, a5;
  algorithm
    a2 := a*a;
    a3 := a2*a;
    a4 := a3*a;
    a5 := a4*a;
    // Exact Taylor shift Q(t) = P(a + h*t)
    c[1] := p[1] + p[2]*a + p[3]*a2 + p[4]*a3 + p[5]*a4 + p[6]*a5;
    hp := h;
    c[2] := hp*(p[2] + 2.0*p[3]*a + 3.0*p[4]*a2 + 4.0*p[5]*a3 + 5.0*p[6]*a4);
    hp := hp*h;
    c[3] := hp*(p[3] + 3.0*p[4]*a + 6.0*p[5]*a2 + 10.0*p[6]*a3);
    hp := hp*h;
    c[4] := hp*(p[4] + 4.0*p[5]*a + 10.0*p[6]*a2);
    hp := hp*h;
    c[5] := hp*(p[5] + 5.0*p[6]*a);
    hp := hp*h;
    c[6] := hp*p[6];

    // Exact power -> degree-5 Bernstein conversion on [0, 1]
    w[1] := c[1];
    w[2] := c[1] + 0.2*c[2];
    w[3] := c[1] + 0.4*c[2] + 0.1*c[3];
    w[4] := c[1] + 0.6*c[2] + 0.3*c[3] + 0.1*c[4];
    w[5] := c[1] + 0.8*c[2] + 0.6*c[3] + 0.4*c[4] + 0.2*c[5];
    w[6] := c[1] + c[2] + c[3] + c[4] + c[5] + c[6];

    for j in 1:6 loop
      magSum := magSum + abs(p[j])*xp;
      xp := xp*max(xMag, 1.0);
    end for;
    errBound := 256.0*2.220446049250313e-16*max(magSum, 1e-30);
  end powerToBernstein5;

  function evalBernstein5 "Evaluate degree-5 Bernstein polynomial and its first derivative at t in [0, 1]"
    input Real w[6];
    input Real t;
    output Real val;
    output Real dval;
  protected
    Real s = 1.0 - t;
    Real b[6] = w;
  algorithm
    for r in 1:4 loop
      for i in 1:(6 - r) loop
        b[i] := s*b[i] + t*b[i + 1];
      end for;
    end for;
    dval := 5.0*(b[2] - b[1]);
    val := s*b[1] + t*b[2];
  end evalBernstein5;

  function splitBernstein5 "Exact midpoint (t = 0.5) de Casteljau split of degree-5 Bernstein polynomial"
    input Real w[6];
    output Real left[6];
    output Real right[6];
  protected
    Real b[6] = w;
  algorithm
    left[1] := b[1];
    right[6] := b[6];
    for r in 1:5 loop
      for i in 1:(6 - r) loop
        b[i] := 0.5*(b[i] + b[i + 1]);
      end for;
      left[r + 1] := b[1];
      right[6 - r] := b[6 - r];
    end for;
  end splitBernstein5;

  function deflateLeftEnd5
    "Deflate a known simple root at s = 0 (w[1] = 0): returns degree-elevated w(s)/s on [0, 1]"
    input Real w[6];
    output Real q[6];
  protected
    Real p4[5];
  algorithm
    // w(s)/s = sum_{k=1}^5 (5/k)*w[k+1]*B_{k-1}^4(s)
    p4[1] := 5.0*w[2];
    p4[2] := 2.5*w[3];
    p4[3] := (5.0/3.0)*w[4];
    p4[4] := 1.25*w[5];
    p4[5] := w[6];
    // Degree-elevate degree 4 -> degree 5
    q[1] := p4[1];
    q[2] := 0.2*p4[1] + 0.8*p4[2];
    q[3] := 0.4*p4[2] + 0.6*p4[3];
    q[4] := 0.6*p4[3] + 0.4*p4[4];
    q[5] := 0.8*p4[4] + 0.2*p4[5];
    q[6] := p4[5];
  end deflateLeftEnd5;

  function deflateRightEnd5
    "Deflate a known simple root at s = 1 (w[6] = 0): returns degree-elevated w(s)/(1 - s) on [0, 1]"
    input Real w[6];
    output Real q[6];
  protected
    Real p4[5];
  algorithm
    // w(s)/(1-s) = sum_{k=0}^4 (5/(5-k))*w[k+1]*B_k^4(s)
    p4[1] := w[1];
    p4[2] := 1.25*w[2];
    p4[3] := (5.0/3.0)*w[3];
    p4[4] := 2.5*w[4];
    p4[5] := 5.0*w[5];
    q[1] := p4[1];
    q[2] := 0.2*p4[1] + 0.8*p4[2];
    q[3] := 0.4*p4[2] + 0.6*p4[3];
    q[4] := 0.6*p4[3] + 0.4*p4[4];
    q[5] := 0.8*p4[4] + 0.2*p4[5];
    q[6] := p4[5];
  end deflateRightEnd5;

  function countCertifiedVariations5
    "Count sign changes of w[6] with conservative error margin eps.
     allStrictSame = true proves no roots in [0, 1]; exactOneSimple = true proves unique simple root in (0, 1)."
    input Real w[6];
    input Real eps;
    output Boolean allStrictSame;
    output Boolean exactOneSimple;
    output Boolean hasUncertain;
    output Integer strictVar;
  protected
    Integer lastSign = 0;
    Integer sgn;
    Boolean allPos = true;
    Boolean allNeg = true;
  algorithm
    strictVar := 0;
    hasUncertain := false;
    for i in 1:6 loop
      if w[i] > eps then
        sgn := 1;
        allNeg := false;
      elseif w[i] < -eps then
        sgn := -1;
        allPos := false;
      else
        sgn := 0;
        allPos := false;
        allNeg := false;
        hasUncertain := true;
      end if;
      if sgn <> 0 then
        if lastSign <> 0 and sgn <> lastSign then
          strictVar := strictVar + 1;
        end if;
        lastSign := sgn;
      end if;
    end for;
    allStrictSame := allPos or allNeg;
    // Certified unique simple root requires strict opposite endpoints, zero uncertain coefficients, and strictVar == 1
    exactOneSimple := (not hasUncertain) and (strictVar == 1) and ((w[1] > eps and w[6] < -eps) or (w[1] < -eps and w[6] > eps));
  end countCertifiedVariations5;

  function refineUniqueRoot5 "Safeguarded Newton-bisection for a certified simple root in (0, 1)"
    input Real w[6];
    output Real sRoot;
  protected
    Real lo = 0.0;
    Real hi = 1.0;
    Real flo = w[1];
    Real s = 0.5;
    Real val, dval, sNew;
  algorithm
    for it in 1:40 loop
      (val, dval) := evalBernstein5(w, s);
      if abs(val) <= 1e-15*max(abs(w[1]) + abs(w[6]), 1.0) or (hi - lo) <= 1e-15 then
        break;
      end if;
      if (flo > 0.0 and val > 0.0) or (flo < 0.0 and val < 0.0) then
        lo := s;
        flo := val;
      else
        hi := s;
      end if;
      if abs(dval) > 1e-30 then
        sNew := s - val/dval;
      else
        sNew := 0.5*(lo + hi);
      end if;
      if sNew <= lo or sNew >= hi then
        s := 0.5*(lo + hi);
      else
        s := sNew;
      end if;
    end for;
    sRoot := s;
  end refineUniqueRoot5;

  function isolateRootsQuintic
    "Certified isolation of all real roots of degree-5 Bernstein polynomial w0 on [0, 1].
     Handles endpoint roots and exact midpoint split roots via exact Bernstein deflation so each root has one owner.
     Sets resolved = false whenever any uncertain/repeated/unisolated root or budget exhaustion could affect completeness."
    input Real w0[6];
    input Real eps0;
    output Integer nRoots;
    output Real roots[12];
    output Boolean resolved;
  protected
    constant Integer MAX_STACK = 64;
    constant Integer MAX_SPLITS = 96;
    Real stA[MAX_STACK];
    Real stB[MAX_STACK];
    Real stW[MAX_STACK, 6];
    Real stEps[MAX_STACK];
    Integer top = 0;
    Integer splits = 0;
    Real a, b, eps, w[6], wl[6], wr[6], wWork[6], epsWork;
    Real mid, sLoc, tRoot, maxAbs, valM, dvalM, step;
    Boolean allSame, oneSimple, hasUnc, allTiny, pushHalves;
    Boolean dup;
    Integer strictVar;
  algorithm
    nRoots := 0;
    roots := zeros(12);
    resolved := true;

    // Reject numerically identically-zero polynomial
    allTiny := true;
    maxAbs := 0.0;
    for i in 1:6 loop
      if abs(w0[i]) > maxAbs then
        maxAbs := abs(w0[i]);
      end if;
      if abs(w0[i]) > eps0 then
        allTiny := false;
      end if;
    end for;
    if allTiny then
      resolved := false;
      return;
    end if;

    wWork := w0;
    epsWork := eps0;

    // Handle left endpoint t = 0 cleanly via exact deflation if simple
    if abs(wWork[1]) <= epsWork then
      nRoots := nRoots + 1;
      roots[nRoots] := 0.0;
      if abs(wWork[2]) > 4.0*epsWork then
        wWork := deflateLeftEnd5(wWork);
        epsWork := 6.0*epsWork + 32.0*2.220446049250313e-16*maxAbs;
      else
        // Potential double/higher-order root at t = 0: keep searching on interior via deflation? No, mark unresolved unless separated
        resolved := false;
      end if;
    end if;

    // Handle right endpoint t = 1 cleanly via exact deflation if simple
    if abs(wWork[6]) <= epsWork then
      if nRoots < 12 then
        nRoots := nRoots + 1;
        roots[nRoots] := 1.0;
      end if;
      if abs(wWork[5]) > 4.0*epsWork then
        wWork := deflateRightEnd5(wWork);
        epsWork := 6.0*epsWork + 32.0*2.220446049250313e-16*maxAbs;
      else
        resolved := false;
      end if;
    end if;

    // Push remaining polynomial onto iterative stack
    top := 1;
    stA[1] := 0.0;
    stB[1] := 1.0;
    stW[1, :] := wWork;
    stEps[1] := epsWork;

    while top > 0 loop
      a := stA[top];
      b := stB[top];
      w := stW[top, :];
      eps := stEps[top];
      top := top - 1;

      (allSame, oneSimple, hasUnc, strictVar) := countCertifiedVariations5(w, eps);
      if allSame then
        // Proven zero roots on [a, b]
        // do nothing
      elseif oneSimple then
        sLoc := refineUniqueRoot5(w);
        tRoot := a + sLoc*(b - a);
        // Refine once on original w0 to eliminate accumulated split roundoff
        for it in 1:4 loop
          (valM, dvalM) := evalBernstein5(w0, tRoot);
          if abs(dvalM) > 1e-30 then
            step := valM/dvalM;
            tRoot := max(0.0, min(1.0, tRoot - step));
            if abs(step) <= 1e-15 then
              break;
            end if;
          end if;
        end for;
        dup := false;
        for k in 1:nRoots loop
          if abs(roots[k] - tRoot) <= 1e-12 then
            dup := true;
          end if;
        end for;
        if not dup and nRoots < 12 then
          nRoots := nRoots + 1;
          roots[nRoots] := tRoot;
        end if;
      elseif (b - a) <= 1e-11 or splits >= MAX_SPLITS or top + 2 > MAX_STACK then
        // Cannot certify uniqueness or absence on this surviving interval
        resolved := false;
        // Record midpoint as diagnostic candidate so flat degenerate minima can still be inspected
        mid := 0.5*(a + b);
        dup := false;
        for k in 1:nRoots loop
          if abs(roots[k] - mid) <= 1e-10 then
            dup := true;
          end if;
        end for;
        if not dup and nRoots < 12 then
          nRoots := nRoots + 1;
          roots[nRoots] := mid;
        end if;
      else
        splits := splits + 1;
        (wl, wr) := splitBernstein5(w);
        mid := 0.5*(a + b);
        maxAbs := 0.0;
        for i in 1:6 loop
          if abs(w[i]) > maxAbs then
            maxAbs := abs(w[i]);
          end if;
        end for;
        epsWork := 1.5*eps + 16.0*2.220446049250313e-16*max(maxAbs, 1e-30);

        // Check if a simple root sits directly on the exact split point mid (wl[6] == wr[1])
        pushHalves := true;
        if abs(wl[6]) <= epsWork then
          if abs(wl[5]) > 4.0*epsWork and abs(wr[2]) > 4.0*epsWork and wl[5]*wr[2] < 0.0 then
            // Certified simple crossing at split point mid: assign one canonical owner and deflate both sides!
            tRoot := mid;
            for it in 1:4 loop
              (valM, dvalM) := evalBernstein5(w0, tRoot);
              if abs(dvalM) > 1e-30 then
                step := valM/dvalM;
                tRoot := max(0.0, min(1.0, tRoot - step));
                if abs(step) <= 1e-15 then
                  break;
                end if;
              end if;
            end for;
            dup := false;
            for k in 1:nRoots loop
              if abs(roots[k] - tRoot) <= 1e-12 then
                dup := true;
              end if;
            end for;
            if not dup and nRoots < 12 then
              nRoots := nRoots + 1;
              roots[nRoots] := tRoot;
            end if;
            wl := deflateRightEnd5(wl);
            wr := deflateLeftEnd5(wr);
            epsWork := 6.0*epsWork + 32.0*2.220446049250313e-16*max(maxAbs, 1e-30);
          else
            // Potential tangent / even-multiplicity root at exact split point: mark unresolved and record diagnostic mid
            resolved := false;
            dup := false;
            for k in 1:nRoots loop
              if abs(roots[k] - mid) <= 1e-10 then
                dup := true;
              end if;
            end for;
            if not dup and nRoots < 12 then
              nRoots := nRoots + 1;
              roots[nRoots] := mid;
            end if;
            pushHalves := false;
          end if;
        end if;

        if pushHalves then
          // Push right then left so left is explored first (deterministic order)
          top := top + 1;
          stA[top] := mid;
          stB[top] := b;
          stW[top, :] := wr;
          stEps[top] := epsWork;

          top := top + 1;
          stA[top] := a;
          stB[top] := mid;
          stW[top, :] := wl;
          stEps[top] := epsWork;
        end if;
      end if;
    end while;
  end isolateRootsQuintic;

  function solveCubicOnInterval
    "Find all real roots of a3*x^3 + a2*x^2 + a1*x + a0 = 0 on [xMin, xMax] via certified Bernstein isolation"
    input Real a3;
    input Real a2;
    input Real a1;
    input Real a0;
    input Real xMin;
    input Real xMax;
    output Integer nRoots;
    output Real roots[6];
    output Boolean resolved;
  protected
    Real p[6] = {a0, a1, a2, a3, 0.0, 0.0};
    Real w[6], eps, tRoots[12], x, fx, dfx, dx;
    Integer nT;
  algorithm
    nRoots := 0;
    roots := zeros(6);
    resolved := true;
    if xMax <= xMin then
      return;
    end if;
    (w, eps) := powerToBernstein5(p, xMin, xMax);
    (nT, tRoots, resolved) := isolateRootsQuintic(w, eps);
    for i in 1:nT loop
      x := xMin + tRoots[i]*(xMax - xMin);
      for it in 1:4 loop
        fx := ((a3*x + a2)*x + a1)*x + a0;
        dfx := (3.0*a3*x + 2.0*a2)*x + a1;
        if abs(dfx) > 1e-30 then
          dx := fx/dfx;
          x := max(xMin, min(xMax, x - dx));
          if abs(dx) <= 1e-15*(1.0 + abs(x)) then
            break;
          end if;
        end if;
      end for;
      if nRoots < 6 then
        nRoots := nRoots + 1;
        roots[nRoots] := x;
      end if;
    end for;
  end solveCubicOnInterval;

end Bernstein;
