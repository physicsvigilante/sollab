within Sollab.Mechanics.Geometry;
package Bernstein
  "Certified 1-D Bernstein polynomial evaluation, BFS scale-invariant quintic isolation, and monotone-certified cubic root solver"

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
    errBound := 64.0*2.220446049250313e-16*max(dMax*vMax, 1e-300);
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
    Real c[6];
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

    w[1] := c[1];
    w[2] := c[1] + 0.2*c[2];
    w[3] := c[1] + 0.4*c[2] + 0.1*c[3];
    w[4] := c[1] + 0.6*c[2] + 0.3*c[3] + 0.1*c[4];
    w[5] := c[1] + 0.8*c[2] + 0.6*c[3] + 0.4*c[4] + 0.2*c[5];
    w[6] := c[1] + c[2] + c[3] + c[4] + c[5] + c[6];

    for j in 1:6 loop
      magSum := magSum + abs(p[j])*xp;
      xp := xp*xMag;
    end for;
    errBound := 256.0*2.220446049250313e-16*max(magSum, 1e-300);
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

  function splitBernstein5At "Exact de Casteljau split of degree-5 Bernstein polynomial at tau in (0, 1)"
    input Real w[6];
    input Real tau;
    output Real left[6];
    output Real right[6];
  protected
    Real s = 1.0 - tau;
    Real b[6] = w;
  algorithm
    left[1] := b[1];
    right[6] := b[6];
    for r in 1:5 loop
      for i in 1:(6 - r) loop
        b[i] := s*b[i] + tau*b[i + 1];
      end for;
      left[r + 1] := b[1];
      right[6 - r] := b[6 - r];
    end for;
  end splitBernstein5At;

  function deflateLeftEnd5
    "Exact deflation for w[1] == 0.0: returns degree-elevated w(s)/s on [0, 1]"
    input Real w[6];
    output Real q[6];
  protected
    Real p4[5];
  algorithm
    p4[1] := 5.0*w[2];
    p4[2] := 2.5*w[3];
    p4[3] := (5.0/3.0)*w[4];
    p4[4] := 1.25*w[5];
    p4[5] := w[6];
    q[1] := p4[1];
    q[2] := 0.2*p4[1] + 0.8*p4[2];
    q[3] := 0.4*p4[2] + 0.6*p4[3];
    q[4] := 0.6*p4[3] + 0.4*p4[4];
    q[5] := 0.8*p4[4] + 0.2*p4[5];
    q[6] := p4[5];
  end deflateLeftEnd5;

  function deflateRightEnd5
    "Exact deflation for w[6] == 0.0: returns degree-elevated w(s)/(1 - s) on [0, 1]"
    input Real w[6];
    output Real q[6];
  protected
    Real p4[5];
  algorithm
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
    "Count sign changes of normalized w[6] with conservative error margin eps.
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
    exactOneSimple := (not hasUncertain) and (strictVar == 1)
      and ((w[1] > eps and w[6] < -eps) or (w[1] < -eps and w[6] > eps));
  end countCertifiedVariations5;

  function refineUniqueRoot5
    "Scale-invariant safeguarded Newton-bisection for a certified simple root in (0, 1); stops only on bracket width"
    input Real w[6];
    output Real sRoot;
  protected
    Real lo = 0.0;
    Real hi = 1.0;
    Real flo = w[1];
    Real s = 0.5;
    Real val, dval, sNew;
  algorithm
    for it in 1:60 loop
      (val, dval) := evalBernstein5(w, s);
      if val == 0.0 then
        sRoot := s;
        return;
      end if;
      if (flo > 0.0 and val > 0.0) or (flo < 0.0 and val < 0.0) then
        lo := s;
        flo := val;
      else
        hi := s;
      end if;
      if (hi - lo) <= 1e-15 then
        break;
      end if;
      if abs(dval) > 0.0 then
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
    sRoot := 0.5*(lo + hi);
  end refineUniqueRoot5;

  function isolateRootsQuintic
    "Certified scale-invariant BFS isolation of all real roots of degree-5 Bernstein polynomial w0 on [0, 1].
     Uses a breadth-first queue so simple crossings are isolated before any repeated-root neighborhood consumes
     split budget, keeps unresolved diagnostic midpoints separate from certified roots, and never promotes an
     uncertain nonzero endpoint coefficient into an exact root."
    input Real w0[6];
    input Real eps0;
    output Integer nRoots;
    output Real roots[12];
    output Boolean resolved;
  protected
    constant Integer Q_CAP = 128;
    constant Integer MAX_SPLITS = 128;
    constant Real GOLDEN_TAU = 0.3819660112501051;
    Real qA[Q_CAP];
    Real qB[Q_CAP];
    Real qW[Q_CAP, 6];
    Real qEps[Q_CAP];
    Integer qHead = 1;
    Integer qTail = 1;
    Integer qCount = 0;
    Integer splits = 0;

    // Separate diagnostic buffer for unresolved intervals so repeated-root clusters cannot crowd out certified crossings!
    Integer nDiag = 0;
    Real diagRoots[6];

    Real wNorm[6], wWork[6], epsNorm, epsWork;
    Real a, b, eps, w[6], wl[6], wr[6];
    Real mid, sLoc, tRoot, maxAbs, valM, dvalM, step, loP, hiP;
    Boolean allSame, oneSimple, hasUnc, allTiny, dup;
    Integer strictVar;
  algorithm
    nRoots := 0;
    roots := zeros(12);
    diagRoots := zeros(6);
    resolved := true;

    maxAbs := 0.0;
    for i in 1:6 loop
      if abs(w0[i]) > maxAbs then
        maxAbs := abs(w0[i]);
      end if;
    end for;
    if maxAbs == 0.0 or maxAbs <= eps0 then
      resolved := false;
      return;
    end if;

    for i in 1:6 loop
      wNorm[i] := w0[i]/maxAbs;
    end for;
    epsNorm := eps0/maxAbs;

    allTiny := true;
    for i in 1:6 loop
      if abs(wNorm[i]) > epsNorm then
        allTiny := false;
      end if;
    end for;
    if allTiny then
      resolved := false;
      return;
    end if;

    wWork := wNorm;
    epsWork := epsNorm;

    if wWork[1] == 0.0 then
      nRoots := nRoots + 1;
      roots[nRoots] := 0.0;
      if abs(wWork[2]) > 4.0*epsWork then
        wWork := deflateLeftEnd5(wWork);
        epsWork := 6.0*epsWork + 32.0*2.220446049250313e-16;
      else
        resolved := false;
      end if;
    end if;

    if wWork[6] == 0.0 then
      if nRoots < 12 then
        nRoots := nRoots + 1;
        roots[nRoots] := 1.0;
      end if;
      if abs(wWork[5]) > 4.0*epsWork then
        wWork := deflateRightEnd5(wWork);
        epsWork := 6.0*epsWork + 32.0*2.220446049250313e-16;
      else
        resolved := false;
      end if;
    end if;

    // Enqueue root interval [0, 1] into circular BFS queue
    qA[1] := 0.0;
    qB[1] := 1.0;
    qW[1, :] := wWork;
    qEps[1] := epsWork;
    qHead := 1;
    qTail := 2;
    qCount := 1;

    while qCount > 0 loop
      a := qA[qHead];
      b := qB[qHead];
      w := qW[qHead, :];
      eps := qEps[qHead];
      qHead := if qHead == Q_CAP then 1 else qHead + 1;
      qCount := qCount - 1;

      (allSame, oneSimple, hasUnc, strictVar) := countCertifiedVariations5(w, eps);
      if allSame then
        // Proven zero roots on [a, b]
      elseif oneSimple then
        sLoc := refineUniqueRoot5(w);
        tRoot := a + sLoc*(b - a);
        loP := a; hiP := b;
        for it in 1:4 loop
          (valM, dvalM) := evalBernstein5(wNorm, tRoot);
          if abs(dvalM) > 1e-15 then
            step := valM/dvalM;
            if tRoot - step > loP and tRoot - step < hiP then
              tRoot := tRoot - step;
            end if;
            if abs(step) <= 1e-15 then
              break;
            end if;
          end if;
        end for;
        dup := false;
        for k in 1:nRoots loop
          if abs(roots[k] - tRoot) <= 1e-13 then
            dup := true;
          end if;
        end for;
        if not dup and nRoots < 12 then
          nRoots := nRoots + 1;
          roots[nRoots] := tRoot;
        end if;
      elseif (b - a) <= 1e-11 or splits >= MAX_SPLITS or qCount + 2 > Q_CAP then
        resolved := false;
        mid := 0.5*(a + b);
        dup := false;
        for k in 1:nDiag loop
          if abs(diagRoots[k] - mid) <= 1e-5 then
            dup := true;
          end if;
        end for;
        if not dup and nDiag < 6 then
          nDiag := nDiag + 1;
          diagRoots[nDiag] := mid;
        end if;
      else
        splits := splits + 1;
        (wl, wr) := splitBernstein5At(w, 0.5);
        mid := 0.5*(a + b);
        maxAbs := 0.0;
        for i in 1:6 loop
          if abs(w[i]) > maxAbs then
            maxAbs := abs(w[i]);
          end if;
        end for;
        epsWork := 1.5*eps + 16.0*2.220446049250313e-16*max(maxAbs, 1e-30);

        if abs(wl[6]) <= epsWork then
          if wl[6] == 0.0 and abs(wl[5]) > 4.0*epsWork and abs(wr[2]) > 4.0*epsWork and wl[5]*wr[2] < 0.0 then
            dup := false;
            for k in 1:nRoots loop
              if abs(roots[k] - mid) <= 1e-13 then
                dup := true;
              end if;
            end for;
            if not dup and nRoots < 12 then
              nRoots := nRoots + 1;
              roots[nRoots] := mid;
            end if;
            wl := deflateRightEnd5(wl);
            wr := deflateLeftEnd5(wr);
            epsWork := 6.0*epsWork + 32.0*2.220446049250313e-16*max(maxAbs, 1e-30);
          else
            (wl, wr) := splitBernstein5At(w, GOLDEN_TAU);
            mid := a + GOLDEN_TAU*(b - a);
          end if;
        end if;

        // Enqueue left then right into BFS queue
        qA[qTail] := a;
        qB[qTail] := mid;
        qW[qTail, :] := wl;
        qEps[qTail] := epsWork;
        qTail := if qTail == Q_CAP then 1 else qTail + 1;
        qCount := qCount + 1;

        qA[qTail] := mid;
        qB[qTail] := b;
        qW[qTail, :] := wr;
        qEps[qTail] := epsWork;
        qTail := if qTail == Q_CAP then 1 else qTail + 1;
        qCount := qCount + 1;
      end if;
    end while;

    // Append distinct diagnostic midpoints only after all certified simple crossings have been collected
    for d in 1:nDiag loop
      dup := false;
      for k in 1:nRoots loop
        if abs(roots[k] - diagRoots[d]) <= 1e-6 then
          dup := true;
        end if;
      end for;
      if not dup and nRoots < 12 then
        nRoots := nRoots + 1;
        roots[nRoots] := diagRoots[d];
      end if;
    end for;
  end isolateRootsQuintic;

  function evalCubicWithErr "Evaluate P(x) = a3*x^3 + a2*x^2 + a1*x + a0, P'(x), and conservative pointwise roundoff bound"
    input Real a3;
    input Real a2;
    input Real a1;
    input Real a0;
    input Real x;
    output Real val;
    output Real dval;
    output Real errBound;
  protected
    Real ax = abs(x);
    Real mag;
  algorithm
    val := ((a3*x + a2)*x + a1)*x + a0;
    dval := (3.0*a3*x + 2.0*a2)*x + a1;
    mag := abs(a3)*ax*ax*ax + abs(a2)*ax*ax + abs(a1)*ax + abs(a0);
    errBound := 16.0*2.220446049250313e-16*mag;
  end evalCubicWithErr;

  function refineCubicMonotone
    "Safeguarded Newton-bisection for a certified simple root of a monotone cubic on [lo0, hi0].
     Requires strict bracket convergence before reporting converged = true."
    input Real a3;
    input Real a2;
    input Real a1;
    input Real a0;
    input Real lo0;
    input Real hi0;
    input Real flo0;
    output Real xRoot;
    output Boolean converged;
  protected
    Real lo = lo0;
    Real hi = hi0;
    Real flo = flo0;
    Real x = 0.5*(lo0 + hi0);
    Real val, dval, eb, xNew, prevWidth;
    Integer stallCount = 0;
  algorithm
    converged := false;
    prevWidth := hi - lo;
    for it in 1:160 loop
      (val, dval, eb) := evalCubicWithErr(a3, a2, a1, a0, x);
      if val == 0.0 and eb == 0.0 then
        xRoot := x;
        converged := true;
        return;
      end if;
      if (flo > 0.0 and val > 0.0) or (flo < 0.0 and val < 0.0) then
        lo := x;
        flo := val;
      elseif (flo > 0.0 and val < 0.0) or (flo < 0.0 and val > 0.0) then
        hi := x;
      else
        // val == 0.0 with eb > 0: tighten bracket around x by stepping slightly or bisecting
        if (hi - lo) <= 1e-14*max(abs(lo) + abs(hi), 1e-300) then
          xRoot := x;
          converged := true;
          return;
        end if;
        // Perturb toward the wider side to collapse the bracket around x
        if (x - lo) > (hi - x) then
          x := 0.5*(lo + x);
        else
          x := 0.5*(x + hi);
        end if;
      end if;

      if (hi - lo) <= 1e-14*max(abs(lo) + abs(hi), 1e-300) then
        xRoot := 0.5*(lo + hi);
        converged := true;
        return;
      end if;

      if val <> 0.0 then
        if (hi - lo) > 0.6*prevWidth then
          stallCount := stallCount + 1;
        else
          stallCount := 0;
        end if;
        prevWidth := hi - lo;

        if stallCount >= 2 then
          // Guaranteed linear halving prevents slow one-sided Newton convergence on steep monomials like x^3 - 1e-24
          x := 0.5*(lo + hi);
          stallCount := 0;
        elseif abs(dval) > 0.0 then
          xNew := x - val/dval;
          if xNew <= lo or xNew >= hi then
            x := 0.5*(lo + hi);
          else
            x := xNew;
          end if;
        else
          x := 0.5*(lo + hi);
        end if;
      end if;
    end for;
    xRoot := 0.5*(lo + hi);
    converged := (hi - lo) <= 1e-13*max(abs(lo) + abs(hi), 1e-300);
  end refineCubicMonotone;

  function solveCubicOnInterval
    "Certified scale-invariant solver for all real roots of P(x) = a3*x^3 + a2*x^2 + a1*x + a0 = 0 on [xMin, xMax].
     Pre-scales coefficients by cScale = max(|a_i|) to prevent overflow/underflow (e.g. 1e308 and 1e-200),
     preserves exact unscaled sign at x == 0 when a tiny nonzero constant flushes under extreme dynamic range,
     guards against flushed-term competition when x != 0, decomposes [xMin, xMax] into strictly monotone
     subintervals via exact scaled critical points of P'(x)=0, certifies each subinterval with pointwise
     roundoff envelopes (requiring algebraic zero for exact endpoint zeros), preserves distinct roots across
     disjoint monotone subintervals, and requires bracket convergence on every refined root."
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
    Real pts[4];
    Integer nPts = 2;
    Real cScale, s3, s2, s1, s0;
    Real qA, qB, qC, qMax, qAn, qBn, qCn, disc, qScale, r, x1, x2, tmp, xMag;
    Real vLo, dLo, eLo, vHi, dHi, eHi, xRoot;
    Boolean conv, anyFlushed, exactZeroLo, exactZeroHi;
  algorithm
    nRoots := 0;
    roots := zeros(6);
    resolved := true;
    if xMax < xMin then
      return;
    end if;

    cScale := max(max(abs(a3), abs(a2)), max(abs(a1), abs(a0)));
    if cScale == 0.0 then
      resolved := false;
      return;
    end if;
    s3 := a3/cScale;
    s2 := a2/cScale;
    s1 := a1/cScale;
    s0 := a0/cScale;
    anyFlushed := (a3 <> 0.0 and s3 == 0.0) or (a2 <> 0.0 and s2 == 0.0)
               or (a1 <> 0.0 and s1 == 0.0) or (a0 <> 0.0 and s0 == 0.0);

    // 1. Collect endpoints and all real interior critical points of P'(x) = 3*s3*x^2 + 2*s2*x + s1 = 0
    //    (max(|s_i|) == 1.0 guarantees 3*s3 and 2*s2 never overflow even for a_i = 1e308!)
    pts[1] := xMin;
    pts[2] := xMax;
    nPts := 2;

    qA := 3.0*s3;
    qB := 2.0*s2;
    qC := s1;
    xMag := max(abs(xMin), abs(xMax));
    qMax := max(abs(qA), max(abs(qB), abs(qC)));
    if qMax > 0.0 then
      qAn := qA/qMax;
      qBn := qB/qMax;
      qCn := qC/qMax;
      qScale := max(max(abs(qAn)*xMag*xMag, abs(qBn)*xMag), abs(qCn));
      if qScale > 0.0 then
        if abs(qAn)*xMag*xMag > 1e-14*qScale then
          disc := qBn*qBn - 4.0*qAn*qCn;
          if disc > 0.0 then
            r := sqrt(disc);
            if qBn >= 0.0 then
              x1 := (-qBn - r)/(2.0*qAn);
              x2 := if abs(x1) > 0.0 then (2.0*qCn)/(-qBn - r) else 0.0;
            else
              x1 := (-qBn + r)/(2.0*qAn);
              x2 := if abs(x1) > 0.0 then (2.0*qCn)/(-qBn + r) else 0.0;
            end if;
            if x1 > xMin and x1 < xMax then
              nPts := nPts + 1; pts[nPts] := x1;
            end if;
            if x2 > xMin and x2 < xMax and abs(x2 - x1) > 1e-15*max(abs(x1) + abs(x2), 1e-300) then
              nPts := nPts + 1; pts[nPts] := x2;
            end if;
          elseif disc >= -16.0*2.220446049250313e-16*(qBn*qBn + 4.0*abs(qAn*qCn)) then
            x1 := -qBn/(2.0*qAn);
            if x1 > xMin and x1 < xMax then
              nPts := nPts + 1; pts[nPts] := x1;
            end if;
          end if;
        elseif abs(qBn)*xMag > 1e-14*qScale then
          x1 := -qCn/qBn;
          if x1 > xMin and x1 < xMax then
            nPts := nPts + 1; pts[nPts] := x1;
          end if;
        end if;
      end if;
    end if;

    // Sort pts[1..nPts] ascending
    for i in 1:(nPts - 1) loop
      for j in (i + 1):nPts loop
        if pts[j] < pts[i] then
          tmp := pts[i]; pts[i] := pts[j]; pts[j] := tmp;
        end if;
      end for;
    end for;

    // 2. Certify each strictly monotone subinterval [pts[k], pts[k+1]]
    for k in 1:(nPts - 1) loop
      (vLo, dLo, eLo) := evalCubicWithErr(s3, s2, s1, s0, pts[k]);
      (vHi, dHi, eHi) := evalCubicWithErr(s3, s2, s1, s0, pts[k + 1]);

      // Preserve exact sign at x == 0 when a tiny nonzero constant flushed during cScale division (e.g. 1e200*x + 1e-200)
      if pts[k] == 0.0 and a0 <> 0.0 and s0 == 0.0 then
        vLo := if a0 > 0.0 then 1.0 else -1.0;
        eLo := 0.0;
      end if;
      if pts[k + 1] == 0.0 and a0 <> 0.0 and s0 == 0.0 then
        vHi := if a0 > 0.0 then 1.0 else -1.0;
        eHi := 0.0;
      end if;

      // Guard against flushed-term competition away from x == 0
      if anyFlushed then
        if pts[k] <> 0.0 and abs(vLo) <= max(eLo, 1e-280) then
          eLo := max(eLo, abs(vLo) + 1e-280);
        end if;
        if pts[k + 1] <> 0.0 and abs(vHi) <= max(eHi, 1e-280) then
          eHi := max(eHi, abs(vHi) + 1e-280);
        end if;
      end if;

      // An outer endpoint is a certified exact zero ONLY when every polynomial term is algebraically zero there
      // (never accepts underflow like 1e-200*1e-130 -> 0 or Horner cancellation like 1+1e-16-1 -> 0!)
      exactZeroLo := (a0 == 0.0) and ((pts[k] == 0.0) or (a1 == 0.0 and a2 == 0.0 and a3 == 0.0));
      exactZeroHi := (a0 == 0.0) and ((pts[k + 1] == 0.0) or (a1 == 0.0 and a2 == 0.0 and a3 == 0.0));

      if (vLo > eLo and vHi > eHi) or (vLo < -eLo and vHi < -eHi) then
        // Strictly monotone & strictly same certified sign => PROVEN 0 roots
      elseif (vLo > eLo and vHi < -eHi) or (vLo < -eLo and vHi > eHi) then
        // Strictly monotone & strictly opposite certified signs => PROVEN 1 unique simple root in (pts[k], pts[k+1])
        if anyFlushed then
          // Cannot refine accurately across >1e308 dynamic range without arbitrary precision
          resolved := false;
        else
          (xRoot, conv) := refineCubicMonotone(s3, s2, s1, s0, pts[k], pts[k + 1], vLo);
          if not conv then
            resolved := false;
          end if;
          if nRoots < 6 then
            nRoots := nRoots + 1;
            roots[nRoots] := xRoot;
          end if;
        end if;
      elseif exactZeroLo and k == 1 and abs(vHi) > eHi and abs(dLo) > 0.0 then
        if nRoots < 6 then
          nRoots := nRoots + 1;
          roots[nRoots] := pts[k];
        end if;
      elseif exactZeroHi and (k + 1) == nPts and abs(vLo) > eLo and abs(dHi) > 0.0 then
        if nRoots < 6 then
          nRoots := nRoots + 1;
          roots[nRoots] := pts[k + 1];
        end if;
      else
        resolved := false;
        if abs(vLo) <= eLo then
          if (nRoots == 0 or abs(roots[nRoots] - pts[k]) > 1e-13*max(abs(pts[k]), 1e-300)) and nRoots < 6 then
            nRoots := nRoots + 1;
            roots[nRoots] := pts[k];
          end if;
        end if;
        if abs(vHi) <= eHi then
          if (nRoots == 0 or abs(roots[nRoots] - pts[k + 1]) > 1e-13*max(abs(pts[k + 1]), 1e-300)) and nRoots < 6 then
            nRoots := nRoots + 1;
            roots[nRoots] := pts[k + 1];
          end if;
        end if;
      end if;
    end for;
  end solveCubicOnInterval;

end Bernstein;
