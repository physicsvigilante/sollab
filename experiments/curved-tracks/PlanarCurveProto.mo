package PlanarCurveProto "Research prototype: general C^2 planar curved-track and groove contact port with exact projection derivatives"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import SM = Sollab.Mechanics;
  import T = Modelica.Mechanics.Translational;

  // Curve family descriptor record (pure value parameters, zero external dependencies).
  // kind: 1 = line (p1=x0, p2=y0, p3=cosA, p4=sinA),
  //       2 = circle (p1=xc, p2=yc, p3=Ra),
  //       3 = parabola y = p1*x^2 + p2*x + p3 (u = x),
  //       4 = sinusoid y = p1*sin(p2*x) + p3 (u = x, S-bend with competing minima).
  record CurveSpec
    Integer kind = 3;
    Real p1 = 0.5;
    Real p2 = 0.0;
    Real p3 = 0.0;
    Real p4 = 0.0;
    Real uMin = -2.0;
    Real uMax = 2.0;
    Real side = 1.0 "+1: free side is +90 deg from q'(u); -1: -90 deg";
    Integer nSamples = 64 "Coarse bracket samples for global minimum search";
    Real uTol = 1e-9 "Endpoint tolerance for onSurface";
  end CurveSpec;

  function evalCurve "Evaluate q(u), q'(u), q''(u) for a CurveSpec"
    input CurveSpec spec;
    input Real u;
    output Real x;
    output Real y;
    output Real dx;
    output Real dy;
    output Real ddx;
    output Real ddy;
  algorithm
    if spec.kind == 1 then
      // Line: q(u) = (p1, p2) + u*(p3, p4)
      x := spec.p1 + u*spec.p3;
      y := spec.p2 + u*spec.p4;
      dx := spec.p3;
      dy := spec.p4;
      ddx := 0.0;
      ddy := 0.0;
    elseif spec.kind == 2 then
      // Circle: q(u) = (p1, p2) + p3*(cos(u), sin(u))
      x := spec.p1 + spec.p3*cos(u);
      y := spec.p2 + spec.p3*sin(u);
      dx := -spec.p3*sin(u);
      dy := spec.p3*cos(u);
      ddx := -spec.p3*cos(u);
      ddy := -spec.p3*sin(u);
    elseif spec.kind == 3 then
      // Parabola: y = p1*u^2 + p2*u + p3
      x := u;
      y := spec.p1*u*u + spec.p2*u + spec.p3;
      dx := 1.0;
      dy := 2.0*spec.p1*u + spec.p2;
      ddx := 0.0;
      ddy := 2.0*spec.p1;
    else
      // Sinusoid S-bend: y = p1*sin(p2*u) + p3
      x := u;
      y := spec.p1*sin(spec.p2*u) + spec.p3;
      dx := 1.0;
      dy := spec.p1*spec.p2*cos(spec.p2*u);
      ddx := 0.0;
      ddy := -spec.p1*spec.p2*spec.p2*sin(spec.p2*u);
    end if;
  end evalCurve;

  function projectCurve "Global bracket + safeguarded Newton closest-point projection onto a bounded C^2 curve"
    input CurveSpec spec;
    input Real cx "Disk centre x in track frame";
    input Real cy "Disk centre y in track frame";
    output Real uStar "Closest parameter in [uMin, uMax]";
    output Real d "Signed distance along outward normal (+ on free side)";
    output Real nx "Outward unit normal x";
    output Real ny "Outward unit normal y";
    output Real tx "Unit tangent x";
    output Real ty "Unit tangent y";
    output Real kappa "Signed curvature (+ when concave toward free side)";
    output Real onInterior "1.0 if interior stationary root within [uMin-uTol, uMax+uTol], else 0.0";
  protected
    Integer n = max(8, spec.nSamples);
    Real du = (spec.uMax - spec.uMin)/n;
    Real bestDist2 = 1e300;
    Real bestU = spec.uMin;
    Boolean bestInt = false;
    Real u0, u1, f0, f1, x, y, dx, dy, ddx, ddy;
    Real lo, hi, flo, u, fu, dfu, uNew, d2, spd, invSpd, nx0, ny0, dotN;
  algorithm
    // 1. Evaluate endpoints first as fallback distance candidates (not interior roots unless stationary)
    for k in 1:2 loop
      u := if k == 1 then spec.uMin else spec.uMax;
      (x, y, dx, dy, ddx, ddy) := evalCurve(spec, u);
      d2 := (cx - x)^2 + (cy - y)^2;
      fu := (cx - x)*dx + (cy - y)*dy;
      spd := sqrt(dx*dx + dy*dy);
      if d2 < bestDist2 then
        bestDist2 := d2;
        bestU := u;
        bestInt := abs(fu) <= max(1e-12, spec.uTol*spd*spd);
      end if;
    end for;

    // 2. Scan all subintervals for sign changes of f(u) = (c - q(u)).q'(u) = 0
    u0 := spec.uMin;
    (x, y, dx, dy, ddx, ddy) := evalCurve(spec, u0);
    f0 := (cx - x)*dx + (cy - y)*dy;
    for i in 1:n loop
      u1 := if i == n then spec.uMax else spec.uMin + i*du;
      (x, y, dx, dy, ddx, ddy) := evalCurve(spec, u1);
      f1 := (cx - x)*dx + (cy - y)*dy;
      if (f0 >= 0.0 and f1 <= 0.0) or (f0 <= 0.0 and f1 >= 0.0) then
        // Safeguarded Newton-bisection on [u0, u1]
        lo := u0; hi := u1; flo := f0;
        u := 0.5*(lo + hi);
        for it in 1:30 loop
          (x, y, dx, dy, ddx, ddy) := evalCurve(spec, u);
          fu := (cx - x)*dx + (cy - y)*dy;
          if abs(fu) <= 1e-14 or abs(hi - lo) <= 1e-14*(1.0 + abs(u)) then
            break;
          end if;
          if (flo > 0.0 and fu > 0.0) or (flo < 0.0 and fu < 0.0) then
            lo := u; flo := fu;
          else
            hi := u;
          end if;
          dfu := (cx - x)*ddx + (cy - y)*ddy - (dx*dx + dy*dy);
          if abs(dfu) > 1e-14 then
            uNew := u - fu/dfu;
          else
            uNew := 0.5*(lo + hi);
          end if;
          if uNew <= lo or uNew >= hi then
            u := 0.5*(lo + hi);
          else
            u := uNew;
          end if;
        end for;
        (x, y, dx, dy, ddx, ddy) := evalCurve(spec, u);
        d2 := (cx - x)^2 + (cy - y)^2;
        // Prefer interior minimum if strictly closer (or tie within 1e-15 against endpoint)
        if d2 < bestDist2 - 1e-15 or (not bestInt and d2 <= bestDist2 + 1e-15) then
          bestDist2 := d2;
          bestU := u;
          bestInt := true;
        end if;
      end if;
      u0 := u1;
      f0 := f1;
    end for;

    // 3. Final geometric frame at bestU
    uStar := bestU;
    (x, y, dx, dy, ddx, ddy) := evalCurve(spec, uStar);
    spd := sqrt(dx*dx + dy*dy);
    invSpd := 1.0/max(spd, 1e-15);
    tx := dx*invSpd;
    ty := dy*invSpd;
    nx0 := -spec.side*ty;
    ny0 := spec.side*tx;
    nx := nx0;
    ny := ny0;
    dotN := (cx - x)*nx + (cy - y)*ny;
    d := dotN;
    kappa := spec.side*(dx*ddy - dy*ddx)*(invSpd*invSpd*invSpd);
    onInterior := if bestInt then 1.0 else 0.0;
  end projectCurve;

  // Differentiable signed-distance wrapper (exact 1st and 2nd order differential-geometry derivatives!)
  function curveSignedDist "Signed distance d(cx, cy) with exact analytic 1st and 2nd time derivatives"
    input CurveSpec spec;
    input Real cx;
    input Real cy;
    output Real d;
  protected
    Real uStar, nx, ny, tx, ty, kappa, onInt;
  algorithm
    (uStar, d, nx, ny, tx, ty, kappa, onInt) := projectCurve(spec, cx, cy);
    annotation(derivative(noDerivative = spec) = curveSignedDist_der,
               derivative(order = 2, noDerivative = spec) = curveSignedDist_der2);
  end curveSignedDist;

  function curveSignedDist_der "Exact first derivative: d_dot = n . c_dot"
    input CurveSpec spec;
    input Real cx;
    input Real cy;
    input Real dcx;
    input Real dcy;
    output Real dd;
  protected
    Real uStar, d, nx, ny, tx, ty, kappa, onInt;
  algorithm
    (uStar, d, nx, ny, tx, ty, kappa, onInt) := projectCurve(spec, cx, cy);
    dd := nx*dcx + ny*dcy;
  end curveSignedDist_der;

  function curveSignedDist_der2 "Exact second derivative: d_ddot = n . c_ddot - (kappa/(1 - kappa*d)) * (t . c_dot)^2"
    input CurveSpec spec;
    input Real cx;
    input Real cy;
    input Real dcx;
    input Real dcy;
    input Real ddcx;
    input Real ddcy;
    output Real ddd;
  protected
    Real uStar, d, nx, ny, tx, ty, kappa, onInt, vt, denom;
  algorithm
    (uStar, d, nx, ny, tx, ty, kappa, onInt) := projectCurve(spec, cx, cy);
    vt := tx*dcx + ty*dcy;
    denom := 1.0 - kappa*d;
    // Guard denominator in case free-flight body passes near focal point
    ddd := nx*ddcx + ny*ddcy - (kappa/(if abs(denom) > 1e-6 then denom else (if denom >= 0 then 1e-6 else -1e-6)))*vt*vt;
  end curveSignedDist_der2;

  function maxConcaveKappa "Scan curve spec on [uMin, uMax] for maximum concave signed curvature kappa > 0"
    input CurveSpec spec;
    output Real kMax;
  protected
    Integer n = max(32, spec.nSamples);
    Real du = (spec.uMax - spec.uMin)/n;
    Real u, x, y, dx, dy, ddx, ddy, invSpd, k;
  algorithm
    kMax := 0.0;
    for i in 0:n loop
      u := spec.uMin + i*du;
      (x, y, dx, dy, ddx, ddy) := evalCurve(spec, u);
      invSpd := 1.0/max(sqrt(dx*dx + dy*dy), 1e-15);
      k := spec.side*(dx*ddy - dy*ddx)*(invSpd*invSpd*invSpd);
      if k > kMax then
        kMax := k;
      end if;
    end for;
  end maxConcaveKappa;

  model PlanarCurvePort "General C^2 planar curved-track contact port (PlanarMechanics frames + normal/tangent flanges)"
    parameter CurveSpec spec = CurveSpec();
    parameter SI.Radius R = 0.1 "Disk radius";
    parameter Real focalMargin = 1e-3 "Minimum 1 - kappa*d allowed while onSurface and near contact";
    PM.Interfaces.Frame_a track "Track frame (may move and turn)";
    PM.Interfaces.Frame_b disk "Disk centre";
    T.Interfaces.Flange_b normal "s = gap; force on disk = +normal.f along outward normal";
    T.Interfaces.Flange_b tangent "der(s) = material slip at contact point; force on disk = +tangent.f along t";
    SI.Position gap "Signed clearance d - R";
    SI.Velocity normalSpeed = der(gap);
    SI.Position slip(start = 0, fixed = true);
    Modelica.Blocks.Interfaces.BooleanOutput onSurface = onInt > 0.5;
    Real uStar;
    Real kappa;
    Real focalFactor = 1.0 - kappa*(gap + R);
  protected
    Real cphi = cos(track.phi);
    Real sphi = sin(track.phi);
    // Inline coordinate differences (per multiball-contact-2026-12-07 backend rule)
    SI.Position cx = cphi*(disk.x - track.x) + sphi*(disk.y - track.y);
    SI.Position cy = -sphi*(disk.x - track.x) + cphi*(disk.y - track.y);
    Real dRaw, nx, ny, tx, ty, onInt;
    Real nWx = cphi*nx - sphi*ny;
    Real nWy = sphi*nx + cphi*ny;
    Real tWx = cphi*tx - sphi*ty;
    Real tWy = sphi*tx + cphi*ty;
    // Shared contact point in local track frame: P = c - R*n
    SI.Position px = cx - R*nx;
    SI.Position py = cy - R*ny;
  initial equation
    assert(gap >= -1e-10 or not onSurface, "PlanarCurvePort starts penetrating over the curve");
    assert(1.0 - maxConcaveKappa(spec)*R > focalMargin,
      "PlanarCurvePort: disk radius approaches or exceeds local concave radius of curvature (global medial-axis/cusp guard: 1 - kappa_max*R <= focalMargin)");
  equation
    (uStar, dRaw, nx, ny, tx, ty, kappa, onInt) = projectCurve(spec, cx, cy);
    gap = curveSignedDist(spec, cx, cy) - R;
    normal.s = gap;
    assert(not (onSurface and gap < R) or focalFactor > focalMargin,
      "PlanarCurvePort: disk radius approaches or exceeds local concave radius of curvature (1 - kappa*d <= focalMargin)");
    // Exact slip velocity of disk material point at P relative to track material point at P
    der(slip) = tx*der(cx) + ty*der(cy) + spec.side*R*(der(disk.phi) - der(track.phi));
    tangent.s = slip;
    // Equal and opposite forces applied at shared point P (exact momentum & zero spurious work)
    disk.fx = -(normal.f*nWx + tangent.f*tWx);
    disk.fy = -(normal.f*nWy + tangent.f*tWy);
    disk.t = -spec.side*R*tangent.f;
    track.fx = -disk.fx;
    track.fy = -disk.fy;
    track.t = px*(normal.f*ny + tangent.f*ty) - py*(normal.f*nx + tangent.f*tx);
  end PlanarCurvePort;

  // Test 1: Circle recovery (inside bowl, moving carrier, friction, UnilateralStop1D)
  model TestCircleRecovery
    parameter SI.Mass M = 2;
    parameter SI.Mass m = 1;
    parameter SI.Radius Ra = 0.5;
    parameter SI.Radius Rb = 0.1;
    parameter Real mu = 0.5;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Joints.Prismatic slide(r = {1, 0}, s(start = 0, fixed = true), v(start = 0, fixed = true), animate = false);
    PM.Parts.Body carrier(m = M, I = 1, animate = false);
    PM.Parts.Body cyl(m = m, I = m*Rb^2/2, r(start = {-0.3, -sqrt((Ra - Rb)^2 - 0.3^2)}, each fixed = true),
      v(start = {0, 0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PlanarCurvePort port(spec = CurveSpec(kind = 2, p1 = 0, p2 = 0, p3 = Ra, uMin = -Modelica.Constants.pi, uMax = 0, side = 1, nSamples = 64), R = Rb);
    SM.UnilateralStop1D law(contactStart = true, useAvailable = true, e = 0.5, tau = 1e-4);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    SI.Energy heat(start = 0, fixed = true);
    SI.Energy E = 0.5*M*carrier.v*carrier.v + 0.5*m*cyl.v*cyl.v + 0.5*cyl.I*cyl.w^2 + m*9.81*cyl.r[2];
    Real px = M*carrier.v[1] + m*cyl.v[1];
  equation
    der(heat) = brake.lossPower;
    connect(ground.frame, slide.frame_a);
    connect(slide.frame_b, carrier.frame_a);
    connect(carrier.frame_a, port.track);
    connect(port.disk, cyl.frame_a);
    connect(port.normal, law.flange);
    connect(port.onSurface, law.available);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    annotation(experiment(StopTime = 1.0, Interval = 1e-3, Tolerance = 1e-10));
  end TestCircleRecovery;

  // Reference using shipped CircleCirclePort on the exact same problem
  model TestCircleReference
    parameter SI.Mass M = 2;
    parameter SI.Mass m = 1;
    parameter SI.Radius Ra = 0.5;
    parameter SI.Radius Rb = 0.1;
    parameter Real mu = 0.5;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Joints.Prismatic slide(r = {1, 0}, s(start = 0, fixed = true), v(start = 0, fixed = true), animate = false);
    PM.Parts.Body carrier(m = M, I = 1, animate = false);
    PM.Parts.Body cyl(m = m, I = m*Rb^2/2, r(start = {-0.3, -sqrt((Ra - Rb)^2 - 0.3^2)}, each fixed = true),
      v(start = {0, 0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    SM.CircleCirclePort port(Ra = Ra, Rb = Rb, inside = true, thetaMid = -Modelica.Constants.pi/2, halfSpan = Modelica.Constants.pi/2, animate = false);
    SM.UnilateralStop1D law(contactStart = true, useAvailable = true, e = 0.5, tau = 1e-4);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    SI.Energy heat(start = 0, fixed = true);
    SI.Energy E = 0.5*M*carrier.v*carrier.v + 0.5*m*cyl.v*cyl.v + 0.5*cyl.I*cyl.w^2 + m*9.81*cyl.r[2];
    Real px = M*carrier.v[1] + m*cyl.v[1];
  equation
    der(heat) = brake.lossPower;
    connect(ground.frame, slide.frame_a);
    connect(slide.frame_b, carrier.frame_a);
    connect(carrier.frame_a, port.circle);
    connect(port.disk, cyl.frame_a);
    connect(port.normal, law.flange);
    connect(port.onSurface, law.available);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    annotation(experiment(StopTime = 1.0, Interval = 1e-3, Tolerance = 1e-10));
  end TestCircleReference;

  // Test 2: Rolling disk on a freely translating parabolic bowl y = a*x^2 (rigid UnilateralStop1D + Brake)
  model TestParabolaRigid
    parameter SI.Mass M = 3;
    parameter SI.Mass m = 1;
    parameter Real a = 0.4 "Parabola y = a*x^2";
    parameter SI.Radius R = 0.1;
    parameter Real mu = 0.5;
    parameter Real u0 = -1.0;
    final parameter Real n0x = -2*a*u0/sqrt(1 + (2*a*u0)^2);
    final parameter Real n0y = 1/sqrt(1 + (2*a*u0)^2);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Joints.Prismatic slide(r = {1, 0}, s(start = 0, fixed = true), v(start = 0, fixed = true), animate = false);
    PM.Parts.Body carrier(m = M, I = 1, animate = false);
    PM.Parts.Body cyl(m = m, I = m*R^2/2,
      r(start = {u0 + R*n0x, a*u0^2 + R*n0y}, each fixed = true),
      v(start = {0, 0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PlanarCurvePort port(spec = CurveSpec(kind = 3, p1 = a, p2 = 0, p3 = 0, uMin = -1.5, uMax = 1.5, side = 1, nSamples = 64), R = R);
    SM.UnilateralStop1D law(contactStart = true, useAvailable = true, e = 0.5, tau = 1e-4);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    SI.Energy heat(start = 0, fixed = true);
    SI.Energy E = 0.5*M*carrier.v*carrier.v + 0.5*m*cyl.v*cyl.v + 0.5*cyl.I*cyl.w^2 + m*9.81*cyl.r[2];
    Real px = M*carrier.v[1] + m*cyl.v[1];
  equation
    der(heat) = brake.lossPower;
    connect(ground.frame, slide.frame_a);
    connect(slide.frame_b, carrier.frame_a);
    connect(carrier.frame_a, port.track);
    connect(port.disk, cyl.frame_a);
    connect(port.normal, law.flange);
    connect(port.onSurface, law.available);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    annotation(experiment(StopTime = 2.0, Interval = 1e-3, Tolerance = 1e-10));
  end TestParabolaRigid;

  // Test 3: Two-wall parabolic groove on a freely moving carrier (compliant ElastoGap on both faces + friction)
  model TestParabolicGroove
    parameter SI.Mass M = 3;
    parameter SI.Mass m = 1;
    parameter Real a = 0.35;
    parameter SI.Length halfGap = 0.14 "Half vertical spacing between upper and lower walls (> R for clearance, < R for pinch)";
    parameter SI.Radius R = 0.1;
    parameter Real c = 5e4 "Wall contact stiffness";
    parameter Real d = 40.0 "Wall contact damping";
    parameter Real mu = 0.3;
    parameter SI.Velocity vx0 = 2.8;
    parameter SI.Velocity vy0 = 1.2;
    parameter SI.Position x0 = -1.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Joints.Prismatic slide(r = {1, 0}, s(start = 0, fixed = true), v(start = 0, fixed = true), animate = false);
    PM.Parts.Body carrier(m = M, I = 1, animate = false);
    PM.Parts.Body cyl(m = m, I = m*R^2/2, r(start = {x0, a*x0*x0}, each fixed = true),
      v(start = {vx0, vy0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PlanarCurvePort lower(spec = CurveSpec(kind = 3, p1 = a, p2 = 0, p3 = -halfGap, uMin = -1.8, uMax = 1.8, side = 1, nSamples = 64), R = R);
    PlanarCurvePort upper(spec = CurveSpec(kind = 3, p1 = a, p2 = 0, p3 = halfGap, uMin = -1.8, uMax = 1.8, side = -1, nSamples = 64), R = R);
    T.Components.Fixed fixLo, fixHi;
    T.Components.ElastoGap gapLo(c = c, d = d, s_rel0 = 0);
    T.Components.ElastoGap gapHi(c = c, d = d, s_rel0 = 0);
    T.Components.Brake brakeLo(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    T.Components.Brake brakeHi(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    SI.Force Nlo = max(0, -gapLo.flange_b.f);
    SI.Force Nhi = max(0, -gapHi.flange_b.f);
    SI.Energy heat(start = 0, fixed = true);
    SI.Energy E = 0.5*M*carrier.v*carrier.v + 0.5*m*cyl.v*cyl.v + 0.5*cyl.I*cyl.w^2 + m*9.81*cyl.r[2];
    Real px = M*carrier.v[1] + m*cyl.v[1];
  equation
    der(heat) = brakeLo.lossPower + brakeHi.lossPower;
    brakeLo.f_normalized = if lower.onSurface then Nlo else 0;
    brakeHi.f_normalized = if upper.onSurface then Nhi else 0;
    connect(ground.frame, slide.frame_a);
    connect(slide.frame_b, carrier.frame_a);
    connect(carrier.frame_a, lower.track);
    connect(carrier.frame_a, upper.track);
    connect(lower.disk, cyl.frame_a);
    connect(upper.disk, cyl.frame_a);
    // ElastoGap: compressive contact when flange_b.s - flange_a.s < s_rel0 = 0, so flange_b -> port.normal, flange_a -> Fixed(0)
    connect(fixLo.flange, gapLo.flange_a);
    connect(gapLo.flange_b, lower.normal);
    connect(fixHi.flange, gapHi.flange_a);
    connect(gapHi.flange_b, upper.normal);
    connect(lower.tangent, brakeLo.flange_a);
    connect(upper.tangent, brakeHi.flange_a);
    annotation(experiment(StopTime = 1.5, Interval = 1e-3, Tolerance = 1e-9));
  end TestParabolicGroove;

  // Test 4: Non-convex S-bend (y = A*sin(k*x)) with competing minima + finite release + cusp guard
  model TestSBend
    parameter Real A = 0.25;
    parameter Real k = 2.0;
    parameter SI.Radius R = 0.1 "Cusp limit: 1/(A*k^2) = 1.0 m > R";
    parameter Real u0 = -1.2;
    final parameter Real dy0 = A*k*cos(k*u0);
    final parameter Real n0x = -dy0/sqrt(1 + dy0^2);
    final parameter Real n0y = 1/sqrt(1 + dy0^2);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Parts.Body cyl(m = 1, I = 0.5*R^2,
      r(start = {u0 + R*n0x, A*sin(k*u0) + R*n0y}, each fixed = true),
      v(start = {1.2, 0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PlanarCurvePort port(spec = CurveSpec(kind = 4, p1 = A, p2 = k, p3 = 0, uMin = -1.5, uMax = 1.5, side = 1, nSamples = 96), R = R);
    SM.UnilateralStop1D law(contactStart = false, useAvailable = true, e = 0.6, tau = 1e-4);
    SI.Energy E = 0.5*cyl.m*(cyl.v*cyl.v) + 0.5*cyl.I*cyl.w^2 + cyl.m*9.81*cyl.r[2];
  equation
    connect(ground.frame, port.track);
    connect(port.disk, cyl.frame_a);
    connect(port.normal, law.flange);
    connect(port.onSurface, law.available);
    annotation(experiment(StopTime = 1.5, Interval = 1e-3, Tolerance = 1e-9));
  end TestSBend;

  // Test 5: Line recovery on tilted finite plane (vs CircleLinePort)
  model TestLineRecovery
    parameter SI.Angle tilt = 0.35;
    parameter SI.Radius R = 0.1;
    parameter Real mu = 0.3;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Parts.Body cyl(m = 1, I = 0.5*R^2,
      r(start = {-R*sin(tilt), R*cos(tilt)}, each fixed = true),
      v(start = {0, 0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PlanarCurvePort port(spec = CurveSpec(kind = 1, p1 = 0, p2 = 0, p3 = cos(tilt), p4 = sin(tilt), uMin = -1.5, uMax = 1.5, side = 1, nSamples = 16), R = R);
    SM.UnilateralStop1D law(contactStart = true, useAvailable = true, e = 0.5, tau = 1e-4);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    SI.Energy heat(start = 0, fixed = true);
  equation
    der(heat) = brake.lossPower;
    connect(ground.frame, port.track);
    connect(port.disk, cyl.frame_a);
    connect(port.normal, law.flange);
    connect(port.onSurface, law.available);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    annotation(experiment(StopTime = 0.8, Interval = 1e-3, Tolerance = 1e-10));
  end TestLineRecovery;

  model TestLineReference
    parameter SI.Angle tilt = 0.35;
    parameter SI.Radius R = 0.1;
    parameter Real mu = 0.3;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed face(r = {0, 0}, phi = tilt);
    PM.Parts.Body cyl(m = 1, I = 0.5*R^2,
      r(start = {-R*sin(tilt), R*cos(tilt)}, each fixed = true),
      v(start = {0, 0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    SM.CircleLinePort port(R = R, sMin = -1.5, sMax = 1.5, animate = false);
    SM.UnilateralStop1D law(contactStart = true, useAvailable = true, e = 0.5, tau = 1e-4);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1, fn_max = 1);
    SI.Energy heat(start = 0, fixed = true);
  equation
    der(heat) = brake.lossPower;
    connect(face.frame, port.line);
    connect(port.disk, cyl.frame_a);
    connect(port.normal, law.flange);
    connect(port.onSurface, law.available);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    annotation(experiment(StopTime = 0.8, Interval = 1e-3, Tolerance = 1e-10));
  end TestLineReference;

  // Test 6: Convex parabola y = -a*x^2 (point/disk on inverted parabola: exact analytic normal force N(u) > 0 + finite-end release at uMax)
  model TestConvexParabola
    parameter Real a = 0.4;
    parameter SI.Radius R = 0.0 "Point contact verifies exact closed-form N(u) = m*g*(1 + 4*a^2*u0^2)/(1 + 4*a^2*u^2)^(3/2)";
    parameter Real u0 = 0.3;
    parameter SI.Velocity vt0 = 1.5 "Initial tangential speed (< sqrt(g*(1+4*a^2*u0^2)/(2*a)) = 3.60 m/s, so N > 0 until finite-end release)";
    final parameter Real dy0 = -2*a*u0;
    final parameter Real s0 = sqrt(1 + dy0^2);
    final parameter Real t0x = 1/s0;
    final parameter Real t0y = dy0/s0;
    final parameter Real n0x = 2*a*u0/s0;
    final parameter Real n0y = 1/s0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Parts.Body cyl(m = 1, I = 0.01,
      r(start = {u0 + R*n0x, -a*u0^2 + R*n0y}, each fixed = true),
      v(start = {vt0*t0x, vt0*t0y}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PlanarCurvePort port(spec = CurveSpec(kind = 3, p1 = -a, p2 = 0, p3 = 0, uMin = -1.5, uMax = 1.5, side = 1, nSamples = 64), R = R);
    SM.UnilateralStop1D law(contactStart = true, useAvailable = true, e = 0.0, tau = 1e-4);
    SI.Energy E = 0.5*cyl.m*(cyl.v*cyl.v) + 0.5*cyl.I*cyl.w^2 + cyl.m*9.81*cyl.r[2];
  equation
    connect(ground.frame, port.track);
    connect(port.disk, cyl.frame_a);
    connect(port.normal, law.flange);
    connect(port.onSurface, law.available);
    annotation(experiment(StopTime = 1.0, Interval = 1e-3, Tolerance = 1e-10));
  end TestConvexParabola;
end PlanarCurveProto;
