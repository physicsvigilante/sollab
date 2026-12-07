package SphereSurfaceProto "Research prototype: genuine 3-D sphere-on-surface and 3-D groove contact on MSL MultiBody"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Frames = Modelica.Mechanics.MultiBody.Frames;

  // General 3-D oriented smooth parametric surface patch descriptor S(u, v) on [uMin, uMax] x [vMin, vMax].
  // kind: 1 = bounded plane through p0 with orthonormal tangent basis (e1, e2), normal = side * (e1 x e2)
  //       2 = elliptic/circular paraboloid z = p1*u^2 + p2*v^2 (u = x, v = y)
  //       3 = curved circular-arc swept flank (3-D curved groove wall along circular centreline radius Rc in xz plane, tilted flank angle alpha)
  record SurfaceSpec
    Integer kind = 1;
    Real p0[3] = {0, 0, 0};
    Real e1[3] = {1, 0, 0};
    Real e2[3] = {0, 1, 0};
    Real p1 = 0.5;
    Real p2 = 0.5;
    Real p3 = 0.0;
    Real uMin = -2.0;
    Real uMax = 2.0;
    Real vMin = -2.0;
    Real vMax = 2.0;
    Real side = 1.0 "+1 or -1 selecting outward free normal";
    Integer nu = 12 "Coarse u grid for 2-D projection";
    Integer nv = 12 "Coarse v grid for 2-D projection";
    Real uvTol = 1e-9;
  end SurfaceSpec;

  function evalSurface "Evaluate S(u,v) and first/second partials Su, Sv, Suu, Suv, Svv"
    input SurfaceSpec spec;
    input Real u;
    input Real v;
    output Real S[3];
    output Real Su[3];
    output Real Sv[3];
    output Real Suu[3];
    output Real Suv[3];
    output Real Svv[3];
  protected
    Real Rc, alpha, ca, sa, cu, su, rho;
  algorithm
    if spec.kind == 1 then
      // Bounded plane: S(u,v) = p0 + u*e1 + v*e2
      S := spec.p0 + u*spec.e1 + v*spec.e2;
      Su := spec.e1;
      Sv := spec.e2;
      Suu := {0, 0, 0};
      Suv := {0, 0, 0};
      Svv := {0, 0, 0};
    elseif spec.kind == 2 then
      // Paraboloid: S(u,v) = (u, v, p1*u^2 + p2*v^2 + p3)
      S := {u, v, spec.p1*u*u + spec.p2*v*v + spec.p3};
      Su := {1, 0, 2*spec.p1*u};
      Sv := {0, 1, 2*spec.p2*v};
      Suu := {0, 0, 2*spec.p1};
      Suv := {0, 0, 0};
      Svv := {0, 0, 2*spec.p2};
    else
      // Swept curved V-groove flank: circular centreline of radius Rc = p1 in xy plane,
      // flank rises at slope tan(alpha) with radial offset v*cos(alpha), height v*sin(alpha)
      // (p2 = flank radial direction sign +1 outer / -1 inner, p3 = flank tilt angle alpha from horizontal)
      Rc := spec.p1;
      alpha := spec.p3;
      ca := cos(alpha);
      sa := sin(alpha);
      cu := cos(u);
      su := sin(u);
      rho := Rc + spec.p2*v*ca;
      S := {rho*cu, rho*su, v*sa};
      Su := {-rho*su, rho*cu, 0};
      Sv := {spec.p2*ca*cu, spec.p2*ca*su, sa};
      Suu := {-rho*cu, -rho*su, 0};
      Suv := {-spec.p2*ca*su, spec.p2*ca*cu, 0};
      Svv := {0, 0, 0};
    end if;
  end evalSurface;

  function projectSurface "Closest-point projection of 3-D point c onto bounded smooth surface S(u,v)"
    input SurfaceSpec spec;
    input Real c[3];
    output Real uStar;
    output Real vStar;
    output Real d "Signed distance along outward normal";
    output Real n[3] "Outward unit normal";
    output Real onInterior "1.0 if closest point lies within [uMin,uMax]x[vMin,vMax] (interior or within uvTol), else 0.0";
  protected
    Real S[3], Su[3], Sv[3], Suu[3], Suv[3], Svv[3], r[3], cr[3];
    Real bestU, bestV, bestD2, u, v, d2, du, dv, f1, f2, j11, j12, j22, det, stepU, stepV, nrm;
    Real uCl, vCl;
    Integer nu, nv;
  algorithm
    if spec.kind == 1 then
      // Exact analytic plane projection
      r := c - spec.p0;
      uStar := r*spec.e1;
      vStar := r*spec.e2;
      onInterior := if uStar >= spec.uMin - spec.uvTol and uStar <= spec.uMax + spec.uvTol
                       and vStar >= spec.vMin - spec.uvTol and vStar <= spec.vMax + spec.uvTol then 1.0 else 0.0;
      uCl := max(spec.uMin, min(spec.uMax, uStar));
      vCl := max(spec.vMin, min(spec.vMax, vStar));
      cr := cross(spec.e1, spec.e2);
      nrm := sqrt(cr*cr);
      n := spec.side * cr / max(nrm, 1e-15);
      d := (c - (spec.p0 + uCl*spec.e1 + vCl*spec.e2)) * n;
    else
      // General 2-D coarse grid search + safeguarded 2-D Newton refinement
      nu := max(4, spec.nu);
      nv := max(4, spec.nv);
      du := (spec.uMax - spec.uMin)/nu;
      dv := (spec.vMax - spec.vMin)/nv;
      bestU := spec.uMin;
      bestV := spec.vMin;
      bestD2 := 1e300;
      for i in 0:nu loop
        u := spec.uMin + i*du;
        for j in 0:nv loop
          v := spec.vMin + j*dv;
          (S, Su, Sv, Suu, Suv, Svv) := evalSurface(spec, u, v);
          r := c - S;
          d2 := r*r;
          if d2 < bestD2 then
            bestD2 := d2;
            bestU := u;
            bestV := v;
          end if;
        end for;
      end for;

      // Damped 2-D Newton on f1 = (c-S).Su = 0, f2 = (c-S).Sv = 0
      u := bestU;
      v := bestV;
      for it in 1:25 loop
        (S, Su, Sv, Suu, Suv, Svv) := evalSurface(spec, u, v);
        r := c - S;
        f1 := r*Su;
        f2 := r*Sv;
        if abs(f1) + abs(f2) <= 1e-13 then
          break;
        end if;
        j11 := r*Suu - Su*Su;
        j12 := r*Suv - Su*Sv;
        j22 := r*Svv - Sv*Sv;
        det := j11*j22 - j12*j12;
        if abs(det) <= 1e-15 then
          break;
        end if;
        stepU := -(j22*f1 - j12*f2)/det;
        stepV := -(-j12*f1 + j11*f2)/det;
        // Clamp step to keep Newton well-behaved
        stepU := max(-0.5*(spec.uMax - spec.uMin), min(0.5*(spec.uMax - spec.uMin), stepU));
        stepV := max(-0.5*(spec.vMax - spec.vMin), min(0.5*(spec.vMax - spec.vMin), stepV));
        u := u + stepU;
        v := v + stepV;
        if abs(stepU) + abs(stepV) <= 1e-13 then
          break;
        end if;
      end for;

      onInterior := if u >= spec.uMin - spec.uvTol and u <= spec.uMax + spec.uvTol
                       and v >= spec.vMin - spec.uvTol and v <= spec.vMax + spec.uvTol then 1.0 else 0.0;
      uStar := max(spec.uMin, min(spec.uMax, u));
      vStar := max(spec.vMin, min(spec.vMax, v));
      (S, Su, Sv, Suu, Suv, Svv) := evalSurface(spec, uStar, vStar);
      cr := cross(Su, Sv);
      nrm := sqrt(cr*cr);
      n := spec.side * cr / max(nrm, 1e-15);
      d := (c - S)*n;
    end if;
  end projectSurface;

  model SphereSurfacePort "Genuine 3-D sphere-to-parametric-surface compliant contact port (MSL MultiBody frames)"
    parameter SurfaceSpec spec = SurfaceSpec();
    parameter SI.Radius R = 0.1 "Sphere radius";
    parameter Real cNorm(unit = "N/m") = 5e4 "Normal contact stiffness";
    parameter Real dNorm(unit = "N.s/m") = 40.0 "Normal contact damping";
    parameter Real mu = 0.3 "Coulomb friction coefficient";
    parameter SI.Velocity vReg = 1e-3 "Regularisation speed for 2-D tangent-plane Coulomb vector";
    MB.Interfaces.Frame_a surface "Surface carrier frame (may translate and rotate freely in 3-D)";
    MB.Interfaces.Frame_b sphere "Sphere centre frame";
    SI.Position gap "Signed clearance d - R";
    SI.Force N "Compressive normal force (>= 0)";
    SI.Force FtMag "Magnitude of tangent-plane friction force";
    SI.Power lossPower "Instantaneous friction dissipation (>= 0)";
    Real uStar;
    Real vStar;
    Boolean onSurface = onInt > 0.5;
  protected
    Real c[3], dRaw, n[3], onInt;
    Real rP_s[3], rP_0[3], rB_0[3];
    Real vP_sphere_0[3], vP_surface_0[3], vRel_s[3], vNorm, vTan[3], vTanNorm;
    Real Ft[3], F_onSphere_s[3], F_onSphere_0[3];
  equation
    c = Frames.resolve2(surface.R, sphere.r_0 - surface.r_0);
    (uStar, vStar, dRaw, n, onInt) = projectSurface(spec, c);
    gap = dRaw - R;
    // Shared spatial contact point P = c - R*n in surface frame
    rP_s = c - R*n;
    rP_0 = Frames.resolve1(surface.R, rP_s);
    rB_0 = -R*Frames.resolve1(surface.R, n);
    // Relative velocity of material points at P
    vP_sphere_0 = der(sphere.r_0) + cross(Frames.angularVelocity1(sphere.R), rB_0);
    vP_surface_0 = der(surface.r_0) + cross(Frames.angularVelocity1(surface.R), rP_0);
    vRel_s = Frames.resolve2(surface.R, vP_sphere_0 - vP_surface_0);
    vNorm = vRel_s*n;
    vTan = vRel_s - vNorm*n;
    vTanNorm = sqrt(vTan*vTan + vReg*vReg);
    // Non-adhesive compliant normal load + isotropic 2-D Coulomb vector in tangent plane
    N = if onSurface and gap < 0 then max(0, cNorm*(-gap) - dNorm*vNorm) else 0;
    Ft = -mu*N*vTan/vTanNorm;
    FtMag = sqrt(Ft*Ft);
    lossPower = -(Ft*vTan);
    F_onSphere_s = N*n + Ft;
    F_onSphere_0 = Frames.resolve1(surface.R, F_onSphere_s);
    // Equal-and-opposite spatial wrenches at shared point P (exact 3-D linear & angular momentum conservation)
    sphere.f = Frames.resolve2(sphere.R, -F_onSphere_0);
    sphere.t = Frames.resolve2(sphere.R, -cross(rB_0, F_onSphere_0));
    surface.f = F_onSphere_s;
    surface.t = cross(rP_s, F_onSphere_s);
  end SphereSurfacePort;

  // Test C1: 3-D symmetric V-groove (two independent SphereSurfacePort planes)
  // Tests: static equilibrium N1 = N2 = m*g/(2*cos(alpha)) and inclined V-groove rolling acceleration
  // a = g*sin(theta) / (1 + (2/5)*(R / (R*cos(alpha)))^2) = g*sin(theta) / (1 + 2/(5*cos^2(alpha)))!
  model TestVGroove3D
    parameter SI.Mass m = 1.0;
    parameter SI.Radius R = 0.1;
    parameter SI.Angle alpha = 0.6 "V-groove flank tilt from horizontal (rad)";
    parameter SI.Angle slope = 0.0 "Downhill inclination of groove axis along +x (rad)";
    parameter Real mu = 0.4;
    parameter Real cNorm = 2e5;
    parameter Real dNorm = 250.0;
    parameter Real yOffset = 0.0 "Initial lateral offset to test single-face then two-face capture";
    parameter SI.Length zDrop = 0.005 "Initial vertical clearance above V-groove equilibrium";
    final parameter SI.Length zEq = R/cos(alpha);
    inner MB.World world(g = 9.81, n = {sin(slope), 0, -cos(slope)}, enableAnimation = false);
    MB.Parts.Fixed fixed;
    MB.Parts.Body sphere(m = m, I_11 = 0.4*m*R^2, I_22 = 0.4*m*R^2, I_33 = 0.4*m*R^2,
      r_0(start = {0, yOffset, zEq + zDrop}, each fixed = true),
      v_0(start = {0, 0, 0}, each fixed = true),
      angles_fixed = true, w_0_fixed = true, enforceStates = true, animation = false);
    // Left flank (y <= 0): normal = (0, +sin(alpha), +cos(alpha)), e1 = (1,0,0), e2 = (0, -cos(alpha), sin(alpha)) -> e1 x e2 = (0, -sin, -cos) so side = -1 gives (0, +sin, +cos)
    SphereSurfacePort leftFlank(
      spec = SurfaceSpec(kind = 1, p0 = {0, 0, 0}, e1 = {1, 0, 0}, e2 = {0, -cos(alpha), sin(alpha)},
                         uMin = -5, uMax = 10, vMin = 0, vMax = 2, side = -1),
      R = R, cNorm = cNorm, dNorm = dNorm, mu = mu, vReg = 1e-4);
    // Right flank (y >= 0): normal = (0, -sin(alpha), +cos(alpha)), e1 = (1,0,0), e2 = (0, cos(alpha), sin(alpha)) -> e1 x e2 = (0, -sin, +cos) so side = +1 gives (0, -sin, +cos)
    SphereSurfacePort rightFlank(
      spec = SurfaceSpec(kind = 1, p0 = {0, 0, 0}, e1 = {1, 0, 0}, e2 = {0, cos(alpha), sin(alpha)},
                         uMin = -5, uMax = 10, vMin = 0, vMax = 2, side = 1),
      R = R, cNorm = cNorm, dNorm = dNorm, mu = mu, vReg = 1e-4);
    Real ax = der(sphere.v_0[1]);
    Real wy = sphere.w_a[2];
    SI.Energy heat(start = 0, fixed = true);
  equation
    der(heat) = leftFlank.lossPower + rightFlank.lossPower;
    connect(fixed.frame_b, leftFlank.surface);
    connect(fixed.frame_b, rightFlank.surface);
    connect(leftFlank.sphere, sphere.frame_a);
    connect(rightFlank.sphere, sphere.frame_a);
    annotation(experiment(StopTime = 1.5, Interval = 1e-3, Tolerance = 1e-9));
  end TestVGroove3D;

  model TestVGroove3DRoll = TestVGroove3D(slope = 0.25, mu = 0.6) "Inclined 3-D V-groove: exact rolling acceleration a = g*sin(slope)/(1 + 2/(5*cos^2(alpha)))";

  // Test C2: Genuine 3-D sphere rolling inside a freely floating & tumbling 3-D paraboloid bowl (zero-g)
  // Verifies exact 3-D linear momentum P[3], 3-D angular momentum L[3], and energy conservation (mu=0) / dissipation (mu>0)!
  model TestFreeParaboloid3D
    parameter SI.Mass M = 2.0;
    parameter SI.Mass m = 0.5;
    parameter SI.Radius R = 0.1;
    parameter Real mu = 0.0;
    inner MB.World world(gravityType = MB.Types.GravityTypes.NoGravity, enableAnimation = false);
    MB.Parts.Body bowl(m = M, I_11 = 0.6, I_22 = 0.6, I_33 = 0.8,
      r_0(start = {0, 0, 0}, each fixed = true), v_0(start = {0, 0, 0}, each fixed = true),
      angles_fixed = true, w_0_fixed = true, enforceStates = true, animation = false);
    MB.Parts.Body sphere(m = m, I_11 = 0.4*m*R^2, I_22 = 0.4*m*R^2, I_33 = 0.4*m*R^2,
      r_0(start = {0.35, -0.2, 0.30}, each fixed = true), v_0(start = {0.5, 0.8, -1.2}, each fixed = true),
      angles_fixed = true, w_0_start = {2.0, -3.0, 1.5}, w_0_fixed = true, enforceStates = true, animation = false);
    SphereSurfacePort port(
      spec = SurfaceSpec(kind = 2, p1 = 0.8, p2 = 0.5, p3 = 0.0, uMin = -1.5, uMax = 1.5, vMin = -1.5, vMax = 1.5, side = 1, nu = 10, nv = 10),
      R = R, cNorm = 3e4, dNorm = 0.0, mu = mu, vReg = 1e-3);
    Real P[3] = M*bowl.v_0 + m*sphere.v_0;
    Real wBowl_0[3] = Frames.angularVelocity1(bowl.frame_a.R);
    Real wSph_0[3] = Frames.angularVelocity1(sphere.frame_a.R);
    Real Lbowl[3] = cross(bowl.r_0, M*bowl.v_0) + Frames.resolve1(bowl.frame_a.R, {bowl.I_11*bowl.w_a[1], bowl.I_22*bowl.w_a[2], bowl.I_33*bowl.w_a[3]});
    Real Lsph[3] = cross(sphere.r_0, m*sphere.v_0) + Frames.resolve1(sphere.frame_a.R, {sphere.I_11*sphere.w_a[1], sphere.I_22*sphere.w_a[2], sphere.I_33*sphere.w_a[3]});
    Real L[3] = Lbowl + Lsph;
    SI.Energy K = 0.5*M*(bowl.v_0*bowl.v_0) + 0.5*(bowl.I_11*bowl.w_a[1]^2 + bowl.I_22*bowl.w_a[2]^2 + bowl.I_33*bowl.w_a[3]^2)
                + 0.5*m*(sphere.v_0*sphere.v_0) + 0.5*(sphere.I_11*sphere.w_a[1]^2 + sphere.I_22*sphere.w_a[2]^2 + sphere.I_33*sphere.w_a[3]^2);
    SI.Energy V = 0.5*port.cNorm*max(0, -port.gap)^2;
    SI.Energy E = K + V;
    SI.Energy heat(start = 0, fixed = true);
  equation
    der(heat) = port.lossPower;
    connect(bowl.frame_a, port.surface);
    connect(port.sphere, sphere.frame_a);
    annotation(experiment(StopTime = 1.0, Interval = 1e-3, Tolerance = 1e-9));
  end TestFreeParaboloid3D;

  // Test C3: 3-D curved circular V-groove track (two swept curved flanks, gravity, rolling around a bend!)
  model TestCurvedGroove3D
    parameter SI.Mass m = 1.0;
    parameter SI.Radius R = 0.1;
    parameter SI.Radius Rc = 1.2 "Groove centreline bend radius";
    parameter SI.Angle alpha = 0.65 "Flank tilt angle from horizontal";
    parameter Real mu = 0.35;
    final parameter SI.Length zEq = R/cos(alpha);
    inner MB.World world(g = 9.81, n = {0, 0, -1}, enableAnimation = false);
    MB.Parts.Fixed fixed;
    MB.Parts.Body sphere(m = m, I_11 = 0.4*m*R^2, I_22 = 0.4*m*R^2, I_33 = 0.4*m*R^2,
      r_0(start = {Rc, 0, zEq + 0.002}, each fixed = true),
      v_0(start = {0, 2.2, 0}, each fixed = true),
      angles_fixed = true, w_0_fixed = true, enforceStates = true, animation = false);
    // Outer flank (p2 = +1): Su = (-rho*su, rho*cu, 0), Sv = (ca*cu, ca*su, sa) -> Su x Sv = (rho*sa*cu, rho*sa*su, -rho*ca) -> inward-upward normal is side = -1
    SphereSurfacePort outerFlank(
      spec = SurfaceSpec(kind = 3, p1 = Rc, p2 = 1.0, p3 = alpha, uMin = -0.3, uMax = 2.0, vMin = 0, vMax = 0.6, side = -1, nu = 16, nv = 6),
      R = R, cNorm = 1e5, dNorm = 150.0, mu = mu, vReg = 1e-4);
    // Inner flank (p2 = -1): Su = (-rho*su, rho*cu, 0), Sv = (-ca*cu, -ca*su, sa) -> Su x Sv = (rho*sa*cu, rho*sa*su, +rho*ca) -> outward-upward normal is side = +1
    SphereSurfacePort innerFlank(
      spec = SurfaceSpec(kind = 3, p1 = Rc, p2 = -1.0, p3 = alpha, uMin = -0.3, uMax = 2.0, vMin = 0, vMax = 0.6, side = 1, nu = 16, nv = 6),
      R = R, cNorm = 1e5, dNorm = 150.0, mu = mu, vReg = 1e-4);
    Real radius = sqrt(sphere.r_0[1]^2 + sphere.r_0[2]^2);
    SI.Energy heat(start = 0, fixed = true);
  equation
    der(heat) = outerFlank.lossPower + innerFlank.lossPower;
    connect(fixed.frame_b, outerFlank.surface);
    connect(fixed.frame_b, innerFlank.surface);
    connect(outerFlank.sphere, sphere.frame_a);
    connect(innerFlank.sphere, sphere.frame_a);
    annotation(experiment(StopTime = 0.8, Interval = 1e-3, Tolerance = 1e-9));
  end TestCurvedGroove3D;
end SphereSurfaceProto;
