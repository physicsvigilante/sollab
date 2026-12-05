package ContactStage3 "Stage 3 rough-impact benchmarks: Sollab contact ports + UnilateralStop1D (Stronge energetic, frictionInImpact = true) + native MSL Brake (peak = 1)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import SM = Sollab.Mechanics;

  model KaneRod "Kane/Stronge oblique rough rod (theta=50 deg, mu=0.7): arrest-to-stick in compression, passivity at e=0.9/1.0, vt0=0 stick seam, e=0 sustained successor"
    parameter Real thetaDeg = 50.0;
    parameter Real mu = 0.7;
    parameter Real e = 1.0;
    parameter SI.Acceleration g = 0.0;
    parameter SI.Velocity vn0 = -1.0;
    parameter SI.Velocity vt0 = 0.5;
    parameter SI.Time tau = 1e-5;
    parameter Boolean frictionInImpact = true;
    parameter SI.Angle th = thetaDeg * Modelica.Constants.pi / 180.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body rod(
      m = 1.0, I = 1.0/3.0,
      r(start = {0.0, sin(th) + 1e-4}, each fixed = true),
      v(start = {vt0, vn0}, each fixed = true),
      phi(start = th, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    PM.Parts.FixedTranslation toTip(r = {-1.0, 0.0}, animate = false);
    SM.PointLinePort port;
    SM.UnilateralStop1D law(contactStart = false, e = e, tau = tau, frictionInImpact = frictionInImpact);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1.0, fn_max = 1.0, v_small = 1e-4);
    SI.Velocity vn = law.gapRate;
    SI.Velocity vt = der(port.tangent.s);
    SI.Force Ft = port.tangent.f;
    SI.Impulse Jn(start = 0.0, fixed = true);
    SI.Impulse Jt(start = 0.0, fixed = true);
    SI.Energy K = 0.5*(rod.v[1]^2 + rod.v[2]^2) + (1.0/6.0)*rod.w^2;
  equation
    der(Jn) = if pre(law.mode) == 2 then law.N else 0.0;
    der(Jt) = if pre(law.mode) == 2 then Ft else 0.0;
    connect(rod.frame_a, toTip.frame_a);
    connect(floor.frame, port.line);
    connect(port.point, toTip.frame_b);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
  end KaneRod;

  model SolReversalLinkage "Sol's exact slip-reversal oracle W=[[1,0.6],[0.6,1]] through retained 45-deg Prismatic + Revolute (M=0.625, I=5, r_tip={-1,-1})"
    parameter Real mu = 0.3;
    parameter Real e = 0.8;
    parameter SI.Velocity vn0 = -1.0;
    parameter SI.Velocity vt0 = -0.1;
    parameter SI.Time tau = 1e-5;
    parameter SI.Velocity v_small = 1e-4;
    parameter SI.Time dtFly = 1e-5 "Pre-impact flight time so phi=0, s=0, tip=(0,0) at exact impact onset";
    constant Real invSq2 = 1.0 / sqrt(2.0);
    parameter SI.Velocity qd0 = (vn0 + vt0)*invSq2;
    parameter SI.AngularVelocity w0 = 0.5*(vt0 - vn0);
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, 0.0}, enableAnimation = false);
    PM.Parts.Fixed floor(r = {0.0, 0.0});
    PM.Parts.Fixed railAnchor(r = {1.0, 1.0});
    PM.Joints.Prismatic rail(r = {1.0, 1.0},
      s(start = -qd0*dtFly, fixed = true), v(start = qd0, fixed = true), animate = false);
    PM.Joints.Revolute pin(
      phi(start = -w0*dtFly, fixed = true), w(start = w0, fixed = true), animate = false);
    PM.Parts.Body arm(m = 0.625, I = 5.0, animate = false);
    PM.Parts.FixedTranslation toTip(r = {-1.0, -1.0}, animate = false);
    SM.PointLinePort port;
    SM.UnilateralStop1D law(contactStart = false, e = e, tau = tau, frictionInImpact = true);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1.0, fn_max = 1.0, v_small = v_small);
    SI.Velocity vn = law.gapRate;
    SI.Velocity vt = der(port.tangent.s);
    SI.Force Ft = port.tangent.f;
    SI.Impulse Jn(start = 0.0, fixed = true);
    SI.Impulse Jt(start = 0.0, fixed = true);
    // Perpendicular reaction exerted by ground on rail along e_perp = (-1, 1)/sqrt(2)
    SI.Force F_rail_perp = (rail.frame_a.fx - rail.frame_a.fy)*invSq2;
    SI.Impulse J_rail_perp(start = 0.0, fixed = true);
    SI.Momentum p_rail = 0.625*rail.v;
    SI.AngularMomentum L_pin = 5.0*pin.w;
    SI.Energy K = 0.5*0.625*rail.v^2 + 0.5*5.0*pin.w^2;
  equation
    der(Jn) = if pre(law.mode) == 2 then law.N else 0.0;
    der(Jt) = if pre(law.mode) == 2 then Ft else 0.0;
    der(J_rail_perp) = if pre(law.mode) == 2 then F_rail_perp else 0.0;
    connect(railAnchor.frame, rail.frame_a);
    connect(rail.frame_b, pin.frame_a);
    connect(pin.frame_b, arm.frame_a);
    connect(arm.frame_a, toTip.frame_a);
    connect(floor.frame, port.line);
    connect(port.point, toTip.frame_b);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
  end SolReversalLinkage;

  model RoughDisk "CircleLinePort spinning disk on rough floor: smooth limit, persistent slip, arrest, reverse slip, frictionInImpact=false control, plastic e=0 continuation, and multi-bounce"
    parameter Real mu = 1.0/12.0;
    parameter Real e = 0.5;
    parameter SI.Acceleration g = 0.0;
    parameter SI.Position y0 = 1.0 + 4e-4;
    parameter SI.Velocity vx0 = 3.0;
    parameter SI.Velocity vy0 = -4.0;
    parameter SI.AngularVelocity w0 = 0.0;
    parameter SI.Time tau = 1e-5;
    parameter Boolean frictionInImpact = true;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -g}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body disk(
      m = 2.0, I = 1.0,
      r(start = {0.0, y0}, each fixed = true),
      v(start = {vx0, vy0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = w0, fixed = true),
      animate = false);
    SM.CircleLinePort port(R = 1.0);
    SM.UnilateralStop1D law(contactStart = false, e = e, tau = tau, frictionInImpact = frictionInImpact);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = max(mu, 1e-12), peak = 1.0, fn_max = 1.0, v_small = 1e-4);
    SI.Velocity vn = law.gapRate;
    SI.Velocity vt = der(port.tangent.s);
    SI.Force Ft = port.tangent.f;
    SI.Impulse Jn(start = 0.0, fixed = true);
    SI.Impulse Jt(start = 0.0, fixed = true);
    SI.Energy heat(start = 0.0, fixed = true);
    SI.Energy E = 0.5*2.0*(disk.v[1]^2 + disk.v[2]^2) + 0.5*1.0*disk.w^2 + 2.0*g*(disk.r[2] - 1.0);
  equation
    der(Jn) = if pre(law.mode) == 2 then law.N else 0.0;
    der(Jt) = if pre(law.mode) == 2 then Ft else 0.0;
    der(heat) = brake.lossPower;
    connect(floor.frame, port.line);
    connect(port.disk, disk.frame_a);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    brake.f_normalized = if mu > 0.0 then law.fn else -1.0;
  end RoughDisk;

  model RailDisk "Constrained RailDisk rough impact (Prismatic + Revolute, e=0.9, mu=0.2): passive Stronge bounce where Newton gained +41/300 J"
    parameter Real mu = 0.2;
    parameter Real e = 0.9;
    parameter SI.Time tau = 1e-5;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, 0.0}, enableAnimation = false);
    PM.Parts.Fixed ground;
    // Wall normal n=(0.8, 0.6), line_x = (0.6, -0.8) = -t_raildisk; placed so gap0 = 6e-5 at y0=0, phi0=0
    PM.Parts.Fixed wallBase(r = {-0.50006*0.8, -0.50006*0.6});
    PM.Parts.FixedRotation wallRot(alpha = -atan2(0.8, 0.6), animate = false);
    PM.Joints.Prismatic rail(r = {0.0, 1.0}, s(start = 0.0, fixed = true), v(start = -1.0, fixed = true), animate = false);
    PM.Joints.Revolute pin(phi(start = 0.0, fixed = true), w(start = -4.0, fixed = true), animate = false);
    PM.Parts.Body disk(m = 2.0, I = 0.25, animate = false);
    PM.Parts.FixedTranslation pt(r = {-0.4, -0.3}, animate = false);
    SM.PointLinePort port;
    SM.UnilateralStop1D law(contactStart = false, e = e, tau = tau, frictionInImpact = true);
    T.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu, peak = 1.0, fn_max = 1.0, v_small = 1e-4);
    SI.Velocity vn = law.gapRate;
    SI.Velocity vt_rd = -der(port.tangent.s);
    SI.Force Ft_rd = -port.tangent.f;
    SI.Impulse Jn(start = 0.0, fixed = true);
    SI.Impulse Jt_rd(start = 0.0, fixed = true);
    SI.Energy K = 0.5*2.0*rail.v^2 + 0.5*0.25*pin.w^2;
  equation
    der(Jn) = if pre(law.mode) == 2 then law.N else 0.0;
    der(Jt_rd) = if pre(law.mode) == 2 then Ft_rd else 0.0;
    connect(ground.frame, rail.frame_a);
    connect(rail.frame_b, pin.frame_a);
    connect(pin.frame_b, disk.frame_a);
    connect(disk.frame_a, pt.frame_a);
    connect(wallBase.frame, wallRot.frame_a);
    connect(wallRot.frame_b, port.line);
    connect(port.point, pt.frame_b);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
  end RailDisk;

  model CoupledRoughRefusal "Scope refusal: coupled 2-contact rough impact where contact 2 loses compression mid-pulse (must stop with named assert)"
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, 0.0}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body bar(
      m = 1.0/0.9, I = 1.0/0.1,
      r(start = {0.0, 5.5e-5}, each fixed = true),
      v(start = {0.0, -0.55}, each fixed = true),
      phi(start = -4.5e-5, fixed = true), w(start = 0.45, fixed = true),
      animate = false);
    PM.Parts.FixedTranslation arm1(r = {-1.0, 0.0}, animate = false);
    PM.Parts.FixedTranslation arm2(r = {+1.0, 0.0}, animate = false);
    SM.PointLinePort p1, p2;
    SM.UnilateralStop1D c1(e = 0.0, tau = 1e-5, frictionInImpact = true);
    SM.UnilateralStop1D c2(e = 0.0, tau = 1e-5, frictionInImpact = true);
    T.Components.Brake b1(mu_pos = [0, 1; 1, 1], cgeo = 0.2, peak = 1.0, fn_max = 1.0);
    T.Components.Brake b2(mu_pos = [0, 1; 1, 1], cgeo = 0.2, peak = 1.0, fn_max = 1.0);
  equation
    connect(bar.frame_a, arm1.frame_a); connect(bar.frame_a, arm2.frame_a);
    connect(floor.frame, p1.line); connect(p1.point, arm1.frame_b);
    connect(floor.frame, p2.line); connect(p2.point, arm2.frame_b);
    connect(p1.normal, c1.flange); connect(p2.normal, c2.flange);
    connect(p1.tangent, b1.flange_a); connect(c1.fn, b1.f_normalized);
    connect(p2.tangent, b2.flange_a); connect(c2.fn, b2.f_normalized);
  end CoupledRoughRefusal;
end ContactStage3;
