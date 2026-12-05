package ContactStage2 "Stage 2 sustained Coulomb friction and rolling benchmarks using Sollab contact ports + UnilateralStop1D.fn + MSL Brake"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import SM = Sollab.Mechanics;
  import SR = Sollab.Ropes;

  model FlatPointLine "Flat PointLinePort + UnilateralStop1D + MSL Brake: ramp breakaway, stuck unload, flight, frictionless pulse, and recontact with slip"
    parameter Real mu_s = 0.4;
    parameter Real mu_k = 0.3;
    parameter SI.Force Fx0 = 0.0;
    parameter Real FxSlope(unit = "N/s") = 10.0;
    parameter Real FySlope(unit = "N/s") = 0.0;
    parameter SI.Time FyDropTime = 10.0 "Time when upward load drops to 0 to allow recontact";
    parameter Real e = 0.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body b(
      m = 1.0, I = 0.01,
      r(start = {0.0, 0.0}, each fixed = true),
      v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    PM.Sources.WorldForce load;
    SM.PointLinePort port;
    SM.UnilateralStop1D law(contactStart = true, e = e, tau = 1e-5);
    T.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0],
      cgeo = mu_k,
      peak = mu_s / mu_k,
      fn_max = 1.0,
      v_small = 1e-4);
    SI.Force Ft = port.tangent.f "Tangential friction force on body along +x (= -brake.f)";
    SI.Velocity vt = der(port.tangent.s);
    SI.Acceleration ax = der(b.v[1]);
    SI.Energy heat(start = 0.0, fixed = true);
    SI.Force Fy_cmd = if time < FyDropTime then FySlope*time else 0.0;
  equation
    load.force = {Fx0 + FxSlope*time, Fy_cmd, 0.0};
    connect(b.frame_a, load.frame_b);
    connect(floor.frame, port.line);
    connect(port.point, b.frame_a);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    der(heat) = brake.lossPower;
  end FlatPointLine;

  model SpringOscillator "Dry-friction spring oscillator: t=0 breakaway, slip -> stick -> reverse -> final arrest"
    parameter SI.Position x0 = 1.0;
    parameter Real k(unit = "N/m") = 20.0;
    parameter Real mu_s = 0.4;
    parameter Real mu_k = 0.3;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed wall(r = {0.0, 0.0});
    PM.Parts.Body b(
      m = 1.0, I = 0.01,
      r(start = {x0, 0.0}, each fixed = true),
      v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    PM.Parts.Spring spr(c_x = k, c_y = 0.0, s_relx0 = 0.0, animate = false);
    SM.PointLinePort port;
    SM.UnilateralStop1D law(contactStart = true, e = 0.0, tau = 1e-5);
    T.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0],
      cgeo = mu_k,
      peak = mu_s / mu_k,
      fn_max = 1.0,
      v_small = 1e-4);
    SI.Force Ft = port.tangent.f;
    SI.Velocity vt = der(port.tangent.s);
    SI.Energy heat(start = 0.0, fixed = true);
    SI.Energy E = 0.5*1.0*b.v[1]^2 + 0.5*k*b.r[1]^2 + heat;
  equation
    connect(wall.frame, spr.frame_a);
    connect(b.frame_a, spr.frame_b);
    connect(wall.frame, port.line);
    connect(port.point, b.frame_a);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    der(heat) = brake.lossPower;
  end SpringOscillator;

  model DiskSlipToRoll "CircleLinePort disk slip-to-roll on flat track: analytic t_roll, v_roll, torque, heat, sustained roll"
    parameter SI.Mass m = 2.0;
    parameter SI.Inertia I = 0.25 "k = I/(m*R^2) = 0.5 for solid disk (m=2, R=0.5)";
    parameter SI.Radius R = 0.5;
    parameter SI.Velocity v0 = 1.5;
    parameter Real mu_s = 0.35;
    parameter Real mu_k = 0.30;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body disk(
      m = m, I = I,
      r(start = {0.0, R}, each fixed = true),
      v(start = {v0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    SM.CircleLinePort port(R = R);
    SM.UnilateralStop1D law(contactStart = true, e = 0.0, tau = 1e-5);
    T.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0],
      cgeo = mu_k,
      peak = mu_s / mu_k,
      fn_max = 1.0,
      v_small = 1e-4);
    SI.Velocity vt = der(port.tangent.s);
    SI.Force Ft = port.tangent.f;
    SI.Torque tau_disk = -port.disk.t "Contact torque exerted on disk (= +R*Ft)";
    SI.Energy heat(start = 0.0, fixed = true);
    SI.Energy E = 0.5*m*(disk.v[1]^2 + disk.v[2]^2) + 0.5*I*disk.w^2 + heat;
  equation
    connect(floor.frame, port.line);
    connect(port.disk, disk.frame_a);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    der(heat) = brake.lossPower;
  end DiskSlipToRoll;

  model RotatingBeamDisk "mech_sb Gate 26 rotating-beam suite on CircleLinePort: 1a capture, 1b reversal, 1b-amb coexistence, 1c breakaway"
    parameter SI.Position s0 = 1.0;
    parameter SI.Position d0 = 1.0;
    parameter SI.AngularVelocity wb0 = -2.0;
    parameter SI.Velocity vdx0 = 0.0;
    parameter SI.AngularVelocity wd0 = 0.0;
    parameter Real mu_s = 1.0;
    parameter Real mu_k = 0.75;
    parameter SI.Velocity v_small = 1e-4;
    parameter SI.Radius R = 0.5;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -10.0}, enableAnimation = false);
    PM.Parts.Fixed pivotFix;
    PM.Joints.Revolute rev(phi(start = 0.0, fixed = true), w(start = wb0, fixed = true), animate = false);
    PM.Parts.Body beam(m = 2.0, I = 0.25, animate = false);
    PM.Parts.FixedTranslation deckOff(r = {0.0, d0}, animate = false);
    PM.Parts.Body disk(
      m = 4.0, I = 0.5,
      r(start = {s0, d0 + R}, each fixed = true),
      v(start = {vdx0, wb0*s0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = wd0, fixed = true),
      animate = false);
    SM.CircleLinePort port(R = R);
    SM.UnilateralStop1D law(contactStart = true, e = 0.0, tau = 1e-5);
    T.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0],
      cgeo = mu_k,
      peak = mu_s / mu_k,
      fn_max = 1.0,
      v_small = v_small);
    SI.Velocity vt = der(port.tangent.s);
    SI.Force Ft = port.tangent.f;
    SI.Energy heat(start = 0.0, fixed = true);
    SI.Energy E = 0.5*0.25*beam.w^2 + 0.5*4.0*(disk.v[1]^2 + disk.v[2]^2) + 0.5*0.5*disk.w^2 + 4.0*10.0*disk.r[2] + heat;
  equation
    connect(pivotFix.frame, rev.frame_a);
    connect(rev.frame_b, beam.frame_a);
    connect(beam.frame_a, deckOff.frame_a);
    connect(deckOff.frame_b, port.line);
    connect(port.disk, disk.frame_a);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    der(heat) = brake.lossPower;
  end RotatingBeamDisk;

  model SpringWheelBreakaway "mech_sb Gate 22 horizontal spring-wheel witness: transverse breakaway (vx0=3) vs grazing tangency (vx0=2)"
    parameter SI.Velocity vx0 = 3.0;
    parameter SI.AngularVelocity w0 = -6.0;
    parameter Real mu_s = 0.2;
    parameter Real mu_k = 0.1;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -10.0}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Fixed anchor(r = {4.0, 0.5});
    PM.Parts.Body wheel(
      m = 2.0, I = 0.25,
      r(start = {0.0, 0.5}, each fixed = true),
      v(start = {vx0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = w0, fixed = true),
      animate = false);
    PM.Parts.Spring spr(c_x = 12.0, c_y = 0.0, s_relx0 = -4.0, animate = false);
    SM.CircleLinePort port(R = 0.5);
    SM.UnilateralStop1D law(contactStart = true, e = 0.0, tau = 1e-5);
    T.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0],
      cgeo = mu_k,
      peak = mu_s / mu_k,
      fn_max = 1.0,
      v_small = 1e-4);
    SI.Velocity vt = der(port.tangent.s);
    SI.Force Ft = port.tangent.f;
    SI.Energy heat(start = 0.0, fixed = true);
    SI.Energy E = 0.5*2.0*wheel.v[1]^2 + 0.5*0.25*wheel.w^2 + 0.5*12.0*wheel.r[1]^2 + heat;
  equation
    connect(anchor.frame, spr.frame_a);
    connect(wheel.frame_a, spr.frame_b);
    connect(floor.frame, port.line);
    connect(port.disk, wheel.frame_a);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
    der(heat) = brake.lossPower;
  end SpringWheelBreakaway;

  model PainleveRod "Painleve negative control with regular flank: D = 2.5 - 1.5*mu (mu=0.5 regular; mu=2, w0=0 jamming; mu=2, w0=6 positive-N coexistence)"
    parameter Real mu = 2.0;
    parameter SI.Velocity vt0 = -2.0;
    parameter SI.AngularVelocity w0 = 0.0;
    parameter SI.Angle theta0 = Modelica.Constants.pi / 4.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body rod(
      m = 1.0, I = 1.0/12.0,
      r(start = {0.5*cos(theta0), 0.5*sin(theta0)}, each fixed = true),
      v(start = {vt0 - 0.5*sin(theta0)*w0, 0.5*cos(theta0)*w0}, each fixed = true),
      phi(start = theta0, fixed = true), w(start = w0, fixed = true),
      animate = false);
    PM.Parts.FixedTranslation tipOff(r = {-0.5, 0.0}, animate = false);
    SM.PointLinePort port;
    SM.UnilateralStop1D law(contactStart = true, e = 0.0, tau = 1e-5);
    T.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0],
      cgeo = mu,
      peak = 1.0,
      fn_max = 1.0,
      v_small = 1e-4);
    SI.Velocity vt = der(port.tangent.s);
    SI.Force Ft = port.tangent.f;
  equation
    connect(rod.frame_a, tipOff.frame_a);
    connect(floor.frame, port.line);
    connect(port.point, tipOff.frame_b);
    connect(port.normal, law.flange);
    connect(port.tangent, brake.flange_a);
    connect(law.fn, brake.f_normalized);
  end PainleveRod;

  model MovingWedgeRopeSpring "mech_sb Moving Wedge + Rope + Spring + Coulomb integration benchmark (STICK -> SLIDE_NEGATIVE -> RESTICK x2)"
    parameter Real mu_s = 0.5;
    parameter Real mu_k = 0.4;
    constant Real sq3 = sqrt(3.0);
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -10.0}, enableAnimation = false);
    PM.Parts.Fixed ground(r = {0.0, 0.0});
    PM.Joints.Prismatic wGuide(r = {1.0, 0.0}, useFlange = true,
      s(start = 6.0, fixed = true), v(start = 0.0, fixed = true), animate = false);
    T.Components.Spring spr(c = 20.0, s_rel0 = 4.0);
    PM.Parts.Body W(m = 5.0, I = 1.0, animate = false);
    // 30-degree incline frame owned by W
    PM.Parts.FixedRotation inclineFrame(alpha = Modelica.Constants.pi / 6.0, animate = false);
    // Pulley P (R=1, clockwise wrap) owned by W at (0.5 + 5*sqrt(3), 5 - sqrt(3)/2)
    PM.Parts.FixedTranslation pulleyOff(r = {0.5 + 5.0*sq3, 5.0 - 0.5*sq3}, animate = false);
    // Downward vertical guide for B owned by W at (1.5 + 5*sqrt(3), -1 - sqrt(3)/2)
    PM.Parts.FixedTranslation bOff(r = {1.5 + 5.0*sq3, -1.0 - 0.5*sq3}, animate = false);
    PM.Joints.Prismatic bGuide(r = {0.0, -1.0},
      s(start = 0.0, fixed = true), v(start = 0.0, fixed = true), animate = false);
    PM.Parts.Body B(m = 1.0, I = 0.01, animate = false);
    // Block A (m=2) resting on W's 30-degree incline via PointLinePort + UnilateralStop1D + MSL Brake
    PM.Parts.Body A(
      m = 2.0, I = 0.01,
      r(start = {6.0, 0.0}, each fixed = true),
      v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    SM.PointLinePort port;
    SM.UnilateralStop1D contactLaw(contactStart = true, e = 0.0, tau = 1e-5);
    T.Components.Brake brake(
      mu_pos = [0.0, 1.0; 1.0, 1.0],
      cgeo = mu_k,
      peak = mu_s / mu_k,
      fn_max = 1.0,
      v_small = 1e-4);
    // Routed PlanarRope: A -> over clockwise pulley P (s=-1, R=1) -> B
    SR.PlanarRope rope(
      nPulleys = 1, s = {-1}, R = {1.0},
      useInitialLength = false, L_fixed = 16.0 + 2.0*Modelica.Constants.pi / 3.0,
      useLengthPort = true, zeroTensionTol = 1e-5, animate = false);
    T.Components.Fixed datumRef;
    SM.UnilateralStop1D ropeLaw(contactStart = true, e = 0.0, tau = 1e-5, NTol = 1e-10);
    SI.Position q_W = wGuide.s;
    SI.Position q_B = bGuide.s;
    SI.Position s_A = port.tangent.s;
    SI.Velocity v_slip = der(port.tangent.s);
    SI.Force Ft = port.tangent.f "Uphill friction force exerted by W on A";
    SI.Energy heat(start = 0.0, fixed = true);
    SI.Energy E = 0.5*5.0*wGuide.v^2 + 0.5*2.0*(A.v[1]^2 + A.v[2]^2) + 0.5*1.0*(B.v[1]^2 + B.v[2]^2)
                  + 2.0*10.0*A.r[2] + 1.0*10.0*B.r[2] + 0.5*20.0*(q_W - 4.0)^2 + heat;
  equation
    connect(ground.frame, wGuide.frame_a);
    connect(wGuide.frame_b, W.frame_a);
    connect(wGuide.support, spr.flange_a);
    connect(wGuide.flange_a, spr.flange_b);
    connect(W.frame_a, inclineFrame.frame_a);
    connect(W.frame_a, pulleyOff.frame_a);
    connect(W.frame_a, bOff.frame_a);
    connect(bOff.frame_b, bGuide.frame_a);
    connect(bGuide.frame_b, B.frame_a);
    connect(inclineFrame.frame_b, port.line);
    connect(port.point, A.frame_a);
    connect(port.normal, contactLaw.flange);
    connect(port.tangent, brake.flange_a);
    connect(contactLaw.fn, brake.f_normalized);
    connect(A.frame_a, rope.frame_start);
    connect(pulleyOff.frame_b, rope.frame_pulley[1]);
    connect(B.frame_a, rope.frame_end);
    connect(datumRef.flange, rope.datum);
    connect(rope.slackPort, ropeLaw.flange);
    der(heat) = brake.lossPower;
  end MovingWedgeRopeSpring;

end ContactStage2;
