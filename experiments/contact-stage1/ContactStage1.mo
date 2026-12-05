package ContactStage1 "Stage 1 frictionless contact benchmarks for UnilateralStop1D, PointCirclePort, PointLinePort, and PlanarRope"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import SM = Sollab.Mechanics;
  import SR = Sollab.Ropes;

  model SlideOff "Outside circle slide-off: exact release cos(phi) = (2/3)cos(phi0) + v0^2/(3 g R)"
    parameter SI.Radius R = 1.0;
    parameter SI.Angle phi0 = 0.05;
    parameter SI.Velocity v0 = 0.0;
    inner PM.PlanarWorld planarWorld(enableAnimation = false);
    PM.Parts.Fixed centre;
    PM.Parts.Body p(
      m = 1.0, I = 0.01,
      r(start = {R*sin(phi0), R*cos(phi0)}, each fixed = true),
      v(start = {v0*cos(phi0), -v0*sin(phi0)}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    SM.PointCirclePort port(R = R);
    SM.UnilateralStop1D law(contactStart = true);
    Real cosPhi = p.r[2]/sqrt(p.r[1]^2 + p.r[2]^2);
    SI.Energy E = 0.5*(p.v[1]^2 + p.v[2]^2) + 9.81*p.r[2];
  equation
    connect(centre.frame, port.circle);
    connect(port.point, p.frame_a);
    connect(port.normal, law.flange);
  end SlideOff;

  model LoopTrack "Inside circle loop-the-loop: leaves where cos(theta) = (2gR - v0^2)/(3gR), theta from bottom"
    parameter SI.Radius R = 1.0;
    parameter SI.Velocity v0 = 5.4;
    inner PM.PlanarWorld planarWorld(enableAnimation = false);
    PM.Parts.Fixed centre;
    PM.Parts.Body p(
      m = 1.0, I = 0.01,
      r(start = {0.0, -R}, each fixed = true),
      v(start = {v0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    SM.PointCirclePort port(R = R, inside = true);
    SM.UnilateralStop1D law(contactStart = true);
    Real cosTheta = -p.r[2]/sqrt(p.r[1]^2 + p.r[2]^2);
    SI.Energy E = 0.5*(p.v[1]^2 + p.v[2]^2) + 9.81*p.r[2];
  equation
    connect(centre.frame, port.circle);
    connect(port.point, p.frame_a);
    connect(port.normal, law.flange);
  end LoopTrack;

  model Bounce "Vertical drop onto floor line: bounce-to-rest (e = 0.6) and tau vs tau/10 convergence (e = 0.9)"
    parameter SI.Position h = 1.0;
    parameter Real e = 0.6;
    parameter SI.Time tau = 1e-5;
    inner PM.PlanarWorld planarWorld(enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body b(
      m = 1.0, I = 0.01,
      r(start = {0.0, h}, each fixed = true),
      v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    SM.PointLinePort port;
    SM.UnilateralStop1D law(e = e, tau = tau);
    SI.Energy E = 0.5*(b.v[1]^2 + b.v[2]^2) + 9.81*b.r[2];
  equation
    connect(floor.frame, port.line);
    connect(port.point, b.frame_a);
    connect(port.normal, law.flange);
  end Bounce;

  model PendulumPeg "Pendulum striking circular peg through Revolute: -w+/w- = e"
    parameter SI.Length L = 1.0;
    parameter SI.Angle theta0 = 1.2;
    parameter Real e = 0.5;
    parameter SI.Radius Rp = 0.05;
    parameter SI.Angle pegAngle = -0.3;
    inner PM.PlanarWorld planarWorld(enableAnimation = false);
    PM.Parts.Fixed pivot;
    PM.Parts.Fixed peg(r = {L*sin(pegAngle), -L*cos(pegAngle)} + (Rp + 0.02)*{cos(pegAngle), sin(pegAngle)});
    PM.Joints.Revolute rev(phi(start = theta0, fixed = true), w(start = 0.0, fixed = true), animate = false);
    PM.Parts.FixedTranslation rod(r = {0.0, -L}, animate = false);
    PM.Parts.Body bob(m = 1.0, I = 0.001, animate = false);
    SM.PointCirclePort port(R = Rp);
    SM.UnilateralStop1D law(e = e);
  equation
    connect(pivot.frame, rev.frame_a);
    connect(rev.frame_b, rod.frame_a);
    connect(rod.frame_b, bob.frame_a);
    connect(peg.frame, port.circle);
    connect(port.point, bob.frame_a);
    connect(port.normal, law.flange);
  end PendulumPeg;

  model ZeroGCapture "Zero-gravity plastic capture on a rocking bar: no Baumgarte self-ejection at t_cap + 1/w0"
    parameter SI.Mass m = 1.0;
    parameter SI.Length b = 0.5;
    parameter SI.Inertia I_bar = 0.08333333333333333;
    parameter SI.Position yCM0 = 0.01;
    parameter SI.Velocity vy0 = -2.0;
    parameter SI.Time tau = 1e-4;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, 0.0}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body bar(
      m = m, I = I_bar,
      r(start = {0.0, yCM0}, each fixed = true),
      v(start = {0.0, vy0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    PM.Parts.FixedTranslation toL(r = {-b, 0.0}, animate = false);
    PM.Parts.FixedTranslation toR(r = {b, 0.0}, animate = false);
    SM.PointLinePort pL;
    SM.PointLinePort pR;
    SM.UnilateralStop1D cL(e = 0.0, tau = tau, w0 = 50.0);
    SM.UnilateralStop1D cR(e = 0.0, tau = tau, w0 = 50.0);
  equation
    connect(bar.frame_a, toL.frame_a);
    connect(bar.frame_a, toR.frame_a);
    connect(floor.frame, pL.line); connect(pL.point, toL.frame_b); connect(pL.normal, cL.flange);
    connect(floor.frame, pR.line); connect(pR.point, toR.frame_b); connect(pR.normal, cR.flange);
  end ZeroGCapture;

  model SolCoupledPlastic "Sol's 2x2 coupled-plastic bar: W=[[1,0.8],[0.8,1]], u-=(-1,-0.1) -> J=(1,0), u+=(0,0.7)"
    parameter Real e = 0.0;
    parameter SI.Time tau = 1e-4;
    parameter SI.Position y0 = 5.5e-5;
    parameter SI.Angle phi0 = -4.5e-5;
    parameter SI.Velocity vy0 = -0.55;
    parameter SI.AngularVelocity w0 = 0.45;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, 0.0}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body bar(
      m = 10.0/9.0, I = 10.0,
      r(start = {0.0, y0}, each fixed = true),
      v(start = {0.0, vy0}, each fixed = true),
      phi(start = phi0, fixed = true), w(start = w0, fixed = true),
      animate = false);
    PM.Parts.FixedTranslation to1(r = {-1.0, 0.0}, animate = false);
    PM.Parts.FixedTranslation to2(r = {1.0, 0.0}, animate = false);
    SM.PointLinePort p1;
    SM.PointLinePort p2;
    SM.UnilateralStop1D c1(e = e, tau = tau);
    SM.UnilateralStop1D c2(e = e, tau = tau);
    SI.Impulse J1(start = 0.0, fixed = true);
    SI.Impulse J2(start = 0.0, fixed = true);
  equation
    der(J1) = c1.N;
    der(J2) = c2.N;
    connect(bar.frame_a, to1.frame_a);
    connect(bar.frame_a, to2.frame_a);
    connect(floor.frame, p1.line); connect(p1.point, to1.frame_b); connect(p1.normal, c1.flange);
    connect(floor.frame, p2.line); connect(p2.point, to2.frame_b); connect(p2.normal, c2.flange);
  end SolCoupledPlastic;

  model NegativeStart "contactStart = true under tension must fail loudly at initialization"
    parameter SI.Force Fy = 20.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body b(
      m = 1.0, I = 0.01,
      r(start = {0.0, 0.0}, each fixed = true),
      v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    PM.Sources.WorldForce lift;
    SM.PointLinePort port;
    SM.UnilateralStop1D law(contactStart = true);
  equation
    lift.force = {0.0, Fy, 0.0};
    connect(b.frame_a, lift.frame_b);
    connect(floor.frame, port.line);
    connect(port.point, b.frame_a);
    connect(port.normal, law.flange);
  end NegativeStart;

  model QuinticRelease "k=3 quintic taut-to-slack release (mech_sb#1#62) via PlanarRope length port + UnilateralStop1D"
    parameter SI.Force stopNTol = 1e-10;
    parameter SI.Force ropeZeroTol = 1e-9;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -10.0}, enableAnimation = false);
    PM.Parts.Fixed origin(r = {0.0, 0.0});
    PM.Joints.Prismatic r1(r = {1, 0}, s(start = 1.0, fixed = true), v(start = 0.0, fixed = true), useFlange = true, animate = false);
    PM.Joints.Prismatic r2(r = {1, 0}, s(start = 1.875, fixed = true), v(start = 0.0, fixed = true), useFlange = true, animate = false);
    PM.Joints.Prismatic r3(r = {1, 0}, s(start = 4.0 + sqrt(2.0)/2.0, fixed = true), v(start = -sqrt(2.0)/2.0, fixed = true), useFlange = true, animate = false);
    PM.Parts.Body b1(m = 1.0, I = 0.01, animate = false);
    PM.Parts.Body b2(m = 1.0, I = 0.01, animate = false);
    PM.Parts.Body b3(m = 1.0, I = 0.01, animate = false);
    T.Components.Spring sp2(c = 4.0, s_rel0 = 1.0);
    T.Components.Spring sp3(c = 1.0, s_rel0 = 3.0);
    SR.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = 1.0, useLengthPort = true,
                       zeroTensionTol = ropeZeroTol, animate = false);
    T.Components.Fixed datumRef;
    SM.UnilateralStop1D law(contactStart = true, NTol = stopNTol);
  equation
    connect(origin.frame, r1.frame_a); connect(r1.frame_b, b1.frame_a);
    connect(origin.frame, r2.frame_a); connect(r2.frame_b, b2.frame_a);
    connect(origin.frame, r3.frame_a); connect(r3.frame_b, b3.frame_a);
    connect(r1.flange_a, sp2.flange_a); connect(sp2.flange_b, r2.flange_a);
    connect(r1.flange_a, sp3.flange_a); connect(sp3.flange_b, r3.flange_a);
    connect(origin.frame, rope.frame_start);
    connect(b1.frame_a, rope.frame_end);
    connect(datumRef.flange, rope.datum);
    connect(rope.slackPort, law.flange);
  end QuinticRelease;

  model CartBobCatch "Two-layer admissibility cart-bob catch (mech_sb#1#63): above floor lifts cart (Lambda_floor=-40/31), below stays seated (+40/31)"
    parameter Real ySign = 1.0 "+1: bob catches above floor at (3/5,+4/5) -> cart lifts off; -1: below floor -> cart stays seated";
    parameter SI.Time tau = 1e-5;
    parameter SI.Force stopNTol = 1e-10;
    // Start 0.01 s before catch along free-fall trajectory (g=10): catch at (0.6, ySign*0.8) with incoming v=(-2.6, ySign*3.2)
    // Exact free-fall backwards by dt0 = 0.01 s:
    //   bob: vx0 = -2.6, vy0 = ySign*3.2 + 10*dt0; x0 = 0.6 - vx0*dt0, y0 = ySign*0.8 - (ySign*3.2)*dt0 - 5*dt0^2
    parameter SI.Time dt0 = 0.01;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -10.0}, enableAnimation = false);
    PM.Parts.Fixed floor;
    PM.Parts.Body cart(
      m = 3.0, I = 1.0,
      r(start = {0.0, 0.0}, each fixed = true),
      v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    PM.Parts.Body bob(
      m = 2.0, I = 0.01,
      r(start = {0.6 + 2.6*dt0, ySign*0.8 - ySign*3.2*dt0 - 5.0*dt0^2}, each fixed = true),
      v(start = {-2.6, ySign*3.2 + 10.0*dt0}, each fixed = true),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    SM.PointLinePort floorPort;
    SM.UnilateralStop1D floorLaw(contactStart = true, e = 0.0, tau = tau, NTol = stopNTol);
    SR.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = 1.0, useLengthPort = true,
                       zeroTensionTol = 1e-5, animate = false);
    T.Components.Fixed datumRef;
    SM.UnilateralStop1D ropeLaw(contactStart = false, e = 0.0, tau = tau, NTol = stopNTol);
    SI.Impulse J_rope(start = 0.0, fixed = true);
    SI.Impulse J_floor(start = 0.0, fixed = true);
  equation
    der(J_rope) = if pre(ropeLaw.mode) == 2 then ropeLaw.N else 0.0;
    der(J_floor) = if pre(ropeLaw.mode) == 2 then floorLaw.N else 0.0;
    connect(floor.frame, floorPort.line);
    connect(floorPort.point, cart.frame_a);
    connect(floorPort.normal, floorLaw.flange);
    connect(cart.frame_a, rope.frame_start);
    connect(bob.frame_a, rope.frame_end);
    connect(datumRef.flange, rope.datum);
    connect(rope.slackPort, ropeLaw.flange);
  end CartBobCatch;

  model D1Atwood "Routed Atwood pair (1 kg, 2 kg, 1 m slack loop): plastic rope capture releases floor natively"
    parameter SI.Mass m1 = 1.0, m2 = 2.0;
    parameter SI.Length H = 1.0, yP = 3.0, R = 0.2;
    parameter SI.Time tau = 1e-4;
    inner PM.PlanarWorld planarWorld(constantGravity = {0.0, -9.81}, enableAnimation = false);
    PM.Parts.Fixed ground(r = {0.0, 0.0});
    PM.Parts.Fixed pulley(r = {0.0, yP});
    PM.Joints.Prismatic rail1(r = {0, 1}, s(start = H, fixed = true), v(start = 0.0, fixed = true), animate = false);
    PM.Joints.Prismatic rail2(r = {0, 1}, s(start = 0.0, fixed = true), v(start = 0.0, fixed = true), animate = false);
    PM.Parts.FixedTranslation off1(r = {-R, 0.0}, animate = false);
    PM.Parts.FixedTranslation off2(r = {R, 0.0}, animate = false);
    PM.Parts.Body b1(m = m1, I = 0.01, animate = false);
    PM.Parts.Body b2(m = m2, I = 0.01, animate = false);
    SR.PlanarRope rope(nPulleys = 1, s = {-1}, R = {R}, useInitialLength = false,
                       L_fixed = yP + yP + Modelica.Constants.pi*R, useLengthPort = true,
                       zeroTensionTol = 1e-5, animate = false);
    T.Components.Fixed datumRef;
    SM.UnilateralStop1D ropeLaw(contactStart = false, e = 0.0, tau = tau, NTol = 1e-10);
    SM.PointLinePort floorPort;
    SM.UnilateralStop1D floorLaw(contactStart = true, e = 0.0, tau = tau, NTol = 1e-10);
  equation
    connect(ground.frame, off1.frame_a); connect(off1.frame_b, rail1.frame_a); connect(rail1.frame_b, b1.frame_a);
    connect(ground.frame, off2.frame_a); connect(off2.frame_b, rail2.frame_a); connect(rail2.frame_b, b2.frame_a);
    connect(b1.frame_a, rope.frame_start);
    connect(pulley.frame, rope.frame_pulley[1]);
    connect(b2.frame_a, rope.frame_end);
    connect(datumRef.flange, rope.datum);
    connect(rope.slackPort, ropeLaw.flange);
    connect(ground.frame, floorPort.line);
    connect(floorPort.point, b2.frame_a);
    connect(floorPort.normal, floorLaw.flange);
  end D1Atwood;
  model StartCheck1D "contactStart = true must be refused unless the start is closed and stationary (Sol's admission cases)"
    parameter SI.Position s0 = 1e-3 "start gap";
    parameter SI.Velocity v0 = 0 "start gap rate";
    T.Components.Mass mass(m = 1, s(start = s0, fixed = true), v(start = v0, fixed = true));
    T.Sources.ConstantForce weight(f_constant = -9.81, useSupport = false);
    SM.UnilateralStop1D law(contactStart = true);
  equation
    connect(weight.flange, mass.flange_a);
    connect(mass.flange_b, law.flange);
  end StartCheck1D;

  model Creep1D "A free contact loaded inward too gently to count as an impact must still close within gTol (Sol's creep case)"
    parameter SI.Force F = -0.5e-6;
    T.Components.Mass mass(m = 1, s(start = 0, fixed = true), v(start = 0, fixed = true));
    T.Sources.ConstantForce load(f_constant = F, useSupport = false);
    SM.UnilateralStop1D law;
  equation
    connect(load.flange, mass.flange_a);
    connect(mass.flange_b, law.flange);
  end Creep1D;

end ContactStage1;
