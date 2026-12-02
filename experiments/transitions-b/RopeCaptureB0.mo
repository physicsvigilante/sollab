package RopeCaptureB0
  "Strict verification models for PlanarRope opt-in zero-tension capture mode (B0)."
  import P = PlanarMechanics;
  import T = Modelica.Mechanics.Translational;
  import SI = Modelica.Units.SI;

  model SlackApproach
    "mech_sb#1 Phase 1: two free 1-D masses separating until full rope extension L = 6 m."
    parameter Real xA0 = -2.0;
    parameter Real xB0 = 2.0;
    parameter Real vA0 = -0.5;
    parameter Real vB0 = 0.5;
    parameter Real L_rope = 6.0;
    parameter Boolean detect = true;
    T.Components.Mass a(m = 1.0, s(start = xA0, fixed = true), v(start = vA0, fixed = true));
    T.Components.Mass b(m = 3.0, s(start = xB0, fixed = true), v(start = vB0, fixed = true));
    input Real pull(unit = "N");
    output Real rate(unit = "m/s") = a.v - b.v;
    T.Sources.Force fa, fb;
    Real separation = b.s - a.s;
    Real K = 0.5 * a.m * a.v ^ 2 + 0.5 * b.m * b.v ^ 2;
    Real momentum = a.m * a.v + b.m * b.v;
  equation
    connect(a.flange_b, fa.flange);
    connect(b.flange_a, fb.flange);
    fa.f = pull;
    fb.f = -pull;
    when detect and b.s - a.s >= L_rope then
      terminate("full extension");
    end when;
  end SlackApproach;

  model JoinedCapture
    "mech_sb#1 Phase 2: post-capture zero-tension coasting with opt-in allowZeroTension = true."
    inner P.PlanarWorld planarWorld(constantGravity = {0, 0}, enableAnimation = false);
    P.Parts.Fixed origin;
    parameter Real xA0 = -3.0;
    parameter Real vA0 = 0.25;
    parameter Real L_rope = 6.0;
    P.Joints.Prismatic a(r = {1, 0}, s(start = xA0, fixed = true), v(start = vA0, fixed = true),
                         stateSelect = StateSelect.always);
    P.Joints.Prismatic b(r = {1, 0}, s(start = xA0 + L_rope));
    P.Parts.Body ma(m = 1.0, I = 0.0, enableGravity = false);
    P.Parts.Body mb(m = 3.0, I = 0.0, enableGravity = false);
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 0, useInitialLength = false, L_fixed = L_rope,
      animate = false, checkTaut = true, allowZeroTension = true);
  equation
    connect(origin.frame, a.frame_a);
    connect(origin.frame, b.frame_a);
    connect(a.frame_b, ma.frame_a);
    connect(b.frame_b, mb.frame_a);
    connect(ma.frame_a, rope.frame_start);
    connect(mb.frame_a, rope.frame_end);
  end JoinedCapture;

  model JoinedDefault
    "Default checkTaut = true, allowZeroTension = false control: must refuse T = 0 at init."
    extends JoinedCapture(rope(allowZeroTension = false));
  end JoinedDefault;

  model AdmissibleZeroToPositive
    "Admissible T(0) = 0 with dT/dt(0) > 0: unstretched spring pulling taut pair apart."
    inner P.PlanarWorld planarWorld(constantGravity = {0, 0}, enableAnimation = false);
    P.Parts.Fixed origin;
    P.Joints.Prismatic a(r = {1, 0}, s(start = -3.0, fixed = true), v(start = 0.0, fixed = true),
                         useFlange = true, stateSelect = StateSelect.always);
    P.Joints.Prismatic b(r = {1, 0}, s(start = 3.0), useFlange = true);
    P.Parts.Body ma(m = 1.0, I = 0.0, enableGravity = false);
    P.Parts.Body mb(m = 3.0, I = 0.0, enableGravity = false);
    T.Sources.Force fPull;
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 0, useInitialLength = false, L_fixed = 6.0,
      animate = false, checkTaut = true, allowZeroTension = true);
  equation
    connect(origin.frame, a.frame_a);
    connect(origin.frame, b.frame_a);
    connect(a.frame_b, ma.frame_a);
    connect(b.frame_b, mb.frame_a);
    connect(ma.frame_a, rope.frame_start);
    connect(mb.frame_a, rope.frame_end);
    connect(b.flange_a, fPull.flange);
    fPull.f = 4.0 * time;
  end AdmissibleZeroToPositive;

  model SlackeningFromZero
    "Negative control: starts at T(0) = 0 but inward ramp force makes d^2 L_free / dt^2 < 0."
    inner P.PlanarWorld planarWorld(constantGravity = {0, 0}, enableAnimation = false);
    P.Parts.Fixed origin;
    parameter Real rampSlope = 1.0;
    P.Joints.Prismatic a(r = {1, 0}, s(start = -3.0, fixed = true), v(start = 0.25, fixed = true),
                         useFlange = true, stateSelect = StateSelect.always);
    P.Joints.Prismatic b(r = {1, 0}, s(start = 3.0), useFlange = true);
    P.Parts.Body ma(m = 1.0, I = 0.0, enableGravity = false);
    P.Parts.Body mb(m = 3.0, I = 0.0, enableGravity = false);
    T.Sources.Force fInward;
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 0, useInitialLength = false, L_fixed = 6.0,
      animate = false, checkTaut = true, allowZeroTension = true, stopAtDomainBoundary = false);
  equation
    connect(origin.frame, a.frame_a);
    connect(origin.frame, b.frame_a);
    connect(a.frame_b, ma.frame_a);
    connect(b.frame_b, mb.frame_a);
    connect(ma.frame_a, rope.frame_start);
    connect(mb.frame_a, rope.frame_end);
    connect(b.flange_a, fInward.flange);
    fInward.f = -rampSlope * time;
  end SlackeningFromZero;

  model VerticalPendulumSlackRefuse
    "Negative control: vertical circle starting taut (v0 = sqrt(3*g*L)) then genuinely slackening."
    parameter Real g = 9.81;
    parameter Real L = 1.0;
    parameter Real m = 1.0;
    parameter Real v0 = sqrt(3.0 * g * L);
    inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    P.Parts.Fixed pivot;
    P.Parts.Body bob(m = m, I = 0.0,
                     r(start = {0.0, -L}, fixed = {true, true}),
                     v(start = {v0, 0.0}, fixed = {true, false}),
                     phi(start = 0.0, fixed = true),
                     w(start = 0.0, fixed = true));
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 0, useInitialLength = true,
      animate = false, checkTaut = true, allowZeroTension = true, stopAtDomainBoundary = false);
  equation
    connect(pivot.frame, rope.frame_start);
    connect(bob.frame_a, rope.frame_end);
  end VerticalPendulumSlackRefuse;

  model VerticalPendulumSlackStop
    "Same vertical pendulum with stopAtDomainBoundary = true: terminates at slack crossing."
    extends VerticalPendulumSlackRefuse(rope(stopAtDomainBoundary = true));
  end VerticalPendulumSlackStop;

  model CompressiveInitial
    "Negative control: constant inward force produces compressive T < -zeroTensionTol at t = 0."
    inner P.PlanarWorld planarWorld(constantGravity = {0, 0}, enableAnimation = false);
    P.Parts.Fixed origin;
    parameter Real inwardForce = 2.0;
    P.Joints.Prismatic a(r = {1, 0}, s(start = -3.0, fixed = true), v(start = 0.25, fixed = true),
                         useFlange = true, stateSelect = StateSelect.always);
    P.Joints.Prismatic b(r = {1, 0}, s(start = 3.0), useFlange = true);
    P.Parts.Body ma(m = 1.0, I = 0.0, enableGravity = false);
    P.Parts.Body mb(m = 3.0, I = 0.0, enableGravity = false);
    T.Sources.Force fInward;
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 0, useInitialLength = false, L_fixed = 6.0,
      animate = false, checkTaut = true, allowZeroTension = true, stopAtDomainBoundary = false);
  equation
    connect(origin.frame, a.frame_a);
    connect(origin.frame, b.frame_a);
    connect(a.frame_b, ma.frame_a);
    connect(b.frame_b, mb.frame_a);
    connect(ma.frame_a, rope.frame_start);
    connect(mb.frame_a, rope.frame_end);
    connect(b.flange_a, fInward.flange);
    fInward.f = -inwardForce;
  end CompressiveInitial;
end RopeCaptureB0;
