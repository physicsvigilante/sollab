package RopePort "Rope length port development problems (2026-12-05 milestone)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import TC = Modelica.Mechanics.Translational.Components;
  import TS = Modelica.Mechanics.Translational.Sources;

  partial model AtwoodBase
    "D1 geometry: m1 (left) and m2 (right) on vertical rails, one fixed pulley; y up"
    parameter SI.Mass m1 = 1.0 "Light ball, dropped";
    parameter SI.Mass m2 = 2.0 "Heavy ball, resting on the floor";
    parameter SI.Acceleration g = 9.81;
    parameter SI.Radius R = 0.2 "Pulley radius";
    parameter SI.Position yp = 3.0 "Pulley centre height";
    parameter SI.Position y1_0 = 2.0 "Initial height of m1";
    parameter SI.Velocity v1_0 = 0 "Initial velocity of m1";
    parameter SI.Position y2_0 = 0 "Initial height of m2";
    parameter SI.Velocity v2_0 = 0 "Initial velocity of m2";
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed pulleyMount(r = {0, yp});
    PM.Parts.Fixed base1(r = {-R, 0});
    PM.Parts.Fixed base2(r = {R, 0});
    PM.Parts.Body b1(m = m1, I = 0, animate = false);
    PM.Parts.Body b2(m = m2, I = 0, animate = false);
  end AtwoodBase;

  model D1Compliant "D1 in one run: ElastoGap on the rope length port and on the floor"
    extends AtwoodBase(y2_0 = -m2*g/c_floor);
    parameter SI.Length h = 1.0 "Initial slack";
    parameter SI.TranslationalSpringConstant c_rope = 1e7;
    parameter Real beta_rope = 50 "Rope damping ratio d/sqrt(c*m_eff), m_eff = m1*m2/(m1 + m2)";
    parameter SI.TranslationalSpringConstant c_floor = 1e7;
    parameter Real beta_floor = 50 "Floor damping ratio d/sqrt(c*m2)";
    PM.Joints.Prismatic rail1(r = {0, 1}, s(start = y1_0, fixed = true), v(start = v1_0, fixed = true), animate = false);
    PM.Joints.Prismatic rail2(r = {0, 1}, useFlange = true, s(start = y2_0, fixed = true), v(start = v2_0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 1, s = {-1}, R = {R}, useLengthPort = true, useInitialSlack = true, slack_start = h, animate = false);
    TC.Fixed ground;
    TC.ElastoGap ropeLaw(c = c_rope, d = beta_rope*sqrt(c_rope*m1*m2/(m1 + m2)), s_rel0 = 0);
    TC.ElastoGap floorLaw(c = c_floor, d = beta_floor*sqrt(c_floor*m2), s_rel0 = 0);
    SI.Energy E_store = 0.5*m1*rail1.v^2 + 0.5*m2*rail2.v^2 + m1*g*rail1.s + m2*g*rail2.s
      + 0.5*c_rope*max(0, -rope.slack)^2 + 0.5*c_floor*max(0, -rail2.s)^2;
    SI.Energy E_lost(start = 0, fixed = true);
  equation
    der(E_lost) = ropeLaw.lossPower + floorLaw.lossPower;
    connect(pulleyMount.frame, rope.frame_pulley[1]);
    connect(b1.frame_a, rope.frame_start);
    connect(b2.frame_a, rope.frame_end);
    connect(base1.frame, rail1.frame_a);
    connect(rail1.frame_b, b1.frame_a);
    connect(base2.frame, rail2.frame_a);
    connect(rail2.frame_b, b2.frame_a);
    connect(ground.flange, rope.datum);
    connect(ground.flange, ropeLaw.flange_a);
    connect(rope.slackPort, ropeLaw.flange_b);
    connect(ground.flange, floorLaw.flange_a);
    connect(rail2.flange_a, floorLaw.flange_b);
  end D1Compliant;

  model D1Fall "Exact chain, phase 1: m1 falls with the rope slack; m2 held by a bilateral floor"
    extends AtwoodBase;
    parameter SI.Length h = 1.0 "Initial slack";
    PM.Joints.Prismatic rail1(r = {0, 1}, s(start = y1_0, fixed = true), v(start = v1_0, fixed = true), animate = false);
    PM.Joints.Prismatic rail2(r = {0, 1}, useFlange = true, animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 1, s = {-1}, R = {R}, useLengthPort = true, useInitialSlack = true, slack_start = h, animate = false);
    TC.Fixed ground;
    TC.Fixed floor(s0 = y2_0);
  equation
    when rope.slack <= 0 then
      terminate("rope capture: slack reached zero");
    end when;
    connect(pulleyMount.frame, rope.frame_pulley[1]);
    connect(b1.frame_a, rope.frame_start);
    connect(b2.frame_a, rope.frame_end);
    connect(base1.frame, rail1.frame_a);
    connect(rail1.frame_b, b1.frame_a);
    connect(base2.frame, rail2.frame_a);
    connect(rail2.frame_b, b2.frame_a);
    connect(ground.flange, rope.datum);
    connect(floor.flange, rail2.flange_a);
  end D1Fall;

  model D1Probe "Exact chain, capture probe: rope and floor rows removed, port impulses as inputs"
    extends AtwoodBase;
    input SI.Force fRope "Rope port effort (tension; opening sign)";
    input SI.Force fFloor "Floor normal effort on m2 (opening sign)";
    output SI.Velocity gRope = -rope.L_rate "Rope slack rate";
    output SI.Velocity gFloor = rail2.v "Floor gap rate";
    PM.Joints.Prismatic rail1(r = {0, 1}, s(start = y1_0, fixed = true), v(start = v1_0, fixed = true), animate = false);
    PM.Joints.Prismatic rail2(r = {0, 1}, useFlange = true, s(start = y2_0, fixed = true), v(start = v2_0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 1, s = {-1}, R = {R}, useLengthPort = true, useInitialSlack = true, slack_start = 0, animate = false);
    TC.Fixed ground;
    TS.Force ropeEffort;
    TS.Force floorEffort;
  equation
    ropeEffort.f = fRope;
    floorEffort.f = fFloor;
    connect(pulleyMount.frame, rope.frame_pulley[1]);
    connect(b1.frame_a, rope.frame_start);
    connect(b2.frame_a, rope.frame_end);
    connect(base1.frame, rail1.frame_a);
    connect(rail1.frame_b, b1.frame_a);
    connect(base2.frame, rail2.frame_a);
    connect(rail2.frame_b, b2.frame_a);
    connect(ground.flange, rope.datum);
    connect(ropeEffort.flange, rope.slackPort);
    connect(floorEffort.flange, rail2.flange_a);
  end D1Probe;

  model D1Lift "Exact chain, phase 2: ideal taut rope, floor released; stops when m2 lands"
    extends AtwoodBase;
    PM.Joints.Prismatic rail1(r = {0, 1}, s(start = y1_0, fixed = true), v(start = v1_0, fixed = true), animate = false);
    PM.Joints.Prismatic rail2(r = {0, 1}, s(start = y2_0, fixed = true), v(start = v2_0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 1, s = {-1}, R = {R}, stopAtDomainBoundary = true, animate = false);
  equation
    when rail2.s < y2_0 - 1e-9 then
      terminate("m2 landing: floor gap closed");
    end when;
    connect(pulleyMount.frame, rope.frame_pulley[1]);
    connect(b1.frame_a, rope.frame_start);
    connect(b2.frame_a, rope.frame_end);
    connect(base1.frame, rail1.frame_a);
    connect(rail1.frame_b, b1.frame_a);
    connect(base2.frame, rail2.frame_a);
    connect(rail2.frame_b, b2.frame_a);
  end D1Lift;
  partial model PendulumBase
    "D2 geometry: pivot P at (0, H) above a smooth floor y = 0; point bob on x and y rails (orientation fixed)"
    parameter SI.Mass m = 1.0;
    parameter SI.Acceleration g = 9.81;
    parameter SI.Length H = 1.0 "Pivot height";
    parameter SI.Length L = 2.0 "String length";
    parameter SI.Position x0 = 2.0 "Initial x (string horizontal: = L)";
    parameter SI.Position y0 = 1.0 "Initial y (= H)";
    parameter SI.Velocity vx0 = 0;
    parameter SI.Velocity vy0 = 0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed pivot(r = {0, H});
    PM.Parts.Fixed origin;
    parameter Boolean fixX = true "false when a taut string determines x and vx from y and vy"
      annotation(Evaluate = true);
    PM.Joints.Prismatic railX(r = {1, 0}, s(start = x0, fixed = fixX), v(start = vx0, fixed = fixX), animate = false);
    PM.Parts.Body bob(m = m, I = 0, animate = false) "Point mass: orientation is held by the rails";
  end PendulumBase;

  model D2Swing "D2 chain, phases 1 and 3: ideal taut string, floor gap open; stops at the floor or at rest"
    extends PendulumBase(fixX = false);
    parameter Boolean stopAtApex = false "true: stop at the next rest (vy turns negative)";
    PM.Joints.Prismatic railY(r = {0, 1}, s(start = y0, fixed = true), v(start = vy0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = L,
      allowZeroTension = true, zeroTensionTol = 1e-6, animate = false);
  equation
    when railY.s < 0 then
      terminate("floor contact: gap closed");
    end when;
    when stopAtApex and railY.v < 0 then
      terminate("next rest: vertical velocity turned negative");
    end when;
    connect(origin.frame, railX.frame_a);
    connect(railX.frame_b, railY.frame_a);
    connect(railY.frame_b, bob.frame_a);
    connect(pivot.frame, rope.frame_start);
    connect(bob.frame_a, rope.frame_end);
  end D2Swing;

  model D2Slide "D2 chain, phase 2: bob slides on the bilateral smooth floor with the string slack"
    extends PendulumBase(y0 = 0);
    PM.Joints.Prismatic railY(r = {0, 1}, useFlange = true, animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = L,
      useLengthPort = true, animate = false);
    TC.Fixed ground;
    TC.Fixed floor(s0 = 0);
  equation
    when rope.slack <= 0 then
      terminate("string re-tension: slack reached zero");
    end when;
    connect(origin.frame, railX.frame_a);
    connect(railX.frame_b, railY.frame_a);
    connect(railY.frame_b, bob.frame_a);
    connect(pivot.frame, rope.frame_start);
    connect(bob.frame_a, rope.frame_end);
    connect(ground.flange, rope.datum);
    connect(floor.flange, railY.flange_a);
  end D2Slide;

  model D2Probe "D2 event probe: string and floor rows removed, port impulses as inputs"
    extends PendulumBase;
    input SI.Force fRope "String port effort (tension; opening sign)";
    input SI.Force fFloor "Floor normal effort (opening sign)";
    output SI.Velocity gRope = -rope.L_rate "String slack rate";
    output SI.Velocity gFloor = railY.v "Floor gap rate";
    PM.Joints.Prismatic railY(r = {0, 1}, useFlange = true, s(start = y0, fixed = true), v(start = vy0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = L,
      useLengthPort = true, animate = false);
    TC.Fixed ground;
    TS.Force ropeEffort;
    TS.Force floorEffort;
  equation
    ropeEffort.f = fRope;
    floorEffort.f = fFloor;
    connect(origin.frame, railX.frame_a);
    connect(railX.frame_b, railY.frame_a);
    connect(railY.frame_b, bob.frame_a);
    connect(pivot.frame, rope.frame_start);
    connect(bob.frame_a, rope.frame_end);
    connect(ground.flange, rope.datum);
    connect(ropeEffort.flange, rope.slackPort);
    connect(floorEffort.flange, railY.flange_a);
  end D2Probe;

  model D2Compliant "D2 in one run: ElastoGap on the string length port and on the floor gap"
    extends PendulumBase;
    parameter SI.TranslationalSpringConstant c_rope = 1e7;
    parameter Real beta_rope = 50 "String damping ratio d/sqrt(c*m)";
    parameter SI.TranslationalSpringConstant c_floor = 1e7;
    parameter Real beta_floor = 50 "Floor damping ratio d/sqrt(c*m)";
    PM.Joints.Prismatic railY(r = {0, 1}, useFlange = true, s(start = y0, fixed = true), v(start = vy0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = L,
      useLengthPort = true, animate = false);
    TC.Fixed ground;
    TC.ElastoGap ropeLaw(c = c_rope, d = beta_rope*sqrt(c_rope*m), s_rel0 = 0);
    TC.ElastoGap floorLaw(c = c_floor, d = beta_floor*sqrt(c_floor*m), s_rel0 = 0);
    SI.Energy E_store = 0.5*m*(railX.v^2 + railY.v^2) + m*g*railY.s
      + 0.5*c_rope*max(0, -rope.slack)^2 + 0.5*c_floor*max(0, -railY.s)^2;
    SI.Energy E_lost(start = 0, fixed = true);
  equation
    der(E_lost) = ropeLaw.lossPower + floorLaw.lossPower;
    connect(origin.frame, railX.frame_a);
    connect(railX.frame_b, railY.frame_a);
    connect(railY.frame_b, bob.frame_a);
    connect(pivot.frame, rope.frame_start);
    connect(bob.frame_a, rope.frame_end);
    connect(ground.flange, rope.datum);
    connect(ground.flange, ropeLaw.flange_a);
    connect(rope.slackPort, ropeLaw.flange_b);
    connect(ground.flange, floorLaw.flange_a);
    connect(railY.flange_a, floorLaw.flange_b);
  end D2Compliant;
  partial model PairBase
    "D3 geometry: equal particles A and B on vertical rails a small distance delta apart on a table y = 0"
    parameter SI.Mass mA = 1.0 "Launched particle";
    parameter SI.Mass mB = 1.0 "Particle left on the table";
    parameter SI.Acceleration g = 9.81;
    parameter SI.Length l = 1.0 "String length";
    parameter SI.Length delta = 0.02 "Horizontal rail separation (string nearly vertical)";
    parameter SI.Position yA0 = 0;
    parameter SI.Velocity vA0 = 9.904544411531507 "Launch speed: v^2 = 10 g l = 98.1 m2/s2";
    parameter SI.Position yB0 = 0;
    parameter SI.Velocity vB0 = 0;
    parameter Boolean fixA = true "false when a taut string determines A from B"
      annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed baseA(r = {-delta/2, 0});
    PM.Parts.Fixed baseB(r = {delta/2, 0});
    PM.Joints.Prismatic railA(r = {0, 1}, s(start = yA0, fixed = fixA), v(start = vA0, fixed = fixA), animate = false);
    PM.Parts.Body bodyA(m = mA, I = 0, animate = false);
    PM.Parts.Body bodyB(m = mB, I = 0, animate = false);
  end PairBase;

  model D3Free "D3 chain, slack phases: string slack, B held by the bilateral table; stops on capture or A landing"
    extends PairBase;
    parameter Boolean stopAtCapture = true "true: stop when the string takes up its slack; false: stop when A lands";
    PM.Joints.Prismatic railB(r = {0, 1}, useFlange = true, animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = l,
      useLengthPort = true, animate = false);
    TC.Fixed ground;
    TC.Fixed table(s0 = 0);
  equation
    when stopAtCapture and rope.slack <= 0 then
      terminate("string capture: slack reached zero");
    end when;
    when not stopAtCapture and railA.s < 0 then
      terminate("A landing: table gap closed");
    end when;
    connect(baseA.frame, railA.frame_a);
    connect(railA.frame_b, bodyA.frame_a);
    connect(baseB.frame, railB.frame_a);
    connect(railB.frame_b, bodyB.frame_a);
    connect(bodyB.frame_a, rope.frame_start);
    connect(bodyA.frame_a, rope.frame_end);
    connect(ground.flange, rope.datum);
    connect(table.flange, railB.flange_a);
  end D3Free;

  model D3Coast "D3 chain: taut string at zero tension, both particles in free flight; stops when B lands"
    extends PairBase(fixA = false);
    PM.Joints.Prismatic railB(r = {0, 1}, s(start = yB0, fixed = true), v(start = vB0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = l,
      allowZeroTension = true, zeroTensionTol = 1e-6, animate = false);
  equation
    when railB.s < 0 then
      terminate("B landing: table gap closed");
    end when;
    connect(baseA.frame, railA.frame_a);
    connect(railA.frame_b, bodyA.frame_a);
    connect(baseB.frame, railB.frame_a);
    connect(railB.frame_b, bodyB.frame_a);
    connect(bodyB.frame_a, rope.frame_start);
    connect(bodyA.frame_a, rope.frame_end);
  end D3Coast;

  model D3Probe "D3 event probe: string and table (under B) rows removed, port impulses as inputs"
    extends PairBase;
    input SI.Force fRope "String port effort (tension; opening sign)";
    input SI.Force fTable "Table normal effort on B (opening sign)";
    output SI.Velocity gRope = -rope.L_rate "String slack rate";
    output SI.Velocity gTable = railB.v "Table gap rate under B";
    PM.Joints.Prismatic railB(r = {0, 1}, useFlange = true, s(start = yB0, fixed = true), v(start = vB0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = l,
      useLengthPort = true, animate = false);
    TC.Fixed ground;
    TS.Force ropeEffort;
    TS.Force tableEffort;
  equation
    ropeEffort.f = fRope;
    tableEffort.f = fTable;
    connect(baseA.frame, railA.frame_a);
    connect(railA.frame_b, bodyA.frame_a);
    connect(baseB.frame, railB.frame_a);
    connect(railB.frame_b, bodyB.frame_a);
    connect(bodyB.frame_a, rope.frame_start);
    connect(bodyA.frame_a, rope.frame_end);
    connect(ground.flange, rope.datum);
    connect(ropeEffort.flange, rope.slackPort);
    connect(tableEffort.flange, railB.flange_a);
  end D3Probe;

  model D3Compliant "D3 in one run: ElastoGap on the string port and under both particles"
    extends PairBase;
    parameter SI.TranslationalSpringConstant c = 1e7;
    parameter Real beta = 50 "Damping ratio for string (m_eff = mA*mB/(mA + mB)) and table (m) contacts";
    PM.Joints.Prismatic railB(r = {0, 1}, useFlange = true, s(start = yB0 - mB*g/c, fixed = true), v(start = vB0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = l,
      useLengthPort = true, animate = false);
    TC.Fixed ground;
    TC.ElastoGap ropeLaw(c = c, d = beta*sqrt(c*mA*mB/(mA + mB)), s_rel0 = 0);
    TC.ElastoGap tableB(c = c, d = beta*sqrt(c*mB), s_rel0 = 0);
  equation
    connect(baseA.frame, railA.frame_a);
    connect(railA.frame_b, bodyA.frame_a);
    connect(baseB.frame, railB.frame_a);
    connect(railB.frame_b, bodyB.frame_a);
    connect(bodyB.frame_a, rope.frame_start);
    connect(bodyA.frame_a, rope.frame_end);
    connect(ground.flange, rope.datum);
    connect(ground.flange, ropeLaw.flange_a);
    connect(rope.slackPort, ropeLaw.flange_b);
    connect(ground.flange, tableB.flange_a);
    connect(railB.flange_a, tableB.flange_b);
  end D3Compliant;
  partial model DrumBase
    "Payout control: string fixed to the rim of a free disc (inertia I, radius r) carries a particle m;
     the disc's payout r*phi enters the length port through IdealGearR2T on datum"
    import RC = Modelica.Mechanics.Rotational.Components;
    parameter SI.Mass m = 1.0;
    parameter SI.Radius r = 0.5;
    parameter SI.Inertia I = 0.25 "Uniform disc of mass 2m: I = m r^2";
    parameter Real windSign = 1 "+1: unwinding turns the disc positively; -1: reversed winding";
    parameter SI.Acceleration g = 9.81;
    parameter SI.Position y0 = -4.0 "Particle height (the rim tangent point is at y = 0)";
    parameter SI.Velocity v0 = 0;
    parameter SI.AngularVelocity w0 = 0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed tangentPoint(r = {r, 0}) "Where the string leaves the rim (disc centre fixed at the origin)";
    PM.Parts.Fixed base(r = {r, 0});
    PM.Joints.Prismatic rail(r = {0, 1}, s(start = y0, fixed = true), v(start = v0, fixed = true), animate = false);
    PM.Parts.Body particle(m = m, I = 0, animate = false);
    parameter Boolean fixDisc = true "false when the taut port determines the disc state from the particle"
      annotation(Evaluate = true);
    RC.Inertia disc(J = I, phi(start = 0, fixed = fixDisc), w(start = w0, fixed = fixDisc));
    Modelica.Mechanics.Rotational.Components.IdealGearR2T payout(ratio = windSign/r) "datum.s = windSign*r*phi";
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = -y0,
      useLengthPort = true, animate = false);
  end DrumBase;

  model DrumProbe "Payout control probe: port impulse at the gap, the disc geared to datum (correct wiring)"
    extends DrumBase;
    input SI.Force fRope "Port effort (tension; opening sign)";
    output SI.Velocity gRope = disc.w*r*windSign - rope.L_rate "True gap rate d(slackPort.s)/dt";
    output SI.Velocity vParticle = rail.v;
    output SI.AngularVelocity wDisc = disc.w;
    Modelica.Mechanics.Translational.Sources.Force ropeEffort;
  equation
    ropeEffort.f = fRope;
    connect(base.frame, rail.frame_a);
    connect(rail.frame_b, particle.frame_a);
    connect(tangentPoint.frame, rope.frame_start);
    connect(particle.frame_a, rope.frame_end);
    connect(disc.flange_b, payout.flangeR);
    connect(payout.flangeT, rope.datum);
    connect(ropeEffort.flange, rope.slackPort);
  end DrumProbe;

  model DrumProbeMiswired "Payout control probe, miswired: the effort acts across datum and slackPort"
    extends DrumBase;
    input SI.Force fRope "Effort between datum and slackPort (cancels the payout reaction)";
    output SI.Velocity gRope = disc.w*r*windSign - rope.L_rate;
    Modelica.Mechanics.Translational.Sources.Force2 ropeEffort;
  equation
    ropeEffort.f = fRope;
    connect(base.frame, rail.frame_a);
    connect(rail.frame_b, particle.frame_a);
    connect(tangentPoint.frame, rope.frame_start);
    connect(particle.frame_a, rope.frame_end);
    connect(disc.flange_b, payout.flangeR);
    connect(payout.flangeT, rope.datum);
    connect(ropeEffort.flange_a, rope.datum);
    connect(ropeEffort.flange_b, rope.slackPort);
  end DrumProbeMiswired;

  model DrumTaut "Payout control, taut winding after capture: slackPort fixed, the disc unwinds"
    extends DrumBase(fixDisc = false);
    Modelica.Mechanics.Translational.Components.Fixed gapReference;
    SI.Power P_particle = -rope.T*rope.L_rate "String power into the particle side (route)";
    SI.Power P_disc = disc.flange_b.tau*disc.w "Power the payout delivers to the disc (reaction torque)";
  equation
    connect(base.frame, rail.frame_a);
    connect(rail.frame_b, particle.frame_a);
    connect(tangentPoint.frame, rope.frame_start);
    connect(particle.frame_a, rope.frame_end);
    connect(disc.flange_b, payout.flangeR);
    connect(payout.flangeT, rope.datum);
    connect(gapReference.flange, rope.slackPort);
  end DrumTaut;
  partial model FrameBase
    "D4 geometry: a frame of mass M pushed by F on a smooth floor; a block m hangs from two equal strings to
     points P (above) and Q (below) on one vertical line of the frame, each at angle theta to the vertical"
    import Modelica.Constants.pi;
    parameter SI.Mass M = 2.0 "Frame";
    parameter SI.Mass m = 1.0 "Block";
    parameter SI.Acceleration g = 9.81;
    parameter SI.Length h = 0.5 "Half-distance PQ";
    parameter SI.Angle theta = pi/6 "String angle to the vertical";
    parameter SI.Force F = 20 "Push on the frame";
    parameter SI.Position xFrame0 = 0 "Initial frame position on its slide";
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false);
    PM.Parts.Fixed ground;
    PM.Joints.Prismatic slide(r = {1, 0}, useFlange = true, s(start = xFrame0, fixed = true), v(start = 0, fixed = true), animate = false);
    PM.Parts.Body frame(m = M, I = 1, animate = false) "Frame (translation only on its slide)";
    PM.Parts.FixedTranslation toP(r = {0, h}, animate = false);
    PM.Parts.FixedTranslation toQ(r = {0, -h}, animate = false);
    PM.Joints.Prismatic blockX(r = {1, 0}, s(start = -h*tan(theta)), animate = false);
    PM.Joints.Prismatic blockY(r = {0, 1}, s(start = 0), animate = false);
    PM.Parts.Body payload(m = m, I = 0, r(start = {xFrame0 - h*tan(theta), 0}), animate = false)
      "Point block: orientation held by its rails. Body's default r(start = {0, 0}) is the symmetric point between
       the two string-length roots; r is in world coordinates, so the start follows the frame and agrees with
       blockX, selecting the root behind the push";
    Modelica.Mechanics.Translational.Sources.ConstantForce push(f_constant = F);
  end FrameBase;

  model D4Ideal "D4 exact: both strings ideal and fixed in length; the lower one may report compression"
    extends FrameBase;
    Sollab.Ropes.PlanarRope upper(nPulleys = 0, useInitialLength = false, L_fixed = h/cos(theta), animate = false);
    Sollab.Ropes.PlanarRope lower(nPulleys = 0, useInitialLength = false, L_fixed = h/cos(theta),
      checkTaut = false, animate = false) "Signed multiplier: negative means the string would need to push";
  equation
    connect(ground.frame, slide.frame_a);
    connect(slide.frame_b, frame.frame_a);
    connect(push.flange, slide.flange_a);
    connect(frame.frame_a, toP.frame_a);
    connect(frame.frame_a, toQ.frame_a);
    connect(frame.frame_a, blockX.frame_a);
    connect(blockX.frame_b, blockY.frame_a);
    connect(blockY.frame_b, payload.frame_a);
    connect(toP.frame_b, upper.frame_start);
    connect(payload.frame_a, upper.frame_end);
    connect(toQ.frame_b, lower.frame_start);
    connect(payload.frame_a, lower.frame_end);
  end D4Ideal;

  model D4Compliant "D4 in one run: ElastoGap on both string length ports (two-strand active set)"
    extends FrameBase(blockX(s(fixed = true), v(start = 0, fixed = true)), blockY(s(fixed = true), v(start = 0, fixed = true)));
    parameter SI.TranslationalSpringConstant c = 1e6;
    parameter Real beta = 2 "Damping ratio d/sqrt(c*m)";
    Sollab.Ropes.PlanarRope upper(nPulleys = 0, useInitialLength = false, L_fixed = h/cos(theta),
      useLengthPort = true, animate = false);
    Sollab.Ropes.PlanarRope lower(nPulleys = 0, useInitialLength = false, L_fixed = h/cos(theta),
      useLengthPort = true, animate = false);
    TC.Fixed reference;
    TC.ElastoGap upperLaw(c = c, d = beta*sqrt(c*m), s_rel0 = 0);
    TC.ElastoGap lowerLaw(c = c, d = beta*sqrt(c*m), s_rel0 = 0);
  equation
    connect(ground.frame, slide.frame_a);
    connect(slide.frame_b, frame.frame_a);
    connect(push.flange, slide.flange_a);
    connect(frame.frame_a, toP.frame_a);
    connect(frame.frame_a, toQ.frame_a);
    connect(frame.frame_a, blockX.frame_a);
    connect(blockX.frame_b, blockY.frame_a);
    connect(blockY.frame_b, payload.frame_a);
    connect(toP.frame_b, upper.frame_start);
    connect(payload.frame_a, upper.frame_end);
    connect(toQ.frame_b, lower.frame_start);
    connect(payload.frame_a, lower.frame_end);
    connect(reference.flange, upper.datum);
    connect(reference.flange, lower.datum);
    connect(reference.flange, upperLaw.flange_a);
    connect(reference.flange, lowerLaw.flange_a);
    connect(upper.slackPort, upperLaw.flange_b);
    connect(lower.slackPort, lowerLaw.flange_b);
  end D4Compliant;
  model GrazingCompliant "Grazing control: vertical circle on an elastic string length port (no floor)"
    extends PendulumBase(H = 0, L = 1.0, x0 = 0, y0 = -1.0, vx0 = 7.003570517957251);
    parameter SI.TranslationalSpringConstant c = 1e7;
    PM.Joints.Prismatic railY(r = {0, 1}, s(start = y0, fixed = true), v(start = vy0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = L, useLengthPort = true, animate = false);
    TC.Fixed ground;
    TC.ElastoGap ropeLaw(c = c, d = 0, s_rel0 = 0) "Undamped: energy is conserved through each opening";
  equation
    connect(origin.frame, railX.frame_a);
    connect(railX.frame_b, railY.frame_a);
    connect(railY.frame_b, bob.frame_a);
    connect(pivot.frame, rope.frame_start);
    connect(bob.frame_a, rope.frame_end);
    connect(ground.flange, rope.datum);
    connect(ground.flange, ropeLaw.flange_a);
    connect(rope.slackPort, ropeLaw.flange_b);
  end GrazingCompliant;
  model D3LandProbe "D3 last event probe: A lands while B rests on the table, string slack; rows (table A, table B)"
    extends PairBase(railA(useFlange = true));
    input SI.Force fTableA "Table normal effort on A (opening sign)";
    input SI.Force fTableB "Table normal effort on B (opening sign)";
    output SI.Velocity gTableA = railA.v;
    output SI.Velocity gTableB = railB.v;
    output SI.Acceleration aFreeB = der(railB.v) "B's free normal acceleration with both table rows removed";
    PM.Joints.Prismatic railB(r = {0, 1}, useFlange = true, s(start = yB0, fixed = true), v(start = vB0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, useInitialLength = false, L_fixed = l,
      useLengthPort = true, animate = false);
    TC.Fixed ground;
    TS.Force effortA;
    TS.Force effortB;
  equation
    effortA.f = fTableA;
    effortB.f = fTableB;
    connect(baseA.frame, railA.frame_a);
    connect(railA.frame_b, bodyA.frame_a);
    connect(baseB.frame, railB.frame_a);
    connect(railB.frame_b, bodyB.frame_a);
    connect(bodyB.frame_a, rope.frame_start);
    connect(bodyA.frame_a, rope.frame_end);
    connect(ground.flange, rope.datum);
    connect(effortA.flange, railA.flange_a);
    connect(effortB.flange, railB.flange_a);
  end D3LandProbe;
end RopePort;
