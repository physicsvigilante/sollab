package SollabQualification
  "Comprehensive Milestone 1 qualification fixtures for Sollab.Ropes.PlanarRope and Sollab.Geometry"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Modelica.Constants.pi;

  // Helper: 2-frame pure central radial spring for reproducing mech_sb transient oracle fixtures
  model RadialSpring2D
    parameter SI.TranslationalSpringConstant k = 2.0;
    parameter SI.Length L0 = 1.0;
    PM.Interfaces.Frame_a frame_a;
    PM.Interfaces.Frame_a frame_b;
    SI.Position dx, dy;
    SI.Length L;
    SI.Force F_mag;
  equation
    dx = frame_b.x - frame_a.x;
    dy = frame_b.y - frame_a.y;
    L = sqrt(dx * dx + dy * dy);
    assert(L > 1e-6, "RadialSpring2D: coincident endpoints");
    F_mag = k * (L - L0);
    // Body a is pulled toward b (+F_mag*(dx,dy)/L) => frame_a.f = -F_mag*(dx,dy)/L
    frame_a.fx = -F_mag * dx / L;
    frame_a.fy = -F_mag * dy / L;
    frame_a.t = 0;
    frame_b.fx = F_mag * dx / L;
    frame_b.fy = F_mag * dy / L;
    frame_b.t = 0;
  end RadialSpring2D;

  // Helper: constant world force applied at a Frame_a port
  model WorldPointForce
    parameter SI.Force fWorld[2] = {0, 0};
    PM.Interfaces.Frame_a frame_a;
  equation
    frame_a.fx = -fWorld[1];
    frame_a.fy = -fWorld[2];
    frame_a.t = 0;
  end WorldPointForce;

  // T01: Direct taut tether (nPulleys = 0) pendulum
  model T01_DirectTether
    parameter SI.Mass m = 2.0;
    parameter SI.Length L = 1.5;
    parameter SI.Angle theta0 = pi / 6;
    parameter SI.Velocity vt0 = 1.0;
    parameter SI.Acceleration g = 9.81;
    parameter Boolean animate = false annotation(Evaluate = true);

    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = animate, animateWorld = false);
    PM.Parts.Fixed pivot(r = {0, 0});
    PM.Parts.Body bob(
      m = m, I = 1.0,
      r(start = {L * sin(theta0), -L * cos(theta0)}, each fixed = true),
      v(start = {vt0 * cos(theta0), vt0 * sin(theta0)}, fixed = {true, false}),
      phi(start = 0, fixed = true), w(start = 0, fixed = true),
      stateSelect = StateSelect.always, animate = animate);
    Sollab.Ropes.PlanarRope rope(nPulleys = 0, animate = animate);

    SI.Energy totalEnergy = 0.5 * m * (bob.v[1] ^ 2 + bob.v[2] ^ 2) + m * g * bob.r[2];
    SI.Force T_analytic = m * g * (-bob.r[2] / L) + m * (bob.v[1] ^ 2 + bob.v[2] ^ 2) / L;
  equation
    connect(pivot.frame, rope.frame_start);
    connect(bob.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 2.0, Interval = 0.01, Tolerance = 1e-10));
  end T01_DirectTether;

  // T02: mech_sb test_world_pulley_free_body_and_transverse_bias (static/moving x forward/reverse)
  model T02_AtwoodTransverseBias
    parameter Real vx_light = 0.0 "0 -> T=15 N, 1 -> T=303/20=15.15 N";
    parameter Boolean reverseRoute = false annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed wheelFix(r = {0.0, 5.0});
    PM.Parts.Body light(
      m = 1.0, I = 1.0,
      r(start = {-0.5, 0.0}, each fixed = true),
      v(start = {vx_light, 0.0}, fixed = {true, false}),
      phi(start = 0, fixed = true), w(start = 0, fixed = true),
      stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body heavy(
      m = 3.0, I = 1.0,
      r(start = {0.5, 1.0}, each fixed = true),
      v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true),
      stateSelect = StateSelect.always, animate = false);
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 1,
      R = {0.5},
      s = {if reverseRoute then 1 else -1},
      animate = false);
    SI.Acceleration a_light[2] = der(light.v);
    SI.Acceleration a_heavy[2] = der(heavy.v);
    SI.Force mountForceWorld[2] = {-rope.frame_pulley[1].fx, -rope.frame_pulley[1].fy};
  equation
    connect(wheelFix.frame, rope.frame_pulley[1]);
    if reverseRoute then
      connect(heavy.frame_a, rope.frame_start);
      connect(light.frame_a, rope.frame_end);
    else
      connect(light.frame_a, rope.frame_start);
      connect(heavy.frame_a, rope.frame_end);
    end if;
    annotation(experiment(StartTime = 0, StopTime = 0.05, Interval = 0.01, Tolerance = 1e-10));
  end T02_AtwoodTransverseBias;

  // T03: mech_sb unequal-radius external common tangent (R=(6,1), T=53/11)
  model T03_TwoPulleyExternal
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed anchorFix(r = {-6.0, -5.0});
    PM.Parts.Fixed fixedPulleyFix(r = {13.0, 0.0});
    PM.Parts.Body zbase(
      m = 4.0, I = 1.0,
      r(start = {0.0, 0.0}, each fixed = true),
      v(start = {0.0, 13.0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true),
      stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body massB(
      m = 1.0, I = 1.0,
      r(start = {14.0, -4.0}, each fixed = true),
      v(start = {0.0, 18.0}, fixed = {true, false}),
      phi(start = 0, fixed = true), w(start = 0, fixed = true),
      animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 2, R = {6.0, 1.0}, s = {-1, -1}, animate = false);
    SI.Acceleration a_zbase[2] = der(zbase.v);
    SI.Acceleration a_B[2] = der(massB.v);
  equation
    connect(anchorFix.frame, rope.frame_start);
    connect(zbase.frame_a, rope.frame_pulley[1]);
    connect(fixedPulleyFix.frame, rope.frame_pulley[2]);
    connect(massB.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.05, Interval = 0.01, Tolerance = 1e-10));
  end T03_TwoPulleyExternal;

  // T04: mech_sb unequal-radius internal crossed common tangent (R=(2,1), T=50/3)
  model T04_TwoPulleyInternal
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed anchorFix(r = {-2.0, 5.0});
    PM.Parts.Fixed fixedPulleyFix(r = {5.0, 0.0});
    PM.Parts.Body zbase(
      m = 4.0, I = 1.0,
      r(start = {0.0, 0.0}, each fixed = true),
      v(start = {0.0, 5.0}, each fixed = true),
      phi(start = 0, fixed = true), w(start = 0, fixed = true),
      stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body massB(
      m = 1.0, I = 1.0,
      r(start = {6.0, -4.0}, each fixed = true),
      v(start = {0.0, -8.0}, fixed = {true, false}),
      phi(start = 0, fixed = true), w(start = 0, fixed = true),
      animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 2, R = {2.0, 1.0}, s = {1, -1}, animate = false);
    SI.Acceleration a_zbase[2] = der(zbase.v);
    SI.Acceleration a_B[2] = der(massB.v);
  equation
    connect(anchorFix.frame, rope.frame_start);
    connect(zbase.frame_a, rope.frame_pulley[1]);
    connect(fixedPulleyFix.frame, rope.frame_pulley[2]);
    connect(massB.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.05, Interval = 0.01, Tolerance = 1e-10));
  end T04_TwoPulleyInternal;

  // T06: mech_sb test_translating_wedge_mount_and_contact (M=2, a=5, b=1 -> T=15; a=1, b=2 -> slack)
  model T06_TranslatingWedgePulley
    parameter SI.Mass M = 2.0;
    parameter SI.Mass a_mass = 5.0;
    parameter SI.Mass b_mass = 1.0;
    parameter SI.Acceleration g = 10.0;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = false, animateWorld = false);

    PM.Parts.Fixed floorFix(r = {0.0, 0.0});
    PM.Joints.Prismatic floorJoint(r = {1, 0}, s(start = 0, fixed = true), v(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body wedge(m = M, I = 0, animate = false);

    // Pulley mounted on wedge at (4, 3)
    PM.Parts.FixedTranslation pulleyArm(r = {4.0, 3.0}, animate = false);
    // Incline surface origin on wedge at (-3/5, 4/5) with direction along slope (4/5, 3/5)
    //Wait: check mech_sb test_translating_wedge_mount_and_contact:
    // Surface("incline", "wedge", (-3/5, 4/5), (4, 3)) => normal = (-3/5, 4/5), point = (4, 3)?
    // Wait: A is at (-3/5, 4/5), incline vector from (-3/5, 4/5) to (4, 3) is (23/5, 11/5)?
    // Let's check exact slope from A=(-3/5,4/5) to pulley=(4,3) R=1:
    // Normal (-3/5, 4/5) is perpendicular to tangent (4/5, 3/5)!
    // Check dot((4,3) - (-3/5, 4/5), (-3/5, 4/5)) = (23/5)(-3/5) + (11/5)(4/5) = (-69+44)/25 = -1 = -R!
    // YES! So incline tangent is {4/5, 3/5} passing through A = {-3/5, 4/5}, parallel to rope leg from A to pulley (4,3) R=1!
    PM.Parts.FixedTranslation inclineOrigin(r = {-0.6, 0.8}, animate = false);
    PM.Joints.Prismatic inclineRail(r = {0.8, 0.6}, s(start = 0, fixed = true), v(start = 0, fixed = false), stateSelect = StateSelect.avoid, animate = false);
    PM.Parts.Body bodyA(m = a_mass, I = 0, animate = false);

    // Side wall on wedge at x = 5, vertical guide along {0, 1} starting at (5, 1)
    PM.Parts.FixedTranslation wallOrigin(r = {5.0, 1.0}, animate = false);
    PM.Joints.Prismatic wallRail(r = {0, 1}, s(start = 0, fixed = true), v(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body bodyB(m = b_mass, I = 0, animate = false);

    Sollab.Ropes.PlanarRope rope(nPulleys = 1, R = {1.0}, s = {-1}, animate = false);

    SI.Acceleration a_wedge_x = der(floorJoint.v);
    SI.Acceleration a_A[2] = {der(floorJoint.v) + 0.8 * der(inclineRail.v), 0.6 * der(inclineRail.v)};
    SI.Acceleration a_B[2] = {der(floorJoint.v), der(wallRail.v)};
    // Normal forces on bodies (outward normal from each surface)
    SI.Force N_upper = (-inclineRail.frame_b.fx) * (-0.6) + (-inclineRail.frame_b.fy) * 0.8;
    SI.Force N_side = -wallRail.frame_b.fx;
    SI.Force N_bottom = -floorJoint.frame_b.fy;
  equation
    connect(floorFix.frame, floorJoint.frame_a);
    connect(floorJoint.frame_b, wedge.frame_a);
    connect(wedge.frame_a, pulleyArm.frame_a);
    connect(wedge.frame_a, inclineOrigin.frame_a);
    connect(inclineOrigin.frame_b, inclineRail.frame_a);
    connect(inclineRail.frame_b, bodyA.frame_a);
    connect(wedge.frame_a, wallOrigin.frame_a);
    connect(wallOrigin.frame_b, wallRail.frame_a);
    connect(wallRail.frame_b, bodyB.frame_a);

    connect(bodyA.frame_a, rope.frame_start);
    connect(pulleyArm.frame_b, rope.frame_pulley[1]);
    connect(bodyB.frame_a, rope.frame_end);
    assert(N_upper > 0, "Incline contact separated (N_upper <= 0)");
    assert(N_side > 0, "Side wall contact separated (N_side <= 0)");
    assert(N_bottom > 0, "Floor contact separated (N_bottom <= 0)");
    annotation(experiment(StartTime = 0, StopTime = 0.05, Interval = 0.01, Tolerance = 1e-10));
  end T06_TranslatingWedgePulley;

  // T07: mech_sb test_two_strings_on_one_groove_and_spare (two independent PlanarRopes on one pulley hub)
  model T07_TwoRopesOneGroove
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed wheelFix(r = {0.0, 5.0});
    PM.Parts.Body light(m = 1.0, I = 1.0, r(start = {-0.5, 0.0}, each fixed = true), v(start = {0, 0}, fixed = {true, false}), phi(start = 0, fixed = true), w(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body heavy(m = 3.0, I = 1.0, r(start = {0.5, 1.0}, each fixed = true), v(start = {0, 0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body one(m = 2.0, I = 1.0, r(start = {-0.5, 0.0}, each fixed = true), v(start = {0, 0}, fixed = {true, false}), phi(start = 0, fixed = true), w(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body two(m = 6.0, I = 1.0, r(start = {0.5, 1.0}, each fixed = true), v(start = {0, 0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);

    Sollab.Ropes.PlanarRope rope1(nPulleys = 1, R = {0.5}, s = {-1}, animate = false);
    Sollab.Ropes.PlanarRope rope2(nPulleys = 1, R = {0.5}, s = {-1}, animate = false);
    SI.Force totalHubForceOnWorld[2] = {wheelFix.frame.fx, wheelFix.frame.fy};
  equation
    connect(light.frame_a, rope1.frame_start);
    connect(wheelFix.frame, rope1.frame_pulley[1]);
    connect(heavy.frame_a, rope1.frame_end);

    connect(one.frame_a, rope2.frame_start);
    connect(wheelFix.frame, rope2.frame_pulley[1]);
    connect(two.frame_a, rope2.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.05, Interval = 0.01, Tolerance = 1e-10));
  end T07_TwoRopesOneGroove;

  // T08: mech_sb test_two_grooves_share_one_translating_owner (T=36/11, Galilean boost & route reversal)
  model T08_TwoGroovesOneCarrier
    parameter SI.Velocity vx_boost = 2.0;
    parameter Boolean reverseRoute = false annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);

    // Translating carrier base (M = 8, no rotation: constrain phi=0 via Prismatic x + Prismatic y!)
    PM.Parts.Fixed worldOrigin(r = {0.0, 0.0});
    PM.Joints.Prismatic baseX(r = {1, 0}, s(start = 0, fixed = true), v(start = vx_boost, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Joints.Prismatic baseY(r = {0, 1}, s(start = 0, fixed = true), v(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body base(m = 8.0, I = 0, animate = false);
    WorldPointForce liftDrive(fWorld = {0.0, 24.0});
    PM.Parts.FixedTranslation leftOffset(r = {4.0, 0.0}, animate = false);

    PM.Parts.Body bodyA(m = 1.0, I = 1.0, r(start = {-1.0, -2.0}, each fixed = true), v(start = {vx_boost, 0.0}, fixed = {true, false}), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    PM.Parts.Body bodyB(m = 3.0, I = 1.0, r(start = {5.0, -2.0}, each fixed = true), v(start = {vx_boost, 0.0}, each fixed = true), phi(start = 0, fixed = true), w(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);

    Sollab.Ropes.PlanarRope rope(
      nPulleys = 2,
      R = {1.0, 1.0},
      s = if reverseRoute then {1, 1} else {-1, -1},
      animate = false);
    SI.Force rightPulleyForce[2] = if reverseRoute then {-rope.frame_pulley[2].fx, -rope.frame_pulley[2].fy} else {-rope.frame_pulley[1].fx, -rope.frame_pulley[1].fy};
    SI.Force leftPulleyForce[2] = if reverseRoute then {-rope.frame_pulley[1].fx, -rope.frame_pulley[1].fy} else {-rope.frame_pulley[2].fx, -rope.frame_pulley[2].fy};
  equation
    connect(worldOrigin.frame, baseX.frame_a);
    connect(baseX.frame_b, baseY.frame_a);
    connect(baseY.frame_b, base.frame_a);
    connect(base.frame_a, liftDrive.frame_a);
    connect(base.frame_a, leftOffset.frame_a);
    if reverseRoute then
      connect(bodyB.frame_a, rope.frame_start);
      connect(leftOffset.frame_b, rope.frame_pulley[1]);
      connect(base.frame_a, rope.frame_pulley[2]);
      connect(bodyA.frame_a, rope.frame_end);
    else
      connect(bodyA.frame_a, rope.frame_start);
      connect(base.frame_a, rope.frame_pulley[1]);
      connect(leftOffset.frame_b, rope.frame_pulley[2]);
      connect(bodyB.frame_a, rope.frame_end);
    end if;
    annotation(experiment(StartTime = 0, StopTime = 0.05, Interval = 0.01, Tolerance = 1e-10));
  end T08_TwoGroovesOneCarrier;

  // T09: mech_sb planar_routed_string_fixtures.primary() transient RK4 oracle comparison
  model T09_OraclePrimary
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.8}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed wheelFix(r = {0.0, 0.0});
    PM.Parts.Body rigidR(
      m = 2.0, I = 3.0,
      r(start = {-0.5, -2.0}, each fixed = true),
      v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true),
      w(start = 1.0, fixed = true),
      stateSelect = StateSelect.always, animate = false);
    PM.Parts.FixedTranslation portA(r = {1.0, 0.0}, animate = false);
    PM.Parts.FixedTranslation portB(r = {0.0, 1.0}, animate = false);
    PM.Parts.Body particleP(
      m = 4.0, I = 1.0,
      r(start = {-3.0, 0.5}, each fixed = true),
      v(start = {-1.0, 0.25}, fixed = {false, true}),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      stateSelect = StateSelect.always, animate = false);

    RadialSpring2D spring(k = 2.0, L0 = 1.0);
    WorldPointForce push(fWorld = {1.0, 0.0});
    Sollab.Ropes.PlanarRope rope(nPulleys = 1, R = {0.5}, s = {1}, animate = false);
  equation
    connect(rigidR.frame_a, portA.frame_a);
    connect(rigidR.frame_a, portB.frame_a);
    connect(portB.frame_b, push.frame_a);
    connect(portB.frame_b, spring.frame_a);
    connect(particleP.frame_a, spring.frame_b);

    connect(portA.frame_b, rope.frame_start);
    connect(wheelFix.frame, rope.frame_pulley[1]);
    connect(particleP.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.125, Interval = 0.0009765625, Tolerance = 1e-12));
  end T09_OraclePrimary;

  // T10: mech_sb planar_routed_string_fixtures.mounted_primary() transient RK4 oracle comparison
  model T10_OracleMounted
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.8}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed worldAnchorA(r = {1.0, -2.0});
    PM.Parts.Body rigidR(
      m = 2.0, I = 3.0,
      r(start = {-1.0, 0.0}, each fixed = true),
      v(start = {0.0, 0.0}, each fixed = true),
      phi(start = 0.0, fixed = true),
      w(start = 0.25, fixed = true),
      stateSelect = StateSelect.always, animate = false);
    PM.Parts.FixedTranslation pulleyMount(r = {1.0, 0.0}, animate = false);
    PM.Parts.FixedTranslation portB(r = {0.0, 1.0}, animate = false);
    PM.Parts.Body particleP(
      m = 4.0, I = 1.0,
      r(start = {-3.0, 1.0}, each fixed = true),
      v(start = {0.25, 0.0}, fixed = {false, true}),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      stateSelect = StateSelect.always, animate = false);

    RadialSpring2D spring(k = 2.0, L0 = 1.0);
    WorldPointForce push(fWorld = {0.0, 50.0});
    Sollab.Ropes.PlanarRope rope(nPulleys = 1, R = {1.0}, s = {1}, animate = false);
  equation
    connect(rigidR.frame_a, pulleyMount.frame_a);
    connect(rigidR.frame_a, portB.frame_a);
    connect(portB.frame_b, push.frame_a);
    connect(portB.frame_b, spring.frame_a);
    connect(particleP.frame_a, spring.frame_b);

    connect(worldAnchorA.frame, rope.frame_start);
    connect(pulleyMount.frame_b, rope.frame_pulley[1]);
    connect(particleP.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.125, Interval = 0.0009765625, Tolerance = 1e-12));
  end T10_OracleMounted;

  // T11: Upper 2*pi wrap boundary crossing (assert vs terminate)
  // Start arm swings CW around fixed CCW pulley so wrap increases smoothly past 2*pi - minWrap
  model T11_UpperBoundary2Pi
    parameter Boolean stopAtDomainBoundary = false annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed wheelFix(r = {0.0, 0.0});
    PM.Parts.Fixed pivotFix(r = {0.0, 0.0});
    PM.Joints.Revolute startDrive(useFlange = true, animate = false);
    Modelica.Mechanics.Rotational.Sources.Position phiActuator(exact = true);
    Modelica.Blocks.Sources.Ramp phiCmd(height = -6.0, duration = 4.0, offset = -pi / 2);
    PM.Parts.FixedTranslation startArm(r = {3.0, 0.0}, animate = false);
    // For s=+1 (CCW), vertical downward exit leaves the left rim at x = -1
    PM.Parts.Fixed endRailBase(r = {-1.0, 0.0});
    PM.Joints.Prismatic endRail(r = {0, 1}, s(start = -3.0, fixed = true), v(start = 0, fixed = false), animate = false);
    PM.Parts.Body endMass(m = 5.0, I = 0, animate = false);

    Sollab.Ropes.PlanarRope rope(
      nPulleys = 1, R = {1.0}, s = {1},
      stopAtDomainBoundary = stopAtDomainBoundary,
      animate = false);
  equation
    connect(phiCmd.y, phiActuator.phi_ref);
    connect(phiActuator.flange, startDrive.flange_a);
    connect(pivotFix.frame, startDrive.frame_a);
    connect(startDrive.frame_b, startArm.frame_a);
    connect(endRailBase.frame, endRail.frame_a);
    connect(endRail.frame_b, endMass.frame_a);
    connect(startArm.frame_b, rope.frame_start);
    connect(wheelFix.frame, rope.frame_pulley[1]);
    connect(endMass.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 4.0, Interval = 0.01, Tolerance = 1e-8));
  end T11_UpperBoundary2Pi;

  // T12: Grazing / brief departure below minWrap followed by re-entry (must catch on FIRST crossing!)
  model T12_GrazingReentry
    parameter Boolean stopAtDomainBoundary = true annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed wheelFix(r = {0.0, 0.0});
    PM.Parts.Fixed pivotFix(r = {0.0, 0.0});
    PM.Joints.Revolute startDrive(useFlange = true, animate = false);
    Modelica.Mechanics.Rotational.Sources.Position phiActuator(exact = true);
    Modelica.Blocks.Sources.Sine phiCmd(amplitude = -0.095, f = 0.5, offset = pi / 3 + 0.10);
    PM.Parts.FixedTranslation startArm(r = {2.0, 0.0}, animate = false);
    PM.Parts.Fixed endRailBase(r = {1.0, 0.0});
    PM.Joints.Prismatic endRail(r = {0, 1}, s(start = -4.0, fixed = true), v(start = 0, fixed = false), animate = false);
    PM.Parts.Body endMass(m = 5.0, I = 0, animate = false);

    Sollab.Ropes.PlanarRope rope(
      nPulleys = 1, R = {1.0}, s = {-1},
      minWrap = 0.02,
      stopAtDomainBoundary = stopAtDomainBoundary,
      animate = false);
  equation
    connect(phiCmd.y, phiActuator.phi_ref);
    connect(phiActuator.flange, startDrive.flange_a);
    connect(pivotFix.frame, startDrive.frame_a);
    connect(startDrive.frame_b, startArm.frame_a);
    connect(endRailBase.frame, endRail.frame_a);
    connect(endRail.frame_b, endMass.frame_a);
    connect(startArm.frame_b, rope.frame_start);
    connect(wheelFix.frame, rope.frame_pulley[1]);
    connect(endMass.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 1.0, Interval = 0.05, Tolerance = 1e-8));
  end T12_GrazingReentry;

  // T13: Dynamic slackness transition (T > 0 at t=0, crosses T = 0 mid-flight)
  model T13_DynamicSlack
    parameter Boolean stopAtDomainBoundary = false annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed pivot(r = {0.0, 0.0});
    // Pendulum bob at bottom (0, -1) with insufficient horizontal speed to loop over top:
    // v0^2 = 3.5*g*L -> T(theta) = m*g*(3*cos(theta) - 2 + v0^2/(g*L)) = m*g*(3*cos(theta) + 1.5) -> goes slack at cos(theta) = -0.5 (theta = 120 deg)!
    PM.Parts.Body bob(
      m = 1.0, I = 1.0,
      r(start = {0.0, -1.0}, each fixed = true),
      v(start = {sqrt(35.0), 0.0}, fixed = {true, false}),
      phi(start = 0, fixed = true), w(start = 0, fixed = true),
      stateSelect = StateSelect.always, animate = false);
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 0,
      stopAtDomainBoundary = stopAtDomainBoundary,
      animate = false);
  equation
    connect(pivot.frame, rope.frame_start);
    connect(bob.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 1.0, Interval = 0.005, Tolerance = 1e-9));
  end T13_DynamicSlack;

  // T14a: Static degenerate leg (d <= |offset| at t = 0) - must fail closed
  model T14a_DegenerateLegStatic
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed eye(r = {0.0, 0.0});
    PM.Parts.Fixed wheelFix(r = {0.5, 0.0}); // d = 0.5 < R = 1.0 -> infeasible!
    PM.Parts.Body massB(m = 1.0, I = 1.0, r(start = {4.0, 0.0}, each fixed = true), v(start = {0, 0}, fixed = {false, true}), phi(start = 0, fixed = true), w(start = 0, fixed = true), animate = false);
    Sollab.Ropes.PlanarRope rope(nPulleys = 1, R = {1.0}, s = {1}, animate = false);
  equation
    connect(eye.frame, rope.frame_start);
    connect(wheelFix.frame, rope.frame_pulley[1]);
    connect(massB.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.1, Interval = 0.01, Tolerance = 1e-8));
  end T14a_DegenerateLegStatic;

  // T14b: Dynamic degenerate leg (mass approaches pulley rim) - assert vs terminate
  model T14b_DegenerateLegDynamic
    parameter Boolean stopAtDomainBoundary = false annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed wheelFix(r = {0.0, 5.0});
    PM.Parts.Fixed rail1Base(r = {-1.0, 0.0});
    PM.Parts.Fixed rail2Base(r = {1.0, 0.0});
    // Light mass 1 at y=4.0 pulled UP toward rim y=5.0 by heavy mass 2
    PM.Joints.Prismatic rail1(r = {0, 1}, s(start = 4.0, fixed = true), v(start = 0, fixed = false), animate = false);
    PM.Joints.Prismatic rail2(r = {0, 1}, s(start = 2.0, fixed = true), v(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body m1(m = 1.0, I = 0, animate = false);
    PM.Parts.Body m2(m = 5.0, I = 0, animate = false);
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 1, R = {1.0}, s = {-1},
      minLegLength = 0.05,
      stopAtDomainBoundary = stopAtDomainBoundary,
      animate = false);
  equation
    connect(rail1Base.frame, rail1.frame_a); connect(rail1.frame_b, m1.frame_a);
    connect(rail2Base.frame, rail2.frame_a); connect(rail2.frame_b, m2.frame_a);
    connect(m1.frame_a, rope.frame_start);
    connect(wheelFix.frame, rope.frame_pulley[1]);
    connect(m2.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 1.0, Interval = 0.005, Tolerance = 1e-9));
  end T14b_DegenerateLegDynamic;

  // T15a: Fixed-length initialization (useInitialLength = false) with seeded assembly
  model T15a_FixedLengthSeeded
    parameter SI.Length L_fixed = 10.370796326794897 "Exact length for x_B = 4.8 (0.2 m shorter than 5.0)";
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed wall(r = {0.0, 5.0});
    PM.Parts.Fixed hingeFix(r = {0.0, 0.0});
    PM.Joints.Revolute hinge(phi(start = 0.0, fixed = true), w(start = 2.0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body carrier(m = 2.0, I = 2.0, animate = false);
    PM.Parts.FixedTranslation mountArm(r = {1.0, 0.0}, animate = false);
    PM.Parts.Body massB(
      m = 1.0, I = 1.0,
      r(start = {4.7, -1.0}, fixed = {false, true}),
      v(start = {2.0, 0.0}, fixed = {false, true}),
      phi(start = 0.0, fixed = true), w(start = 0.0, fixed = true),
      animate = false);
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 1, R = {1.0}, s = {1},
      useInitialLength = false,
      L_fixed = L_fixed,
      animate = false);
    SI.AngularAcceleration alpha_carrier = der(hinge.w);
  equation
    connect(hingeFix.frame, hinge.frame_a);
    connect(hinge.frame_b, carrier.frame_a);
    connect(hinge.frame_b, mountArm.frame_a);
    connect(mountArm.frame_b, rope.frame_pulley[1]);
    connect(wall.frame, rope.frame_start);
    connect(massB.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.1, Interval = 0.01, Tolerance = 1e-10));
  end T15a_FixedLengthSeeded;

  // T16: Direct unit probe for Sollab.Geometry.signedTangent & wrapSweep
  model T16_GeometryProbe
    SI.Length L_ext, L_int, L_pp;
    Real u_ext[2], u_int[2], u_pp[2];
    SI.Position Ta_ext[2], Tb_ext[2], Ta_int[2], Tb_int[2], Ta_pp[2], Tb_pp[2];
    SI.Angle w_90, w_180, w_270;
    Real cw1, sw1, cw2, sw2, cw3, sw3;
  equation
    // 5-12-13 external: (0,0) R=6 s=-1 to (13,0) R=1 s=-1 -> L=12, u=(12/13, -5/13)
    (L_ext, u_ext, Ta_ext, Tb_ext) = Sollab.Geometry.signedTangent({0, 0}, 6, -1, {13, 0}, 1, -1);
    // 3-4-5 internal: (0,0) R=2 s=+1 to (5,0) R=1 s=-1 -> L=4, u=(4/5, 3/5)
    (L_int, u_int, Ta_int, Tb_int) = Sollab.Geometry.signedTangent({0, 0}, 2, 1, {5, 0}, 1, -1);
    // Direct point-point: (1,2) to (4,6) -> L=5, u=(3/5, 4/5)
    (L_pp, u_pp, Ta_pp, Tb_pp) = Sollab.Geometry.signedTangent({1, 2}, 0, 0, {4, 6}, 0, 0);
    // Wrap sweeps
    (w_90, cw1, sw1) = Sollab.Geometry.wrapSweep({0, 1}, {-1, 0}, 1);
    (w_180, cw2, sw2) = Sollab.Geometry.wrapSweep({0, 1}, {0, -1}, -1);
    (w_270, cw3, sw3) = Sollab.Geometry.wrapSweep({0, 1}, {1, 0}, 1);
    annotation(experiment(StartTime = 0, StopTime = 0.01, Interval = 0.01));
  end T16_GeometryProbe;

  // T17: Route-reversed TwoPulleyOblique (verifying exact invariance against forward TwoPulleyOblique)
  model T17_TwoPulleyReversed
    parameter SI.Mass m1 = 1.6, m2 = 2.4;
    parameter SI.Radius R1 = 0.35, R2 = 0.25;
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -9.81}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed fixPulley1(r = {0.0, 2.8});
    PM.Parts.Fixed fixAnchor(r = {2.4, 2.6});
    PM.Parts.Fixed rail1Base(r = {-1.0, 0.0});
    PM.Parts.Fixed rail2Base(r = {1.1, 0.0});
    PM.Joints.Prismatic rail1(r = {0, 1}, s(start = 1.3, fixed = true), v(start = 0, fixed = false), animate = false);
    PM.Joints.Prismatic rail2(r = {0, 1}, s(start = 1.4, fixed = true), v(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body mass1(m = m1, I = 0, animate = false);
    PM.Parts.Body mass2(m = m2, I = 0, animate = false);
    // Reversed route: fixAnchor -> pulley2(s=-1) -> pulley1(s=+1) -> mass1
    Sollab.Ropes.PlanarRope rope(nPulleys = 2, R = {R2, R1}, s = {-1, 1}, animate = false);
    SI.Position y1 = rail1.s;
    SI.Position y2 = rail2.s;
  equation
    connect(rail1Base.frame, rail1.frame_a); connect(rail1.frame_b, mass1.frame_a);
    connect(rail2Base.frame, rail2.frame_a); connect(rail2.frame_b, mass2.frame_a);
    connect(fixAnchor.frame, rope.frame_start);
    connect(mass2.frame_a, rope.frame_pulley[1]);
    connect(fixPulley1.frame, rope.frame_pulley[2]);
    connect(mass1.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 2.0, Interval = 0.01, Tolerance = 1e-08));
  end T17_TwoPulleyReversed;

  // T18: Dynamically interacting two-rope compound Atwood (ChatGPT Pro independent composition benchmark)
  // Upper rope: m1=2 kg, carrier mc=0.5 kg; lower rope on carrier: m3=1 kg, m4=3 kg; g=10 m/s^2.
  // Exact: T_upper = 280/11 N, T_lower = 120/11 N, upward a = (30, -30, 10, -70)/11 m/s^2.
  model T18_InteractingTwoRopes
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed topHub(r = {0.0, 5.0});
    PM.Parts.Fixed r1Base(r = {-0.5, 0.0});
    PM.Parts.Fixed rcBase(r = {0.5, 0.0});
    PM.Parts.Fixed r3Base(r = {0.2, 0.0});
    PM.Parts.Fixed r4Base(r = {0.8, 0.0});

    PM.Joints.Prismatic rail1(r = {0, 1}, s(start = 2.0, fixed = true), v(start = 0, fixed = false), animate = false);
    PM.Joints.Prismatic railC(r = {0, 1}, s(start = 3.0, fixed = true), v(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Joints.Prismatic rail3(r = {0, 1}, s(start = 0.5, fixed = true), v(start = 0, fixed = false), animate = false);
    PM.Joints.Prismatic rail4(r = {0, 1}, s(start = 0.5, fixed = true), v(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);

    PM.Parts.Body m1(m = 2.0, I = 0, animate = false);
    PM.Parts.Body mc(m = 0.5, I = 0, animate = false);
    PM.Parts.Body m3(m = 1.0, I = 0, animate = false);
    PM.Parts.Body m4(m = 3.0, I = 0, animate = false);

    Sollab.Ropes.PlanarRope ropeUpper(nPulleys = 1, R = {0.5}, s = {-1}, animate = false);
    Sollab.Ropes.PlanarRope ropeLower(nPulleys = 1, R = {0.3}, s = {-1}, animate = false);

    SI.Acceleration a1 = der(rail1.v);
    SI.Acceleration ac = der(railC.v);
    SI.Acceleration a3 = der(rail3.v);
    SI.Acceleration a4 = der(rail4.v);
  equation
    connect(r1Base.frame, rail1.frame_a); connect(rail1.frame_b, m1.frame_a);
    connect(rcBase.frame, railC.frame_a); connect(railC.frame_b, mc.frame_a);
    connect(r3Base.frame, rail3.frame_a); connect(rail3.frame_b, m3.frame_a);
    connect(r4Base.frame, rail4.frame_a); connect(rail4.frame_b, m4.frame_a);

    connect(m1.frame_a, ropeUpper.frame_start);
    connect(topHub.frame, ropeUpper.frame_pulley[1]);
    connect(mc.frame_a, ropeUpper.frame_end);

    connect(m3.frame_a, ropeLower.frame_start);
    connect(mc.frame_a, ropeLower.frame_pulley[1]);
    connect(m4.frame_a, ropeLower.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.1, Interval = 0.01, Tolerance = 1e-10));
  end T18_InteractingTwoRopes;

  // T19: Overlapping pulley disks (ChatGPT Pro Counterexample A: C1=(0,0), C2=(1.5,0), R=(1,1), s=(-1,-1))
  // plane2 = 1 (default): refused fail-closed for same-plane disk overlap; plane2 = 2: explicitly exempted axial projection
  model T19_OverlappingDisks
    parameter Integer plane2 = 1 annotation(Evaluate = true);
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed fixC1(r = {0.0, 0.0});
    PM.Parts.Fixed fixC2(r = {1.5, 0.0});
    PM.Parts.Fixed railABase(r = {-1.0, 0.0});
    PM.Parts.Fixed railBBase(r = {2.5, 0.0});
    PM.Joints.Prismatic railA(r = {0, 1}, s(start = -3.0, fixed = true), v(start = 0, fixed = false), animate = false);
    PM.Joints.Prismatic railB(r = {0, 1}, s(start = -3.0, fixed = true), v(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body massA(m = 1.0, I = 0, animate = false);
    PM.Parts.Body massB(m = 3.0, I = 0, animate = false);
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 2, R = {1.0, 1.0}, s = {-1, -1},
      pulleyPlane = {1, plane2}, animate = false);
    SI.Acceleration aA = der(railA.v);
    SI.Acceleration aB = der(railB.v);
  equation
    connect(railABase.frame, railA.frame_a); connect(railA.frame_b, massA.frame_a);
    connect(railBBase.frame, railB.frame_a); connect(railB.frame_b, massB.frame_a);
    connect(massA.frame_a, rope.frame_start);
    connect(fixC1.frame, rope.frame_pulley[1]);
    connect(fixC2.frame, rope.frame_pulley[2]);
    connect(massB.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.1, Interval = 0.01, Tolerance = 1e-10));
  end T19_OverlappingDisks;

  // T20: Nonincident pulley obstruction (ChatGPT Pro Counterexample B: C1=(0,0), C2=(6,0), C3=(3,1), R=(1,1,0.5))
  // Span 2 from (0,1) to (6,1) passes straight through pulley 3's center (3,1) -> refused fail-closed
  model T20_NonincidentObstruction
    inner PM.PlanarWorld planarWorld(constantGravity = {0, -10.0}, enableAnimation = false, animateWorld = false);
    PM.Parts.Fixed fixC1(r = {0.0, 0.0});
    PM.Parts.Fixed fixC2(r = {6.0, 0.0});
    PM.Parts.Fixed fixC3(r = {3.0, 1.0});
    PM.Parts.Fixed railABase(r = {-1.0, 0.0});
    PM.Parts.Fixed railBBase(r = {2.5, 0.0});
    PM.Joints.Prismatic railA(r = {0, 1}, s(start = -3.0, fixed = true), v(start = 0, fixed = false), animate = false);
    PM.Joints.Prismatic railB(r = {0, 1}, s(start = -3.0, fixed = true), v(start = 0, fixed = true), stateSelect = StateSelect.always, animate = false);
    PM.Parts.Body massA(m = 1.0, I = 0, animate = false);
    PM.Parts.Body massB(m = 3.0, I = 0, animate = false);
    Sollab.Ropes.PlanarRope rope(
      nPulleys = 3, R = {1.0, 1.0, 0.5}, s = {-1, -1, 1}, animate = false);
  equation
    connect(railABase.frame, railA.frame_a); connect(railA.frame_b, massA.frame_a);
    connect(railBBase.frame, railB.frame_a); connect(railB.frame_b, massB.frame_a);
    connect(massA.frame_a, rope.frame_start);
    connect(fixC1.frame, rope.frame_pulley[1]);
    connect(fixC2.frame, rope.frame_pulley[2]);
    connect(fixC3.frame, rope.frame_pulley[3]);
    connect(massB.frame_a, rope.frame_end);
    annotation(experiment(StartTime = 0, StopTime = 0.1, Interval = 0.01, Tolerance = 1e-10));
  end T20_NonincidentObstruction;

  // T21: Direct round-trip probe for Sollab.Geometry.placeTangentNode (all endpoint/tangent types & scaled dirs)
  model T21_PlaceTangentNodeProbe
    parameter SI.Position p_pp[2] = Sollab.Geometry.placeTangentNode({1, 2}, 0, 0, 0, 0, {3e-3, 4e-3}, 5.0);
    parameter SI.Position p_p2c[2] = Sollab.Geometry.placeTangentNode({0, 0}, 0, 0, 0.30, -1, {cos(0.5), sin(0.5)}, 2.5);
    parameter SI.Position p_ext[2] = Sollab.Geometry.placeTangentNode({0, 0}, 6.0, -1, 1.0, -1, {12e3, -5e3}, 12.0);
    parameter SI.Position p_int[2] = Sollab.Geometry.placeTangentNode({0, 0}, 2.0, 1, 1.0, -1, {4, 3}, 4.0);
    parameter SI.Position p_c2p[2] = Sollab.Geometry.placeTangentNode({2.0, -1.0}, 0.25, 1, 0, 0, {0, 2.5}, 3.0);
    output SI.Length L_pp, L_p2c, L_ext, L_int, L_c2p;
    output Real u_pp[2], u_p2c[2], u_ext[2], u_int[2], u_c2p[2];
    SI.Position Ta1[2], Tb1[2], Ta2[2], Tb2[2], Ta3[2], Tb3[2], Ta4[2], Tb4[2], Ta5[2], Tb5[2];
  equation
    (L_pp, u_pp, Ta1, Tb1) = Sollab.Geometry.signedTangent({1, 2}, 0, 0, p_pp, 0, 0);
    (L_p2c, u_p2c, Ta2, Tb2) = Sollab.Geometry.signedTangent({0, 0}, 0, 0, p_p2c, 0.30, -1);
    (L_ext, u_ext, Ta3, Tb3) = Sollab.Geometry.signedTangent({0, 0}, 6.0, -1, p_ext, 1.0, -1);
    (L_int, u_int, Ta4, Tb4) = Sollab.Geometry.signedTangent({0, 0}, 2.0, 1, p_int, 1.0, -1);
    (L_c2p, u_c2p, Ta5, Tb5) = Sollab.Geometry.signedTangent({2.0, -1.0}, 0.25, 1, p_c2p, 0, 0);

    annotation(experiment(StartTime = 0, StopTime = 0.01, Interval = 0.01));
  end T21_PlaceTangentNodeProbe;

  // T22: Invalid placeTangentNode input precondition refusal (RFrom=1, sFrom=0)
  model T22_PlaceTangentNodeInvalid
    SI.Position p_bad[2];
  equation
    p_bad = Sollab.Geometry.placeTangentNode({0, 0}, 1.0, 0, 0.5, -1, {1, 0}, 2.0);
    annotation(experiment(StartTime = 0, StopTime = 0.01, Interval = 0.01));
  end T22_PlaceTangentNodeInvalid;

  // T23: Pure Sollab.Geometry.framePoint probe
  model T23_FramePointProbe
    output SI.Position fp_pt[3];
  equation
    fp_pt = Sollab.Geometry.framePoint(1.5, -0.5, Modelica.Math.atan2(0.6, 0.8), {2.0, -0.5, -0.05});
    annotation(experiment(StartTime = 0, StopTime = 0.01, Interval = 0.01));
  end T23_FramePointProbe;
end SollabQualification;
