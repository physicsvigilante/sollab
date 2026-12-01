within Sollab.Examples;
model WedgeMultiPulleySprings
  "Composed moving wedge + 3 oblique pulleys + 3 sliding masses + 2 springs using Sollab.Ropes.PlanarRope"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;

  // --- Runtime-editable physical parameters (isValueChangeable = true for OMEdit resimulate) ---
  parameter SI.Mass M_wedge = 4.0 "Moving wedge mass";
  parameter SI.Mass m_A = 2.0 "Mass sliding on wedge 3-4-5 incline";
  parameter SI.Mass m_B = 3.6 "Movable middle pulley carrier mass";
  parameter SI.Mass m_C = 1.6 "Right-side guided hanging mass";
  parameter SI.TranslationalSpringConstant k_wedge = 35.0 "Horizontal spring anchoring wedge to left wall";
  parameter SI.TranslationalSpringConstant k_incline = 18.0 "Axial spring anchoring mass A along wedge incline";
  parameter SI.Radius R1(min = 0.05) = 0.28 "Wedge-apex pulley radius (CW)";
  parameter SI.Radius R2(min = 0.05) = 0.30 "Movable lower pulley radius (CCW)";
  parameter SI.Radius R3(min = 0.05) = 0.26 "Fixed upper-right pulley radius (CW)";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);
  parameter Boolean animateKinematicSpin = true "Show visual-only kinematic pulley marker spin" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // --- Fixed supports ---
  PM.Parts.Fixed floorFix(r = {0.0, 0.0});
  PM.Parts.Fixed railBBase(r = {4.6, 0.0});
  PM.Parts.Fixed fixPulley3(r = {5.8, 3.2});
  PM.Parts.Fixed railCBase(r = {6.9, 0.0});

  // --- Moving wedge on horizontal floor rail + wall spring ---
  PM.Joints.Prismatic floorRail(
    r = {1, 0},
    useFlange = true,
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = animate);
  Trans.Spring springWedge(c = k_wedge, s_rel0 = 0.0);
  PM.Parts.Body wedge(m = M_wedge, I = 0, animate = false);

  // --- Wedge geometry mounts: 3-4-5 incline (base {0.4, 0.3}, dir {0.8, 0.6}) & apex pulley ---
  PM.Parts.FixedTranslation inclineOrigin(r = {0.4, 0.3}, animate = false);
  PM.Parts.FixedTranslation apexPulleyArm(r = {3.2, 2.7}, animate = false);

  // --- Sliding mass A on moving wedge incline + incline spring ---
  PM.Joints.Prismatic inclineRail(
    r = {0.8, 0.6},
    useFlange = true,
    s(start = 1.6, fixed = true),
    v(start = 0.0, fixed = false),
    animate = animate);
  Trans.Spring springIncline(c = k_incline, s_rel0 = 1.6);
  PM.Parts.Body massA(m = m_A, I = 0, animate = false);

  // --- Movable lower pulley carrier B & right hanging mass C on vertical rails ---
  PM.Joints.Prismatic railB(
    r = {0, 1},
    s(start = 1.1, fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = animate);
  PM.Parts.Body massB(m = m_B, I = 0, animate = false);

  PM.Joints.Prismatic railC(
    r = {0, 1},
    s(start = 1.4, fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = animate);
  PM.Parts.Body massC(m = m_C, I = 0, animate = false);

  // --- Single composable PlanarRope: massA -> apex(CW) -> massB(CCW) -> fixPulley3(CW) -> massC ---
  Sollab.Ropes.PlanarRope rope(
    nPulleys = 3,
    R = {R1, R2, R3},
    s = {-1, 1, -1},
    ropeRadius = 0.02,
    sheaveThickness = 0.08,
    animate = animate,
    animateKinematicSpin = animateKinematicSpin);

  // --- Pure one-way native 3D visualizers for wedge triangle, springs, and blocks ---
  Sollab.Visualizers.RodView wedgeBaseVis(
    radius = 0.04, color = {95, 110, 128},
    A = {wedge.frame_a.x, 0.0, -0.05},
    B = {wedge.frame_a.x + 3.2, 0.0, -0.05}) if animate;
  Sollab.Visualizers.RodView wedgeBackVis(
    radius = 0.04, color = {95, 110, 128},
    A = {wedge.frame_a.x + 3.2, 0.0, -0.05},
    B = {wedge.frame_a.x + 3.2, 2.4, -0.05}) if animate;
  Sollab.Visualizers.BoxView wedgeSlopeVis(
    length = 4.0, height = 0.08, depth = 0.24,
    centerLocal = {2.0, -0.04, -0.02},
    color = {95, 110, 128},
    x = wedge.frame_a.x,
    y = 0.0,
    phi = Modelica.Math.atan2(0.6, 0.8)) if animate;
  Sollab.Visualizers.RodView apexPostVis(
    radius = 0.03, color = {95, 110, 128},
    A = {wedge.frame_a.x + 3.2, 2.4, -0.05},
    B = {apexPulleyArm.frame_b.x, apexPulleyArm.frame_b.y, -0.05}) if animate;

  Sollab.Visualizers.SpringView wallSpringVis(
    coilRadius = 0.055, wireRadius = 0.012, windings = 8,
    color = {68, 152, 92},
    A = {-1.4, 0.0, 0.0},
    B = {wedge.frame_a.x, 0.0, 0.0}) if animate;
  Sollab.Visualizers.SpringView inclineSpringVis(
    coilRadius = 0.048, wireRadius = 0.011, windings = 7,
    color = {68, 152, 92},
    fallbackDir = {0.8, 0.6, 0.0},
    A = {inclineOrigin.frame_b.x, inclineOrigin.frame_b.y, 0.0},
    B = {massA.frame_a.x, massA.frame_a.y, 0.0}) if animate;

  Sollab.Visualizers.BoxView blockAVis(
    length = 0.30, height = 0.22, depth = 0.22,
    centerLocal = {0.0, 0.11, 0.0},
    color = {191, 93, 58},
    x = massA.frame_a.x,
    y = massA.frame_a.y,
    phi = Modelica.Math.atan2(0.6, 0.8)) if animate;
  Sollab.Visualizers.WeightView blockBVis(
    width = 0.34, height = 0.26, depth = 0.22,
    color = {60, 126, 186},
    x = massB.frame_a.x,
    yTop = massB.frame_a.y - R2 - 0.10) if animate;
  Sollab.Visualizers.RodView hangerBVis(
    radius = 0.018, color = {95, 110, 128},
    A = {massB.frame_a.x, massB.frame_a.y, 0.0},
    B = {massB.frame_a.x, massB.frame_a.y - R2 - 0.10, 0.0}) if animate;
  Sollab.Visualizers.WeightView blockCVis(
    width = 0.28, height = 0.24, depth = 0.20,
    color = {186, 134, 52},
    x = massC.frame_a.x,
    yTop = massC.frame_a.y) if animate;

  // --- Physical observables & contact admissibility diagnostics ---
  SI.Position x_wedge = floorRail.s;
  SI.Position s_A = inclineRail.s;
  SI.Position y_B = railB.s;
  SI.Position y_C = railC.s;
  SI.Force N_incline = (-inclineRail.frame_b.fx) * (-0.6) + (-inclineRail.frame_b.fy) * 0.8;
  SI.Force N_floor = -floorRail.frame_b.fy;
  SI.Energy totalEnergy =
      0.5 * M_wedge * floorRail.v ^ 2
    + 0.5 * m_A * (massA.v[1] ^ 2 + massA.v[2] ^ 2)
    + 0.5 * m_B * railB.v ^ 2
    + 0.5 * m_C * railC.v ^ 2
    + g * (m_A * massA.r[2] + m_B * railB.s + m_C * railC.s)
    + 0.5 * k_wedge * floorRail.s ^ 2
    + 0.5 * k_incline * (inclineRail.s - 1.6) ^ 2;

equation
  // Mechanical topology (zero problem-specific equations of motion)
  connect(floorFix.frame, floorRail.frame_a);
  connect(floorRail.frame_b, wedge.frame_a);
  connect(floorRail.support, springWedge.flange_a);
  connect(floorRail.flange_a, springWedge.flange_b);

  connect(wedge.frame_a, inclineOrigin.frame_a);
  connect(inclineOrigin.frame_b, inclineRail.frame_a);
  connect(inclineRail.frame_b, massA.frame_a);
  connect(inclineRail.support, springIncline.flange_a);
  connect(inclineRail.flange_a, springIncline.flange_b);

  connect(wedge.frame_a, apexPulleyArm.frame_a);

  connect(railBBase.frame, railB.frame_a);
  connect(railB.frame_b, massB.frame_a);
  connect(railCBase.frame, railC.frame_a);
  connect(railC.frame_b, massC.frame_a);

  // Single PlanarRope routing across 3 oblique pulleys
  connect(massA.frame_a, rope.frame_start);
  connect(apexPulleyArm.frame_b, rope.frame_pulley[1]);
  connect(massB.frame_a, rope.frame_pulley[2]);
  connect(fixPulley3.frame, rope.frame_pulley[3]);
  connect(massC.frame_a, rope.frame_end);

  // Unilateral support contact admissibility
  assert(N_incline > 0, "WedgeMultiPulleySprings: mass A lifted off incline (N_incline <= 0)");
  assert(N_floor > 0, "WedgeMultiPulleySprings: wedge lifted off floor (N_floor <= 0)");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 4.0, Interval = 0.01, Tolerance = 1e-08),
    Documentation(info = "<html>
<p>Interactive desktop demonstration composing a horizontally translating wedge
(<code>M_wedge</code>, wall spring <code>k_wedge</code>), an incline-sliding mass
(<code>m_A</code>, incline spring <code>k_incline</code>), a movable lower pulley
carrier (<code>m_B</code>), a fixed upper redirect pulley, and a guided hanging mass
(<code>m_C</code>) connected by one <code>Sollab.Ropes.PlanarRope</code> with three
oblique pulleys and zero problem-specific equations of motion.</p>
</html>"));
end WedgeMultiPulleySprings;
