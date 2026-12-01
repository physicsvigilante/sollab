within Sollab.Examples;
model InclineFourPulleySpring
  "Incline block-spring + 4-pulley chain staying incline-parallel & vertical across runtime theta and R1..R4 sweeps"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;

  // --- Runtime-editable geometric & physical controls (isValueChangeable = true for resimulate / -override) ---
  parameter SI.Angle theta = 0.50 "Incline angle above horizontal";
  parameter SI.Length inclineLength = 3.0 "Pulley 1 station along incline from inclineOrigin";
  parameter SI.Position s0 = 1.2 "Initial slider position along incline";
  parameter SI.Position eyeFrontOffset = 0.0
    "Extra along-incline offset of rope eye beyond uphill front face (0 = front-face midpoint)";
  parameter SI.Length h_attach = 0.0
    "Perpendicular height of block rope eye above block COM datum (0 = collinear with COM and spring)";
  parameter SI.Length drop12 = 2.0 "Initial straight vertical span length from pulley 1 to movable pulley 2";
  parameter SI.Length rise23 = 2.2 "Initial straight vertical span length from movable pulley 2 to fixed pulley 3";
  parameter SI.Length drop34 = 2.1 "Initial straight vertical span length from fixed pulley 3 to movable pulley 4";
  parameter SI.Length rise4End = 2.0 "Initial straight vertical span length from movable pulley 4 to ceiling anchor";
  parameter SI.Position inclineOrigin[2] = {0.0, 0.0} "World origin of incline datum";

  parameter SI.Radius R1(min = 0.05) = 0.30 "Incline-top fixed pulley 1 radius (CW)";
  parameter SI.Radius R2(min = 0.05) = 0.27 "Lower movable pulley 2 radius (CCW)";
  parameter SI.Radius R3(min = 0.05) = 0.25 "Upper fixed pulley 3 radius (CW)";
  parameter SI.Radius R4(min = 0.05) = 0.24 "Lower movable pulley 4 radius (CCW)";

  parameter SI.Mass m_block = 2.0 "Incline block mass";
  parameter SI.Mass m2 = 2.8 "Movable pulley 2 carrier mass";
  parameter SI.Mass m4 = 3.0 "Movable pulley 4 carrier mass";
  parameter SI.TranslationalSpringConstant k_spring = 18.0 "Axial incline spring stiffness";
  parameter SI.Length L_spring0 = 0.90 "Axial incline spring unstretched length";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";

  // --- Runtime-editable schematic display & finite support dimensions ---
  parameter SI.Length blockLength(min = 0.05) = 0.34 "Block length along incline (schematic visual outline)";
  parameter SI.Length blockHeight(min = 0.05) = 0.22 "Block height normal to incline (schematic visual outline)";
  parameter SI.Length blockDepth(min = 0.05) = 0.22 "Block out-of-plane z depth";
  parameter SI.Length rampThickness(min = 0.02) = 0.10 "Incline support plate thickness";
  parameter SI.Length pulley1Clearance(min = 0.02) = 0.20
    "Clearance between uphill end of finite support plate and pulley 1 disk";

  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);
  parameter Boolean animateKinematicSpin = true "Show visual-only kinematic pulley marker spin" annotation(Evaluate = true);

  // Structural wrap senses matching the 4-pulley over/under/over/under layout
  final parameter Integer sRoute[4] = {-1, 1, -1, 1} annotation(Evaluate = true);

  // --- Derived geometric stations (auto-track warm -override / resimulate sweeps) ---
  final parameter SI.Position eyeOffsetAlong = blockLength / 2.0 + eyeFrontOffset
    "Total along-incline offset of rope eye from block COM";
  final parameter SI.Length supportLength = inclineLength - R1 - pulley1Clearance
    "Uphill extent of drawn finite incline plate (clears pulley 1 disk automatically)";

  // --- Derived world coordinates via Sollab.Geometry (zero manual trig/offset bookkeeping) ---
  final parameter SI.Position p1_3d[3] = Sollab.Geometry.framePoint(
    inclineOrigin[1], inclineOrigin[2], theta, {inclineLength, h_attach + sRoute[1] * R1, 0.0});
  final parameter SI.Position p1[2] = p1_3d[1:2]
    "World position of incline-mounted pulley 1 (identical to native FixedTranslation on inclineBase)";

  final parameter SI.Position p2_0[2] = Sollab.Geometry.placeTangentNode(
    pFrom = p1, RFrom = R1, sFrom = sRoute[1],
    RNext = R2, sNext = sRoute[2], dir = {0, -1}, length = drop12)
    "Initial world position of movable pulley 2";

  final parameter SI.Position p3[2] = Sollab.Geometry.placeTangentNode(
    pFrom = p2_0, RFrom = R2, sFrom = sRoute[2],
    RNext = R3, sNext = sRoute[3], dir = {0, 1}, length = rise23)
    "World position of fixed pulley 3";

  final parameter SI.Position p4_0[2] = Sollab.Geometry.placeTangentNode(
    pFrom = p3, RFrom = R3, sFrom = sRoute[3],
    RNext = R4, sNext = sRoute[4], dir = {0, -1}, length = drop34)
    "Initial world position of movable pulley 4";

  final parameter SI.Position pEnd[2] = Sollab.Geometry.placeTangentNode(
    pFrom = p4_0, RFrom = R4, sFrom = sRoute[4],
    RNext = 0, sNext = 0, dir = {0, 1}, length = rise4End)
    "World position of fixed right rope anchor";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // --- Part A: Native rotated incline frame tree (keeps span 1 identically parallel to incline) ---
  PM.Parts.Fixed inclineBase(r = inclineOrigin, phi = theta);
  PM.Joints.Prismatic inclineRail(
    r = {1, 0},
    useFlange = true,
    s(start = s0, fixed = true),
    v(start = 0.0, fixed = false),
    animate = false);
  Trans.Spring inclineSpring(c = k_spring, s_rel0 = L_spring0);
  PM.Parts.Body blockMass(m = m_block, I = 0, animate = false);
  PM.Parts.FixedTranslation blockEye(
    r = {eyeOffsetAlong, h_attach},
    animate = animate,
    width = 0.024,
    color = {70, 82, 96});
  PM.Parts.FixedTranslation pulley1Mount(r = {inclineLength, h_attach + sRoute[1] * R1}, animate = false);

  // --- Part B: Downstream grounded supports & vertical rails positioned from placeTangentNode ---
  PM.Parts.Fixed rail2Base(r = {p2_0[1], 0.0});
  PM.Joints.Prismatic rail2(
    r = {0, 1},
    s(start = p2_0[2], fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.Body mass2(m = m2, I = 0, animate = false);

  PM.Parts.Fixed fixPulley3(r = p3);

  PM.Parts.Fixed rail4Base(r = {p4_0[1], 0.0});
  PM.Joints.Prismatic rail4(
    r = {0, 1},
    s(start = p4_0[2], fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.Body mass4(m = m4, I = 0, animate = false);

  PM.Parts.Fixed fixAnchor(r = pEnd);

  // --- Single composable PlanarRope (default same-plane admissibility, zero exemptions) ---
  Sollab.Ropes.PlanarRope rope(
    nPulleys = 4,
    R = {R1, R2, R3, R4},
    s = sRoute,
    ropeRadius = 0.018,
    sheaveThickness = 0.07,
    animate = animate,
    animateKinematicSpin = animateKinematicSpin);

  // --- Pure one-way native 3D visualizers (COM-centered block, flush support plate at -H/2, exact-stroke coil) ---
  Sollab.Visualizers.BoxView rampVis(
    length = supportLength + blockLength / 2.0,
    height = rampThickness,
    depth = blockDepth + 0.04,
    centerLocal = {(supportLength - blockLength / 2.0) / 2.0, -blockHeight / 2.0 - rampThickness / 2.0, 0.0},
    color = {95, 110, 128},
    x = inclineOrigin[1],
    y = inclineOrigin[2],
    phi = theta) if animate;
  Sollab.Visualizers.BoxView springStopVis(
    length = 0.04,
    height = blockHeight,
    depth = blockDepth,
    centerLocal = {-blockLength / 2.0 - 0.02, 0.0, 0.0},
    color = {78, 92, 108},
    x = inclineOrigin[1],
    y = inclineOrigin[2],
    phi = theta) if animate;
  Sollab.Visualizers.RodView pulley1BracketVis(
    radius = 0.022,
    color = {82, 96, 112},
    A = Sollab.Geometry.framePoint(
      inclineOrigin[1], inclineOrigin[2], theta,
      {supportLength, -blockHeight / 2.0 - rampThickness / 2.0, -0.05}),
    B = {pulley1Mount.frame_b.x, pulley1Mount.frame_b.y, -0.05}) if animate;
  Sollab.Visualizers.SpringView springVis(
    coilRadius = 0.055,
    wireRadius = 0.012,
    windings = 8,
    color = {46, 138, 92},
    fallbackDir = {cos(theta), sin(theta), 0.0},
    A = Sollab.Geometry.framePoint(
      inclineOrigin[1], inclineOrigin[2], theta, {-blockLength / 2.0, 0.0, 0.0}),
    B = Sollab.Geometry.framePoint(
      blockMass.frame_a.x, blockMass.frame_a.y, blockMass.frame_a.phi, {-blockLength / 2.0, 0.0, 0.0})) if animate;
  Sollab.Visualizers.BoxView blockVis(
    length = blockLength,
    height = blockHeight,
    depth = blockDepth,
    centerLocal = {0.0, 0.0, 0.0},
    color = {178, 86, 52},
    x = blockMass.frame_a.x,
    y = blockMass.frame_a.y,
    phi = blockMass.frame_a.phi) if animate;
  Sollab.Visualizers.WeightView weight2Vis(
    width = 0.32, height = 0.26, depth = 0.22,
    color = {58, 120, 182},
    x = mass2.frame_a.x,
    yTop = mass2.frame_a.y - R2 - 0.12) if animate;
  Sollab.Visualizers.RodView hanger2Vis(
    radius = 0.016, color = {95, 110, 128},
    A = {mass2.frame_a.x, mass2.frame_a.y, 0.0},
    B = {mass2.frame_a.x, mass2.frame_a.y - R2 - 0.12, 0.0}) if animate;
  Sollab.Visualizers.WeightView weight4Vis(
    width = 0.32, height = 0.26, depth = 0.22,
    color = {54, 146, 94},
    x = mass4.frame_a.x,
    yTop = mass4.frame_a.y - R4 - 0.12) if animate;
  Sollab.Visualizers.RodView hanger4Vis(
    radius = 0.016, color = {95, 110, 128},
    A = {mass4.frame_a.x, mass4.frame_a.y, 0.0},
    B = {mass4.frame_a.x, mass4.frame_a.y - R4 - 0.12, 0.0}) if animate;

  // --- Physical observables & independent alignment invariants ---
  SI.Position q_block = inclineRail.s;
  SI.Position y2 = rail2.s;
  SI.Position y4 = rail4.s;
  SI.Position p2_x = mass2.frame_a.x;
  SI.Position p4_x = mass4.frame_a.x;
  SI.Length alignedLengthCombo = q_block + 2.0 * y2 + 2.0 * y4
    "Mechanical-advantage invariant (must remain constant while all 5 spans stay aligned)";
  SI.Force N_incline = (-inclineRail.frame_b.fx) * (-sin(theta)) + (-inclineRail.frame_b.fy) * cos(theta);
  SI.Energy totalEnergy =
      0.5 * m_block * inclineRail.v ^ 2
    + 0.5 * m2 * rail2.v ^ 2
    + 0.5 * m4 * rail4.v ^ 2
    + g * (m_block * blockMass.r[2] + m2 * y2 + m4 * y4)
    + 0.5 * k_spring * (q_block - L_spring0) ^ 2;

initial equation
  // G1 forward-station guard: prevent starting on the opposite tangent branch behind pulley 1
  assert(inclineLength - (s0 + eyeOffsetAlong) > rope.minLegLength,
    "InclineFourPulleySpring: pulley 1 station must stay strictly ahead of initial rope eye along incline");
  assert(s0 >= 0 and s0 + blockLength / 2.0 <= supportLength,
    "InclineFourPulleySpring: initial block footprint lies outside drawn finite support [0, supportLength]");

equation
  // Mechanical composition (zero problem-specific equations of motion)
  connect(inclineBase.frame, inclineRail.frame_a);
  connect(inclineRail.frame_b, blockMass.frame_a);
  connect(blockMass.frame_a, blockEye.frame_a);
  connect(inclineRail.support, inclineSpring.flange_a);
  connect(inclineRail.flange_a, inclineSpring.flange_b);
  connect(inclineBase.frame, pulley1Mount.frame_a);

  connect(rail2Base.frame, rail2.frame_a);
  connect(rail2.frame_b, mass2.frame_a);
  connect(rail4Base.frame, rail4.frame_a);
  connect(rail4.frame_b, mass4.frame_a);

  // Single PlanarRope across all 4 pulleys
  connect(blockEye.frame_b, rope.frame_start);
  connect(pulley1Mount.frame_b, rope.frame_pulley[1]);
  connect(mass2.frame_a, rope.frame_pulley[2]);
  connect(fixPulley3.frame, rope.frame_pulley[3]);
  connect(mass4.frame_a, rope.frame_pulley[4]);
  connect(fixAnchor.frame, rope.frame_end);

  // Runtime forward-station, finite-support footprint, and contact-support admissibility
  assert(inclineLength - (q_block + eyeOffsetAlong) > rope.minLegLength,
    "InclineFourPulleySpring: rope eye reached or passed pulley 1 station along incline");
  assert(q_block >= 0 and q_block + blockLength / 2.0 <= supportLength,
    "InclineFourPulleySpring: block footprint exited drawn finite support [0, supportLength]");
  assert(N_incline > 0,
    "InclineFourPulleySpring: block lifted off incline (N_incline <= 0)");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.01, Tolerance = 1e-08),
    Documentation(info = "<html>
<p>Demonstrates parameter-coupled geometric authoring combining native
<code>PlanarMechanics</code> relative frames (<code>Fixed(phi = theta)</code>,
local <code>Prismatic(r = {1, 0})</code>, <code>FixedTranslation</code>) with
<code>Sollab.Geometry.placeTangentNode</code> and <code>Sollab.Geometry.framePoint</code>
(zero manual trig in visualizers or pulley layout).</p>
<p>Changing <code>theta</code> or any pulley radius <code>R1..R4</code> via warm
<code>-override</code> / OMEdit <code>resimulate</code> keeps span 1 identically parallel to
the incline and spans 2–5 identically vertical without recompilation, while keeping
<code>PlanarRope</code>'s default same-plane admissibility guards active.</p>
<p>Note: Because <code>PlanarRope</code> uses default <code>useInitialLength = true</code>,
sweeping <code>theta</code> or <code>R1..R4</code> keeps the initial pose fixed and recomputes
the inferred inextensible length <code>L0</code>. By default the rope attaches collinearly with
the block COM and spring axis at the uphill front face (<code>h_attach = 0</code>,
<code>eyeFrontOffset = 0</code>), the sliding block is COM-centered on the prismatic guide
datum via <code>Sollab.Visualizers.BoxView</code>, the support plate top face sits flush at
<code>-blockHeight/2</code> and automatically stops at
<code>supportLength = inclineLength - R1 - pulley1Clearance</code> to clear pulley 1 (with an
overhanging bracket), and <code>Sollab.Visualizers.SpringView</code> renders the axial spring
coil at exact stroke <code>q_block</code>.</p>
</html>"));
end InclineFourPulleySpring;
