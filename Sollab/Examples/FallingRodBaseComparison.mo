within Sollab.Examples;
model FallingRodBaseComparison
  "Side-by-side falling uniform rods: fixed-pivot base vs. frictionless sliding base (M08)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Modelica.Constants.pi;

  // --- Runtime-editable physical & geometric controls (isValueChangeable = true for -override / resimulate) ---
  parameter SI.Mass m(min = 1e-3) = 2.0 "Mass of each uniform slender rod";
  parameter SI.Length L(min = 0.2) = 2.0 "Length of each uniform slender rod";
  parameter SI.Angle theta0(min = 1e-3, max = 1.45) = 0.40
    "Initial tilt angle clockwise from vertical (+y) for both rods";
  parameter SI.Acceleration g(min = 1e-3) = 9.81 "Gravity magnitude";
  parameter SI.Position x_piv = 0.0 "World x position of the fixed pivot base";
  parameter SI.Position x_slide = 2.8 "Initial world x position of the frictionless sliding base";
  parameter SI.Length rodWidth(min = 0.02) = 0.08 "Visual rod thickness";
  parameter SI.Length floorThickness(min = 0.04) = 0.12 "Visual floor slab thickness";
  parameter SI.Angle floorStopMargin(min = 1e-5) = 1e-3
    "Stop margin before horizontal (pi/2 - floorStopMargin) to avoid unmodeled floor penetration";

  parameter Boolean stopAtFloor = true
    "true: cleanly terminate() when first rod reaches floor; false: fail-closed assert"
    annotation(Evaluate = true);
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // --- Rod 1: Fixed-pivot base at (x_piv, 0) ---
  PM.Parts.Fixed pivotFix(r = {x_piv, 0.0}, phi = 0.0);
  PM.Joints.Revolute pivotJoint(
    phi(start = pi / 2.0 - theta0, fixed = true),
    w(start = 0.0, fixed = true),
    animate = false);
  PM.Parts.FixedTranslation pivToCom(r = {L / 2.0, 0.0}, animate = false);
  PM.Parts.Body pivRod(m = m, I = m * L * L / 12.0, animate = false);

  // --- Rod 2: Frictionless horizontally sliding base starting at (x_slide, 0) ---
  PM.Parts.Fixed slideFix(r = {x_slide, 0.0}, phi = 0.0);
  PM.Joints.Prismatic slideBase(
    r = {1, 0},
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = true),
    animate = false);
  PM.Joints.Revolute slidePin(
    phi(start = pi / 2.0 - theta0, fixed = true),
    w(start = 0.0, fixed = true),
    animate = false);
  PM.Parts.FixedTranslation slideToCom(r = {L / 2.0, 0.0}, animate = false);
  PM.Parts.Body slideRod(m = m, I = m * L * L / 12.0, animate = false);

  // --- Zero-load native 3D visualizers ---
  Sollab.Visualizers.BoxView floorVis(
    length = 7.5,
    height = floorThickness,
    depth = 0.55,
    centerLocal = {2.2, -floorThickness / 2.0, -0.02},
    color = {188, 196, 206},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.DiskView pivotHubVis(
    radius = 0.075,
    thickness = 0.16,
    color = {74, 86, 102},
    spokeColor = {74, 86, 102},
    x = x_piv,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView pivRodVis(
    length = L,
    height = rodWidth,
    depth = 0.10,
    centerLocal = {0.0, 0.0, 0.0},
    color = {190, 92, 54},
    x = pivRod.frame_a.x,
    y = pivRod.frame_a.y,
    phi = pivRod.frame_a.phi) if animate;
  Sollab.Visualizers.BoxView slideShoeVis(
    length = 0.18,
    height = 0.06,
    depth = 0.16,
    centerLocal = {0.0, 0.03, -0.01},
    color = {74, 86, 102},
    x = slideBase.frame_b.x,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView slideRodVis(
    length = L,
    height = rodWidth,
    depth = 0.10,
    centerLocal = {0.0, 0.0, 0.0},
    color = {56, 122, 184},
    x = slideRod.frame_a.x,
    y = slideRod.frame_a.y,
    phi = slideRod.frame_a.phi) if animate;
  // Vertical plumb line through sliding rod's initial COM: visually demonstrates purely vertical COM fall
  Sollab.Visualizers.RodView slideComPlumbVis(
    radius = 0.010,
    color = {120, 152, 184},
    A = {x_slide + 0.5 * L * sin(theta0), 0.0, -0.09},
    B = {x_slide + 0.5 * L * sin(theta0), 0.55 * L, -0.09}) if animate;

  // --- Physical observables, reaction forces & conservation invariants ---
  SI.Angle theta_piv = pi / 2.0 - pivotJoint.phi "Pivoted rod tilt angle clockwise from vertical";
  SI.AngularVelocity omega_piv = -pivotJoint.w "Pivoted rod clockwise angular speed";
  SI.Force H_piv = pivRod.frame_a.fx "Horizontal reaction exerted by fixed pivot on rod (+right)";
  SI.Force N_piv = pivRod.frame_a.fy "Vertical normal reaction exerted by fixed pivot on rod (+up)";
  SI.Energy E_piv =
      0.5 * m * (pivRod.v[1] ^ 2 + pivRod.v[2] ^ 2)
    + 0.5 * pivRod.I * pivRod.w ^ 2
    + m * g * pivRod.r[2];

  SI.Angle theta_slide = pi / 2.0 - slidePin.phi "Sliding-base rod tilt angle clockwise from vertical";
  SI.AngularVelocity omega_slide = -slidePin.w "Sliding-base rod clockwise angular speed";
  SI.Position x_slideBase = slideBase.s "Sliding base displacement relative to x_slide";
  SI.Position x_slideCom = slideRod.r[1] "Sliding-base rod COM horizontal coordinate (invariant)";
  SI.Force H_slide = slideRod.frame_a.fx "Horizontal reaction on frictionless sliding rod (identically 0)";
  SI.Force N_slide = slideRod.frame_a.fy "Vertical normal reaction exerted by frictionless floor on rod (+up)";
  SI.Energy E_slide =
      0.5 * m * (slideRod.v[1] ^ 2 + slideRod.v[2] ^ 2)
    + 0.5 * slideRod.I * slideRod.w ^ 2
    + m * g * slideRod.r[2];

  Boolean floorReached =
    theta_slide >= pi / 2.0 - floorStopMargin or theta_piv >= pi / 2.0 - floorStopMargin;
  discrete Boolean hitFloor(start = false, fixed = true);

initial equation
  assert(theta0 > 0.0 and theta0 < pi / 2.0 - floorStopMargin,
    "FallingRodBaseComparison: theta0 must lie strictly in (0, pi/2 - floorStopMargin)");

equation
  // Native PlanarMechanics composition (zero manual equations of motion)
  connect(pivotFix.frame, pivotJoint.frame_a);
  connect(pivotJoint.frame_b, pivToCom.frame_a);
  connect(pivToCom.frame_b, pivRod.frame_a);

  connect(slideFix.frame, slideBase.frame_a);
  connect(slideBase.frame_b, slidePin.frame_a);
  connect(slidePin.frame_b, slideToCom.frame_a);
  connect(slideToCom.frame_b, slideRod.frame_a);

  when floorReached then
    hitFloor = true;
    if stopAtFloor then
      terminate("FallingRodBaseComparison: first rod reached horizontal floor contact");
    end if;
  end when;

  assert(stopAtFloor or not hitFloor,
    "FallingRodBaseComparison: rod penetrated unmodeled floor plane (theta >= pi/2)");
  assert(N_slide > 0.0,
    "FallingRodBaseComparison: sliding rod lost unilateral floor contact (N_slide <= 0)");
  assert(N_piv > 0.0,
    "FallingRodBaseComparison: pivoted rod normal reaction became non-positive (N_piv <= 0)");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.005, Tolerance = 1e-08),
    Documentation(info = "<html>
<p>Side-by-side comparison of two identical ideal uniform slender rods released from rest at
angle <code>theta0</code> from vertical (JEE archetype M08): one with a fixed-pivot base
(copper) and one with a frictionless floor-sliding base (blue). The physics models ideal
slender centrelines with point base contacts; <code>rodWidth</code> is schematic display
thickness only, and the simulation stops when the first rod reaches
<code>pi/2 - floorStopMargin</code> (it does not model subsequent floor impact of the
slower pivoted rod).</p>
<p>Composed purely from native <code>PlanarMechanics</code> joints and bodies with zero
manual equations of motion. Demonstrates:</p>
<ul>
  <li>Horizontal pivot force <code>H_piv</code> reverses sign at
      <code>cos(theta) = (2/3)*cos(theta0)</code>;</li>
  <li>The sliding rod's center of mass drops strictly vertically along the plumb line
      (<code>x_slideCom = const</code>, <code>H_slide = 0</code>) and hits the floor before
      the pivoted rod;</li>
  <li>Both rods maintain strictly positive normal reactions (<code>N_piv &gt; 0</code>,
      <code>N_slide &gt; 0</code>) up to floor contact termination.</li>
</ul>
</html>"));
end FallingRodBaseComparison;
