within Sollab.Examples;
model TwoPulleyOblique
  "Two-pulley oblique block-and-tackle composed from PlanarMechanics rails and Sollab.Ropes.PlanarRope"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;

  parameter SI.Mass m1 = 1.6 "Hanging mass on left oblique segment";
  parameter SI.Mass m2 = 2.4 "Movable pulley 2 mass";
  parameter SI.Radius R1 = 0.35 "Fixed pulley 1 radius";
  parameter SI.Radius R2 = 0.25 "Movable pulley 2 radius";
  parameter SI.Position C1[2] = {0.0, 2.8} "Fixed pulley 1 center";
  parameter SI.Position A_end[2] = {2.4, 2.6} "Fixed right rope anchor";
  parameter SI.Position x1 = -1.0 "Vertical rail x-coordinate of mass 1";
  parameter SI.Position y1_0 = 1.3 "Initial y-coordinate of mass 1";
  parameter SI.Position x2 = 1.1 "Vertical rail x-coordinate of movable pulley 2";
  parameter SI.Position y2_0 = 1.4 "Initial y-coordinate of movable pulley 2";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter Boolean stopAtDomainBoundary = false
    "false: fail-closed assert on wrap exit; true: controlled terminate()"
    annotation(Evaluate = true);
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);
  parameter Boolean animateKinematicSpin = false "Show visual-only kinematic pulley marker spin" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false);

  PM.Parts.Fixed fixPulley1(r = C1);
  PM.Parts.Fixed fixAnchor(r = A_end);
  PM.Parts.Fixed rail1Base(r = {x1, 0.0});
  PM.Parts.Fixed rail2Base(r = {x2, 0.0});

  PM.Joints.Prismatic rail1(
    r = {0, 1},
    s(start = y1_0, fixed = true),
    v(start = 0, fixed = false),
    animate = animate);
  PM.Joints.Prismatic rail2(
    r = {0, 1},
    s(start = y2_0, fixed = true),
    v(start = 0, fixed = true),
    stateSelect = StateSelect.always,
    animate = animate);

  PM.Parts.Body mass1(m = m1, I = 0, animate = false);
  PM.Parts.Body mass2(m = m2, I = 0, animate = false);

  Sollab.Ropes.PlanarRope rope(
    nPulleys = 2,
    R = {R1, R2},
    s = {-1, 1},
    stopAtDomainBoundary = stopAtDomainBoundary,
    animate = animate,
    animateKinematicSpin = animateKinematicSpin);

  Sollab.Visualizers.WeightView weight1(
    width = 0.28, height = 0.24, depth = 0.20,
    color = {191, 93, 58},
    x = mass1.frame_a.x,
    yTop = mass1.frame_a.y) if animate;
  Sollab.Visualizers.WeightView weight2(
    width = 0.32, height = 0.24, depth = 0.20,
    color = {60, 126, 186},
    x = mass2.frame_a.x,
    yTop = mass2.frame_a.y - R2 - 0.08) if animate;
  Sollab.Visualizers.RodView hanger2(
    radius = 0.015, color = {95, 110, 126},
    A = {mass2.frame_a.x, mass2.frame_a.y, 0},
    B = {mass2.frame_a.x, mass2.frame_a.y - R2 - 0.08, 0}) if animate;

  // Convenient physical observables
  SI.Position y1 = rail1.s;
  SI.Position y2 = rail2.s;
  SI.Velocity v1 = rail1.v;
  SI.Velocity v2 = rail2.v;
  SI.Energy totalEnergy = 0.5 * m1 * v1 ^ 2 + 0.5 * m2 * v2 ^ 2 + m1 * g * y1 + m2 * g * y2;

equation
  connect(rail1Base.frame, rail1.frame_a);
  connect(rail1.frame_b, mass1.frame_a);
  connect(rail2Base.frame, rail2.frame_a);
  connect(rail2.frame_b, mass2.frame_a);

  connect(mass1.frame_a, rope.frame_start);
  connect(fixPulley1.frame, rope.frame_pulley[1]);
  connect(mass2.frame_a, rope.frame_pulley[2]);
  connect(fixAnchor.frame, rope.frame_end);

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.01, Tolerance = 1e-08),
    Documentation(info = "<html>
<p>Composable PlanarMechanics version of the two-pulley oblique rope benchmark.
All vertical rails are explicit <code>PlanarMechanics.Joints.Prismatic</code> joints,
and all rope kinematics and reactions come from <code>Sollab.Ropes.PlanarRope</code>.</p>
<p>Setting <code>m1 = 3.0</code> drives pulley 2 to lift-off near <code>t = 1.086 s</code>,
which is deterministically refused (or cleanly terminated when <code>stopAtDomainBoundary = true</code>).</p>
</html>"));
end TwoPulleyOblique;
