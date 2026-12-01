within Sollab.Examples;
model SixPulleyOblique
  "Six-pulley oblique block-and-tackle composed from PlanarMechanics rails and Sollab.Ropes.PlanarRope"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;

  parameter SI.Mass m0 = 2.1 "Hanging mass at rope start";
  parameter SI.Mass m_mov[3] = {1.7, 2.2, 1.6} "Masses of movable pulleys 2, 4, 6";
  parameter SI.Radius R[6] = {0.34, 0.24, 0.28, 0.22, 0.32, 0.26} "Pulley radii (alternating fixed/movable)";
  parameter SI.Position C_fix[3, 2] = {{0.0, 3.6}, {2.1, 3.2}, {4.2, 3.9}} "Fixed pulley centers (1, 3, 5)";
  parameter SI.Position x_mov[3] = {1.1, 3.2, 5.3} "Horizontal rail positions of movable pulleys (2, 4, 6)";
  parameter SI.Position y_mov0[3] = {1.5, 1.2, 1.7} "Initial heights of movable pulleys (2, 4, 6)";
  parameter SI.Position x0 = -0.9 "Horizontal rail position of hanging mass m0";
  parameter SI.Position y0_start = 1.6 "Initial height of hanging mass m0";
  parameter SI.Position A_end[2] = {6.3, 3.4} "Fixed right rope anchor";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false);

  PM.Parts.Fixed fixPulley[3](r = C_fix);
  PM.Parts.Fixed fixAnchor(r = A_end);
  PM.Parts.Fixed rail0Base(r = {x0, 0.0});
  PM.Parts.Fixed railMovBase[3](
    r = {{x_mov[1], 0.0}, {x_mov[2], 0.0}, {x_mov[3], 0.0}});

  PM.Joints.Prismatic rail0(
    r = {0, 1},
    s(start = y0_start, fixed = true),
    v(start = 0, fixed = false),
    animate = animate);
  PM.Joints.Prismatic railMov[3](
    each r = {0, 1},
    s(start = y_mov0, each fixed = true),
    v(each start = 0, each fixed = true),
    each stateSelect = StateSelect.always,
    each animate = animate);

  PM.Parts.Body mass0(m = m0, I = 0, animate = false);
  PM.Parts.Body massMov[3](m = m_mov, each I = 0, each animate = false);

  Sollab.Ropes.PlanarRope rope(
    nPulleys = 6,
    R = R,
    s = {-1, 1, -1, 1, -1, 1},
    nArcSegments = 10,
    animate = animate);

  Sollab.Visualizers.WeightView weight0(
    width = 0.28, height = 0.24, depth = 0.20,
    color = {191, 93, 58},
    x = mass0.frame_a.x,
    yTop = mass0.frame_a.y) if animate;
  Sollab.Visualizers.WeightView weightMov[3](
    each width = 0.30, each height = 0.22, each depth = 0.18,
    each color = {60, 126, 186},
    x = {massMov[1].frame_a.x, massMov[2].frame_a.x, massMov[3].frame_a.x},
    yTop = {massMov[1].frame_a.y - R[2] - 0.08, massMov[2].frame_a.y - R[4] - 0.08, massMov[3].frame_a.y - R[6] - 0.08}) if animate;
  Sollab.Visualizers.RodView hangerMov[3](
    each radius = 0.015, each color = {95, 110, 126},
    A = {{massMov[1].frame_a.x, massMov[1].frame_a.y, 0},
         {massMov[2].frame_a.x, massMov[2].frame_a.y, 0},
         {massMov[3].frame_a.x, massMov[3].frame_a.y, 0}},
    B = {{massMov[1].frame_a.x, massMov[1].frame_a.y - R[2] - 0.08, 0},
         {massMov[2].frame_a.x, massMov[2].frame_a.y - R[4] - 0.08, 0},
         {massMov[3].frame_a.x, massMov[3].frame_a.y - R[6] - 0.08, 0}}) if animate;

  SI.Position y0 = rail0.s;
  SI.Position y_mov[3] = railMov.s;
  SI.Energy totalEnergy = 0.5 * m0 * rail0.v ^ 2 + m0 * g * rail0.s
    + sum(0.5 * m_mov[k] * railMov[k].v ^ 2 + m_mov[k] * g * railMov[k].s for k in 1:3);

equation
  connect(rail0Base.frame, rail0.frame_a);
  connect(rail0.frame_b, mass0.frame_a);
  for k in 1:3 loop
    connect(railMovBase[k].frame, railMov[k].frame_a);
    connect(railMov[k].frame_b, massMov[k].frame_a);
    connect(fixPulley[k].frame, rope.frame_pulley[2 * k - 1]);
    connect(massMov[k].frame_a, rope.frame_pulley[2 * k]);
  end for;
  connect(mass0.frame_a, rope.frame_start);
  connect(fixAnchor.frame, rope.frame_end);

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 1.1, Interval = 0.01, Tolerance = 1e-08),
    Documentation(info = "<html>
<p>Six-pulley oblique block-and-tackle composed purely from standard <code>PlanarMechanics</code>
prismatic rails and bodies plus one <code>Sollab.Ropes.PlanarRope</code>.</p>
</html>"));
end SixPulleyOblique;
