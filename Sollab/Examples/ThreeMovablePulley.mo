within Sollab.Examples;
model ThreeMovablePulley
  "Four-pulley benchmark anchored to movable pulley Y's own center (mech_sb complex_three_movable_pulley)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;

  parameter SI.Mass m_A = 3.0 "Mass of body Z (pulley Z)";
  parameter SI.Mass m_B = 2.0 "Mass of body X (pulley X)";
  parameter SI.Mass m_Y = 4.0 "Mass of body Y (pulley Y + rope end anchor)";
  parameter SI.Acceleration g = 10.0 "Gravity magnitude";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false);

  PM.Parts.Fixed ceilingEnd(r = {0.0, 8.0});
  PM.Parts.Fixed fixPulleyP(r = {6.0, 8.0});
  PM.Parts.Fixed railXBase(r = {2.0, 0.0});
  PM.Parts.Fixed railYBase(r = {4.0, 4.0});
  PM.Parts.Fixed railZBase(r = {8.0, 0.0});

  // Downward generalized coordinates q_X, q_Y, q_Z along (0, -1)
  PM.Joints.Prismatic railX(
    r = {0, -1},
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = false),
    animate = animate);
  PM.Joints.Prismatic railY(
    r = {0, -1},
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = animate);
  PM.Joints.Prismatic railZ(
    r = {0, -1},
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = animate);

  PM.Parts.Body bodyX(m = m_B, I = 0, animate = false);
  PM.Parts.Body bodyY(m = m_Y, I = 0, animate = false);
  PM.Parts.Body bodyZ(m = m_A, I = 0, animate = false);

  // Route: ceiling_end -> X(R=1,CCW) -> Y(R=2,CW) -> Z(R=1,CCW) -> P(R=1,CCW) -> Y_center_end
  // endMountPulley = 2 explicitly declares that frame_end attaches to movable pulley Y's carrier hub.
  Sollab.Ropes.PlanarRope rope(
    nPulleys = 4,
    R = {1.0, 2.0, 1.0, 1.0},
    s = {1, -1, 1, 1},
    endMountPulley = 2,
    ropeRadius = 0.05,
    sheaveThickness = 0.16,
    animate = animate);

  SI.Acceleration a_X = der(railX.v);
  SI.Acceleration a_Y = der(railY.v);
  SI.Acceleration a_Z = der(railZ.v);

equation
  connect(railXBase.frame, railX.frame_a);
  connect(railX.frame_b, bodyX.frame_a);
  connect(railYBase.frame, railY.frame_a);
  connect(railY.frame_b, bodyY.frame_a);
  connect(railZBase.frame, railZ.frame_a);
  connect(railZ.frame_b, bodyZ.frame_a);

  connect(ceilingEnd.frame, rope.frame_start);
  connect(bodyX.frame_a, rope.frame_pulley[1]);
  connect(bodyY.frame_a, rope.frame_pulley[2]);
  connect(bodyZ.frame_a, rope.frame_pulley[3]);
  connect(fixPulleyP.frame, rope.frame_pulley[4]);
  // Rope end anchors directly to movable pulley Y's own center frame!
  connect(bodyY.frame_a, rope.frame_end);

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 0.25, Interval = 0.005, Tolerance = 1e-10),
    Documentation(info = "<html>
<p>Composed PlanarMechanics reproduction of the <code>mech_sb</code> four-pulley benchmark
(<code>test_complex_three_movable_pulley.py</code>), where the rope terminates on the
center of movable pulley <code>Y</code> itself. At <code>t = 0</code>, exact analytical
values are <code>a_X = 1.576188657673507 m/s^2</code>,
<code>a_Y = 12.08046329277209 m/s^2</code>, <code>a_Z = 4.415993714890841 m/s^2</code>,
and <code>T = 8.614539830697494 N</code>.</p>
</html>"));
end ThreeMovablePulley;
