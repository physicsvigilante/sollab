within Sollab.Examples;
model EccentricCarrierRope
  "Rotating rigid carrier with eccentrically mounted pulley (mech_sb benchmark: T=10/3 N, alpha=5/3 rad/s^2)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;

  parameter SI.Mass M_carrier = 2.0 "Carrier mass";
  parameter SI.Inertia I_carrier = 2.0 "Carrier rotational inertia about hinge";
  parameter SI.Mass m_B = 1.0 "Free particle B mass";
  parameter SI.Radius R_wheel = 1.0 "Eccentric pulley radius";
  parameter SI.Acceleration g = 10.0 "Gravity magnitude";
  parameter SI.Angle phi0 = 0.0 "Initial carrier angle (0 or pi/2 with matching local mount)";
  parameter SI.AngularVelocity w0 = 2.0 "Initial carrier angular velocity";
  parameter SI.Position r_mount_local[2] = {1.0, 0.0} "Pulley mount offset in carrier frame";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false);

  PM.Parts.Fixed wall(r = {0.0, 5.0});
  PM.Parts.Fixed hingeFix(r = {0.0, 0.0});
  PM.Joints.Revolute hinge(
    phi(start = phi0, fixed = true),
    w(start = w0, fixed = true),
    stateSelect = StateSelect.always,
    animate = animate);
  PM.Parts.Body carrier(m = M_carrier, I = I_carrier, animate = animate);
  PM.Parts.FixedTranslation mountArm(r = r_mount_local, animate = animate);
  PM.Parts.Body massB(
    m = m_B,
    I = 1.0,
    r(start = {5.0, -1.0}, each fixed = true),
    v(start = {2.0, 0.0}, fixed = {false, true}),
    phi(start = 0.0, fixed = true),
    w(start = 0.0, fixed = true),
    animate = animate);

  Sollab.Ropes.PlanarRope rope(
    nPulleys = 1,
    R = {R_wheel},
    s = {1},
    ropeRadius = 0.04,
    sheaveThickness = 0.12,
    animate = animate);

  SI.AngularAcceleration alpha_carrier = der(hinge.w);
  SI.Acceleration a_B[2] = der(massB.v);
  SI.Force hingeForceOnCarrier[2] = {-hinge.frame_b.fx, -hinge.frame_b.fy};
  SI.Power mountPower = -(rope.frame_pulley[1].fx * der(rope.frame_pulley[1].x)
                        + rope.frame_pulley[1].fy * der(rope.frame_pulley[1].y));

equation
  connect(hingeFix.frame, hinge.frame_a);
  connect(hinge.frame_b, carrier.frame_a);
  connect(hinge.frame_b, mountArm.frame_a);
  connect(mountArm.frame_b, rope.frame_pulley[1]);
  connect(wall.frame, rope.frame_start);
  connect(massB.frame_a, rope.frame_end);

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 0.5, Interval = 0.01, Tolerance = 1e-10),
    Documentation(info = "<html>
<p>Composed PlanarMechanics reproduction of the <code>mech_sb</code> eccentric-mount
benchmark (<code>test_eccentric_mount_acceleration_and_power</code>). At <code>t = 0</code>,
the exact analytical values are <code>T = 10/3 N</code>, <code>alpha_carrier = 5/3 rad/s^2</code>,
<code>a_B = (-10/3, -10) m/s^2</code>, hinge reaction <code>(-10/3, 50/3) N</code>,
mount power <code>20/3 W</code>, and total rope power <code>0 W</code>.</p>
<p>Because the initial pulley wrap is exactly <code>pi/2</code> (vertical/horizontal tangents),
this example also exercises the continuous wrap lift immune to OpenModelica#18553.</p>
</html>"));
end EccentricCarrierRope;
