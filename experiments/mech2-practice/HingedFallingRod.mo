model HingedFallingRod
  "Uniform rigid rod hinged at one end and released from rest in the horizontal position"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Modelica.Constants.pi;

  parameter SI.Mass m = 2.5 "Rod mass";
  parameter SI.Length L = 1.4 "Rod length";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter SI.Angle phi0 = 0.0 "Initial rod angle from +x horizontal (rad)";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  PM.Parts.Fixed hingeBase(r = {0.0, 0.0});
  PM.Joints.Revolute hinge(
    phi(start = phi0, fixed = true),
    w(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.FixedTranslation toCOM(r = {L / 2.0, 0.0}, animate = false);
  PM.Parts.Body rodBody(m = m, I = m * L^2 / 12.0, animate = false);
  PM.Parts.FixedTranslation toTip(r = {L / 2.0, 0.0}, animate = false);
  PM.Parts.Body tipMarker(m = 0.0, I = 0.0, animate = false);

  // Physical observables
  SI.Angle thetaFromVertical = hinge.phi + pi / 2.0 "Angle measured CCW from downward vertical (rad)";
  SI.AngularAcceleration alpha = hinge.z "Rod angular acceleration (CCW positive)";
  SI.Velocity v_tip = abs(L * hinge.w) "Speed of free tip P";
  SI.Acceleration a_cm_x = der(rodBody.v[1]) "World x acceleration of rod centre of mass";
  SI.Acceleration a_cm_y = der(rodBody.v[2]) "World y acceleration of rod centre of mass";
  SI.Acceleration a_cm_mag = sqrt(a_cm_x^2 + a_cm_y^2) "Magnitude of centre-of-mass acceleration";
  // World-frame reaction force exerted by hinge on the rod (flow into hinge.frame_a == flow into rodBody.frame_a)
  SI.Force hingeFx = hinge.frame_a.fx "Horizontal hinge force on rod (+x)";
  SI.Force hingeFy = hinge.frame_a.fy "Vertical hinge force on rod (+y)";
  SI.Force hingeFmag = sqrt(hingeFx^2 + hingeFy^2) "Resultant hinge reaction magnitude";

  // Native 3D visualizers
  Sollab.Visualizers.BoxView wallVis(
    length = 0.12,
    height = 1.6,
    depth = 0.30,
    centerLocal = {-0.06, -0.4, -0.08},
    color = {112, 120, 132},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView rodVis(
    length = L,
    height = 0.06,
    depth = 0.06,
    centerLocal = {L / 2.0, 0.0, 0.0},
    color = {184, 102, 58},
    x = 0.0,
    y = 0.0,
    phi = hinge.phi) if animate;
  Sollab.Visualizers.DiskView hingePinVis(
    radius = 0.055,
    thickness = 0.14,
    zOffset = 0.0,
    color = {68, 76, 88},
    hubColor = {68, 76, 88},
    spokeColor = {230, 234, 240},
    x = 0.0,
    y = 0.0,
    phi = hinge.phi) if animate;
  // Scaled schematic reaction vector rod at hinge (length 1 m per 50 N)
  Sollab.Visualizers.RodView reactionVecVis(
    radius = 0.016,
    color = {46, 148, 92},
    A = {0.0, 0.0, 0.08},
    B = {hingeFx / 50.0, hingeFy / 50.0, 0.08}) if animate;

equation
  connect(hingeBase.frame, hinge.frame_a);
  connect(hinge.frame_b, toCOM.frame_a);
  connect(toCOM.frame_b, rodBody.frame_a);
  connect(rodBody.frame_a, toTip.frame_a);
  connect(toTip.frame_b, tipMarker.frame_a);

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 1.2, Interval = 0.001, Tolerance = 1e-10));
end HingedFallingRod;
