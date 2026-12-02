model BlockOnFreeWedge
  "Smooth block sliding down a freely translating triangular wedge on a smooth floor (horizontal COM invariance)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Math = Modelica.Math;
  import Sollab.Geometry.framePoint;

  parameter SI.Mass M_wedge = 4.0 "Mass of wedge";
  parameter SI.Mass m_block = 1.5 "Mass of sliding block";
  parameter SI.Angle theta = 30.0 * Modelica.Constants.pi / 180.0 "Wedge inclination angle";
  parameter SI.Length h_travel = 1.20 "Vertical drop of block COM along the wedge slope";
  parameter SI.Acceleration g = 9.81 "Gravitational acceleration";
  parameter SI.Length blockLength = 0.28 "Block visual length along slope";
  parameter SI.Length blockHeight = 0.16 "Block visual height normal to slope";
  parameter SI.Length slopeMargin = 0.22 "Extra slope margin beyond start/stop centers";
  parameter Boolean stopOnRefusal = true annotation(Evaluate = true);
  parameter Boolean animate = true annotation(Evaluate = true);

  final parameter SI.Length L_travel = h_travel / Math.sin(theta) "Block COM travel along slope";
  final parameter SI.Length B_travel = h_travel / Math.tan(theta) "Horizontal projection of block travel";
  final parameter SI.Length L_slope_vis = L_travel + 2.0 * slopeMargin "Visual slope length";
  final parameter SI.Length h_wedge_vis = L_slope_vis * Math.sin(theta) "Visual wedge apex height";
  final parameter SI.Length B_wedge_vis = L_slope_vis * Math.cos(theta) "Visual wedge base width";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0.0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Pure-component frame tree: floor -> horizontal wedge rail -> wedge body + rotated slope rail -> block
  PM.Parts.Fixed floorBase(r = {0.0, 0.0}, phi = 0.0);
  PM.Joints.Prismatic wedgeRail(
    r = {1.0, 0.0},
    stateSelect = StateSelect.always,
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = true),
    animate = false);
  PM.Parts.FixedTranslation wedgeComMount(
    r = {B_wedge_vis / 3.0, h_wedge_vis / 3.0},
    animate = false);
  PM.Parts.Body wedgeBody(m = M_wedge, I = 1.0, animate = false);

  PM.Parts.FixedTranslation slopeApex(
    r = {0.0, h_wedge_vis},
    animate = false);
  PM.Parts.FixedRotation slopeTilt(alpha = -theta, animate = false);
  PM.Parts.FixedTranslation startOffset(r = {slopeMargin, 0.0}, animate = false);
  PM.Joints.Prismatic slopeRail(
    r = {1.0, 0.0},
    stateSelect = StateSelect.always,
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = true),
    animate = false);
  PM.Parts.FixedTranslation blockComLift(r = {0.0, blockHeight / 2.0}, animate = false);
  PM.Parts.Body blockBody(m = m_block, I = 0.05, animate = false);

  // Zero-load 3D visualizers
  Sollab.Visualizers.BoxView floorVis(
    length = 6.0,
    height = 0.06,
    depth = 0.45,
    centerLocal = {1.0, -0.03, 0.0},
    color = {185, 194, 204},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.RodView wedgeBackVis(
    radius = 0.035,
    color = {72, 98, 128},
    A = {wedgeRail.s, 0.0, 0.0},
    B = {wedgeRail.s, h_wedge_vis, 0.0}) if animate;
  Sollab.Visualizers.RodView wedgeBaseVis(
    radius = 0.035,
    color = {72, 98, 128},
    A = {wedgeRail.s, 0.0, 0.0},
    B = {wedgeRail.s + B_wedge_vis, 0.0, 0.0}) if animate;
  Sollab.Visualizers.BoxView wedgeRampVis(
    length = L_slope_vis,
    height = 0.06,
    depth = 0.34,
    centerLocal = {L_slope_vis / 2.0, -0.03, 0.0},
    color = {88, 118, 152},
    x = slopeApex.frame_b.x,
    y = slopeApex.frame_b.y,
    phi = -theta) if animate;
  Sollab.Visualizers.BoxView blockVis(
    length = blockLength,
    height = blockHeight,
    depth = 0.28,
    centerLocal = {0.0, 0.0, 0.0},
    color = {212, 102, 54},
    x = blockBody.frame_a.x,
    y = blockBody.frame_a.y,
    phi = blockBody.frame_a.phi) if animate;

  // Diagnostic observables (no EOMs)
  SI.Position x_wedge = wedgeRail.s "Wedge horizontal displacement";
  SI.Velocity v_wedge = wedgeRail.v "Wedge horizontal velocity";
  SI.Acceleration a_wedge = wedgeRail.a "Wedge horizontal acceleration";
  SI.Position s_rel = slopeRail.s "Block travel along slope relative to wedge";
  SI.Velocity v_rel = slopeRail.v "Block speed relative to wedge";
  SI.Acceleration a_rel = slopeRail.a "Block relative acceleration along slope";
  SI.Position x_cm = (M_wedge * wedgeBody.frame_a.x + m_block * blockBody.frame_a.x) / (M_wedge + m_block) "System horizontal COM";
  SI.Momentum P_x = M_wedge * der(wedgeBody.frame_a.x) + m_block * der(blockBody.frame_a.x) "Total horizontal momentum";
  SI.Force N_slope = (-slopeRail.frame_b.fx) * Math.sin(theta) + (-slopeRail.frame_b.fy) * Math.cos(theta) "Block-wedge normal reaction";
  SI.Force N_floor = -wedgeRail.frame_b.fy "Floor normal reaction on wedge";

  discrete Boolean reachedBottom(start = false, fixed = true);
  discrete Boolean refusedNormal(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

initial algorithm
  assert(M_wedge > 0.0 and m_block > 0.0, "Masses must be positive");
  assert(theta > 0.05 and theta < 1.50, "Wedge angle must be strictly between 0 and pi/2");
  assert(h_travel > 0.0, "Travel height must be positive");

equation
  connect(floorBase.frame, wedgeRail.frame_a);
  connect(wedgeRail.frame_b, wedgeComMount.frame_a);
  connect(wedgeComMount.frame_b, wedgeBody.frame_a);
  connect(wedgeRail.frame_b, slopeApex.frame_a);
  connect(slopeApex.frame_b, slopeTilt.frame_a);
  connect(slopeTilt.frame_b, startOffset.frame_a);
  connect(startOffset.frame_b, slopeRail.frame_a);
  connect(slopeRail.frame_b, blockComLift.frame_a);
  connect(blockComLift.frame_b, blockBody.frame_a);

equation
  when slopeRail.s >= L_travel then
    reachedBottom = true;
    if stopOnRefusal then
      terminate("Block reached bottom of wedge slope");
    end if;
  end when;

  when {N_slope <= 0.0, N_floor <= 0.0} then
    refusedNormal = true;
    if stopOnRefusal then
      terminate("Unilateral normal reaction vanished");
    end if;
  end when;

  when {slopeRail.s >= L_travel, N_slope <= 0.0, N_floor <= 0.0} then
    t_refusal = if pre(t_refusal) < 0.0 then time else pre(t_refusal);
  end when;

  assert(stopOnRefusal or not reachedBottom, "Block exited finite wedge slope");
  assert(stopOnRefusal or not refusedNormal, "Unilateral contact reaction became non-positive");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 1.5, Interval = 0.001, Tolerance = 1e-10));
end BlockOnFreeWedge;
