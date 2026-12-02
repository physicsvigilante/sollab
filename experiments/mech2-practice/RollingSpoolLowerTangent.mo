model RollingSpoolLowerTangent
  "Rolling spool on a horizontal floor with a lower-tangent wound line over an edge pulley to a hanging load"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import R = Modelica.Mechanics.Rotational;
  import Rope = Sollab.Ropes.PlanarRope;
  import Modelica.Constants.pi;

  parameter SI.Mass M_spool = 3.0 "Spool mass";
  parameter SI.Inertia J_spool = 0.30 "Spool moment of inertia about centre";
  parameter SI.Mass m_load = 1.5 "Hanging load mass";
  parameter SI.Radius R_outer = 0.50 "Spool outer rolling radius";
  parameter SI.Radius r_inner = 0.20 "Spool inner winding core radius (0 < r_inner < R_outer)";
  parameter SI.Radius R_guide = 0.15 "Fixed edge pulley radius";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter Real mu_floor = 0.8 "Floor static friction coefficient for pure rolling";
  parameter SI.Position x_guide = 3.5 "Horizontal position of fixed edge pulley centre";
  parameter SI.Length guideHeightOffset = 0.0 "Vertical offset of edge pulley above horizontal lower-tangent alignment";
  parameter SI.Length drop0 = 1.0 "Initial vertical rope length below edge pulley centre";
  parameter SI.Length tailOffset = 2.0 "Initial virtual tail length above inner-core left tangent";
  parameter SI.Length L_wound0 = 3.0 "Initial wound rope inventory on inner core";
  parameter SI.Length L_woundMax = 10.0 "Maximum spool drum winding capacity";
  parameter SI.Length edgeClearance = 0.05 "Minimum horizontal rim-to-pulley clearance";
  parameter Boolean stopOnRefusal = true "true: terminate on admissibility exit; false: assert(false)" annotation(Evaluate = true);
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // World-fixed reference frames: floor at y = 0, spool centre at y = R_outer
  PM.Parts.Fixed floorRail(r = {0.0, R_outer});
  PM.Parts.Fixed guide(r = {x_guide, R_outer - r_inner - R_guide + guideHeightOffset});
  PM.Parts.Fixed dropRailBase(r = {x_guide + R_guide, R_outer - r_inner - R_guide + guideHeightOffset - drop0});

  // Spool translation (rolling along +x) and spin (CCW positive)
  PM.Joints.Prismatic roll(
    r = {1, 0},
    useFlange = true,
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Joints.Revolute shaft(useFlange = true, animate = false);
  PM.Parts.Body spoolBody(m = M_spool, I = J_spool, animate = false);

  // Virtual winding rack carried on the translating spool centre
  PM.Parts.FixedTranslation tailMount(r = {-r_inner, tailOffset}, animate = false);
  PM.Joints.Prismatic tail(r = {0, 1}, useFlange = true, animate = false);

  // Hanging load moving vertically downward
  PM.Joints.Prismatic drop(
    r = {0, -1},
    s(start = 0.0, fixed = true),
    v(start = 0.0, fixed = false),
    animate = false);
  PM.Parts.Body loadBody(m = m_load, I = 0.0, animate = false);

  // Pure rolling (v_c + R_outer*w = 0 => phi = -s/R_outer)
  // Lower-tangent CW winding (s_tail_dot = -r_inner*w => phi = -s_tail/r_inner)
  R.Components.IdealGearR2T rolling(ratio = -1.0 / R_outer);
  R.Components.IdealGearR2T winding(ratio = -1.0 / r_inner);

  // Routed rope: hanging load -> CCW over edge pulley -> CW under spool inner core -> virtual tail up
  Rope rope(
    nPulleys = 2,
    s = {1, -1},
    R = {R_guide, r_inner},
    ropeRadius = 0.015,
    sheaveThickness = 0.08,
    animate = animate,
    animateKinematicSpin = false);

  // Physical diagnostics and guard observables
  SI.Force normalForce = M_spool * g + rope.T * rope.u[2, 2] "Floor normal reaction on spool";
  SI.Force floorFriction = -rolling.flangeT.f "Signed horizontal floor friction on spool (+x)";
  SI.Force frictionMargin = mu_floor * normalForce - abs(floorFriction) "Static rolling traction reserve";
  SI.Length woundInventory = L_wound0 + (rope.L_seg[3] - tailOffset) + r_inner * (rope.wrap[2] - pi / 2.0)
    "Remaining wound rope length on inner core";
  SI.Length edgeMargin = (x_guide - roll.s) - (R_outer + R_guide + edgeClearance)
    "Horizontal clearance before spool reaches edge pulley";
  SI.Power ropePower = rope.T * (-drop.v - rope.u[2, 1] * roll.v + r_inner * shaft.w)
    "Net power of physical rope (must vanish)";
  Real accelRatio = if noEvent(abs(roll.a) > 1e-12) then drop.a / roll.a else 1.0 - r_inner / R_outer
    "Ratio a_load / a_spool_centre";
  Real velRatio = if noEvent(abs(roll.v) > 1e-12) then drop.v / roll.v else 1.0 - r_inner / R_outer
    "Ratio v_load / v_spool_centre";

  discrete Boolean refusedNormal(start = false, fixed = true);
  discrete Boolean refusedFriction(start = false, fixed = true);
  discrete Boolean refusedEdge(start = false, fixed = true);
  discrete Boolean refusedInventory(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

  // Native 3D visualizers
  Sollab.Visualizers.BoxView tableTop(
    length = x_guide - R_guide + 1.0,
    height = 0.14,
    depth = 0.44,
    centerLocal = {(x_guide - R_guide + 1.0) / 2.0, -0.07, 0.0},
    color = {132, 140, 150},
    x = -1.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView tableEdgeWall(
    length = 0.14,
    height = 3.0,
    depth = 0.44,
    centerLocal = {-0.07, -1.5, 0.0},
    color = {112, 120, 130},
    x = x_guide - R_guide,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.DiskView outerDiskBack(
    radius = R_outer,
    thickness = 0.06,
    zOffset = -0.10,
    color = {186, 104, 62},
    x = roll.frame_b.x,
    y = roll.frame_b.y,
    phi = shaft.phi) if animate;
  Sollab.Visualizers.DiskView outerDiskFront(
    radius = R_outer,
    thickness = 0.06,
    zOffset = 0.10,
    color = {186, 104, 62},
    x = roll.frame_b.x,
    y = roll.frame_b.y,
    phi = shaft.phi) if animate;
  Sollab.Visualizers.DiskView innerCore(
    radius = r_inner,
    thickness = 0.14,
    zOffset = 0.0,
    color = {78, 118, 158},
    x = roll.frame_b.x,
    y = roll.frame_b.y,
    phi = shaft.phi) if animate;
  Sollab.Visualizers.WeightView loadVis(
    width = 0.34,
    height = 0.34,
    depth = 0.24,
    color = {196, 86, 58},
    x = drop.frame_b.x,
    yTop = drop.frame_b.y) if animate;

initial algorithm
  assert(r_inner > 0.0 and r_inner < R_outer, "Require 0 < r_inner < R_outer for lower-tangent rolling spool");
  assert(edgeMargin > 0.0, "Spool starts too close to edge pulley");
  assert(normalForce > 0.0, "Initial normal reaction must be positive");
  assert(frictionMargin >= 0.0, "Initial static rolling friction exceeded");
  assert(woundInventory > 0.0 and woundInventory < L_woundMax, "Initial wound inventory out of bounds");

equation
  connect(floorRail.frame, roll.frame_a);
  connect(roll.frame_b, shaft.frame_a);
  connect(shaft.frame_b, spoolBody.frame_a);
  connect(roll.frame_b, tailMount.frame_a);
  connect(tailMount.frame_b, tail.frame_a);

  connect(roll.flange_a, rolling.flangeT);
  connect(tail.flange_a, winding.flangeT);
  connect(rolling.flangeR, shaft.flange_a);
  connect(winding.flangeR, shaft.flange_a);

  connect(dropRailBase.frame, drop.frame_a);
  connect(drop.frame_b, loadBody.frame_a);

  connect(drop.frame_b, rope.frame_start);
  connect(guide.frame, rope.frame_pulley[1]);
  connect(roll.frame_b, rope.frame_pulley[2]);
  connect(tail.frame_b, rope.frame_end);

  when normalForce <= 0.0 then
    refusedNormal = true;
    if stopOnRefusal then
      terminate("Spool lost floor contact (normalForce <= 0)");
    end if;
  end when;

  when frictionMargin < 0.0 then
    refusedFriction = true;
    if stopOnRefusal then
      terminate("Floor static friction limit exceeded (spool slipped)");
    end if;
  end when;

  when edgeMargin <= 0.0 then
    refusedEdge = true;
    if stopOnRefusal then
      terminate("Spool reached table edge clearance guard");
    end if;
  end when;

  when woundInventory <= 0.0 or woundInventory >= L_woundMax then
    refusedInventory = true;
    if stopOnRefusal then
      terminate("Wound rope inventory exhausted or drum full");
    end if;
  end when;

  when {normalForce <= 0.0, frictionMargin < 0.0, edgeMargin <= 0.0,
        woundInventory <= 0.0 or woundInventory >= L_woundMax} then
    t_refusal = if pre(t_refusal) < 0.0 then time else pre(t_refusal);
  end when;

  assert(stopOnRefusal or not refusedNormal, "Spool lost floor contact (normalForce <= 0)");
  assert(stopOnRefusal or not refusedFriction, "Floor static friction limit exceeded (spool slipped)");
  assert(stopOnRefusal or not refusedEdge, "Spool reached table edge clearance guard");
  assert(stopOnRefusal or not refusedInventory, "Wound rope inventory exhausted or drum full");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 1.0, Interval = 0.002, Tolerance = 1e-10));
end RollingSpoolLowerTangent;
