model SlidingBeadsOnRotor
  "Two symmetric beads sliding freely outward along a spinning uniform rod in a horizontal plane"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;

  parameter SI.Mass M_rod = 2.4 "Uniform rod mass";
  parameter SI.Mass m_bead = 0.5 "Mass of each sliding bead";
  parameter SI.Length L_rod = 1.6 "Total rod length";
  parameter SI.AngularVelocity w0 = 6.0 "Initial rod angular speed";
  parameter SI.Position r0 = 0.02 "Small symmetric initial bead radial offset from centre (r0 > 0 breaks unstable equilibrium)";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, 0},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  PM.Parts.Fixed pivot(r = {0.0, 0.0});
  PM.Joints.Revolute shaft(
    phi(start = 0.0, fixed = true),
    w(start = w0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.Body rodBody(m = M_rod, I = M_rod * L_rod^2 / 12.0, animate = false);

  // Two opposing smooth radial guides mounted on the rotating rod frame
  PM.Joints.Prismatic railPos(
    r = {1, 0},
    s(start = r0, fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Joints.Prismatic railNeg(
    r = {-1, 0},
    s(start = r0, fixed = true),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.Body beadPos(m = m_bead, I = 0.0, animate = false);
  PM.Parts.Body beadNeg(m = m_bead, I = 0.0, animate = false);

  // Physical invariants and observables
  SI.Inertia I_rod = M_rod * L_rod^2 / 12.0 "Rod moment of inertia about centre";
  SI.Inertia I_total = I_rod + m_bead * (railPos.s^2 + railNeg.s^2) "Instantaneous total axial moment of inertia";
  Real angularMomentum = I_total * shaft.w "Total axial angular momentum (conserved)";
  // Coriolis normal force exerted by rod on beadPos perpendicular to rod (+theta direction)
  SI.Force coriolisForcePos = -beadPos.frame_a.fx * sin(shaft.phi) + beadPos.frame_a.fy * cos(shaft.phi)
    "Perpendicular reaction force from rod on positive-side bead";
  discrete Boolean reachedEnds(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

  // Native 3D visualizers
  Sollab.Visualizers.BoxView rodVis(
    length = L_rod,
    height = 0.05,
    depth = 0.05,
    centerLocal = {0.0, 0.0, 0.0},
    color = {96, 118, 146},
    x = 0.0,
    y = 0.0,
    phi = shaft.phi) if animate;
  Sollab.Visualizers.DiskView pivotVis(
    radius = 0.05,
    thickness = 0.12,
    zOffset = 0.0,
    color = {64, 72, 84},
    hubColor = {64, 72, 84},
    spokeColor = {220, 224, 232},
    x = 0.0,
    y = 0.0,
    phi = shaft.phi) if animate;
  Sollab.Visualizers.DiskView beadPosVis(
    radius = 0.065,
    thickness = 0.10,
    zOffset = 0.0,
    color = {204, 86, 56},
    hubColor = {204, 86, 56},
    spokeColor = {245, 245, 245},
    x = beadPos.frame_a.x,
    y = beadPos.frame_a.y,
    phi = shaft.phi) if animate;
  Sollab.Visualizers.DiskView beadNegVis(
    radius = 0.065,
    thickness = 0.10,
    zOffset = 0.0,
    color = {204, 86, 56},
    hubColor = {204, 86, 56},
    spokeColor = {245, 245, 245},
    x = beadNeg.frame_a.x,
    y = beadNeg.frame_a.y,
    phi = shaft.phi) if animate;

initial algorithm
  assert(r0 > 0.0 and r0 < L_rod / 2.0, "Require 0 < r0 < L_rod/2");

equation
  connect(pivot.frame, shaft.frame_a);
  connect(shaft.frame_b, rodBody.frame_a);
  connect(shaft.frame_b, railPos.frame_a);
  connect(shaft.frame_b, railNeg.frame_a);
  connect(railPos.frame_b, beadPos.frame_a);
  connect(railNeg.frame_b, beadNeg.frame_a);

equation
  when {railPos.s >= L_rod / 2.0, railNeg.s >= L_rod / 2.0} then
    reachedEnds = true;
    t_refusal = if pre(t_refusal) < 0.0 then time else pre(t_refusal);
    terminate("Beads reached the ends of the rod (r = L/2)");
  end when;

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.001, Tolerance = 1e-10));
end SlidingBeadsOnRotor;
