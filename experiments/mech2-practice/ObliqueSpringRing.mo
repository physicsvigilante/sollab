model ObliqueSpringRing
  "Smooth ring on a fixed vertical rod attached to a wall pin by a rotating radial spring"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;

  parameter SI.Mass m = 1.5 "Sliding ring mass";
  parameter SI.TranslationalSpringConstant k = 60.0 "Radial spring stiffness";
  parameter SI.Length d = 0.80 "Horizontal distance from wall pin to vertical rod";
  parameter SI.Length L0_spring = 0.80 "Spring natural length";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter SI.Position y0 = 0.60 "Initial ring height above wall pin (y0/d = 3/4 => 37 deg)";
  parameter SI.Velocity vy0 = 0.0 "Initial ring vertical velocity";
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  PM.Parts.Fixed wallPin(r = {0.0, 0.0});
  PM.Parts.Fixed rodBase(r = {d, 0.0});

  // Ring slides vertically on smooth rod at x = d
  PM.Joints.Prismatic rodSlide(
    r = {0, 1},
    s(start = y0, fixed = true),
    v(start = vy0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.Body ringBody(m = m, I = 0.0, animate = false);

  // Rotating radial spring closed loop (Cookbook section 2): Revolute + Prismatic(useFlange=true) + Revolute
  PM.Joints.Revolute springPivot(
    phi(start = atan2(y0, d), fixed = false),
    animate = false);
  PM.Joints.Prismatic springRail(
    r = {1, 0},
    useFlange = true,
    s(start = sqrt(d^2 + y0^2), fixed = false),
    animate = false);
  PM.Joints.Revolute ringPin(
    phi(start = -atan2(y0, d), fixed = false),
    animate = false);
  Trans.Spring springK(c = k, s_rel0 = L0_spring);

  // Observables
  SI.Position y = rodSlide.s "Ring vertical coordinate relative to wall pin";
  SI.Velocity vy = rodSlide.v "Ring vertical velocity";
  SI.Length springLength = springRail.s "Instantaneous radial spring length";
  SI.Force springTension = springK.f "Signed radial spring tension (>0 stretched, <0 compressed)";
  SI.Force rodNormalX = -rodSlide.frame_b.fx "Horizontal normal force exerted by vertical rod on ring (+x)";

  // Native 3D visualizers
  Sollab.Visualizers.BoxView wallVis(
    length = 0.14,
    height = 2.4,
    depth = 0.36,
    centerLocal = {-0.07, 0.0, 0.0},
    color = {106, 114, 126},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.RodView guideRodVis(
    radius = 0.018,
    color = {120, 132, 148},
    A = {d, -1.2, 0.0},
    B = {d, 1.2, 0.0}) if animate;
  Sollab.Visualizers.SpringView springVis(
    coilRadius = 0.048,
    wireRadius = 0.011,
    windings = 10,
    color = {46, 138, 92},
    A = {0.0, 0.0, 0.0},
    B = {ringBody.frame_a.x, ringBody.frame_a.y, 0.0}) if animate;
  Sollab.Visualizers.DiskView ringVis(
    radius = 0.065,
    thickness = 0.10,
    zOffset = 0.0,
    color = {198, 86, 56},
    hubColor = {60, 68, 80},
    spokeColor = {198, 86, 56},
    x = ringBody.frame_a.x,
    y = ringBody.frame_a.y,
    phi = 0.0) if animate;

equation
  connect(rodBase.frame, rodSlide.frame_a);
  connect(rodSlide.frame_b, ringBody.frame_a);

  connect(wallPin.frame, springPivot.frame_a);
  connect(springPivot.frame_b, springRail.frame_a);
  connect(springRail.frame_b, ringPin.frame_a);
  connect(ringPin.frame_b, ringBody.frame_a);

  connect(springRail.support, springK.flange_a);
  connect(springRail.flange_a, springK.flange_b);

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.001, Tolerance = 1e-10));
end ObliqueSpringRing;
