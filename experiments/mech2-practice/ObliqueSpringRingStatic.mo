model ObliqueSpringRingStatic
  "Static equilibrium and linearization variant of ObliqueSpringRing (Milestone 3 Recipe A/B)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;

  parameter SI.Mass m = 1.5 "Sliding ring mass";
  parameter SI.TranslationalSpringConstant k = 60.0 "Radial spring stiffness";
  parameter SI.Length d = 0.80 "Horizontal distance from wall pin to vertical rod";
  parameter SI.Length L0_spring = 0.80 "Spring natural length";
  parameter SI.Acceleration g = 9.81 "Gravity magnitude";
  parameter SI.Position y_guess = -0.60 "Equilibrium height seed";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0, -g},
    enableAnimation = false);

  PM.Parts.Fixed wallPin(r = {0.0, 0.0});
  PM.Parts.Fixed rodBase(r = {d, 0.0});

  PM.Joints.Prismatic rodSlide(
    r = {0, 1},
    s(start = y_guess, fixed = false),
    v(start = 0.0, fixed = true),
    stateSelect = StateSelect.always,
    animate = false);
  PM.Parts.Body ringBody(m = m, I = 0.0, animate = false);

  PM.Joints.Revolute springPivot(
    phi(start = atan2(y_guess, d), fixed = false),
    animate = false);
  PM.Joints.Prismatic springRail(
    r = {1, 0},
    useFlange = true,
    s(start = sqrt(d^2 + y_guess^2), fixed = false),
    animate = false);
  PM.Joints.Revolute ringPin(
    phi(start = -atan2(y_guess, d), fixed = false),
    animate = false);
  Trans.Spring springK(c = k, s_rel0 = L0_spring);

  SI.Force rodNormalX = -rodSlide.frame_b.fx "Horizontal normal reaction exerted by rod on ring (+x)";

initial equation
  der(rodSlide.v) = 0.0;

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
      Modelica(version = "4.1.0")));
end ObliqueSpringRingStatic;
