within;
model SpringRider "A spring cart with a rider on a level, idealized long deck"
  import SI = Modelica.Units.SI;
  import P = PlanarMechanics;

  parameter SI.Length amplitude(min = 0) = 0.60 "Spring extension at release";
  parameter SI.Mass cartMass = 4;
  parameter SI.Mass riderMass = 1.5;
  parameter SI.TranslationalSpringConstant k = 24;
  parameter SI.Acceleration g = 9.81;
  parameter Real muStatic = 0.28;
  parameter Real muKinetic = 0.18;
  parameter Boolean animate = true annotation(Evaluate = true);
  final parameter SI.Length restLength = 1.4;
  final parameter SI.Length deckLength = 1.8 "Schematic display width";

  inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, enableAnimation = animate,
    animateWorld = false, animateGravity = false);
  P.Parts.Fixed ground;
  P.Parts.Fixed wall(r = {-restLength - deckLength/2, 0});
  P.Joints.Prismatic cartGuide(r = {1, 0}, animate = false,
    s(start = amplitude, fixed = true), v(start = 0, fixed = true));
  P.Parts.Body cart(m = cartMass, I = 0, animate = false);
  P.Parts.FixedTranslation springMount(r = {-deckLength/2, 0}, animate = false);
  P.Parts.Spring spring(c_x = k, c_y = 0, c_phi = 0, s_relx0 = restLength, animate = false);
  P.Parts.FixedTranslation deck(r = {0, 0.24}, animate = false);
  P.Joints.Prismatic riderGuide(r = {1, 0}, useFlange = true, animate = false,
    s(start = 0, fixed = true), v(start = 0, fixed = true));
  P.Parts.Body rider(m = riderMass, I = 0, animate = false);
  Modelica.Mechanics.Translational.Components.Brake contact(useSupport = true,
    fn_max = riderMass*g, mu_pos = [0, muKinetic; 1, muKinetic], cgeo = 1,
    peak = muStatic/muKinetic);

  Sollab.Visualizers.BoxView cartView(x = cart.r[1], y = cart.r[2], phi = cart.phi,
    length = deckLength, height = 0.22, color = {46, 106, 156}) if animate;
  Sollab.Visualizers.BoxView riderView(x = rider.r[1], y = rider.r[2], phi = rider.phi,
    length = 0.30, height = 0.26, color = {194, 113, 51}) if animate;
  Sollab.Visualizers.SpringView springView(A = {wall.frame.x, wall.frame.y, 0},
    B = {springMount.frame_b.x, springMount.frame_b.y, 0}) if animate;

  output SI.Position extension = cartGuide.s;
  output SI.Velocity cartVelocity = cart.v[1];
  output SI.Velocity riderVelocity = rider.v[1];
  output SI.Acceleration cartAcceleration = cart.a[1];
  output SI.Acceleration riderAcceleration = rider.a[1];
  output SI.Position relativePosition = riderGuide.s "Rider minus cart";
  output SI.Velocity relativeVelocity = riderGuide.v;
  output SI.Force springForce = -spring.frame_b.fx "Spring on cart, right positive";
  output SI.Force riderFriction = -contact.f "Cart on rider, right positive";
  output SI.Force riderNormal = -riderGuide.frame_b.fy;
  output SI.Force staticReserve = muStatic*riderNormal -
    abs(riderMass*springForce/(cartMass + riderMass));
  output Integer frictionMode = contact.mode;
  output SI.Power frictionLossPower = -riderFriction*relativeVelocity;
  output SI.Energy energy = (cartMass*cartVelocity^2 + riderMass*riderVelocity^2 + k*extension^2)/2;
equation
  connect(ground.frame, cartGuide.frame_a);
  connect(cartGuide.frame_b, cart.frame_a);
  connect(cartGuide.frame_b, springMount.frame_a);
  connect(wall.frame, spring.frame_a);
  connect(spring.frame_b, springMount.frame_b);
  connect(cartGuide.frame_b, deck.frame_a);
  connect(deck.frame_b, riderGuide.frame_a);
  connect(riderGuide.frame_b, rider.frame_a);
  connect(riderGuide.flange_a, contact.flange_a);
  connect(riderGuide.support, contact.support);
  contact.f_normalized = riderNormal/contact.fn_max;
  assert(riderNormal > 0, "Rider requires compressive contact.");

  annotation(experiment(StopTime = 3.1, Interval = 0.001, Tolerance = 1e-11),
    uses(Modelica(version = "4.1.0"), PlanarMechanics(version = "1.7.0"),
      Sollab(version = "0.1.0")));
end SpringRider;
