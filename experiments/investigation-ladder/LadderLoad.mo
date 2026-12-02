within;
model LadderLoad "Admissibility of an arrested ladder at a fixed load station"
  import P = PlanarMechanics;
  import SI = Modelica.Units.SI;
  import Modelica.Constants.pi;

  parameter SI.Length L = 4.8;
  parameter SI.Mass ladderMass = 24;
  parameter SI.Mass loadMass = 16;
  parameter SI.Angle theta = 0.9272952180016122 "Acute angle above the floor";
  parameter SI.Acceleration g = 9.81;
  parameter Real mu_s(min = 0) = 0.32;
  parameter SI.Length station = 1.2 "Distance from the foot along the ladder";
  parameter Boolean animate = true annotation(Evaluate = true);
  parameter Real heightSeedSign = 1 "Initialization seed only" annotation(Dialog(tab = "Advanced"));
  final parameter SI.Length footX = L*cos(theta);
  final parameter SI.Angle bearingSeed = heightSeedSign*(pi - theta);
  final parameter SI.Position topSeed = heightSeedSign*L*sin(theta);
  final parameter SI.Force forceTol = 1e-9 "Roundoff allowance at static equality";

  inner P.PlanarWorld planarWorld(constantGravity = {0, -g}, defaultN_to_m = 230,
    enableAnimation = animate, animateWorld = false, animateGravity = false);
  P.Parts.Fixed floorAnchor(r = {footX, 0}), wallAnchor;
  P.Joints.Revolute floorPin(phi(start = bearingSeed, fixed = false), animate = false),
    topPin(phi(start = bearingSeed, fixed = false), animate = false);
  P.Joints.Prismatic wallRail(r = {0, 1}, s(start = topSeed, fixed = false), animate = false);
  P.Parts.FixedTranslation toCentre(r = {L/2, 0}, animate = false),
    toTop(r = {L, 0}, animate = false), toLoad(r = {station, 0}, animate = false);
  // The compiler can use either body's angle as the closed loop's iteration variable.
  P.Parts.Body ladder(m = ladderMass, I = ladderMass*L^2/12,
    phi(start = bearingSeed), animate = false),
    payload(m = loadMass, I = 0, phi(start = bearingSeed), animate = false);

  Sollab.Visualizers.RodView ladderView(A = {floorPin.frame_b.x, floorPin.frame_b.y, 0},
    B = {topPin.frame_b.x, topPin.frame_b.y, 0}, radius = 0.045) if animate;
  Sollab.Visualizers.DiskView loadView(x = payload.r[1], y = payload.r[2], radius = 0.115,
    thickness = 0.10, showSpoke = false, color = {190, 110, 42}) if animate;
  Sollab.Visualizers.BoxView floorView(x = L/2, y = -0.07, length = L, height = 0.14) if animate;
  Sollab.Visualizers.BoxView wallView(x = -0.07, y = L/2, phi = pi/2, length = L,
    height = 0.14) if animate;
  Modelica.Mechanics.MultiBody.Visualizers.Advanced.Vector floorNormalArrow(
    r = {floorPin.frame_b.x, floorPin.frame_b.y, 0.12},
    coordinates = {0, floorNormal, 0}/planarWorld.defaultN_to_m,
    color = {30, 145, 90}, quantity = Modelica.Mechanics.MultiBody.Types.VectorQuantity.Force) if animate;
  Modelica.Mechanics.MultiBody.Visualizers.Advanced.Vector frictionArrow(
    r = {floorPin.frame_b.x, floorPin.frame_b.y, 0.12},
    coordinates = {floorFriction, 0, 0}/planarWorld.defaultN_to_m,
    color = {206, 96, 22}, quantity = Modelica.Mechanics.MultiBody.Types.VectorQuantity.Force) if animate;
  Modelica.Mechanics.MultiBody.Visualizers.Advanced.Vector wallNormalArrow(
    r = {topPin.frame_b.x, topPin.frame_b.y, 0.12},
    coordinates = {wallNormal, 0, 0}/planarWorld.defaultN_to_m,
    color = {38, 101, 182}, quantity = Modelica.Mechanics.MultiBody.Types.VectorQuantity.Force) if animate;

  output SI.Force floorNormal = -floorPin.frame_b.fy;
  output SI.Force floorFriction = -floorPin.frame_b.fx "Force on the ladder, positive away from the wall";
  output SI.Force wallNormal = -topPin.frame_b.fx;
  output SI.Force frictionReserve = mu_s*floorNormal - abs(floorFriction);
  output SI.Power floorPower = floorFriction*der(floorPin.frame_b.x) +
    floorNormal*der(floorPin.frame_b.y) - floorPin.frame_b.t*der(floorPin.frame_b.phi);
  output SI.Power wallPower = wallNormal*der(topPin.frame_b.x) -
    topPin.frame_b.fy*der(topPin.frame_b.y) - topPin.frame_b.t*der(topPin.frame_b.phi);
  output SI.Power payloadMountPower = -toLoad.frame_b.fx*der(toLoad.frame_b.x) -
    toLoad.frame_b.fy*der(toLoad.frame_b.y) - toLoad.frame_b.t*der(toLoad.frame_b.phi);
  output SI.Power ladderPower = floorPower + wallPower - payloadMountPower - ladderMass*g*ladder.v[2];
  output SI.Power payloadPower = payloadMountPower - loadMass*g*payload.v[2];
  output Integer refusal(start = 0, fixed = true) "0 holds, 1 friction, 2 wall, 3 floor";
initial equation
  assert(L > 0 and ladderMass > 0 and loadMass > 0 and g > 0 and mu_s >= 0,
    "Ladder requires positive length, masses and gravity, and nonnegative friction.");
  assert(theta > 0 and theta < pi/2 and station >= 0 and station <= L,
    "Ladder requires an acute angle and a load station on the ladder.");
  assert(topPin.frame_b.y > floorPin.frame_b.y, "Ladder pose refused: top is below the floor.");
equation
  connect(floorAnchor.frame, floorPin.frame_a);
  connect(floorPin.frame_b, toCentre.frame_a);
  connect(floorPin.frame_b, toTop.frame_a);
  connect(floorPin.frame_b, toLoad.frame_a);
  connect(toCentre.frame_b, ladder.frame_a);
  connect(toLoad.frame_b, payload.frame_a);
  connect(wallAnchor.frame, wallRail.frame_a);
  connect(wallRail.frame_b, topPin.frame_a);
  connect(topPin.frame_b, toTop.frame_b);

  when {initial(), frictionReserve < -forceTol, wallNormal < -forceTol, floorNormal < -forceTol} then
    refusal = if wallNormal < -forceTol then 2 else if floorNormal < -forceTol then 3
      else if frictionReserve < -forceTol then 1 else 0;
    if refusal == 1 then
      terminate("Ladder refused: floor friction exhausted");
    elseif refusal == 2 then
      terminate("Ladder refused: wall would pull");
    elseif refusal == 3 then
      terminate("Ladder refused: floor would pull");
    end if;
  end when;
  annotation(experiment(StopTime = 0.2, Interval = 0.005, Tolerance = 1e-10),
    uses(Modelica(version = "4.1.0"), PlanarMechanics(version = "1.7.0"),
      Sollab(version = "0.1.0")));
end LadderLoad;
