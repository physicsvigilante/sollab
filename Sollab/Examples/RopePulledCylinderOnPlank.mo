within Sollab.Examples;
model RopePulledCylinderOnPlank
  "CS2: Rolling/slipping cylinder on a freely moving plank, pulled by a horizontal rope over a fixed pulley"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;
  import Rot = Modelica.Mechanics.Rotational.Components;
  import Heat = Modelica.Thermal.HeatTransfer.Components;

  // --- Physical & geometric parameters (CS2 spec) ---
  parameter SI.Length L_p(min = 0.2) = 2.0 "Plank length";
  parameter SI.Length t_p(min = 0.01) = 0.05 "Plank thickness";
  parameter SI.Radius R(min = 0.01) = 0.10 "Cylinder outer radius";
  parameter SI.Position x_pulley = 2.0 "Fixed pulley center world x";
  parameter SI.Radius r_p(min = 0.005) = 0.05 "Fixed pulley radius";
  parameter SI.Mass M_p(min = 1e-3) = 3.0 "Plank mass";
  parameter SI.Mass m_c(min = 1e-3) = 2.0 "Cylinder mass";
  parameter Real inertiaFactor(min = 1e-3) = 0.5 "Dimensionless inertia J/(m_c*R^2) (0.5 = uniform solid cylinder)";
  parameter SI.Mass m_h(min = 1e-3) = 1.0 "Hanging mass";
  parameter Real mu_s(min = 0.0) = 0.30 "Static friction coefficient at cylinder-plank contact";
  parameter Real mu_k(min = 1e-6) = 0.25 "Kinetic friction coefficient at cylinder-plank contact";
  parameter SI.Position x_p0 = 0.0 "Initial plank center world x";
  parameter SI.Velocity v_p0 = -1.0 "Initial plank horizontal velocity";
  parameter SI.Position s0 = -0.6 "Initial cylinder relative position on plank (x_c(0) - x_p(0))";
  parameter SI.Velocity v_c0 = 0.0 "Initial cylinder axle horizontal velocity";
  parameter SI.AngularVelocity omega0 = 0.0 "Initial cylinder angular velocity (+CCW)";
  parameter SI.Length L_vert0(min = 0.05) = 1.00 "Initial vertical rope length below pulley center height";
  parameter SI.Acceleration g(min = 1e-3) = 9.81 "Gravity magnitude";

  parameter SI.HeatCapacity C_th(min = 1e-3) = 1.0 "Ideal calorimeter heat capacity for friction heat ledger";
  parameter SI.Temperature T0 = 293.15 "Reference calorimeter temperature";

  parameter Boolean stopOnRefusal = true
    "true: cleanly terminate() on domain refusal; false: fail-closed assert"
    annotation(Evaluate = true);
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);
  parameter Boolean animateKinematicSpin = false "Opt-in visual-only pulley marker spin" annotation(Evaluate = true);

  // --- Derived geometric quantities ---
  final parameter Integer sRoute[1] = {-1} annotation(Evaluate = true);
  final parameter SI.Position y_axle = t_p + R "Cylinder axle world y";
  final parameter SI.Position y_pulley = t_p + R - r_p "Pulley center world y (top tangent at axle height)";
  final parameter SI.Position x_h = x_pulley + r_p "Vertical guide world x directly below pulley right tangent";
  final parameter SI.Position y_h0 = y_pulley - L_vert0 "Initial hanging-mass world y";
  final parameter SI.Inertia J_cyl = inertiaFactor * m_c * R * R "Cylinder moment of inertia";
  final parameter SI.Force N_const = m_c * g "Constant cylinder-plank normal force (horizontal rope)";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0.0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // --- Native 2-D PlanarMechanics frame tree: floor -> plank COM -> cylinder axle -> spinning cylinder ---
  PM.Parts.Fixed floorBase(r = {0.0, t_p / 2.0}, phi = 0.0);
  PM.Joints.Prismatic plankRail(
    r = {1.0, 0.0},
    useFlange = false,
    stateSelect = StateSelect.always,
    s(start = x_p0, fixed = true),
    v(start = v_p0, fixed = true),
    animate = false);
  PM.Parts.Body plankBody(m = M_p, I = 0.0, animate = false);
  PM.Parts.FixedTranslation axleElevation(r = {0.0, t_p / 2.0 + R}, animate = false);
  PM.Joints.Prismatic cylRail(
    r = {1.0, 0.0},
    useFlange = true,
    stateSelect = StateSelect.prefer,
    s(start = s0, fixed = true),
    v(start = v_c0 - v_p0, fixed = true),
    animate = false);
  PM.Joints.Revolute cylSpin(
    useFlange = true,
    stateSelect = StateSelect.prefer,
    phi(start = 0.0, fixed = true),
    w(start = omega0, fixed = true),
    animate = false);
  PM.Parts.Body cylBody(m = m_c, I = J_cyl, animate = false);

  // --- Fixed pulley and hanging mass on vertical guide ---
  PM.Parts.Fixed pulleyMount(r = {x_pulley, y_pulley}, phi = 0.0);
  PM.Parts.Fixed hangBase(r = {x_h, 0.0}, phi = 0.0);
  PM.Joints.Prismatic hangRail(
    r = {0.0, 1.0},
    s(start = y_h0, fixed = true),
    v(start = 0.0, fixed = false),
    animate = false);
  PM.Parts.Body hangMass(m = m_h, I = 0.0, animate = false);

  // --- Phase 2A 1-D rolling/slip contact chain bridged to 2-D PlanarMechanics joints ---
  // cylRail.s = x_c - x_p (already relative to plank), so contactMap.flangeT.s = (x_c - x_p) + R*phi,
  // contact.v = v_c - v_p + R*omega = u (material contact point velocity relative to plank).
  Rot.IdealGearR2T contactMap(ratio = 1.0 / R, useSupportT = true);
  Trans.SupportFriction contact(
    f_pos = [0.0, mu_k * N_const; 1.0, mu_k * N_const],
    peak = mu_s / mu_k,
    useSupport = false,
    useHeatPort = true);
  Heat.HeatCapacitor calorimeter(C = C_th, T(start = T0, fixed = true));

  // --- Existing Sollab.Ropes.PlanarRope (axle center -> fixed pulley CW -> hanging mass) ---
  Sollab.Ropes.PlanarRope rope(
    nPulleys = 1,
    R = {r_p},
    s = sRoute,
    stopAtDomainBoundary = stopOnRefusal,
    checkTaut = true,
    ropeRadius = 0.008,
    sheaveThickness = 0.035,
    animate = animate,
    animateKinematicSpin = animateKinematicSpin);

  // --- Native 3D visualizers (zero physical load, removed when animate = false) ---
  Sollab.Visualizers.BoxView floorVis(
    length = 8.0,
    height = 0.05,
    depth = 0.36,
    centerLocal = {0.0, -0.025, -0.02},
    color = {205, 212, 220},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView plankVis(
    length = L_p,
    height = t_p,
    depth = 0.24,
    centerLocal = {0.0, 0.0, 0.0},
    color = {92, 110, 130},
    x = plankRail.frame_b.x,
    y = plankRail.frame_b.y,
    phi = 0.0) if animate;
  Sollab.Visualizers.DiskView cylVis(
    radius = R,
    thickness = 0.18,
    color = {196, 102, 58},
    spokeColor = {246, 248, 252},
    x = cylRail.frame_b.x,
    y = y_axle,
    phi = cylSpin.phi) if animate;
  Sollab.Visualizers.RodView pulleyPostVis(
    radius = 0.012,
    color = {82, 96, 112},
    A = {x_pulley, -0.025, -0.03},
    B = {x_pulley, y_pulley, -0.03}) if animate;
  Sollab.Visualizers.WeightView hangWeightVis(
    width = 0.16,
    height = 0.16,
    depth = 0.14,
    color = {58, 120, 182},
    x = hangMass.frame_a.x,
    yTop = hangMass.frame_a.y) if animate;

  // --- Required physical observables ---
  SI.Position x_p = plankRail.s "Plank center world x";
  SI.Velocity v_p = plankRail.v "Plank horizontal velocity";
  SI.Position x_c = cylRail.frame_b.x "Cylinder axle world x";
  SI.Velocity v_c = cylBody.v[1] "Cylinder axle horizontal velocity";
  SI.Position s = cylRail.s "Cylinder relative position on plank (x_c - x_p)";
  SI.Angle phi_c = cylSpin.phi "Cylinder rotation angle (+CCW)";
  SI.AngularVelocity omega = cylSpin.w "Cylinder angular velocity (+CCW)";
  SI.Velocity u = contact.v "Slip velocity of cylinder material contact point relative to plank (v_c + R*omega - v_p)";
  SI.Force f_friction = -contact.f "Signed friction force acting on cylinder at contact point along +x";
  Integer frictionMode = contact.mode "Friction mode (-1=backward slip, 0=pure rolling/stuck, 1=forward slip)";
  Boolean isLocked = contact.locked "True when contact is locked (pure rolling)";
  SI.Force T = rope.T "Rope tension";
  SI.Force N = -cylRail.frame_b.fy "Normal force exerted by plank on cylinder";
  SI.Force N_floor = -plankRail.frame_b.fy "Normal force exerted by floor on plank";
  SI.Position y_h = hangRail.s "Hanging mass height y_h";
  SI.Velocity v_h = hangRail.v "Hanging mass vertical velocity";
  SI.Energy kineticEnergy =
      0.5 * M_p * v_p ^ 2
    + 0.5 * m_c * v_c ^ 2
    + 0.5 * J_cyl * omega ^ 2
    + 0.5 * m_h * v_h ^ 2;
  SI.Energy potentialEnergyGravity =
      M_p * g * plankBody.r[2]
    + m_c * g * cylBody.r[2]
    + m_h * g * y_h;
  SI.Energy dissipatedHeat = C_th * (calorimeter.T - T0) "Cumulative friction heat dissipated";
  SI.Energy energyBudget = kineticEnergy + potentialEnergyGravity + dissipatedHeat
    "Total mechanical energy + cumulative friction heat";
  SI.Momentum totalHorizontalMomentum = M_p * v_p + m_c * v_c "Total horizontal momentum of plank + cylinder";
  SI.Impulse ropeHorizontalImpulse(start = 0.0, fixed = true) "Cumulative horizontal impulse delivered by rope";
  SI.Length L_rope = rope.L_total "Total geometric rope length";
  SI.Length L_rope_drift = rope.L_total - rope.L0 "Rope geometric length drift";

  // --- Event & refusal latches ---
  discrete SI.Time t_roll(start = -1.0, fixed = true) "First slip-to-roll transition time (-1 if not reached)";
  discrete SI.Time t_reslip(start = -1.0, fixed = true) "First post-roll re-slip time (-1 if not reached)";
  discrete Boolean refusedEdge(start = false, fixed = true);
  discrete Boolean refusedNormal(start = false, fixed = true);
  discrete Boolean refusedSlack(start = false, fixed = true);
  discrete Boolean refusedStation(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

initial equation
  assert(mu_s >= mu_k, "RopePulledCylinderOnPlank: mu_s must be >= mu_k");
  assert(abs(s0) <= L_p / 2.0,
    "RopePulledCylinderOnPlank: initial contact point s0 lies outside plank [-L_p/2, L_p/2]");
  assert(x_pulley - (x_p0 + s0) > rope.minLegLength,
    "RopePulledCylinderOnPlank: initial cylinder axle must stay strictly behind pulley");
  assert(N > 0.0,
    "RopePulledCylinderOnPlank: initial normal force N must be strictly positive");

equation
  // 2-D PlanarMechanics frame tree
  connect(floorBase.frame, plankRail.frame_a);
  connect(plankRail.frame_b, plankBody.frame_a);
  connect(plankRail.frame_b, axleElevation.frame_a);
  connect(axleElevation.frame_b, cylRail.frame_a);
  connect(cylRail.frame_b, cylSpin.frame_a);
  connect(cylSpin.frame_b, cylBody.frame_a);

  // Fixed pulley + vertical hanging mass
  connect(hangBase.frame, hangRail.frame_a);
  connect(hangRail.frame_b, hangMass.frame_a);

  // 1-D rolling/slip contact chain bridged to 2-D joints
  connect(cylSpin.flange_a, contactMap.flangeR);
  connect(cylRail.flange_a, contactMap.supportT);
  connect(contactMap.flangeT, contact.flange_a);
  connect(contact.heatPort, calorimeter.port);

  // Rope routing: cylinder axle -> pulley (CW) -> hanging mass
  connect(cylRail.frame_b, rope.frame_start);
  connect(pulleyMount.frame, rope.frame_pulley[1]);
  connect(hangMass.frame_a, rope.frame_end);

  // Diagnostic horizontal rope impulse integrator
  der(ropeHorizontalImpulse) = -rope.frame_start.fx;

  // Slip-to-roll and re-slip event latches
  when frictionMode == 0 and time > 0.0 then
    t_roll = if pre(t_roll) < 0.0 then time else pre(t_roll);
  end when;
  when pre(t_roll) >= 0.0 and frictionMode <> 0 then
    t_reslip = if pre(t_reslip) < 0.0 then time else pre(t_reslip);
  end when;

  // Runtime admissibility & refusal guards
  when {s >= L_p / 2.0, s <= -L_p / 2.0} then
    refusedEdge = true;
    if stopOnRefusal then
      terminate("RopePulledCylinderOnPlank: Refusal - cylinder contact point reached finite plank edge (s="
        + String(s) + " m, limit=+/-" + String(L_p / 2.0) + " m)");
    end if;
  end when;
  assert(stopOnRefusal or not refusedEdge,
    "RopePulledCylinderOnPlank: Refusal - cylinder contact point exited finite plank [-L_p/2, L_p/2]");

  when N <= 0.0 then
    refusedNormal = true;
    if stopOnRefusal then
      terminate("RopePulledCylinderOnPlank: Refusal - normal force reached zero (lift-off, N=" + String(N) + " N)");
    end if;
  end when;
  assert(stopOnRefusal or not refusedNormal,
    "RopePulledCylinderOnPlank: Refusal - normal force became non-positive (N=" + String(N) + " N)");

  when T <= 0.0 then
    refusedSlack = true;
  end when;

  when x_pulley - x_c <= rope.minLegLength then
    refusedStation = true;
    if stopOnRefusal then
      terminate("RopePulledCylinderOnPlank: Refusal - cylinder axle reached pulley station");
    end if;
  end when;
  assert(stopOnRefusal or not refusedStation,
    "RopePulledCylinderOnPlank: Refusal - cylinder axle reached or passed pulley station");

  when {s >= L_p / 2.0, s <= -L_p / 2.0, N <= 0.0, T <= 0.0, x_pulley - x_c <= rope.minLegLength} then
    t_refusal = if pre(t_refusal) < 0.0 then time else pre(t_refusal);
  end when;

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.001, Tolerance = 1e-11),
    Documentation(info = "<html>
<p>Phase 2B composition-seam model CS2: rolling/slipping solid cylinder on a freely moving
finite plank, pulled at its axle by a horizontal <code>PlanarRope</code> over a fixed pulley
to a hanging mass.</p>
<p>Carries the Phase 2A 1-D rolling/slip contact chain (<code>IdealGearR2T(ratio = 1/R, useSupportT = true)</code>
+ <code>SupportFriction</code>) directly into a 2-D <code>PlanarMechanics</code> frame tree
(<code>plankRail</code> -> <code>cylRail</code> -> <code>cylSpin</code> -> <code>cylBody</code>)
with zero hand-written equations of motion.</p>
</html>"));
end RopePulledCylinderOnPlank;
