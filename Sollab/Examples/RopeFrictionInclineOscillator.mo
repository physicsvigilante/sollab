within Sollab.Examples;
model RopeFrictionInclineOscillator
  "CS1a: Rope-coupled Coulomb oscillator on a rough incline (rope parallel to incline, constant normal load)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;
  import Heat = Modelica.Thermal.HeatTransfer.Components;

  // --- Physical & geometric parameters (CS1a spec) ---
  parameter SI.Angle theta = Modelica.Constants.pi / 6.0 "Incline angle above +x (30 deg)";
  parameter SI.Length h(min = 1e-3) = 0.10 "Perpendicular height of block COM/attachment P above incline surface";
  parameter SI.Position s_C(min = 0.1) = 2.5 "Pulley center station along incline";
  parameter SI.Radius r_p(min = 1e-3) = 0.05 "Fixed pulley radius";
  parameter SI.Mass m_block(min = 1e-3) = 2.0 "Block mass";
  parameter SI.Mass M_hang(min = 1e-3) = 2.0 "Hanging mass";
  parameter SI.TranslationalSpringConstant k_spring(min = 0.0) = 40.0 "Spring stiffness along e_s";
  parameter SI.Length s_free(min = 0.0) = 1.0 "Spring natural length";
  parameter Real mu_s(min = 0.0) = 0.12 "Static friction coefficient";
  parameter Real mu_k(min = 1e-6) = 0.10 "Kinetic friction coefficient (velocity-independent)";
  parameter SI.Position s0 = 0.85 "Initial block position along incline";
  parameter SI.Velocity v0 = 0.0 "Initial block velocity along incline";
  parameter SI.Length L_vert0(min = 0.05) = 1.00 "Initial vertical rope length below pulley center height";
  parameter SI.Acceleration g(min = 1e-3) = 9.81 "Gravity magnitude";

  parameter SI.HeatCapacity C_th(min = 1e-3) = 1.0 "Ideal calorimeter heat capacity for friction heat ledger";
  parameter SI.Temperature T0 = 293.15 "Reference calorimeter temperature";

  // --- Display parameters (visualization only) ---
  parameter SI.Length blockLength(min = 0.02) = 0.24 "Visual block length along incline";
  parameter SI.Length blockDepth(min = 0.02) = 0.18 "Visual block out-of-plane depth";
  parameter SI.Length rampThickness(min = 0.01) = 0.08 "Visual incline plate thickness";
  parameter SI.Length pulleyClearance(min = 0.01) = 0.10 "Visual clearance between ramp end and pulley";

  parameter Boolean stopOnRefusal = true
    "true: cleanly terminate() on domain refusal; false: fail-closed assert"
    annotation(Evaluate = true);
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);
  parameter Boolean animateKinematicSpin = false "Opt-in visual-only pulley marker spin" annotation(Evaluate = true);

  // --- Derived geometric quantities ---
  final parameter Integer sRoute[1] = {-1} annotation(Evaluate = true);
  final parameter SI.Position pC_3d[3] = Sollab.Geometry.framePoint(0.0, 0.0, theta, {s_C, h - r_p, 0.0});
  final parameter SI.Position pC[2] = pC_3d[1:2] "Pulley center world coordinates";
  final parameter SI.Position x_M = pC[1] + r_p "Vertical guide x coordinate directly below pulley right tangent";
  final parameter SI.Position y_M0 = pC[2] - L_vert0 "Initial hanging-mass world y";
  final parameter SI.Force N_const = m_block * g * cos(theta) "Constant normal reaction magnitude on rough incline";
  final parameter SI.Length supportLength = s_C - r_p - pulleyClearance "Visual ramp length clearing pulley";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0.0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // --- Native PlanarMechanics frame tree: incline, block, pulley, hanging mass ---
  PM.Parts.Fixed inclineBase(r = {0.0, 0.0}, phi = theta);
  PM.Parts.FixedTranslation inclineDatum(r = {0.0, h}, animate = false);
  PM.Joints.Prismatic inclineRail(
    r = {1.0, 0.0},
    useFlange = true,
    stateSelect = StateSelect.prefer,
    s(start = s0, fixed = true),
    v(start = v0, fixed = true),
    animate = false);
  PM.Parts.Body blockMass(m = m_block, I = 0.0, animate = false);
  PM.Parts.FixedTranslation pulleyMount(r = {s_C, h - r_p}, animate = false);

  PM.Parts.Fixed hangBase(r = {x_M, 0.0});
  PM.Joints.Prismatic hangRail(
    r = {0.0, 1.0},
    s(start = y_M0, fixed = true),
    v(start = 0.0, fixed = false),
    animate = false);
  PM.Parts.Body hangMass(m = M_hang, I = 0.0, animate = false);

  // --- 1-D MSL translational spring + constant-load Coulomb friction + calorimeter ---
  Trans.Spring inclineSpring(c = k_spring, s_rel0 = s_free);
  Trans.SupportFriction friction(
    f_pos = [0.0, mu_k * N_const; 1.0, mu_k * N_const],
    peak = mu_s / mu_k,
    useSupport = true,
    useHeatPort = true);
  Heat.HeatCapacitor calorimeter(C = C_th, T(start = T0, fixed = true));

  // --- Existing Sollab.Ropes.PlanarRope (clockwise wrap over fixed pulley) ---
  Sollab.Ropes.PlanarRope rope(
    nPulleys = 1,
    R = {r_p},
    s = sRoute,
    stopAtDomainBoundary = stopOnRefusal,
    checkTaut = true,
    ropeRadius = 0.010,
    sheaveThickness = 0.04,
    animate = animate,
    animateKinematicSpin = animateKinematicSpin);

  // --- Native 3D visualizers (zero physical load, removed when animate = false) ---
  Sollab.Visualizers.BoxView rampVis(
    length = supportLength,
    height = rampThickness,
    depth = blockDepth + 0.04,
    centerLocal = {supportLength / 2.0, -rampThickness / 2.0, 0.0},
    color = {95, 110, 128},
    x = 0.0,
    y = 0.0,
    phi = theta) if animate;
  Sollab.Visualizers.BoxView anchorStopVis(
    length = 0.04,
    height = 2.0 * h,
    depth = blockDepth,
    centerLocal = {-0.02, h, 0.0},
    color = {78, 92, 108},
    x = 0.0,
    y = 0.0,
    phi = theta) if animate;
  Sollab.Visualizers.RodView pulleyBracketVis(
    radius = 0.014,
    color = {82, 96, 112},
    A = Sollab.Geometry.framePoint(0.0, 0.0, theta, {supportLength, -rampThickness / 2.0, -0.03}),
    B = {pC[1], pC[2], -0.03}) if animate;
  Sollab.Visualizers.SpringView springVis(
    coilRadius = 0.035,
    wireRadius = 0.008,
    windings = 10,
    color = {46, 138, 92},
    fallbackDir = {cos(theta), sin(theta), 0.0},
    A = Sollab.Geometry.framePoint(0.0, 0.0, theta, {0.0, h, 0.0}),
    B = {blockMass.frame_a.x, blockMass.frame_a.y, 0.0}) if animate;
  Sollab.Visualizers.BoxView blockVis(
    length = blockLength,
    height = 2.0 * h,
    depth = blockDepth,
    centerLocal = {0.0, 0.0, 0.0},
    color = {178, 86, 52},
    x = blockMass.frame_a.x,
    y = blockMass.frame_a.y,
    phi = blockMass.frame_a.phi) if animate;
  Sollab.Visualizers.WeightView hangWeightVis(
    width = 0.20,
    height = 0.20,
    depth = 0.18,
    color = {58, 120, 182},
    x = hangMass.frame_a.x,
    yTop = hangMass.frame_a.y) if animate;

  // --- Required physical observables ---
  SI.Position s = inclineRail.s "Block coordinate along incline e_s";
  SI.Velocity v_s = inclineRail.v "Block velocity along incline";
  SI.Acceleration a_s = inclineRail.a "Block acceleration along incline";
  SI.Force T = rope.T "Rope tension";
  SI.Force N = (-inclineRail.frame_b.fx) * (-sin(theta)) + (-inclineRail.frame_b.fy) * cos(theta)
    "Normal reaction exerted by incline on block along e_n";
  SI.Force f_friction = -friction.f "Signed friction force acting on block along +e_s";
  Integer frictionMode = friction.mode "Friction mode (-1=backward slip, 0=stuck, 1=forward slip)";
  Boolean isLocked = friction.locked "True when friction element is locked (static stuck)";
  SI.Force f_spring = -inclineSpring.flange_b.f "Signed spring force acting on block along +e_s";
  SI.Position y_M = hangRail.s "Hanging mass height y_M";
  SI.Velocity v_M = hangRail.v "Hanging mass vertical velocity";
  SI.Acceleration a_M = hangRail.a "Hanging mass vertical acceleration";
  SI.Energy kineticEnergy = 0.5 * m_block * v_s ^ 2 + 0.5 * M_hang * v_M ^ 2;
  SI.Energy potentialEnergyGravity = m_block * g * blockMass.r[2] + M_hang * g * y_M;
  SI.Energy potentialEnergySpring = 0.5 * k_spring * (s - s_free) ^ 2;
  SI.Energy dissipatedHeat = C_th * (calorimeter.T - T0) "Cumulative friction heat dissipated";
  SI.Energy energyBudget = kineticEnergy + potentialEnergyGravity + potentialEnergySpring + dissipatedHeat
    "Total mechanical energy + cumulative friction heat";
  SI.Length L_rope = rope.L_total "Total geometric rope length";
  SI.Length L_rope_drift = rope.L_total - rope.L0 "Rope geometric length drift";

  // --- Refusal latches ---
  discrete Boolean refusedNormal(start = false, fixed = true);
  discrete Boolean refusedSlack(start = false, fixed = true);
  discrete Boolean refusedStation(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

initial equation
  assert(mu_s >= mu_k, "RopeFrictionInclineOscillator: mu_s must be >= mu_k");
  assert(s_C - s0 > rope.minLegLength,
    "RopeFrictionInclineOscillator: initial block position must be strictly behind pulley station s_C");
  assert(N > 0.0,
    "RopeFrictionInclineOscillator: initial normal force N must be strictly positive");

equation
  // Mechanical connections
  connect(inclineBase.frame, inclineDatum.frame_a);
  connect(inclineDatum.frame_b, inclineRail.frame_a);
  connect(inclineRail.frame_b, blockMass.frame_a);
  connect(inclineBase.frame, pulleyMount.frame_a);

  connect(inclineRail.support, inclineSpring.flange_a);
  connect(inclineRail.flange_a, inclineSpring.flange_b);
  connect(inclineRail.flange_a, friction.flange_a);
  connect(inclineRail.support, friction.support);
  connect(friction.heatPort, calorimeter.port);

  connect(hangBase.frame, hangRail.frame_a);
  connect(hangRail.frame_b, hangMass.frame_a);

  // Rope routing: block COM P -> pulley C (CW) -> hanging mass
  connect(blockMass.frame_a, rope.frame_start);
  connect(pulleyMount.frame_b, rope.frame_pulley[1]);
  connect(hangMass.frame_a, rope.frame_end);

  // Runtime admissibility & refusal guards
  when N <= 0.0 then
    refusedNormal = true;
    if stopOnRefusal then
      terminate("RopeFrictionInclineOscillator: Refusal - normal force reached zero (lift-off, N=" + String(N) + " N)");
    end if;
  end when;
  assert(stopOnRefusal or not refusedNormal,
    "RopeFrictionInclineOscillator: Refusal - normal force became non-positive (N=" + String(N) + " N)");

  when T <= 0.0 then
    refusedSlack = true;
  end when;

  when s_C - s <= rope.minLegLength then
    refusedStation = true;
    if stopOnRefusal then
      terminate("RopeFrictionInclineOscillator: Refusal - block reached pulley station s_C");
    end if;
  end when;
  assert(stopOnRefusal or not refusedStation,
    "RopeFrictionInclineOscillator: Refusal - block reached or passed pulley station s_C");

  when {N <= 0.0, T <= 0.0, s_C - s <= rope.minLegLength} then
    t_refusal = if pre(t_refusal) < 0.0 then time else pre(t_refusal);
  end when;

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 6.0, Interval = 0.002, Tolerance = 1e-10),
    Documentation(info = "<html>
<p>Phase 2B composition-seam model CS1a: rope-coupled Coulomb oscillator on a rough incline
with rope parallel to the incline (constant normal load <code>N = m*g*cos(theta)</code>).</p>
<p>Composes <code>PlanarMechanics</code> (<code>Fixed</code>, <code>FixedTranslation</code>,
<code>Prismatic(useFlange=true)</code>, <code>Body</code>), <code>Sollab.Ropes.PlanarRope</code>,
and MSL 4.1.0 <code>Translational.Components.Spring</code> + <code>SupportFriction</code>
without hand-written equations of motion.</p>
</html>"));
end RopeFrictionInclineOscillator;
