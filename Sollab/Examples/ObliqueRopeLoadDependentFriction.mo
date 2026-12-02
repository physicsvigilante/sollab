within Sollab.Examples;
model ObliqueRopeLoadDependentFriction
  "CS1b: Oblique rope pull on a rough table with varying rope angle and dynamic normal-load-dependent Coulomb friction"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational.Components;
  import Heat = Modelica.Thermal.HeatTransfer.Components;
  import Modelica.Math.atan2;

  // --- Physical & geometric parameters (CS1b spec, default = Scenario B1) ---
  parameter SI.Length h(min = 1e-3) = 0.05 "Height of block COM/attachment P above table surface y = 0";
  parameter SI.Length H(min = 0.05) = 0.60 "Pulley center height above table surface y = 0";
  parameter SI.Radius r_p(min = 1e-3) = 0.05 "Fixed pulley radius";
  parameter SI.Mass m_block(min = 1e-3) = 0.8 "Block mass";
  parameter SI.Mass M_hang(min = 1e-3) = 1.0 "Hanging mass";
  parameter Real mu_s(min = 0.0) = 0.5 "Static friction coefficient";
  parameter Real mu_k(min = 1e-6) = 0.4 "Kinetic friction coefficient (velocity-independent)";
  parameter SI.Position x0 = -1.2 "Initial block horizontal position x(0) (< 0)";
  parameter SI.Velocity v0 = 0.0 "Initial block horizontal velocity x_dot(0)";
  parameter SI.Length L_vert0(min = 0.05) = 1.00 "Initial vertical rope length below pulley center height";
  parameter SI.Acceleration g(min = 1e-3) = 9.81 "Gravity magnitude";

  parameter SI.HeatCapacity C_th(min = 1e-3) = 1.0 "Ideal calorimeter heat capacity for friction heat ledger";
  parameter SI.Temperature T0 = 293.15 "Reference calorimeter temperature";

  // --- Display parameters (visualization only) ---
  parameter SI.Length blockLength(min = 0.02) = 0.16 "Visual block length along x";
  parameter SI.Length blockDepth(min = 0.02) = 0.14 "Visual block out-of-plane depth";
  parameter SI.Length tableLength(min = 0.5) = 2.0 "Visual table length along -x";
  parameter SI.Length tableThickness(min = 0.01) = 0.06 "Visual table thickness";

  parameter Boolean stopOnRefusal = true
    "true: cleanly terminate() on domain refusal; false: fail-closed assert"
    annotation(Evaluate = true);
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);
  parameter Boolean animateKinematicSpin = false "Opt-in visual-only pulley marker spin" annotation(Evaluate = true);

  final parameter Integer sRoute[1] = {-1} annotation(Evaluate = true);
  final parameter SI.Position y_M0 = H - L_vert0 "Initial hanging-mass world y";

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0.0, -g},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // --- Native PlanarMechanics frame tree: horizontal table, block, elevated pulley, hanging mass ---
  PM.Parts.Fixed tableBase(r = {0.0, h}, phi = 0.0);
  PM.Joints.Prismatic tableRail(
    r = {1.0, 0.0},
    useFlange = true,
    stateSelect = StateSelect.prefer,
    s(start = x0, fixed = true),
    v(start = v0, fixed = true),
    animate = false);
  PM.Parts.Body blockMass(m = m_block, I = 0.0, animate = false);

  PM.Parts.Fixed pulleyMount(r = {0.0, H}, phi = 0.0);

  PM.Parts.Fixed hangBase(r = {r_p, 0.0}, phi = 0.0);
  PM.Joints.Prismatic hangRail(
    r = {0.0, 1.0},
    s(start = y_M0, fixed = true),
    v(start = 0.0, fixed = false),
    animate = false);
  PM.Parts.Body hangMass(m = M_hang, I = 0.0, animate = false);

  // --- Load-dependent MSL 4.1.0 Coulomb friction (Brake) + calorimeter ---
  Trans.Brake friction(
    mu_pos = [0.0, mu_k; 1.0, mu_k],
    peak = mu_s / mu_k,
    cgeo = 1.0,
    fn_max = m_block * g,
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
    ropeRadius = 0.008,
    sheaveThickness = 0.035,
    animate = animate,
    animateKinematicSpin = animateKinematicSpin);

  // --- Native 3D visualizers (zero physical load, removed when animate = false) ---
  Sollab.Visualizers.BoxView tableVis(
    length = tableLength,
    height = tableThickness,
    depth = blockDepth + 0.04,
    centerLocal = {-tableLength / 2.0, -tableThickness / 2.0, 0.0},
    color = {95, 110, 128},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.RodView pulleyPostVis(
    radius = 0.012,
    color = {82, 96, 112},
    A = {0.0, -tableThickness / 2.0, -0.03},
    B = {0.0, H, -0.03}) if animate;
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
    width = 0.16,
    height = 0.16,
    depth = 0.14,
    color = {58, 120, 182},
    x = hangMass.frame_a.x,
    yTop = hangMass.frame_a.y) if animate;

  // --- Required physical observables ---
  SI.Position x = tableRail.s "Block horizontal position x";
  SI.Velocity v_x = tableRail.v "Block horizontal velocity x_dot";
  SI.Acceleration a_x = tableRail.a "Block horizontal acceleration x_ddot";
  SI.Angle beta = noEvent(atan2(rope.u[1, 2], rope.u[1, 1]))
    "Angle of straight rope span (from P towards pulley) above +x axis";
  SI.Length ell = rope.L_seg[1] "Straight rope span length from P to pulley tangent";
  SI.Force T = rope.T "Rope tension";
  SI.Force N = -tableRail.frame_b.fy "Normal reaction exerted by table on block along +y";
  SI.Force f_friction = -friction.f "Signed friction force acting on block along +x";
  Integer frictionMode = friction.mode "Friction mode (-1=backward, 0=stuck, 1=forward, 2=free)";
  Boolean isLocked = friction.locked "True when friction element is locked (static stuck)";
  SI.Position y_M = hangRail.s "Hanging mass height y_M";
  SI.Velocity v_M = hangRail.v "Hanging mass vertical velocity";
  SI.Acceleration a_M = hangRail.a "Hanging mass vertical acceleration";
  SI.Energy kineticEnergy = 0.5 * m_block * v_x ^ 2 + 0.5 * M_hang * v_M ^ 2;
  SI.Energy potentialEnergyGravity = m_block * g * blockMass.r[2] + M_hang * g * y_M;
  SI.Energy dissipatedHeat = C_th * (calorimeter.T - T0) "Cumulative friction heat dissipated";
  SI.Energy energyBudget = kineticEnergy + potentialEnergyGravity + dissipatedHeat
    "Total mechanical energy + cumulative friction heat";
  SI.Length L_rope = rope.L_total "Total geometric rope length";
  SI.Length L_rope_drift = rope.L_total - rope.L0 "Rope geometric length drift";
  Real j_active =
    if frictionMode == 1 then 1.0
    elseif frictionMode == -1 then -1.0
    elseif noEvent(v_x > 0.0) then 1.0
    elseif noEvent(v_x < 0.0) then -1.0
    else (if noEvent(rope.u[1, 1] >= 0.0) then 1.0 else -1.0)
    "Active sliding direction (+1 forward, -1 backward; unique pull-onset direction sign(c) at rest)";
  SI.Mass D = m_block + M_hang * rope.u[1, 1] * (rope.u[1, 1] + j_active * mu_k * rope.u[1, 2])
    "Unilateral contact well-posedness indicator D = m + M*c*(c + j*mu_k*b) for active sliding direction";

  // --- Refusal latches ---
  discrete Boolean refusedNormal(start = false, fixed = true);
  discrete Boolean refusedSlack(start = false, fixed = true);
  discrete Boolean refusedTableEdge(start = false, fixed = true);
  discrete Boolean refusedWellPosedness(start = false, fixed = true);
  discrete SI.Time t_refusal(start = -1.0, fixed = true);

initial algorithm
  assert(mu_s >= mu_k, "ObliqueRopeLoadDependentFriction: mu_s must be >= mu_k");
  assert(x0 < 0.0, "ObliqueRopeLoadDependentFriction: initial block position x0 must be < 0");
  assert(
    not (v0 > 0.0 or v0 < 0.0) or D > 1e-12 * m_block,
    "ObliqueRopeLoadDependentFriction: Refusal at initialization - ill-posed unilateral contact (sliding with well-posedness indicator D <= 0; D = "
    + String(D) + " kg)");
  assert(N > 0.0,
    "ObliqueRopeLoadDependentFriction: initial normal force N must be strictly positive (N = "
    + String(N) + " N)");

equation
  // Mechanical connections
  connect(tableBase.frame, tableRail.frame_a);
  connect(tableRail.frame_b, blockMass.frame_a);

  connect(tableRail.flange_a, friction.flange_a);
  connect(tableRail.support, friction.support);
  connect(friction.heatPort, calorimeter.port);

  // Signal glue: feed measured prismatic normal constraint force into Brake normal-force input
  friction.f_normalized = N / (m_block * g);

  connect(hangBase.frame, hangRail.frame_a);
  connect(hangRail.frame_b, hangMass.frame_a);

  // Rope routing: block COM P -> pulley C (CW) -> hanging mass
  connect(blockMass.frame_a, rope.frame_start);
  connect(pulleyMount.frame, rope.frame_pulley[1]);
  connect(hangMass.frame_a, rope.frame_end);

  // Runtime admissibility & refusal guards
  when N <= 0.0 then
    refusedNormal = true;
    if stopOnRefusal then
      terminate("ObliqueRopeLoadDependentFriction: Refusal - normal force reached zero (lift-off, N=" + String(N) + " N)");
    end if;
  end when;
  assert(stopOnRefusal or not refusedNormal,
    "ObliqueRopeLoadDependentFriction: Refusal - normal force became non-positive (lift-off, N=" + String(N) + " N)");

  when T <= 0.0 then
    refusedSlack = true;
  end when;

  when x >= 0.0 then
    refusedTableEdge = true;
    if stopOnRefusal then
      terminate("ObliqueRopeLoadDependentFriction: Refusal - block reached x = 0 under pulley");
    end if;
  end when;
  assert(stopOnRefusal or not refusedTableEdge,
    "ObliqueRopeLoadDependentFriction: Refusal - block crossed x = 0 under pulley");

  when (frictionMode == 1 or frictionMode == -1) and D <= 0.0 then
    refusedWellPosedness = true;
    if stopOnRefusal then
      terminate("ObliqueRopeLoadDependentFriction: Refusal - ill-posed unilateral contact during sliding (well-posedness indicator D <= 0, D="
        + String(D) + " kg)");
    end if;
  end when;
  assert(stopOnRefusal or not refusedWellPosedness,
    "ObliqueRopeLoadDependentFriction: Refusal - ill-posed unilateral contact during sliding (well-posedness indicator D <= 0, D="
    + String(D) + " kg)");

  when {N <= 0.0, T <= 0.0, x >= 0.0, (frictionMode == 1 or frictionMode == -1) and D <= 0.0} then
    t_refusal = if pre(t_refusal) < 0.0 then time else pre(t_refusal);
  end when;

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 2.0, Interval = 0.001, Tolerance = 1e-11),
    Documentation(info = "<html>
<p>Phase 2B composition-seam model CS1b/CS1c: oblique rope pull on a rough horizontal table with
varying rope angle <code>beta</code> and dynamic normal-load-dependent Coulomb friction.</p>
<p>Composes <code>PlanarMechanics</code> (<code>Fixed</code>, <code>Prismatic(useFlange=true)</code>,
<code>Body</code>), <code>Sollab.Ropes.PlanarRope</code>, and MSL 4.1.0
<code>Translational.Components.Brake</code> with its normal-force input driven directly by
the prismatic guide's normal constraint reaction <code>N = -tableRail.frame_b.fy</code>.</p>
<p>Monitors the reconciled unilateral contact well-posedness indicator
<code>D = m_block + M_hang*c*(c + j*mu_k*b)</code> for the active sliding direction
<code>j</code> (using rope span unit tangent <code>(c, b) = rope.u[1, :]</code>) and refuses
ill-posed states (<code>D &lt;= 0</code> while sliding) both at initialization (CS1c-init,
CS1c-singular) and at runtime.</p>
</html>"));
end ObliqueRopeLoadDependentFriction;
