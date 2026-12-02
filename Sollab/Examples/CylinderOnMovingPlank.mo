within Sollab.Examples;
model CylinderOnMovingPlank
  "Rolling and slip-to-roll transition of a cylinder on a freely moving finite plank (M01 / M04)"
  import SI = Modelica.Units.SI;
  import Trans = Modelica.Mechanics.Translational.Components;
  import Rot = Modelica.Mechanics.Rotational.Components;
  import Heat = Modelica.Thermal.HeatTransfer.Components;

  // --- Runtime-editable physical & geometric controls (isValueChangeable = true for -override / resimulate) ---
  parameter SI.Mass m_cyl(min = 1e-3) = 2.0 "Cylinder mass";
  parameter SI.Mass M_plank(min = 1e-3) = 2.0 "Freely moving plank mass";
  parameter SI.Radius R(min = 0.02) = 0.35 "Cylinder outer radius";
  parameter Real inertiaFactor(min = 1e-3) = 0.5
    "Dimensionless moment of inertia J/(m*R^2): 0.5=solid cylinder, 0.4=solid sphere, 1.0=thin hoop";
  parameter SI.Length plankLength(min = 0.5) = 5.0 "Finite plank length along horizontal x";
  parameter SI.Length plankThickness(min = 0.02) = 0.12 "Visual plank thickness";
  parameter SI.Position startOffset = 0.6 "Initial contact distance from plank left edge (in [0, plankLength])";
  parameter Real mu(min = 1e-4) = 0.20 "Coulomb friction coefficient (static = kinetic)";
  parameter SI.Acceleration g(min = 1e-3) = 9.81 "Gravity magnitude";
  parameter SI.Velocity v_cyl0 = 0.0 "Initial cylinder center velocity (+x right)";
  parameter SI.Velocity v_plank0 = -3.0 "Initial plank velocity (+x right; negative shoots plank left)";
  parameter SI.AngularVelocity omega0 = 0.0 "Initial cylinder angular velocity (+CCW in XY plane)";
  parameter SI.HeatCapacity C_th(min = 1e-3) = 5.0 "Ideal calorimeter heat capacity for friction energy ledger";
  parameter SI.Temperature T0 = 293.15 "Reference calorimeter temperature";

  parameter Boolean stopAtEdge = true
    "true: cleanly terminate() at finite plank edge; false: fail-closed assert on edge exit"
    annotation(Evaluate = true);
  parameter Boolean animate = true "Enable native 3D visualization" annotation(Evaluate = true);

  // --- Native MSL 1D translational/rotational mechanics (no imposed no-slip constraint during slip) ---
  Trans.Mass cylinder(
    m = m_cyl,
    s(start = startOffset, fixed = true),
    v(start = v_cyl0, fixed = true));
  Trans.Mass plank(
    m = M_plank,
    s(start = 0.0, fixed = true),
    v(start = v_plank0, fixed = true));
  Rot.Inertia spin(
    J = inertiaFactor * m_cyl * R * R,
    phi(start = 0.0, fixed = true),
    w(start = omega0, fixed = true));

  // Right-handed CCW convention (+x right, +y up, +phi CCW):
  // generalized tangential contact coordinate is s_contact = x_cyl + R * phi_CCW (ratio = +1/R;
  // this is integrated surface travel, distinct from geometric contact location positionOnPlank = x_cyl - x_plank).
  // IdealGearR2T transmits tangential force <-> torque without enforcing v_contact == v_plank during slip.
  Rot.IdealGearR2T contactMap(ratio = 1.0 / R, useSupportT = true);
  Trans.SupportFriction contact(
    f_pos = [0, mu * m_cyl * g; 1, mu * m_cyl * g],
    peak = 1,
    useSupport = true,
    useHeatPort = true);
  Heat.HeatCapacitor calorimeter(C = C_th, T(start = T0, fixed = true));

  // --- Zero-load native 3D visualizers (plank top face at y = 0; cylinder bottom tangent flush at y = 0) ---
  Sollab.Visualizers.BoxView floorVis(
    length = 18.0,
    height = 0.08,
    depth = 0.60,
    centerLocal = {0.0, -plankThickness - 0.04, -0.02},
    color = {205, 212, 220},
    x = 0.0,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.BoxView plankVis(
    length = plankLength,
    height = plankThickness,
    depth = 0.42,
    centerLocal = {plankLength / 2.0, -plankThickness / 2.0, 0.0},
    color = {92, 110, 130},
    x = plank.s,
    y = 0.0,
    phi = 0.0) if animate;
  Sollab.Visualizers.DiskView cylVis(
    radius = R,
    thickness = 0.30,
    color = {196, 102, 58},
    spokeColor = {246, 248, 252},
    x = cylinder.s,
    y = R,
    phi = spin.phi) if animate;

  // --- Physical observables, conservation ledgers & domain diagnostics ---
  SI.Position x_cyl = cylinder.s "Cylinder center world x";
  SI.Position x_plank = plank.s "Plank left-edge world x";
  SI.Velocity v_cyl = cylinder.v "Cylinder center velocity";
  SI.Velocity v_plank = plank.v "Plank velocity";
  SI.Angle phi_cyl = spin.phi "Cylinder CCW angle";
  SI.AngularVelocity omega = spin.w "Cylinder CCW angular velocity";
  SI.Velocity slipSpeed = contact.v "Contact relative tangential velocity v_cyl + R*omega - v_plank";
  SI.Position positionOnPlank = cylinder.s - plank.s "Geometric contact distance from plank left edge";
  SI.Force frictionForce = -contact.f "Signed tangential friction force acting on cylinder contact point (+x right)";
  SI.Force N_contact = m_cyl * g "Normal contact force on cylinder";
  SI.Force frictionReserve = mu * N_contact - abs(frictionForce) "Static friction margin (>= 0)";
  Integer frictionMode = contact.mode "SupportFriction mode (0=pure rolling/stuck, +-1=slipping)";
  SI.Momentum totalMomentum = m_cyl * v_cyl + M_plank * v_plank "Conserved horizontal linear momentum";
  SI.Energy kineticEnergy = 0.5 * m_cyl * v_cyl ^ 2 + 0.5 * M_plank * v_plank ^ 2 + 0.5 * spin.J * omega ^ 2;
  SI.Energy dissipatedHeat = C_th * (calorimeter.T - T0) "Cumulative friction heat dissipated";
  SI.Energy energyBudget = kineticEnergy + dissipatedHeat "Conserved mechanical + thermal energy ledger";

  Boolean reachedRightEdge = positionOnPlank >= plankLength and v_cyl > v_plank;
  Boolean reachedLeftEdge = positionOnPlank <= 0.0 and v_cyl < v_plank;
  Boolean reachedEdge = reachedRightEdge or reachedLeftEdge;
  discrete Boolean edgeExited(start = false, fixed = true);

initial equation
  assert(startOffset >= 0.0 and startOffset <= plankLength,
    "CylinderOnMovingPlank: startOffset must lie within finite plank [0, plankLength]");
  assert(N_contact > 0.0,
    "CylinderOnMovingPlank: normal contact load N_contact must be strictly positive");

equation
  connect(spin.flange_a, contactMap.flangeR);
  connect(cylinder.flange_a, contactMap.supportT);
  connect(contactMap.flangeT, contact.flange_a);
  connect(contact.support, plank.flange_a);
  connect(contact.heatPort, calorimeter.port);

  when reachedEdge then
    edgeExited = true;
    if stopAtEdge then
      terminate("CylinderOnMovingPlank: cylinder reached finite plank edge");
    end if;
  end when;

  assert(stopAtEdge or not edgeExited,
    "CylinderOnMovingPlank: cylinder exited finite plank [0, plankLength]");
  assert(N_contact > 0.0,
    "CylinderOnMovingPlank: normal contact load lost (N_contact <= 0)");

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 3.0, Interval = 0.005, Tolerance = 1e-08),
    Documentation(info = "<html>
<p>Original native Modelica investigation of rolling and slip-to-roll transition of a
cylinder on a freely moving finite plank (covers JEE archetypes M01 and M04).</p>
<p>Uses native MSL <code>IdealGearR2T(ratio = +1/R, useSupportT = true)</code> with
<code>SupportFriction(useSupport = true, useHeatPort = true)</code> in standard
right-handed CCW coordinates (<code>v_slip = v_cyl + R*omega - v_plank</code>).
No no-slip constraint is imposed during slipping; rolling emerges natively when
<code>SupportFriction</code> enters stuck mode (<code>mode == 0</code>).</p>
<p>Default parameters demonstrate slip-to-roll followed by finite-plank edge exit in
under 3 s with live 3D animation (<code>BoxView</code> finite plank + <code>DiskView</code>
cylinder with explicit radial spin spoke). Pure-spin M01 or large-plank M04 scenarios can
be explored via warm <code>-override</code> / OMEdit <code>resimulate</code> without
recompilation.</p>
</html>"));
end CylinderOnMovingPlank;
