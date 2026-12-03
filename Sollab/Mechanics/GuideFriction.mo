within Sollab.Mechanics;
model GuideFriction
  "Planar prismatic guide with live-orientation normal projection, MSL Brake Coulomb friction, and fail-closed unilateral lift-off guard"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Trans = Modelica.Mechanics.Translational;

  // --- Structural parameters (compile-time, Pantelides-safe) ---
  parameter Boolean useFlange = false
    "true: expose 1-D translational axis connectors flange_a and support"
    annotation(Evaluate = true);
  parameter Boolean useHeatPort = false
    "true: expose thermal port heatPort receiving frictional dissipation (-Q_flow = lossPower)"
    annotation(Evaluate = true);
  parameter Boolean useRoughSwitch = false
    "true: enable BooleanInput isRough (false disables friction while keeping N and lift-off guard active)"
    annotation(Evaluate = true);
  parameter Boolean refuseLiftOff = true
    "true: fail-closed refusal on N <= normalTol; false: indicator-only mode (exposes liftOff/refusedLiftOff/t_liftOff)"
    annotation(Evaluate = true);
  parameter Boolean stopOnRefusal = false
    "When refuseLiftOff = true: false calls fail-closed assert; true calls clean terminate()"
    annotation(Evaluate = true);
  parameter Boolean animate = false
    "Enable PlanarMechanics Prismatic box visual (default false; use Sollab.Visualizers for scene geometry)"
    annotation(Evaluate = true);
  parameter StateSelect stateSelect = StateSelect.default
    "Priority to use s and v as states";
  parameter Modelica.Blocks.Types.Smoothness smoothness = Modelica.Blocks.Types.Smoothness.LinearSegments
    "Interpolation smoothness forwarded to MSL Brake"
    annotation(Evaluate = true);

  // --- Runtime-overridable physical parameters ---
  parameter SI.Position r[2] = {1.0, 0.0}
    "Local guide rail direction in frame_a (at frame_a.phi = 0); normalized by Prismatic";
  parameter Integer supportSide = 1
    "Outward contact normal side relative to live world rail tangent +e0: +1 = left (+90 deg CCW, e.g. +y on +x floor), -1 = right (-90 deg CW, e.g. -y ceiling or +y on -x floor)";
  parameter Real mu_k(min = 1e-9) = 0.3
    "Kinetic Coulomb friction coefficient (> 0)";
  parameter Real mu_s(min = 0.0) = mu_k
    "Static Coulomb friction coefficient (>= mu_k)";
  parameter SI.Force fn_ref(min = 1e-9) = 1.0
    "Positive reference normal-force scale passed to MSL Brake.fn_max (cancels algebraically)";
  parameter SI.Velocity v_small(min = 1e-9) = 1e-3
    "MSL PartialFriction near-zero slip velocity regularization";
  parameter SI.Force normalTol(min = 0.0) = 0.0
    "Lift-off threshold: liftOff triggers whenever N <= normalTol";

  // --- Standard native connectors ---
  PM.Interfaces.Frame_a frame_a "Guide / support reference frame";
  PM.Interfaces.Frame_b frame_b "Sliding body attachment frame";
  Trans.Interfaces.Flange_a flange_a if useFlange
    "Optional 1-D translational axis flange along +e0 (for external springs, drives, or gears)";
  Trans.Interfaces.Flange_b support if useFlange
    "Optional 1-D translational support flange matching Prismatic.support";
  Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a heatPort if useHeatPort
    "Optional thermal port receiving frictional dissipation (-Q_flow = lossPower)";
  Modelica.Blocks.Interfaces.BooleanInput isRough if useRoughSwitch
    "Optional rough/smooth switch (true = rough friction active, false = smooth zero-friction)";

  // --- Native wrapped components (no custom friction law or equations of motion) ---
  PM.Joints.Prismatic joint(
    r = r,
    useFlange = true,
    stateSelect = stateSelect,
    animate = animate);
  Trans.Components.Brake brake(
    mu_pos = [0.0, 1.0; 1.0, 1.0],
    peak = mu_s / mu_k,
    cgeo = mu_k,
    fn_max = fn_ref,
    useSupport = true,
    useHeatPort = useHeatPort,
    smoothness = smoothness,
    v_small = v_small);

  // --- Public observables & unilateral diagnostics ---
  SI.Position s(start = 0.0, fixed = false) "Relative displacement along +e0";
  SI.Velocity v(start = 0.0, fixed = false) "Relative slip velocity along +e0";
  SI.Acceleration a "Relative acceleration along +e0";
  Real e0[2] "Live world-frame unit rail tangent (+r rotated by frame_a.phi)";
  Real n0[2] "Live world-frame unit contact normal pointing from guide toward frame_b";
  SI.Force N "Signed compressive normal reaction exerted by guide on frame_b along n0 (> 0 compressive)";
  SI.Force f_friction "Signed friction force exerted on frame_b body along +e0 (= -brake.f)";
  Integer mode "MSL Brake friction mode (-1: backward, 0: stuck, 1: forward, 2: free/smooth, 3: unknown)";
  Boolean locked "True when friction element is locked in static stuck mode";
  SI.Power lossPower "Instantaneous frictional dissipation power (>= 0)";
  Boolean liftOff "Instantaneous lift-off indicator (true whenever N <= normalTol)";
  discrete Boolean refusedLiftOff(start = false, fixed = true)
    "Latched true once N <= normalTol occurs during simulation";
  discrete SI.Time t_liftOff(start = -1.0, fixed = true)
    "First simulation time at which N <= normalTol occurred (-1 if never)";

protected
  Boolean roughActive "Effective rough-surface flag (true when friction is active)";

initial algorithm
  assert(supportSide == 1 or supportSide == -1,
    getInstanceName() + ": supportSide must be +1 (left of +e0) or -1 (right of +e0).");
  assert(mu_k > 0.0,
    getInstanceName() + ": mu_k must be strictly positive (use useRoughSwitch = true with isRough = false for smooth guides).");
  assert(mu_s >= mu_k,
    getInstanceName() + ": mu_s must be >= mu_k.");
  assert(fn_ref > 0.0,
    getInstanceName() + ": fn_ref must be strictly positive.");
  if refuseLiftOff and N <= normalTol then
    if stopOnRefusal then
      terminate(getInstanceName()
        + ": Refusal at initialization - non-positive normal reaction N = "
        + String(N) + " N (lift-off).");
    else
      assert(false, getInstanceName()
        + ": Refusal at initialization - non-positive normal reaction N = "
        + String(N) + " N (lift-off).");
    end if;
  end if;

equation
  connect(frame_a, joint.frame_a);
  connect(frame_b, joint.frame_b);
  connect(joint.flange_a, brake.flange_a);
  connect(joint.support, brake.support);
  connect(flange_a, joint.flange_a);
  connect(support, joint.support);
  connect(heatPort, brake.heatPort);

equation
  // Kinematics and native Brake observables
  s = joint.s;
  v = joint.v;
  a = joint.a;
  e0 = joint.e0;
  f_friction = -brake.f;
  mode = brake.mode;
  locked = brake.locked;
  lossPower = brake.lossPower;

  // Live world-frame contact normal from rotated guide tangent e0
  n0 = supportSide * {-joint.e0[2], joint.e0[1]};
  N = (-joint.frame_b.fx) * n0[1] + (-joint.frame_b.fy) * n0[2];

  // Feed signed normal load into MSL Brake; use -1.0 when smooth so fn = -fn_ref < 0
  // clears Brake's `free = fn <= 0` zero-crossing cleanly without grazing 0.0.
  if useRoughSwitch then
    roughActive = isRough;
  else
    roughActive = true;
  end if;
  brake.f_normalized = if roughActive then N / fn_ref else -1.0;

  // Unilateral contact indicator and fail-closed latch (assert outside when for OMC 1.27.1 safety)
  liftOff = N <= normalTol;
  when {liftOff, initial()} then
    refusedLiftOff = if liftOff then true else pre(refusedLiftOff);
    t_liftOff = if liftOff and pre(t_liftOff) < 0.0 then time else pre(t_liftOff);
  end when;
  assert(not refuseLiftOff or stopOnRefusal or not refusedLiftOff,
    getInstanceName() + ": Refusal - normal reaction became non-positive (lift-off, N = "
    + String(N) + " N).");

algorithm
  // Conditional terminate placed in algorithm when-block for OMC 1.27.1 BackendDAECreate compatibility
  when liftOff then
    if refuseLiftOff and stopOnRefusal then
      terminate(getInstanceName()
        + ": Refusal - normal reaction became non-positive (lift-off, N = "
        + String(N) + " N).");
    end if;
  end when;

  annotation(
    Documentation(info = "<html>
<p><b>GuideFriction</b> wraps <code>PlanarMechanics.Joints.Prismatic(useFlange = true)</code> and
<code>Modelica.Mechanics.Translational.Components.Brake(useSupport = true)</code> into a reusable
2-D planar rough guide with live-orientation normal projection, optional rough/smooth switching,
and a fail-closed unilateral contact guard. It adds no custom friction law or equations of motion.</p>
<h4>Live Normal Projection &amp; Sign Convention</h4>
<ul>
  <li><code>Prismatic</code> resolves its unit rail tangent <code>e0 = R(frame_a.phi) * (r / |r|)</code>
      in the world frame at every instant, so fixed inclines, translating/accelerating wedges, stacked
      moving planks, and rotating planar guides all share the exact same projection.</li>
  <li><code>supportSide = +1</code> selects the left-hand unit normal <code>n0 = {-e0[2], e0[1]}</code>
      (+90&deg; CCW from <code>+e0</code>, e.g., <code>+y</code> on a horizontal <code>+x</code> floor);
      <code>supportSide = -1</code> selects the right-hand unit normal <code>n0 = {e0[2], -e0[1]}</code>
      (&minus;90&deg; CW from <code>+e0</code>, e.g., a ceiling/underside support or <code>+y</code> on a
      <code>r = {-1, 0}</code> floor).</li>
  <li>The signed compressive normal reaction exerted by the guide on the <code>frame_b</code> body is
      <code>N = (-joint.frame_b.fx)*n0[1] + (-joint.frame_b.fy)*n0[2]</code>.</li>
  <li>The signed friction force acting on the <code>frame_b</code> body along <code>+e0</code> is
      <code>f_friction = -brake.f</code>.</li>
</ul>
<h4>Scope Limits</h4>
<ul>
  <li><b>2-D planar only:</b> 3-D <code>MultiBody.Joints.Prismatic</code> cut forces are already
      frame-local and span a 2-D transverse normal plane (one-sided wall vs. cylindrical collar);
      compose native <code>MultiBody</code> + <code>Brake</code> per <code>docs/AUTHORING-COOKBOOK.md</code> &sect;7.1.</li>
  <li><b>Bilateral guide with unilateral refusal (not compliant re-entry):</b> Lift-off
      (<code>N &lt;= normalTol</code>) is refused fail-closed by default (<code>refuseLiftOff = true</code>)
      because MSL <code>Brake</code> enters <code>mode == Free</code> at <code>N &lt;= 0</code> while
      <code>Prismatic</code> can still sustain tension. Setting <code>refuseLiftOff = false</code>
      exposes <code>liftOff</code>, <code>refusedLiftOff</code>, and <code>t_liftOff</code> without
      halting the run.</li>
  <li><b>Painlev&eacute; normal&ndash;friction feedback not guarded internally:</b> Whenever friction
      feeds back algebraically into <code>N</code> (e.g., oblique ropes or eccentric struts), a
      bilateral guide plus <code>Brake</code> does not solve normal complementarity. Authors must still
      derive and guard the problem-specific unilateral well-posedness indicator <code>D &gt; 0</code>.</li>
  <li><b>Release from zero speed:</b> Inherited from MSL <code>PartialFriction</code>, <code>mode</code>
      may read <code>0</code> (stuck) at <code>t = 0</code> on a slipping release; inspect signed
      <code>a</code>, <code>f_friction</code>, and post-release samples.</li>
</ul>
</html>"));
end GuideFriction;
