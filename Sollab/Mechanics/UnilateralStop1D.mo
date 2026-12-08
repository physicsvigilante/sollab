within Sollab.Mechanics;
model UnilateralStop1D "Ideal unilateral contact law on a 1-D gap flange: sustained contact, release at zero force, restitution impact"
  import SI = Modelica.Units.SI;
  Modelica.Mechanics.Translational.Interfaces.Flange_a flange "Connect to a contact port's normal flange (s = gap >= 0)";
  parameter Real e(min = 0, max = 1) = 0 "Coefficient of restitution (energetic, Stronge: rebound work = e^2 x compression work; equals Newton's ratio on the gap rate for frictionless impacts)";
  parameter Boolean frictionInImpact = false "= true: fn carries the normal force through impacts too, so a friction element on the tangent flange acts during the impulse (rough impact)";
  parameter Boolean useAvailable = false "= true: enable the available input (e.g. from a finite surface's onSurface)" annotation(Evaluate = true);
  parameter Boolean blockNegativeEntry = false "= false (default): refuse negative finite-surface acquisition (gap < -gEntry, including at t = 0 when not contactStart); = true (requires useAvailable = true): explicit one-sided-sheet policy (block until gap >= 0 while available, counting blockedEntries)";
  parameter Boolean contactStart = false "= true: start in sustained contact (the start pose must have gap = 0 and zero gap rate)";
  parameter SI.Time tau = 1e-5 "Nominal impact duration (exact for a frictionless impact at constant mobility; a rough impact can last somewhat longer): time resolution of the regularised impact";
  parameter SI.Velocity vRest = 1e-3 "Arrival speeds below this are captured plastically (ends bounce sequences)";
  parameter Real w0(unit = "1/s") = 20 "Drift stabilisation rate of the sustained gap";
  parameter SI.Velocity vEps = 1e-6 "Closing-speed dead band";
  parameter SI.Acceleration aEps = 1e-6 "Inward-acceleration dead band for resting closure (above drift-stabilisation residue)";
  parameter SI.Length gTol = 1e-9 "Gap tolerance: start-in-contact admission and the penetration budget of a slowly closing free contact";
  parameter SI.Length gEntry(min = 0) = 1e-6 "Finite surface: declared absolute entry-error bound; gap < -gEntry on acquisition is refused by default (or blocked under blockNegativeEntry = true)";
  parameter SI.Length maxPenetration(min = 0) = 0.0 "Optional immutable penetration budget (> 0 fails closed if -gap > maxPenetration during active contact/impact or armed acquisition)";
  parameter SI.Force NTol = 1e-10 "Tension tolerance for release (keep below PlanarRope.zeroTensionTol)";
  Modelica.Blocks.Interfaces.BooleanInput available if useAvailable "false: no contact possible here (beyond a finite surface); a sustained contact is released";
  SI.Position gap = flange.s;
  SI.Velocity gapRate = der(gap);
  SI.Acceleration gapAcc = der(gapRate);
  SI.Force N = -flange.f "Compressive contact force (>= 0)";
  Modelica.Blocks.Interfaces.RealOutput fn(unit = "N") = if pre(mode) == 1 or frictionInImpact and pre(mode) == 2 then N else 0 "Normal force for a friction element (e.g. MSL Brake f_normalized with fn_max = 1): sustained contact, and impacts when frictionInImpact; zero in flight";
  Integer mode(start = if contactStart then 1 else 0, fixed = true) "0 free, 1 sustained contact, 2 impact";
  Integer nImpacts(start = 0, fixed = true) "Completed impacts";
  Integer blockedEntries(start = 0) "Times the body came over a finite surface from behind it (gap < -gEntry): no contact admitted (useAvailable only)";
  SI.Energy work(start = 0, fixed = true) "Work done by the contact force on the bodies (negative = dissipated)";
  discrete SI.Energy Wc(start = 0, fixed = true) "Normal work of the last impact's compression phase (<= 0)";
  discrete Boolean restitution(start = false, fixed = true) "Impact is in its restitution phase";
protected
  Modelica.Blocks.Interfaces.BooleanInput avail "available, or true when unused";
  discrete SI.Acceleration aImp(start = 0, fixed = true);
  discrete SI.Position gRef(start = 0, fixed = true);
  discrete Real eEff(start = 0, fixed = true);
  discrete SI.Energy W0(start = 0, fixed = true) "work at impact onset";
  discrete Boolean unresolved(start = false, fixed = true);
  discrete Boolean armed(fixed = false) "Finite-surface arming state";
  discrete Boolean refusedNegativeEntry(fixed = false) "Latched refusal flag when gap < -gEntry occurs on acquisition under default blockNegativeEntry = false";
  Real eCand = if -gapRate < vRest then 0 else e "Restitution an arrival would get";
  Boolean arrive = avail and (if useAvailable then pre(armed) else true) and pre(mode) == 0 and gap < 0 and gapRate < -vEps and gapAcc < -(1 + eCand)*gapRate/tau;
  Boolean rest = avail and (if useAvailable then pre(armed) else true) and pre(mode) == 0 and abs(gapRate) <= vEps and (gap < 0 and gapAcc < -aEps or gap < pre(gRef) - gTol) "closing at rest, or creeping inward past the gap budget";
  Boolean release = pre(mode) <> 0 and (N < -NTol or not avail);
  Boolean compEnd = pre(mode) == 2 and not pre(restitution) and gapRate >= 0;
  Boolean restEnd = pre(mode) == 2 and pre(restitution) and work - pre(W0) - pre(Wc) >= -pre(eEff)^2*pre(Wc) "rebound work reached e^2 x compression work";
initial equation
  if useAvailable then
    armed = avail and (contactStart or gap >= -gEntry);
    blockedEntries = 0;
    refusedNegativeEntry = avail and not contactStart and gap < -gEntry and not blockNegativeEntry;
  end if;
  assert(useAvailable or not blockNegativeEntry,
    "UnilateralStop1D: blockNegativeEntry = true requires useAvailable = true (one-sided-sheet policy applies only to finite surfaces)");
  assert(not contactStart or avail, "UnilateralStop1D: contactStart, but the surface is not available at the start pose (beyond its span); start it free, or check the pose and the surface ends");
  assert(not contactStart or abs(gap) <= gTol and abs(gapRate) <= vEps, "UnilateralStop1D: contactStart needs a closed (|gap| <= gTol), stationary (|gap rate| <= vEps) start; start it free (contactStart = false)");
  assert(not contactStart or N >= -NTol, "UnilateralStop1D starts in contact under tension: start it free (contactStart = false)");
  assert(not (useAvailable and refusedNegativeEntry), "UnilateralStop1D: negative finite-surface acquisition (gap < -gEntry) at initialization refused by default policy (check pose/gEntry or explicitly select blockNegativeEntry = true for a one-sided sheet)");
equation
  connect(available, avail);
  if not useAvailable then
    avail = true;
  end if;
  // The same equation count in every mode: the law fixes either the gap acceleration or the force.
  0 = if pre(mode) == 1 then gapAcc + 2*w0*gapRate + w0^2*(gap - pre(gRef))
      elseif pre(mode) == 2 then gapAcc - pre(aImp)
      else N;
  der(work) = N*gapRate;
  // Finite-surface admission: gap < -gEntry on acquisition fails closed by default (blockNegativeEntry = false)
  // rather than silently dropping through a surface. Setting blockNegativeEntry = true explicitly selects the
  // one-sided-sheet policy (block until gap >= 0 while available, counting blockedEntries).
  if useAvailable then
    when {avail, not avail, avail and not pre(armed) and not (gap < 0)} then
      armed = avail and gap >= -gEntry;
      blockedEntries = if avail and not pre(avail) and gap < -gEntry and blockNegativeEntry then
        pre(blockedEntries) + 1 else pre(blockedEntries);
      refusedNegativeEntry = pre(refusedNegativeEntry)
        or (avail and not pre(avail) and gap < -gEntry and not blockNegativeEntry);
    end when;
  else
    armed = true;
    blockedEntries = 0;
    refusedNegativeEntry = false;
  end if;
  assert(not refusedNegativeEntry, "UnilateralStop1D: negative finite-surface acquisition (gap < -gEntry) refused by default policy (refine tau/tolerance or size immutable gEntry/maxPenetration, or explicitly select blockNegativeEntry = true for a one-sided sheet)");
  assert(maxPenetration <= 0.0 or not (avail and armed and (mode <> 0 or gap < 0.0)) or -gap <= maxPenetration,
    "UnilateralStop1D: penetration exceeded immutable maxPenetration budget");
  assert(not unresolved, "UnilateralStop1D: a rough impact lost compression (N < -NTol) during the impulse - unresolved coupled or Painleve impact, outside this law's scope");
  when {arrive, rest, release, compEnd, restEnd} then
    if arrive then
      // Capture grazing/sub-resolution arrivals whose local frozen-acceleration flight-time estimate 2*e*(-gapRate)/(-gapAcc) < tau
      eEff = if 2*eCand*(-gapRate) < -gapAcc*tau then 0 else eCand;
      mode = 2; aImp = -(1 + eEff)*gapRate/tau; W0 = work; Wc = 0; restitution = false;
      gRef = pre(gRef); nImpacts = pre(nImpacts); unresolved = pre(unresolved);
    elseif rest then
      eEff = 0; mode = 1; aImp = 0; W0 = pre(W0); Wc = pre(Wc); restitution = false;
      gRef = gap; nImpacts = pre(nImpacts); unresolved = pre(unresolved);
    elseif release then
      eEff = pre(eEff); mode = 0; aImp = 0; W0 = pre(W0); Wc = pre(Wc); restitution = false;
      gRef = pre(gRef); nImpacts = pre(nImpacts); unresolved = pre(unresolved) or frictionInImpact and pre(mode) == 2 and avail;
    elseif compEnd then
      // Compression ended: latch its work; plastic impacts end here, others rebound until the energetic target
      eEff = pre(eEff); W0 = pre(W0); Wc = work - pre(W0); unresolved = pre(unresolved);
      mode = if pre(eEff) > 0 then 2 else 1; aImp = if pre(eEff) > 0 then pre(aImp) else 0;
      restitution = pre(eEff) > 0; gRef = if pre(eEff) > 0 then pre(gRef) else gap;
      nImpacts = if pre(eEff) > 0 then pre(nImpacts) else pre(nImpacts) + 1;
    else
      eEff = pre(eEff); mode = 0; aImp = 0; W0 = pre(W0); Wc = pre(Wc); restitution = false;
      gRef = gap; nImpacts = pre(nImpacts) + 1; unresolved = pre(unresolved);
    end if;
  end when;
  annotation (Icon(graphics = {
    Rectangle(extent = {{-20, 60}, {0, -60}}, fillColor = {175, 175, 175}, fillPattern = FillPattern.Backward),
    Line(points = {{-90, 0}, {-20, 0}}),
    Line(points = {{20, 40}, {20, -40}}, thickness = 0.5),
    Line(points = {{20, 0}, {60, 0}}, arrow = {Arrow.None, Arrow.Filled}),
    Text(extent = {{-150, 105}, {150, 70}}, textString = "%name", textColor = {0, 0, 255}),
    Text(extent = {{-100, -70}, {100, -100}}, textString = "e=%e")}),
    Documentation(info = "<html>
<p>Rigid unilateral contact on any Sollab contact port's <code>normal</code> flange (or a <code>PlanarRope</code> length port).
No contact stiffness. In sustained contact the gap acceleration is constrained (with drift stabilisation <code>w0</code>),
so the contact force is computed by the model; the contact releases when it falls below -<code>NTol</code> (keep
<code>NTol</code> below a connected rope's <code>zeroTensionTol</code>). A start in contact (<code>contactStart</code>) must be closed,
stationary and compressive, or the run stops at initialisation. A free contact that creeps inward too slowly to count as an
impact is closed once it penetrates <code>gTol</code>.</p>
<p>An arriving contact gets an impact phase with a constant gap acceleration (sized so a frictionless impact lasts <code>tau</code>).
Compression ends when the gap rate reaches zero; the rebound ends when the rebound work reaches e<sup>2</sup> times the compression
work (Stronge's energetic restitution). The model's own equations carry the impulse through whatever mechanism is attached.
For a frictionless impact at constant mobility this equals Newton's v<sup>+</sup> = -e&middot;v<sup>-</sup>, lasts <code>tau</code>
and leaves an exit gap (1-e)/2&middot;v<sup>-</sup>&middot;tau relative to impact onset; with friction or changing mobility
<code>tau</code> is a nominal clock and the duration can differ. A completed energetic impact with dissipative friction does no
net positive normal work. Arrivals slower than <code>vRest</code>, or whose local frozen-acceleration flight-time estimate <code>2*e*(-gapRate)/(-gapAcc_free)</code> (using the nominal frictionless rebound speed <code>e*(-gapRate)</code> and the instantaneous free-motion gap acceleration <code>gapAcc_free &lt; 0</code> at arrival) is shorter than one impact duration <code>tau</code>, are captured plastically. Because this criterion evaluates <code>gapAcc_free</code> locally at arrival, an inward load that drops sharply during or immediately after the impact (or a rough/variable-mobility impact) can still be captured even if a changing load would have allowed a longer free flight. After a plastic capture the position
offset is kept as the contact reference. Position and impulse carry an O(<code>tau</code>) error, so size <code>tau</code> on the
most demanding observable and check <code>tau</code>/10 when an impact result matters. A contact pulled in tension during the impact drops out, so a coupled
contact that should separate does. <code>work</code> includes the (small) drift-stabilisation work.</p>
<p><b>Friction and rolling</b> (mu_k &gt; 0, mu_s &ge; mu_k) use the MSL Coulomb element on the port's tangential flange, driven by <code>fn</code>
(zero in flight and impacts, so impacts stay frictionless):</p>
<pre>  Modelica.Mechanics.Translational.Components.Brake brake(mu_pos = [0, 1; 1, 1], cgeo = mu_k, peak = mu_s/mu_k, fn_max = 1);
  connect(port.tangent, brake.flange_a);  connect(law.fn, brake.f_normalized);</pre>
<p>Stick of the brake on a <code>CircleLinePort</code> is rolling without slip. Read breakaway from <code>brake.locked</code>
(its <code>mode</code> reports Stuck until slip starts). Where static friction exceeds kinetic friction, a slip-zero can admit
both sticking and reverse sliding; the brake's state machine selects one (reverse sliding in the tested rotating-beam case).
That selection is not a uniqueness result: when a question needs the unique continuation, evaluate the alternative branch or
report it unresolved. Friction feeding back into the normal force (Painlev&eacute;) needs a positive normal mobility margin
D &gt; 0 for the slip direction; this is a condition of use, checked per mechanism (analytically, or by a frozen-pose effort
probe). The tested inconsistent rod failed initialisation; a positive-force coexistence case is accepted, so no local check
replaces it.</p>
<p><b>Rough impacts</b>: set <code>frictionInImpact = true</code> and use the brake with <code>peak = 1</code> (one friction
coefficient during the impulse); the brake's stick, slip and slip reversal during the impulse then follow the Darboux-Keller
impulse path (benchmarked to 1e-6 or better, refining as O(<code>tau</code>), with no measurable dependence on the brake's
<code>v_small</code> in the tested range). Conditions of use: a single contact, a positive normal mobility and a regular retained
constraint set, and no other impact on the same body overlapping the pulse. A rough impact that loses compression during the impulse stops the run with a named message (unresolved coupled or
Painlev&eacute; impact).</p>
<p><b>Finite surfaces</b> (<code>useAvailable = true</code>, <code>available</code> from a port's <code>onSurface</code> / <code>available</code>):
negative acquisitions (<code>gap &lt; -gEntry</code>, including at initialization when <code>contactStart = false</code>) are <b>refused fail-closed by default</b>
(<code>blockNegativeEntry = false</code>) so numerical drift or regularised-impact offsets never silently bypass a surface. Setting
<code>blockNegativeEntry = true</code> explicitly selects the one-sided-sheet policy (no contact admitted until <code>gap &gt;= 0</code> over the span;
counts <code>blockedEntries</code>). This is an author-selected policy, not an automatic topological proof of backside motion. An optional immutable
<code>maxPenetration &gt; 0</code> bounds accepted captures and sustained contact. <code>gEntry</code> is an immutable SI entry-error bound; refine
<code>tau</code> and solver tolerance on long grazing horizons rather than letting drift accumulate silently. A <code>contactStart</code> must be over the surface.</p>
<p>Outside this law's scope: statically indeterminate contact sets (the rigid split is arbitrary), impacts on one body that
overlap in time (judge overlap by the actual impact phases, see <code>mode</code>), Painlev&eacute; situations. Use compliance (MSL <code>ElastoGap</code>) or the exact
impulse tools there.</p>
</html>"));
end UnilateralStop1D;
