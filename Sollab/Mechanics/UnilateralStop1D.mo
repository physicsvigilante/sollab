within Sollab.Mechanics;
model UnilateralStop1D "Ideal unilateral contact law on a 1-D gap flange: sustained contact, release at zero force, restitution impact"
  import SI = Modelica.Units.SI;
  Modelica.Mechanics.Translational.Interfaces.Flange_a flange "Connect to a contact port's normal flange (s = gap >= 0)";
  parameter Real e(min = 0, max = 1) = 0 "Coefficient of restitution (Newton, on the gap rate)";
  parameter Boolean contactStart = false "= true: start in sustained contact (the start pose must have gap = 0 and zero gap rate)";
  parameter SI.Time tau = 1e-5 "Impact duration: time resolution of the regularised impact (O(tau) position error)";
  parameter SI.Velocity vRest = 1e-3 "Arrival speeds below this are captured plastically (ends bounce sequences)";
  parameter Real w0(unit = "1/s") = 20 "Drift stabilisation rate of the sustained gap";
  parameter SI.Velocity vEps = 1e-6 "Closing-speed dead band";
  parameter SI.Acceleration aEps = 1e-6 "Inward-acceleration dead band for resting closure (above drift-stabilisation residue)";
  parameter SI.Length gTol = 1e-9 "Gap tolerance: start-in-contact admission and the penetration budget of a slowly closing free contact";
  parameter SI.Force NTol = 1e-10 "Tension tolerance for release (keep below PlanarRope.zeroTensionTol)";
  SI.Position gap = flange.s;
  SI.Velocity gapRate = der(gap);
  SI.Acceleration gapAcc = der(gapRate);
  SI.Force N = -flange.f "Compressive contact force (>= 0)";
  Modelica.Blocks.Interfaces.RealOutput fn(unit = "N") = if pre(mode) == 1 then N else 0 "Normal force during sustained contact, zero in flight and during impacts: drives a friction element (e.g. MSL Brake f_normalized with fn_max = 1)";
  Integer mode(start = if contactStart then 1 else 0, fixed = true) "0 free, 1 sustained contact, 2 impact";
  Integer nImpacts(start = 0, fixed = true) "Completed impacts";
  SI.Energy work(start = 0, fixed = true) "Work done by the contact force on the bodies (negative = dissipated)";
protected
  discrete SI.Acceleration aImp(start = 0, fixed = true);
  discrete SI.Time tEnd(start = -1, fixed = true);
  discrete SI.Position gRef(start = 0, fixed = true);
  discrete Real eEff(start = 0, fixed = true);
  Real eCand = if -gapRate < vRest then 0 else e "Restitution an arrival would get";
  Boolean arrive = pre(mode) == 0 and gap < 0 and gapRate < -vEps and gapAcc < -(1 + eCand)*gapRate/tau;
  Boolean rest = pre(mode) == 0 and abs(gapRate) <= vEps and (gap < 0 and gapAcc < -aEps or gap < pre(gRef) - gTol) "closing at rest, or creeping inward past the gap budget";
  Boolean release = pre(mode) <> 0 and N < -NTol;
  Boolean pulseEnd = pre(mode) == 2 and time > pre(tEnd);
initial equation
  assert(not contactStart or abs(gap) <= gTol and abs(gapRate) <= vEps, "UnilateralStop1D: contactStart needs a closed (|gap| <= gTol), stationary (|gap rate| <= vEps) start; start it free (contactStart = false)");
  assert(not contactStart or N >= -NTol, "UnilateralStop1D starts in contact under tension: start it free (contactStart = false)");
equation
  // The same equation count in every mode: the law fixes either the gap acceleration or the force.
  0 = if pre(mode) == 1 then gapAcc + 2*w0*gapRate + w0^2*(gap - pre(gRef))
      elseif pre(mode) == 2 then gapAcc - pre(aImp)
      else N;
  der(work) = N*gapRate;
  when {arrive, rest, release, pulseEnd} then
    if arrive then
      eEff = eCand;
      mode = 2;
      aImp = -(1 + eEff)*gapRate/tau;
      tEnd = time + tau;
      gRef = pre(gRef);
      nImpacts = pre(nImpacts);
    elseif rest then
      eEff = 0;
      mode = 1;
      aImp = 0;
      tEnd = pre(tEnd);
      gRef = gap;
      nImpacts = pre(nImpacts);
    elseif release then
      eEff = pre(eEff);
      mode = 0;
      aImp = 0;
      tEnd = pre(tEnd);
      gRef = pre(gRef);
      nImpacts = pre(nImpacts);
    else
      eEff = pre(eEff);
      mode = if pre(eEff) > 0 then 0 else 1;
      aImp = 0;
      tEnd = pre(tEnd);
      gRef = gap;
      nImpacts = pre(nImpacts) + 1;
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
<p>An arriving contact gets an impact phase of duration <code>tau</code> with a constant gap acceleration that turns the gap rate
from v<sup>-</sup> into -e&middot;v<sup>-</sup>. The model's own equations carry the impulse through whatever mechanism is
attached. A completed impact meets the target rate ratio; arrivals slower than <code>vRest</code> are captured plastically.
Position and impulse carry an O(<code>tau</code>) error (exit gap (1-e)/2&middot;v<sup>-</sup>&middot;tau relative to impact onset;
after a plastic capture this offset is kept as the contact reference), so size <code>tau</code> on the most demanding observable and
check <code>tau</code>/10 when an impact result matters. A contact pulled in tension during the impact drops out, so a coupled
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
<p>Outside this law's scope: statically indeterminate contact sets (the rigid split is arbitrary), impacts on one body that
overlap within <code>tau</code>, Painlev&eacute; situations. Use compliance (MSL <code>ElastoGap</code>) or the exact
impulse tools there.</p>
</html>"));
end UnilateralStop1D;
