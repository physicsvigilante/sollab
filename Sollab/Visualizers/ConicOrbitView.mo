within Sollab.Visualizers;
model ConicOrbitView
  "Zero-event, zero-load 3D visualizer of the instantaneous osculating two-body conic about an explicit centre"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import Modelica.Constants.pi;

  // Regime classification constants
  constant Integer REGIME_INVALID = 0 "Invalid inputs (mu <= 0 or |r - center| <= rMinTol)";
  constant Integer REGIME_ELLIPSE = 1 "Bound elliptical osculating conic (0 <= e < 1 - parabolicTol)";
  constant Integer REGIME_PARABOLA = 2 "Near-parabolic osculating conic (|e - 1| <= parabolicTol)";
  constant Integer REGIME_HYPERBOLA = 3 "Hyperbolic osculating conic (e > 1 + parabolicTol)";
  constant Integer REGIME_RADIAL = 4 "Radial / degenerate conic (|h| <= radialTol * sqrt(mu * r))";

  // Parameters
  parameter Real mu(unit = "m3/s2") = 16.0
    "Central gravitational parameter GM (values <= 0 classify as REGIME_INVALID and hide the curve)";
  parameter Integer nSeg(min = 12) = 72
    "Number of chord segments used to draw the conic (compile-time structural parameter)"
    annotation(Evaluate = true);
  parameter SI.Radius lineRadius(min = 1e-4) = 0.03 "Visual path cylinder radius";
  parameter Real color[3] = {30, 144, 255} "RGB path color in [0, 255]";
  parameter Real specularCoefficient = 0.4 "Surface specular reflection coefficient";
  parameter SI.Position zOffset = 0.0 "Out-of-plane z offset";
  parameter Real radiusWindowFactor(min = 1.01) = 4.0
    "Automatic radial draw window multiplier for open/radial branches when maxRadius == 0";
  parameter SI.Length maxRadius(min = 0.0) = 0.0
    "Explicit maximum draw radius for open/radial branches (0 = automatic radiusWindowFactor * max(r, r_peri))";
  parameter Real parabolicTol(min = 1e-9, max = 0.1) = 1e-3
    "Half-width around e = 1 classified as near-parabolic";
  parameter Real radialTol(min = 1e-12, max = 0.1) = 1e-5
    "Dimensionless angular-momentum threshold |h|/sqrt(mu*r) below which motion is classified as radial";
  parameter SI.Length rMinTol(min = 1e-12) = 1e-6
    "Minimum distance |r - center| below which inputs are classified as invalid";

  // Declared one-way inputs (zero load; attracting centre is explicit, never an implicit origin)
  input SI.Position center[2]
    "Attracting centre position {cx, cy} in the orbital plane";
  input SI.Position r_xy[2]
    "Body position {x, y} in the orbital plane";
  input SI.Velocity v_xy[2]
    "Body velocity {vx, vy} relative to the attracting centre in the orbital plane";

  // Public diagnostic outputs
  output Integer regime "Classified conic regime (0=invalid, 1=ellipse, 2=parabola, 3=hyperbola, 4=radial)";
  output Boolean supported "True iff the instantaneous conic is faithfully drawn (false => hidden)";
  output Real eccentricity "Instantaneous osculating eccentricity |e_vec| (0 when invalid)";
  output SI.Length semiLatusRectum "Instantaneous semi-latus rectum p = h^2 / mu (0 when invalid or radial)";
  output SI.Radius periapsisRadius "Instantaneous periapsis distance r_p = p / (1 + e) (0 when invalid or radial)";
  output Real specificEnergy(unit = "J/kg") "Instantaneous specific two-body energy v^2/2 - mu/r (0 when invalid)";
  output Real specificAngularMomentum(unit = "m2/s") "Instantaneous specific z-angular momentum (r - center) x v";
  output SI.Position pts[nSeg + 1, 3] "Drawn polyline vertices in world coordinates (collapsed to center when hidden)";

protected
  final parameter Integer kMid = div(nSeg, 2) + 1 annotation(Evaluate = true);

  SI.Position dx;
  SI.Position dy;
  SI.Length r_norm;
  SI.Length r_safe;
  Real mu_safe;
  Real v2;
  Real h_z;
  Real eps_raw;
  Real ex;
  Real ey;
  Real ecc_raw;
  Real p_raw;
  Real r_peri_raw;
  Boolean isInvalid;
  Boolean isRadial;
  Boolean isEllipse;
  Boolean isParabola;
  Boolean isHyperbola;
  Boolean useClosedEllipse;
  Boolean validWindow;

  // Perifocal / radial basis
  Real cw;
  Real sw;
  Real ux_r;
  Real uy_r;
  SI.Position x_pf;
  SI.Position y_pf;

  // Regime-specific exact parameterization helpers (no clamping of ecc or p)
  SI.Length r_win;
  SI.Length r_rad_end;
  Boolean splitRadial;

  // Ellipse helpers (eccentric anomaly E anchored at body)
  Real oneMinusE2;
  SI.Length a_ell;
  SI.Length b_ell;
  Real cE0_raw;
  Real sE0_raw;
  Real nE0;
  Real cE0;
  Real sE0;

  // Near-parabolic exact half-tangent helpers (t = tan(nu / 2))
  Real den_t_max;
  Real t_max;
  Real t_body;
  Boolean splitPar;

  // Hyperbola helpers (hyperbolic eccentric anomaly H on physical branch only)
  Real e2m1;
  SI.Length a_hyp;
  SI.Length b_hyp;
  Real u_hyp_max;
  Real H_max;
  Real s_hyp_body;
  Real H_body;
  Boolean splitHyp;

  // Per-vertex work arrays (u_k is strictly dimensionless across all regimes)
  Real u_k[nSeg + 1];
  SI.Position xp_k[nSeg + 1];
  SI.Position yp_k[nSeg + 1];
  SI.Position segVec[nSeg, 3];
  SI.Length segLen[nSeg];
  Real segDir[nSeg, 3];
  SI.Length drawLen[nSeg];
  SI.Length drawDia[nSeg];

  Shape chords[nSeg](
    each shapeType = "cylinder",
    r = pts[1:nSeg, :],
    lengthDirection = segDir,
    each widthDirection = {0.0, 0.0, 1.0},
    length = drawLen,
    width = drawDia,
    height = drawDia,
    each color = color,
    each specularCoefficient = specularCoefficient);

equation
  // Relative state with respect to the explicit attracting centre
  dx = r_xy[1] - center[1];
  dy = r_xy[2] - center[2];
  r_norm = sqrt(dx * dx + dy * dy);
  v2 = v_xy[1] * v_xy[1] + v_xy[2] * v_xy[2];

  // Zero-event domain and regime classification
  isInvalid = noEvent(mu <= 0.0 or r_norm <= rMinTol);
  r_safe = noEvent(if r_norm > rMinTol then r_norm else 1.0);
  mu_safe = noEvent(if mu > 0.0 then mu else 1.0);

  h_z = dx * v_xy[2] - dy * v_xy[1];
  eps_raw = 0.5 * v2 - mu_safe / r_safe;
  ex = (v_xy[2] * h_z) / mu_safe - dx / r_safe;
  ey = (-v_xy[1] * h_z) / mu_safe - dy / r_safe;
  ecc_raw = sqrt(ex * ex + ey * ey);
  p_raw = (h_z * h_z) / mu_safe;
  r_peri_raw = p_raw / (1.0 + ecc_raw);

  isRadial = noEvent((not isInvalid) and abs(h_z) <= radialTol * sqrt(mu_safe * r_safe));
  isEllipse = noEvent((not isInvalid) and (not isRadial) and ecc_raw < 1.0 - parabolicTol);
  isParabola = noEvent((not isInvalid) and (not isRadial) and abs(ecc_raw - 1.0) <= parabolicTol);
  isHyperbola = noEvent((not isInvalid) and (not isRadial) and ecc_raw > 1.0 + parabolicTol);

  regime = noEvent(
    if isInvalid then REGIME_INVALID
    elseif isRadial then REGIME_RADIAL
    elseif isEllipse then REGIME_ELLIPSE
    elseif isParabola then REGIME_PARABOLA
    else REGIME_HYPERBOLA);

  // Radial unit vector and perifocal basis (periapsis unit vector; falls back to radial unit vector for e == 0)
  ux_r = dx / r_safe;
  uy_r = dy / r_safe;
  cw = noEvent(if ecc_raw > 1e-10 then ex / ecc_raw else ux_r);
  sw = noEvent(if ecc_raw > 1e-10 then ey / ecc_raw else uy_r);
  x_pf = dx * cw + dy * sw;
  y_pf = -dx * sw + dy * cw;

  // Bounded radial draw window for open/radial conics
  r_win = noEvent(
    if maxRadius > 0.0 then maxRadius
    else radiusWindowFactor * max(r_safe, r_peri_raw));

  // A near-parabolic ellipse whose apoapsis actually fits inside r_win can be drawn as a full closed ellipse
  den_t_max = p_raw - r_win * (1.0 - ecc_raw);
  useClosedEllipse = noEvent(
    isEllipse or (isParabola and ecc_raw < 1.0 and den_t_max <= 1e-9 * max(p_raw, 1e-12)));

  // Validity of window without clamping or substitute curves
  validWindow = noEvent(
    if isInvalid then false
    elseif useClosedEllipse then true
    elseif isRadial then (r_win >= r_safe * (1.0 - 1e-9) and r_win > rMinTol)
    else (r_win > r_peri_raw * (1.0 + 1e-6) and r_safe <= r_win * (1.0 + 1e-9)));

  supported = validWindow;

  // Public observables (exact un-clamped values; zeroed when invalid)
  eccentricity = noEvent(if isInvalid then 0.0 else ecc_raw);
  semiLatusRectum = noEvent(if isInvalid or isRadial then 0.0 else p_raw);
  periapsisRadius = noEvent(if isInvalid or isRadial then 0.0 else r_peri_raw);
  specificEnergy = noEvent(if isInvalid then 0.0 else eps_raw);
  specificAngularMomentum = noEvent(if isInvalid then 0.0 else h_z);

  // --- Branch 1: Exact closed ellipse via eccentric anomaly E anchored at body ---
  oneMinusE2 = noEvent(if useClosedEllipse then max(1.0 - ecc_raw * ecc_raw, 1e-12) else 1.0);
  a_ell = noEvent(if useClosedEllipse then p_raw / oneMinusE2 else 1.0);
  b_ell = noEvent(if useClosedEllipse then p_raw / sqrt(oneMinusE2) else 1.0);
  cE0_raw = noEvent(if useClosedEllipse then (x_pf / a_ell) + ecc_raw else 1.0);
  sE0_raw = noEvent(if useClosedEllipse then y_pf / b_ell else 0.0);
  nE0 = max(sqrt(cE0_raw * cE0_raw + sE0_raw * sE0_raw), 1e-12);
  cE0 = cE0_raw / nE0;
  sE0 = sE0_raw / nE0;

  // --- Branch 2: Exact near-parabolic open arc via half-tangent t = tan(nu / 2) ---
  t_max = noEvent(
    if isParabola and (not useClosedEllipse) and validWindow then
      sqrt(max((r_win * (1.0 + ecc_raw) - p_raw) / max(den_t_max, 1e-12), 0.0))
    else 1.0);
  t_body = noEvent(
    if isParabola and (not useClosedEllipse) and validWindow then
      y_pf / max(r_safe + x_pf, 1e-12)
    else 0.0);
  splitPar = noEvent(abs(t_body) < 0.999 * t_max and t_max > 1e-9);

  // --- Branch 3: Exact hyperbolic physical branch via hyperbolic anomaly H ---
  e2m1 = noEvent(if isHyperbola then max(ecc_raw * ecc_raw - 1.0, 1e-12) else 1.0);
  a_hyp = noEvent(if isHyperbola then p_raw / e2m1 else 1.0);
  b_hyp = noEvent(if isHyperbola then p_raw / sqrt(e2m1) else 1.0);
  u_hyp_max = noEvent(
    if isHyperbola and validWindow then max((r_win / a_hyp + 1.0) / max(ecc_raw, 1.0), 1.0)
    else 1.0);
  H_max = noEvent(log(u_hyp_max + sqrt(max(u_hyp_max * u_hyp_max - 1.0, 0.0))));
  s_hyp_body = noEvent(if isHyperbola and validWindow then y_pf / b_hyp else 0.0);
  H_body = noEvent(
    if s_hyp_body >= 0.0 then log(s_hyp_body + sqrt(s_hyp_body * s_hyp_body + 1.0))
    else -log(-s_hyp_body + sqrt(s_hyp_body * s_hyp_body + 1.0)));
  splitHyp = noEvent(abs(H_body) < 0.999 * H_max and H_max > 1e-9);

  // --- Branch 4: Exact radial line segment from centre to turnaround or r_win ---
  r_rad_end = noEvent(
    if isRadial and validWindow then
      (if eps_raw < -mu_safe / r_win then -mu_safe / eps_raw else r_win)
    else 1.0);
  splitRadial = noEvent(r_rad_end - r_safe > 1e-6 * r_rad_end and r_safe > 1e-6 * r_rad_end);

  // Evaluate exact polyline vertices across all regimes without events
  for k in 1:nSeg + 1 loop
    u_k[k] = noEvent(
      if not supported then
        0.0
      elseif useClosedEllipse then
        2.0 * pi * (k - 1) / nSeg
      elseif isParabola then
        (if splitPar then
          (if k <= kMid then -t_max + (t_body + t_max) * (k - 1) / (kMid - 1)
           else t_body + (t_max - t_body) * (k - kMid) / (nSeg + 1 - kMid))
         else -t_max + 2.0 * t_max * (k - 1) / nSeg)
      elseif isHyperbola then
        (if splitHyp then
          (if k <= kMid then -H_max + (H_body + H_max) * (k - 1) / (kMid - 1)
           else H_body + (H_max - H_body) * (k - kMid) / (nSeg + 1 - kMid))
         else -H_max + 2.0 * H_max * (k - 1) / nSeg)
      else
        (if splitRadial then
          (if k <= kMid then (r_safe / r_rad_end) * (k - 1) / (kMid - 1)
           else (r_safe / r_rad_end) + (1.0 - r_safe / r_rad_end) * (k - kMid) / (nSeg + 1 - kMid))
         else (k - 1) / nSeg));

    xp_k[k] = noEvent(
      if not supported then
        0.0
      elseif useClosedEllipse then
        a_ell * ((cE0 * cos(u_k[k]) - sE0 * sin(u_k[k])) - ecc_raw)
      elseif isParabola then
        p_raw * (1.0 - u_k[k] * u_k[k])
          / max((1.0 + ecc_raw) + (1.0 - ecc_raw) * u_k[k] * u_k[k], 1e-12)
      elseif isHyperbola then
        a_hyp * (ecc_raw - cosh(u_k[k]))
      else
        r_rad_end * u_k[k]);

    yp_k[k] = noEvent(
      if not supported then
        0.0
      elseif useClosedEllipse then
        b_ell * (sE0 * cos(u_k[k]) + cE0 * sin(u_k[k]))
      elseif isParabola then
        2.0 * p_raw * u_k[k]
          / max((1.0 + ecc_raw) + (1.0 - ecc_raw) * u_k[k] * u_k[k], 1e-12)
      elseif isHyperbola then
        b_hyp * sinh(u_k[k])
      else
        0.0);

    pts[k, 1] = noEvent(
      if not supported then center[1]
      elseif isRadial then center[1] + xp_k[k] * ux_r
      else center[1] + xp_k[k] * cw - yp_k[k] * sw);
    pts[k, 2] = noEvent(
      if not supported then center[2]
      elseif isRadial then center[2] + xp_k[k] * uy_r
      else center[2] + xp_k[k] * sw + yp_k[k] * cw);
    pts[k, 3] = zOffset;
  end for;

  // Drive cylinder chords directly so unsupported regimes hide cleanly with zero geometry and zero events
  for k in 1:nSeg loop
    segVec[k, 1] = pts[k + 1, 1] - pts[k, 1];
    segVec[k, 2] = pts[k + 1, 2] - pts[k, 2];
    segVec[k, 3] = pts[k + 1, 3] - pts[k, 3];
    segLen[k] = sqrt(segVec[k, 1]^2 + segVec[k, 2]^2 + segVec[k, 3]^2);
    segDir[k, 1] = noEvent(if segLen[k] > 1e-12 then segVec[k, 1] / segLen[k] else 1.0);
    segDir[k, 2] = noEvent(if segLen[k] > 1e-12 then segVec[k, 2] / segLen[k] else 0.0);
    segDir[k, 3] = noEvent(if segLen[k] > 1e-12 then segVec[k, 3] / segLen[k] else 0.0);
    drawLen[k] = noEvent(if supported then segLen[k] else 0.0);
    drawDia[k] = noEvent(if supported and segLen[k] > 1e-12 then 2.0 * lineRadius else 0.0);
  end for;

  annotation(
    Documentation(info = "<html>
<p>Zero-load, zero-event 3D visualizer of the <b>instantaneous osculating two-body Keplerian conic</b>
defined by position <code>r_xy</code>, relative velocity <code>v_xy</code>, and gravitational parameter
<code>mu</code> about the explicitly stated attracting centre <code>center</code>.</p>
<p><b>Important physical meaning:</b> This component draws the instantaneous osculating two-body conic
about <code>center</code> alone. Under perturbations, drag, thrust, third bodies, oblateness, or any
non-central force, the osculating conic is <b>not</b> the actual future or past trajectory of the body;
it is the tangent Keplerian orbit the body would follow if all forces other than the central inverse-square
attraction <code>-mu * (r - center) / |r - center|^3</code> vanished at the current instant.</p>
<p><b>Regime classification &amp; faithful rendering (no clamping):</b></p>
<ul>
  <li><code>REGIME_ELLIPSE (1)</code>: draws the exact closed ellipse parameterized by eccentric anomaly
      anchored at the current body position.</li>
  <li><code>REGIME_PARABOLA (2)</code>: draws the exact un-clamped near-parabolic conic using the
      half-tangent parameterization <code>t = tan(nu/2)</code> over a bounded radial window
      <code>r &lt;= r_win</code> (or the full closed ellipse if <code>e &lt; 1</code> and apoapsis lies inside
      <code>r_win</code>).</li>
  <li><code>REGIME_HYPERBOLA (3)</code>: draws <b>only the physically traversed branch</b> via hyperbolic
      anomaly <code>H</code> over the bounded window <code>r &lt;= r_win</code>, never crossing the asymptote.</li>
  <li><code>REGIME_RADIAL (4)</code>: draws the radial line segment from <code>center</code> to the exact
      turnaround radius <code>-mu / eps</code> (if bound inside <code>r_win</code>) or to <code>r_win</code>.</li>
  <li><code>REGIME_INVALID (0)</code> (or unsupported window, e.g. <code>r_norm &gt; maxRadius &gt; 0</code>):
      sets <code>supported = false</code> and hides all chords with zero dimensions; never draws a substitute curve.</li>
</ul>
<p>All regime switches use <code>noEvent(...)</code> and a compile-time segment count <code>nSeg</code>
so enabling or disabling the visualizer never injects solver events or alters mechanical states.</p>
</html>"));
end ConicOrbitView;
