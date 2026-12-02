package Orbits
  "Native orbital-mechanics investigations: tangential burns and inelastic capture"

  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import PM = PlanarMechanics;

  model OsculatingOrbitView
    "Chord-tessellated 3D visualizer of the instantaneous bound Keplerian conic (visual only, zero events)"
    parameter Real mu(unit = "m3/s2", min = 1e-9) = 16.0 "Central gravitational parameter GM";
    parameter Integer nSeg(min = 12) = 48 "Number of chord segments around the closed conic"
      annotation(Evaluate = true);
    parameter SI.Radius lineRadius(min = 1e-4) = 0.03 "Visual path cylinder radius";
    parameter Real color[3] = {30, 144, 255} "RGB path color in [0, 255]";
    parameter SI.Position zOffset = 0.0 "Out-of-plane z offset";

    input SI.Position r_xy[2] "Orbiter position {x, y} in orbital plane";
    input SI.Velocity v_xy[2] "Orbiter velocity {vx, vy} in orbital plane";

  protected
    Real r_norm;
    Real h_z;
    Real ex;
    Real ey;
    Real ecc;
    Real ecc_clamped;
    Real p_latus;
    Real cw;
    Real sw;
    SI.Position pts[nSeg + 1, 3];
    Sollab.Visualizers.RodView chords[nSeg](each radius = lineRadius, each color = color);

  equation
    r_norm = max(sqrt(r_xy[1]^2 + r_xy[2]^2), 1e-9);
    h_z = r_xy[1] * v_xy[2] - r_xy[2] * v_xy[1];
    ex = (v_xy[2] * h_z) / mu - r_xy[1] / r_norm;
    ey = (-v_xy[1] * h_z) / mu - r_xy[2] / r_norm;
    ecc = sqrt(ex^2 + ey^2);
    ecc_clamped = noEvent(min(ecc, 0.98));
    p_latus = noEvent(max(h_z^2 / mu, 1e-6));
    cw = noEvent(if ecc > 1e-8 then ex / ecc else 1.0);
    sw = noEvent(if ecc > 1e-8 then ey / ecc else 0.0);

    for k in 1:nSeg + 1 loop
      pts[k, 1] = (p_latus / (1.0 + ecc_clamped * cos(2.0 * Modelica.Constants.pi * (k - 1) / nSeg)))
        * (cos(2.0 * Modelica.Constants.pi * (k - 1) / nSeg) * cw
           - sin(2.0 * Modelica.Constants.pi * (k - 1) / nSeg) * sw);
      pts[k, 2] = (p_latus / (1.0 + ecc_clamped * cos(2.0 * Modelica.Constants.pi * (k - 1) / nSeg)))
        * (cos(2.0 * Modelica.Constants.pi * (k - 1) / nSeg) * sw
           + sin(2.0 * Modelica.Constants.pi * (k - 1) / nSeg) * cw);
      pts[k, 3] = zOffset;
    end for;

    for k in 1:nSeg loop
      chords[k].A = pts[k, :];
      chords[k].B = pts[k + 1, :];
    end for;
  end OsculatingOrbitView;

  model SampledTrailView
    "Experimental sampled polyline trail using discrete time events (for animation-invariance benchmarking)"
    parameter Integer nPts(min = 4) = 40 "Number of recorded trajectory samples"
      annotation(Evaluate = true);
    parameter SI.Time dtSample(min = 1e-4) = 0.5 "Sampling interval between recorded breadcrumbs";
    parameter SI.Radius lineRadius(min = 1e-4) = 0.025 "Visual trail cylinder radius";
    parameter Real color[3] = {255, 140, 0} "RGB trail color in [0, 255]";
    parameter SI.Position zOffset = -0.02 "Out-of-plane z offset";

    input SI.Position r_xy[2] "Current body position {x, y}";

  protected
    discrete Integer count(start = 0, fixed = true);
    discrete SI.Position hist[nPts, 3](each start = 0.0, each fixed = true);
    Sollab.Visualizers.RodView segs[nPts - 1](each radius = lineRadius, each color = color);

  equation
    when initial() then
      count = 1;
      for k in 1:nPts loop
        hist[k, 1] = r_xy[1];
        hist[k, 2] = r_xy[2];
        hist[k, 3] = zOffset;
      end for;
    elsewhen sample(dtSample, dtSample) then
      count = min(pre(count) + 1, nPts);
      for k in 1:nPts loop
        hist[k, 1] = if k >= pre(count) + 1 then r_xy[1] else pre(hist[k, 1]);
        hist[k, 2] = if k >= pre(count) + 1 then r_xy[2] else pre(hist[k, 2]);
        hist[k, 3] = zOffset;
      end for;
    end when;

    for k in 1:nPts - 1 loop
      segs[k].A = hist[k, :];
      segs[k].B = hist[k + 1, :];
    end for;
  end SampledTrailView;

  model TangentialBurnMultiBody
    "Route A: Native MSL MultiBody PointGravity with instantaneous tangential velocity jump via when/reinit"
    parameter Real mu(unit = "m3/s2", min = 1e-9) = 16.0 "Central gravitational parameter GM";
    parameter SI.Mass m(min = 1e-6) = 1.0 "Orbiter mass";
    parameter SI.Radius R_central(min = 1e-6) = 1.0 "Central body surface radius";
    parameter SI.Radius r0(min = 1e-6) = 2.0 "Initial circular orbit radius (r0 > R_central)";
    parameter Real speedFactor(min = 0.05) = 1.25 "Post-burn tangential speed multiplier kappa = v+/v_c";
    parameter SI.Time t_burn(min = 0.0) = Modelica.Constants.pi * sqrt(r0^3 / mu)
      "Burn time (default: half initial circular period)";
    parameter Boolean stopOnSurfaceImpact = true "Terminate if r <= R_central"
      annotation(Evaluate = true);
    parameter Boolean animate = true "Enable 3D visualization"
      annotation(Evaluate = true);
    parameter Boolean showOsculatingOrbit = true "Show zero-event osculating ellipse chords"
      annotation(Evaluate = true);
    parameter Boolean showSampledTrail = false "Enable discrete sampled trail (invariance test)"
      annotation(Evaluate = true);

    final parameter SI.Velocity v_c = sqrt(mu / r0) "Initial circular speed";
    final parameter SI.Time T0 = 2.0 * Modelica.Constants.pi * sqrt(r0^3 / mu) "Initial circular period";

    inner MB.World world(
      gravityType = MB.Types.GravityTypes.PointGravity,
      mu = mu,
      enableAnimation = animate,
      animateWorld = false,
      animateGravity = animate,
      gravitySphereDiameter = 2.0 * R_central,
      gravitySphereColor = {65, 130, 195},
      nominalLength = r0);

    MB.Parts.PointMass sat(
      m = m,
      stateSelect = StateSelect.always,
      animation = animate,
      sphereDiameter = 0.25 * R_central,
      sphereColor = {230, 75, 45},
      r_0(start = {r0, 0.0, 0.0}, each fixed = true),
      v_0(start = {0.0, v_c, 0.0}, each fixed = true));

    OsculatingOrbitView orbitView(
      mu = mu,
      lineRadius = 0.025 * R_central,
      r_xy = {sat.r_0[1], sat.r_0[2]},
      v_xy = {sat.v_0[1], sat.v_0[2]}) if animate and showOsculatingOrbit;

    SampledTrailView trailView(
      nPts = 40,
      dtSample = 0.5,
      lineRadius = 0.02 * R_central,
      r_xy = {sat.r_0[1], sat.r_0[2]}) if animate and showSampledTrail;

    MB.Visualizers.Advanced.Vector velArrow(
      r = sat.r_0,
      R = MB.Frames.nullRotation(),
      coordinates = 0.35 * sat.v_0,
      quantity = MB.Types.VectorQuantity.Velocity,
      color = {240, 180, 30}) if animate;

    // Physical observables
    SI.Radius r "Radial distance from central body";
    SI.Velocity speed "Orbital speed";
    Real rdotv(unit = "m2/s") "Radial rate r . v (zero at apsides)";
    Real eps(unit = "J/kg") "Specific mechanical energy v^2/2 - mu/r";
    Real h_z(unit = "m2/s") "Specific z-angular momentum x*vy - y*vx";
    Real ecc "Instantaneous eccentricity magnitude |e_vec|";
    SI.Energy E_total "Total mechanical energy m * eps";

    // Event latches & apsis diagnostics
    discrete Boolean burned(start = false, fixed = true);
    discrete Boolean impacted(start = false, fixed = true);
    discrete SI.Time t_impact(start = -1.0, fixed = true);
    discrete Integer n_apo(start = 0, fixed = true);
    discrete Integer n_peri(start = 0, fixed = true);
    discrete SI.Radius r_apo_last(start = 0.0, fixed = true);
    discrete SI.Radius r_peri_last(start = 0.0, fixed = true);
    discrete SI.Velocity v_apo_last(start = 0.0, fixed = true);
    discrete SI.Velocity v_peri_last(start = 0.0, fixed = true);
    discrete SI.Time t_apo_last(start = 0.0, fixed = true);
    discrete SI.Time t_apo_prev(start = 0.0, fixed = true);
    discrete SI.Time T_apo_meas(start = 0.0, fixed = true);
    discrete SI.Time t_peri_last(start = 0.0, fixed = true);
    discrete SI.Time t_peri_prev(start = 0.0, fixed = true);
    discrete SI.Time T_peri_meas(start = 0.0, fixed = true);

  protected
    Real ex;
    Real ey;
    Real v_post_x;
    Real v_post_y;

  initial algorithm
    assert(r0 > R_central, "Initial orbit radius r0 must strictly exceed R_central.");
    assert(mu > 0.0, "Gravitational parameter mu must be positive.");

  equation
    r = sqrt(sat.r_0[1]^2 + sat.r_0[2]^2 + sat.r_0[3]^2);
    speed = sqrt(sat.v_0[1]^2 + sat.v_0[2]^2 + sat.v_0[3]^2);
    rdotv = sat.r_0[1] * sat.v_0[1] + sat.r_0[2] * sat.v_0[2] + sat.r_0[3] * sat.v_0[3];
    eps = 0.5 * speed^2 - mu / r;
    h_z = sat.r_0[1] * sat.v_0[2] - sat.r_0[2] * sat.v_0[1];
    ex = (sat.v_0[2] * h_z) / mu - sat.r_0[1] / r;
    ey = (-sat.v_0[1] * h_z) / mu - sat.r_0[2] / r;
    ecc = sqrt(ex^2 + ey^2);
    E_total = m * eps;

    // Continuous candidate post-burn velocity (MLS 8.3.6 safe)
    v_post_x = speedFactor * sat.v_0[1];
    v_post_y = speedFactor * sat.v_0[2];

    when time >= t_burn and not pre(burned) then
      burned = true;
      reinit(sat.v_0[1], v_post_x);
      reinit(sat.v_0[2], v_post_y);
    end when;

    // Apsis detection after burn (circular orbit before burn has rdotv == 0 identically)
    when pre(burned) and time > t_burn + 1e-3 and rdotv <= 0.0 then
      n_apo = pre(n_apo) + 1;
      r_apo_last = r;
      v_apo_last = speed;
      t_apo_prev = pre(t_apo_last);
      t_apo_last = time;
      T_apo_meas = if pre(n_apo) >= 1 then time - pre(t_apo_last) else 0.0;
    end when;

    when pre(burned) and time > t_burn + 1e-3 and rdotv >= 0.0 then
      n_peri = pre(n_peri) + 1;
      r_peri_last = r;
      v_peri_last = speed;
      t_peri_prev = pre(t_peri_last);
      t_peri_last = time;
      T_peri_meas = if pre(n_peri) >= 1 then time - pre(t_peri_last) else 0.0;
    end when;

    when r <= R_central and not pre(impacted) then
      impacted = true;
      t_impact = time;
      if stopOnSurfaceImpact then
        terminate("Orbiter intersected central body surface (r <= R_central).");
      end if;
    end when;

    assert(stopOnSurfaceImpact or not impacted, "Orbiter intersected central body surface (r <= R_central).");

    annotation(experiment(StopTime = 50.0, Tolerance = 1e-10, Interval = 0.02));
  end TangentialBurnMultiBody;

  model TangentialBurnPlanar
    "Route B: PlanarMechanics Body + WorldForce driven by explicit inverse-square central force signal"
    parameter Real mu(unit = "m3/s2", min = 1e-9) = 16.0 "Central gravitational parameter GM";
    parameter SI.Mass m(min = 1e-6) = 1.0 "Orbiter mass";
    parameter SI.Radius R_central(min = 1e-6) = 1.0 "Central body surface radius";
    parameter SI.Radius r0(min = 1e-6) = 2.0 "Initial circular orbit radius";
    parameter Real speedFactor(min = 0.05) = 1.25 "Post-burn tangential speed multiplier kappa = v+/v_c";
    parameter SI.Time t_burn(min = 0.0) = Modelica.Constants.pi * sqrt(r0^3 / mu) "Burn time";
    parameter Boolean stopOnSurfaceImpact = true annotation(Evaluate = true);
    parameter Boolean animate = true annotation(Evaluate = true);

    final parameter SI.Velocity v_c = sqrt(mu / r0);

    inner PM.PlanarWorld planarWorld(
      constantGravity = {0.0, 0.0},
      enableAnimation = animate,
      animateWorld = false,
      animateGravity = false,
      nominalLength = r0);

    PM.Parts.Body sat(
      m = m,
      I = 1e-3,
      enableGravity = false,
      stateSelect = StateSelect.always,
      animate = animate,
      sphereDiameter = 0.25 * R_central,
      sphereColor = {230, 75, 45},
      r(start = {r0, 0.0}, each fixed = true),
      v(start = {0.0, v_c}, each fixed = true),
      phi(start = 0.0, fixed = true),
      w(start = 0.0, fixed = true));

    // Must explicitly override resolveInFrame = world (default is frame_b!)
    PM.Sources.WorldForce centralGravity(
      resolveInFrame = MB.Types.ResolveInFrameB.world,
      animation = false);

    MB.Visualizers.Advanced.Shape centralBody(
      shapeType = "sphere",
      r = {-R_central, 0.0, 0.0},
      lengthDirection = {1, 0, 0},
      widthDirection = {0, 1, 0},
      length = 2.0 * R_central,
      width = 2.0 * R_central,
      height = 2.0 * R_central,
      color = {65, 130, 195}) if animate;

    OsculatingOrbitView orbitView(
      mu = mu,
      lineRadius = 0.025 * R_central,
      r_xy = sat.r,
      v_xy = sat.v) if animate;

    SI.Radius r;
    SI.Velocity speed;
    Real rdotv(unit = "m2/s");
    Real eps(unit = "J/kg");
    Real h_z(unit = "m2/s");
    Real ecc;
    SI.Energy E_total;

    discrete Boolean burned(start = false, fixed = true);
    discrete Boolean impacted(start = false, fixed = true);
    discrete SI.Time t_impact(start = -1.0, fixed = true);
    discrete Integer n_apo(start = 0, fixed = true);
    discrete Integer n_peri(start = 0, fixed = true);
    discrete SI.Radius r_apo_last(start = 0.0, fixed = true);
    discrete SI.Radius r_peri_last(start = 0.0, fixed = true);
    discrete SI.Time t_apo_last(start = 0.0, fixed = true);
    discrete SI.Time T_apo_meas(start = 0.0, fixed = true);

  protected
    Real ex;
    Real ey;
    Real v_post_x;
    Real v_post_y;

  initial algorithm
    assert(r0 > R_central, "Initial orbit radius r0 must strictly exceed R_central.");

  equation
    connect(centralGravity.frame_b, sat.frame_a);

    r = sqrt(sat.r[1]^2 + sat.r[2]^2);
    speed = sqrt(sat.v[1]^2 + sat.v[2]^2);
    rdotv = sat.r[1] * sat.v[1] + sat.r[2] * sat.v[2];
    eps = 0.5 * speed^2 - mu / r;
    h_z = sat.r[1] * sat.v[2] - sat.r[2] * sat.v[1];
    ex = (sat.v[2] * h_z) / mu - sat.r[1] / r;
    ey = (-sat.v[1] * h_z) / mu - sat.r[2] / r;
    ecc = sqrt(ex^2 + ey^2);
    E_total = m * eps;

    // Hand-written inverse-square central force law wired via WorldForce
    centralGravity.force[1] = -mu * m * sat.r[1] / (r^3);
    centralGravity.force[2] = -mu * m * sat.r[2] / (r^3);
    centralGravity.force[3] = 0.0;

    v_post_x = speedFactor * sat.v[1];
    v_post_y = speedFactor * sat.v[2];

    when time >= t_burn and not pre(burned) then
      burned = true;
      reinit(sat.v[1], v_post_x);
      reinit(sat.v[2], v_post_y);
    end when;

    when pre(burned) and time > t_burn + 1e-3 and rdotv <= 0.0 then
      n_apo = pre(n_apo) + 1;
      r_apo_last = r;
      t_apo_last = time;
      T_apo_meas = if pre(n_apo) >= 1 then time - pre(t_apo_last) else 0.0;
    end when;

    when pre(burned) and time > t_burn + 1e-3 and rdotv >= 0.0 then
      n_peri = pre(n_peri) + 1;
      r_peri_last = r;
    end when;

    when r <= R_central and not pre(impacted) then
      impacted = true;
      t_impact = time;
      if stopOnSurfaceImpact then
        terminate("Orbiter intersected central body surface (r <= R_central).");
      end if;
    end when;

    assert(stopOnSurfaceImpact or not impacted, "Orbiter intersected central body surface (r <= R_central).");

    annotation(experiment(StopTime = 50.0, Tolerance = 1e-10, Interval = 0.02));
  end TangentialBurnPlanar;

  model InelasticCaptureMultiBody
    "Single-run native MultiBody inelastic orbital capture via when/reinit with explicit pre/post mass accounting"
    parameter Real mu(unit = "m3/s2", min = 1e-9) = 25.0 "Central gravitational parameter GM";
    parameter SI.Radius R_central(min = 1e-6) = 0.5 "Central body surface radius";
    parameter SI.Radius r0(min = 1e-6) = 4.0 "Initial circular orbit radius";
    parameter SI.Mass m1(min = 1e-6) = 2.0 "Orbiting body mass";
    parameter SI.Mass m2(min = 1e-6) = 1.0 "Incoming radial body mass";
    parameter SI.Velocity v_in(min = 0.0) = 3.0 "Inward radial arrival speed of m2 at r0";
    parameter SI.Time t_hit(min = 0.0) = 2.0 "Encounter time after circular cruise";
    parameter Boolean stopOnSurfaceImpact = true annotation(Evaluate = true);
    parameter Boolean animate = true annotation(Evaluate = true);

    final parameter SI.Velocity v_c = sqrt(mu / r0) "Circular orbital speed at r0";
    final parameter SI.Mass m_merged = m1 + m2 "Merged mass after completely inelastic sticking";

    inner MB.World world(
      gravityType = MB.Types.GravityTypes.PointGravity,
      mu = mu,
      enableAnimation = animate,
      animateWorld = false,
      animateGravity = animate,
      gravitySphereDiameter = 2.0 * R_central,
      gravitySphereColor = {65, 130, 195},
      nominalLength = r0);

    // Note: PointMass.m is a fixed parameter; by weak equivalence, specific acceleration
    // -mu*r/r^3 is mass-independent, so m_eff is tracked explicitly for total energy/momentum.
    MB.Parts.PointMass body(
      m = m_merged,
      stateSelect = StateSelect.always,
      animation = animate,
      sphereDiameter = 0.35 * R_central,
      sphereColor = {230, 75, 45},
      r_0(start = {r0, 0.0, 0.0}, each fixed = true),
      v_0(start = {0.0, v_c, 0.0}, each fixed = true));

    OsculatingOrbitView orbitView(
      mu = mu,
      lineRadius = 0.03 * R_central,
      r_xy = {body.r_0[1], body.r_0[2]},
      v_xy = {body.v_0[1], body.v_0[2]}) if animate;

    // Observables
    SI.Radius r;
    SI.Velocity speed;
    Real rdotv(unit = "m2/s");
    Real eps(unit = "J/kg") "Specific mechanical energy";
    Real h_z(unit = "m2/s") "Specific angular momentum";
    Real ecc "Instantaneous eccentricity";
    SI.Mass m_active "True active mass (m1 before hit, m1 + m2 after hit)";
    SI.Energy E_active "Total mechanical energy of active body";
    discrete SI.Energy E_dissipated(start = 0.0, fixed = true)
      "Mechanical energy dissipated in the inelastic sticking";

    discrete Boolean captured(start = false, fixed = true);
    discrete Boolean impacted(start = false, fixed = true);
    discrete SI.Time t_impact(start = -1.0, fixed = true);
    discrete Integer n_peri(start = 0, fixed = true);
    discrete Integer n_apo(start = 0, fixed = true);
    discrete SI.Radius r_peri_last(start = 0.0, fixed = true);
    discrete SI.Radius r_apo_last(start = 0.0, fixed = true);
    discrete SI.Time t_peri_last(start = 0.0, fixed = true);
    discrete SI.Time T_peri_meas(start = 0.0, fixed = true);

  protected
    Real ux;
    Real uy;
    Real v_in_x;
    Real v_in_y;
    Real v_post_x;
    Real v_post_y;
    Real dK_loss;
    Real ex;
    Real ey;

  initial algorithm
    assert(r0 > R_central, "Initial radius r0 must strictly exceed R_central.");

  equation
    r = sqrt(body.r_0[1]^2 + body.r_0[2]^2 + body.r_0[3]^2);
    speed = sqrt(body.v_0[1]^2 + body.v_0[2]^2 + body.v_0[3]^2);
    rdotv = body.r_0[1] * body.v_0[1] + body.r_0[2] * body.v_0[2] + body.r_0[3] * body.v_0[3];
    eps = 0.5 * speed^2 - mu / r;
    h_z = body.r_0[1] * body.v_0[2] - body.r_0[2] * body.v_0[1];
    ex = (body.v_0[2] * h_z) / mu - body.r_0[1] / r;
    ey = (-body.v_0[1] * h_z) / mu - body.r_0[2] / r;
    ecc = sqrt(ex^2 + ey^2);

    m_active = if captured then m_merged else m1;
    E_active = m_active * eps;

    // Unit outward radial vector at current position; incoming m2 arrives radially inward
    ux = body.r_0[1] / r;
    uy = body.r_0[2] / r;
    v_in_x = -v_in * ux;
    v_in_y = -v_in * uy;
    v_post_x = (m1 * body.v_0[1] + m2 * v_in_x) / m_merged;
    v_post_y = (m1 * body.v_0[2] + m2 * v_in_y) / m_merged;
    dK_loss = 0.5 * (m1 * m2 / m_merged) * ((body.v_0[1] - v_in_x)^2 + (body.v_0[2] - v_in_y)^2);

    when time >= t_hit and not pre(captured) then
      captured = true;
      E_dissipated = dK_loss;
      reinit(body.v_0[1], v_post_x);
      reinit(body.v_0[2], v_post_y);
    end when;

    when pre(captured) and time > t_hit + 1e-3 and rdotv >= 0.0 then
      n_peri = pre(n_peri) + 1;
      r_peri_last = r;
      t_peri_last = time;
      T_peri_meas = if pre(n_peri) >= 1 then time - pre(t_peri_last) else 0.0;
    end when;

    when pre(captured) and time > t_hit + 1e-3 and rdotv <= 0.0 then
      n_apo = pre(n_apo) + 1;
      r_apo_last = r;
    end when;

    when r <= R_central and not pre(impacted) then
      impacted = true;
      t_impact = time;
      if stopOnSurfaceImpact then
        terminate("Merged body intersected central body surface (r <= R_central).");
      end if;
    end when;

    assert(stopOnSurfaceImpact or not impacted, "Merged body intersected central body surface (r <= R_central).");

    annotation(experiment(StopTime = 22.0, Tolerance = 1e-10, Interval = 0.01));
  end InelasticCaptureMultiBody;

  model InelasticCapturePhase1
    "Two-phase chaining Phase 1: two distinct PointMass bodies (m1 orbiting, m2 infalling) until encounter"
    parameter Real mu(unit = "m3/s2", min = 1e-9) = 25.0;
    parameter SI.Radius R_central(min = 1e-6) = 0.5;
    parameter SI.Radius r0(min = 1e-6) = 4.0;
    parameter SI.Mass m1(min = 1e-6) = 2.0;
    parameter SI.Mass m2(min = 1e-6) = 1.0;
    parameter SI.Position r2_init[2] = {6.0, 0.0} "Initial position of radial infaller m2";
    parameter SI.Velocity v2_init[2] = {-1.0, 0.0} "Initial velocity of radial infaller m2";
    parameter SI.Angle theta1_init = -0.5 "Initial orbital angle of m1 so both meet at (r0, 0)";
    parameter Boolean animate = false annotation(Evaluate = true);

    final parameter SI.Velocity v_c = sqrt(mu / r0);

    inner MB.World world(
      gravityType = MB.Types.GravityTypes.PointGravity,
      mu = mu,
      enableAnimation = animate,
      animateWorld = false,
      animateGravity = animate,
      gravitySphereDiameter = 2.0 * R_central,
      nominalLength = r0);

    MB.Parts.PointMass sat1(
      m = m1,
      stateSelect = StateSelect.always,
      animation = animate,
      r_0(start = {r0 * cos(theta1_init), r0 * sin(theta1_init), 0.0}, each fixed = true),
      v_0(start = {-v_c * sin(theta1_init), v_c * cos(theta1_init), 0.0}, each fixed = true));

    MB.Parts.PointMass imp2(
      m = m2,
      stateSelect = StateSelect.always,
      animation = animate,
      r_0(start = {r2_init[1], r2_init[2], 0.0}, each fixed = true),
      v_0(start = {v2_init[1], v2_init[2], 0.0}, each fixed = true));

    SI.Radius r1;
    SI.Radius r2;
    SI.Distance separation;
    SI.Energy E1;
    SI.Energy E2;
    SI.Energy E_total;
    Real p_total_x(unit = "kg.m/s");
    Real p_total_y(unit = "kg.m/s");
    SI.Velocity v_merged_x;
    SI.Velocity v_merged_y;

  equation
    r1 = sqrt(sat1.r_0[1]^2 + sat1.r_0[2]^2 + sat1.r_0[3]^2);
    r2 = sqrt(imp2.r_0[1]^2 + imp2.r_0[2]^2 + imp2.r_0[3]^2);
    separation = sqrt((sat1.r_0[1] - imp2.r_0[1])^2 + (sat1.r_0[2] - imp2.r_0[2])^2 + (sat1.r_0[3] - imp2.r_0[3])^2);
    E1 = m1 * (0.5 * (sat1.v_0[1]^2 + sat1.v_0[2]^2) - mu / r1);
    E2 = m2 * (0.5 * (imp2.v_0[1]^2 + imp2.v_0[2]^2) - mu / r2);
    E_total = E1 + E2;
    p_total_x = m1 * sat1.v_0[1] + m2 * imp2.v_0[1];
    p_total_y = m1 * sat1.v_0[2] + m2 * imp2.v_0[2];
    v_merged_x = p_total_x / (m1 + m2);
    v_merged_y = p_total_y / (m1 + m2);

    // Stop when radial infaller crosses encounter radius r0
    when r2 <= r0 then
      terminate("Phase 1 reached encounter radius r0.");
    end when;

    annotation(experiment(StopTime = 5.0, Tolerance = 1e-11, Interval = 0.005));
  end InelasticCapturePhase1;

  model InelasticCapturePhase2
    "Two-phase chaining Phase 2: single merged PointMass (m1 + m2) from Phase 1 handoff state"
    parameter Real mu(unit = "m3/s2", min = 1e-9) = 25.0;
    parameter SI.Radius R_central(min = 1e-6) = 0.5;
    parameter SI.Mass m_merged(min = 1e-6) = 3.0;
    parameter SI.Position r_init[2] = {4.0, 0.0};
    parameter SI.Velocity v_init[2] = {-1.0, 5.0 / 3.0};
    parameter Boolean stopOnSurfaceImpact = true annotation(Evaluate = true);
    parameter Boolean animate = true annotation(Evaluate = true);

    inner MB.World world(
      gravityType = MB.Types.GravityTypes.PointGravity,
      mu = mu,
      enableAnimation = animate,
      animateWorld = false,
      animateGravity = animate,
      gravitySphereDiameter = 2.0 * R_central,
      gravitySphereColor = {65, 130, 195},
      nominalLength = 4.0);

    MB.Parts.PointMass merged(
      m = m_merged,
      stateSelect = StateSelect.always,
      animation = animate,
      sphereDiameter = 0.35 * R_central,
      sphereColor = {230, 75, 45},
      r_0(start = {r_init[1], r_init[2], 0.0}, each fixed = true),
      v_0(start = {v_init[1], v_init[2], 0.0}, each fixed = true));

    OsculatingOrbitView orbitView(
      mu = mu,
      lineRadius = 0.03 * R_central,
      r_xy = {merged.r_0[1], merged.r_0[2]},
      v_xy = {merged.v_0[1], merged.v_0[2]}) if animate;

    SI.Radius r;
    SI.Velocity speed;
    Real rdotv(unit = "m2/s");
    Real eps(unit = "J/kg");
    Real h_z(unit = "m2/s");
    Real ecc;
    SI.Energy E_total;

    discrete Boolean impacted(start = false, fixed = true);
    discrete SI.Time t_impact(start = -1.0, fixed = true);
    discrete Integer n_peri(start = 0, fixed = true);
    discrete Integer n_apo(start = 0, fixed = true);
    discrete SI.Radius r_peri_last(start = 0.0, fixed = true);
    discrete SI.Radius r_apo_last(start = 0.0, fixed = true);
    discrete SI.Time t_peri_last(start = 0.0, fixed = true);
    discrete SI.Time T_peri_meas(start = 0.0, fixed = true);

  protected
    Real ex;
    Real ey;

  equation
    r = sqrt(merged.r_0[1]^2 + merged.r_0[2]^2 + merged.r_0[3]^2);
    speed = sqrt(merged.v_0[1]^2 + merged.v_0[2]^2 + merged.v_0[3]^2);
    rdotv = merged.r_0[1] * merged.v_0[1] + merged.r_0[2] * merged.v_0[2] + merged.r_0[3] * merged.v_0[3];
    eps = 0.5 * speed^2 - mu / r;
    h_z = merged.r_0[1] * merged.v_0[2] - merged.r_0[2] * merged.v_0[1];
    ex = (merged.v_0[2] * h_z) / mu - merged.r_0[1] / r;
    ey = (-merged.v_0[1] * h_z) / mu - merged.r_0[2] / r;
    ecc = sqrt(ex^2 + ey^2);
    E_total = m_merged * eps;

    when time > 1e-3 and rdotv >= 0.0 then
      n_peri = pre(n_peri) + 1;
      r_peri_last = r;
      t_peri_last = time;
      T_peri_meas = if pre(n_peri) >= 1 then time - pre(t_peri_last) else 0.0;
    end when;

    when time > 1e-3 and rdotv <= 0.0 then
      n_apo = pre(n_apo) + 1;
      r_apo_last = r;
    end when;

    when r <= R_central and not pre(impacted) then
      impacted = true;
      t_impact = time;
      if stopOnSurfaceImpact then
        terminate("Merged body intersected central body surface (r <= R_central).");
      end if;
    end when;

    assert(stopOnSurfaceImpact or not impacted, "Merged body intersected central body surface (r <= R_central).");

    annotation(experiment(StopTime = 20.0, Tolerance = 1e-10, Interval = 0.01));
  end InelasticCapturePhase2;

end Orbits;
