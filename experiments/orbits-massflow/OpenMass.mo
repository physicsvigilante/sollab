package OpenMass
  "Native open-system variable-mass mechanics investigations: finite burn and swept accretion"

  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Trans = Modelica.Mechanics.Translational;

  model OpenMass1D
    "Minimal 1-D control-volume body with signed mass/momentum flux and unified energy ledger"
    extends Trans.Interfaces.PartialRigid(L = 0.0, s(start = s0, fixed = true, stateSelect = StateSelect.always));

    parameter SI.Mass m0(min = 1e-6) = 1.0 "Initial mass";
    parameter SI.Mass m_min(min = 1e-9) = 1e-6 "Strict positive mass floor";
    parameter SI.Acceleration g_axis = 0.0 "Signed uniform gravity along +s (e.g., -9.81 for upward +s)";
    parameter SI.Position s0 = 0.0 "Initial position";
    parameter SI.Velocity v0 = 0.0 "Initial velocity";

    Modelica.Blocks.Interfaces.RealInput q(unit = "kg/s")
      "Signed mass inflow rate dm/dt (>0 accretion, <0 ejection)";
    Modelica.Blocks.Interfaces.RealInput v_stream(unit = "m/s")
      "Inertial-frame velocity of mass crossing the control boundary";

    SI.Mass m(start = m0, fixed = true, stateSelect = StateSelect.always) "Instantaneous control-volume mass";
    SI.Momentum p(start = m0 * v0, fixed = true, stateSelect = StateSelect.always) "Instantaneous linear momentum m*v";
    SI.Velocity v(start = v0, fixed = false) "Inertial velocity der(s)";
    SI.Acceleration a "Inertial acceleration";
    SI.Force F_flange "Net external force from translational flanges";
    SI.Force F_grav "Gravitational body force m * g_axis";
    SI.Force F_thrust "Apparent open-system thrust/drag force q * (v_stream - v)";

    // Cumulative momentum-balance ledger
    SI.Impulse P_stream(start = 0.0, fixed = true) "Cumulative momentum convected across boundary";
    SI.Impulse J_grav(start = 0.0, fixed = true) "Cumulative gravitational impulse";
    SI.Impulse J_flange(start = 0.0, fixed = true) "Cumulative external flange impulse";
    SI.Momentum momentumResidual "Momentum-balance residual (should vanish)";

    // Cumulative open-system energy ledger
    SI.Energy K "Control-volume kinetic energy 0.5*m*v^2";
    SI.Energy U_grav "Control-volume gravitational potential -m*g_axis*s";
    SI.Energy E_sys "Total control-volume mechanical energy K + U_grav";
    SI.Energy E_conv(start = 0.0, fixed = true) "Cumulative mechanical energy convected across boundary";
    SI.Energy E_int(start = 0.0, fixed = true)
      "Cumulative internal/mixing energy (>0 propulsive release for q<0; <0 dissipation for q>0)";
    SI.Energy W_flange(start = 0.0, fixed = true) "Cumulative external work done via flanges";
    SI.Energy energyResidual "Open-system energy-balance residual (should vanish)";

  initial algorithm
    assert(m0 >= m_min, "Initial mass m0 must be at least m_min.");

  equation
    v = der(s);
    der(m) = q;
    p = m * v;
    F_flange = flange_a.f + flange_b.f;
    F_grav = m * g_axis;
    F_thrust = q * (v_stream - v);
    der(p) = F_flange + F_grav + q * v_stream;
    a = (F_flange + F_grav + F_thrust) / m;

    // Momentum ledger
    der(P_stream) = q * v_stream;
    der(J_grav) = F_grav;
    der(J_flange) = F_flange;
    momentumResidual = (p - m0 * v0) - (P_stream + J_grav + J_flange);

    // Unified open-system energy ledger
    K = 0.5 * m * v^2;
    U_grav = -m * g_axis * s;
    E_sys = K + U_grav;
    der(E_conv) = q * (0.5 * v_stream^2 - g_axis * s);
    der(E_int) = -0.5 * q * (v_stream - v)^2;
    der(W_flange) = F_flange * v;
    energyResidual = (E_sys - (0.5 * m0 * v0^2 - m0 * g_axis * s0)) - (E_conv + E_int + W_flange);

    assert(m >= m_min, "OpenMass1D mass dropped below positive floor m_min.");
  end OpenMass1D;

  model VerticalBurn1D
    "Finite-duration vertical rocket burn and coast under constant gravity using OpenMass1D"
    parameter SI.Mass m0(min = 1e-3) = 600.0 "Initial wet mass";
    parameter SI.Mass m_dry(min = 1e-3) = 200.0 "Dry mass at propellant exhaustion";
    parameter SI.MassFlowRate m_dot_burn(min = 1e-6) = 8.0 "Positive propellant burn rate";
    parameter SI.Velocity v_rel(min = 1e-3) = 1600.0 "Exhaust speed downward relative to vehicle";
    parameter SI.Acceleration g(min = 0.0) = 9.81 "Downward gravitational acceleration magnitude";
    parameter SI.Velocity v0 = 0.0 "Initial upward velocity";
    parameter Boolean requireLiftoff = true "Refuse sub-unit initial thrust-to-weight ratio"
      annotation(Evaluate = true);
    parameter Boolean animate = true "Enable 3D schematic visualization"
      annotation(Evaluate = true);

    final parameter SI.Force T_nom = m_dot_burn * v_rel "Nominal rocket thrust during burn";
    final parameter Real TWR0 = T_nom / max(m0 * g, 1e-12) "Initial thrust-to-weight ratio";

    OpenMass1D vehicle(
      m0 = m0,
      m_min = 0.5 * m_dry,
      g_axis = -g,
      s0 = 0.0,
      v0 = v0);

    discrete Boolean burnedOut(start = false, fixed = true);
    discrete SI.Time t_burnout(start = -1.0, fixed = true);
    discrete SI.Velocity v_burnout(start = 0.0, fixed = true);
    discrete SI.Position y_burnout(start = 0.0, fixed = true);
    discrete SI.Mass m_burnout(start = 0.0, fixed = true);
    discrete Boolean apogeeReached(start = false, fixed = true);
    discrete SI.Time t_apogee(start = -1.0, fixed = true);
    discrete SI.Position y_apogee(start = 0.0, fixed = true);

    // Schematic 3D visualization (altitude scaled by 1e-4 so 10 km -> 1 m in OMEdit view)
    protected
      constant Real visScale = 1e-4;
      MB.Visualizers.Advanced.Shape launchPad(
        shapeType = "box",
        r = {-0.6, -0.05, 0.0},
        lengthDirection = {1, 0, 0},
        widthDirection = {0, 1, 0},
        length = 1.2,
        width = 0.1,
        height = 1.2,
        color = {120, 120, 130}) if animate;
      MB.Visualizers.Advanced.Shape rocketBody(
        shapeType = "cylinder",
        r = {0.0, visScale * vehicle.s, 0.0},
        lengthDirection = {0, 1, 0},
        widthDirection = {1, 0, 0},
        length = 0.5,
        width = 0.12,
        height = 0.12,
        color = {225, 225, 235}) if animate;
      MB.Visualizers.Advanced.Shape exhaustPlume(
        shapeType = "cone",
        r = {0.0, visScale * vehicle.s, 0.0},
        lengthDirection = {0, -1, 0},
        widthDirection = {1, 0, 0},
        length = if burnedOut then 1e-4 else 0.35,
        width = if burnedOut then 1e-4 else 0.12,
        height = if burnedOut then 1e-4 else 0.12,
        color = {255, 120, 20}) if animate;

  initial algorithm
    assert(m0 > m_dry, "Initial mass m0 must strictly exceed m_dry.");
    if requireLiftoff then
      assert(T_nom >= m0 * g, "Thrust T_nom is below initial weight m0*g (no free liftoff).");
    end if;

  equation
    when vehicle.m <= m_dry and not pre(burnedOut) then
      burnedOut = true;
      t_burnout = time;
      v_burnout = vehicle.v;
      y_burnout = vehicle.s;
      m_burnout = vehicle.m;
    end when;

    when pre(burnedOut) and vehicle.v <= 0.0 and not pre(apogeeReached) then
      apogeeReached = true;
      t_apogee = time;
      y_apogee = vehicle.s;
    end when;

    vehicle.q = if burnedOut then 0.0 else -m_dot_burn;
    vehicle.v_stream = vehicle.v - v_rel;

    annotation(experiment(StopTime = 190.0, Tolerance = 1e-10, Interval = 0.05));
  end VerticalBurn1D;

  model VerticalBurnWithDrag1D
    "Composability check: OpenMass1D coupled to native MSL Translational.Components.Damper via flange_a"
    parameter SI.Mass m0 = 600.0;
    parameter SI.Mass m_dry = 200.0;
    parameter SI.MassFlowRate m_dot_burn = 8.0;
    parameter SI.Velocity v_rel = 1600.0;
    parameter SI.Acceleration g = 9.81;
    parameter SI.TranslationalDampingConstant d_drag = 2.5 "Linear aerodynamic drag coefficient";

    OpenMass1D vehicle(
      m0 = m0,
      m_min = 0.5 * m_dry,
      g_axis = -g,
      s0 = 0.0,
      v0 = 0.0);

    Trans.Components.Fixed ground(s0 = 0.0);
    Trans.Components.Damper airDrag(d = d_drag);

    discrete Boolean burnedOut(start = false, fixed = true);
    SI.Energy Q_drag(start = 0.0, fixed = true) "Cumulative energy dissipated in native Damper";
    SI.Energy dragWorkResidual "Check that vehicle.W_flange + Q_drag == 0";

  equation
    connect(ground.flange, airDrag.flange_a);
    connect(airDrag.flange_b, vehicle.flange_a);

    when vehicle.m <= m_dry and not pre(burnedOut) then
      burnedOut = true;
    end when;

    vehicle.q = if burnedOut then 0.0 else -m_dot_burn;
    vehicle.v_stream = vehicle.v - v_rel;

    der(Q_drag) = airDrag.lossPower;
    dragWorkResidual = vehicle.W_flange + Q_drag;

    annotation(experiment(StopTime = 80.0, Tolerance = 1e-10, Interval = 0.05));
  end VerticalBurnWithDrag1D;

  model SweptAccretion1D
    "Motion-dependent inflow accretion from a stationary or moving medium using the exact same OpenMass1D"
    parameter SI.Mass m0(min = 1e-6) = 2.0 "Initial collector mass";
    parameter SI.Area A(min = 1e-9) = 0.05 "Fixed frontal collection area";
    parameter SI.Density rho(min = 0.0) = 0.4 "Ambient medium mass density";
    parameter SI.Velocity v0(min = 0.0) = 20.0 "Initial collector velocity";
    parameter SI.Velocity v_medium = 0.0 "Inertial velocity of ambient medium (0 = stationary)";
    parameter Boolean stopOnReverse = true "Terminate if relative sweeping speed becomes negative"
      annotation(Evaluate = true);
    parameter Boolean animate = true "Enable 3D schematic visualization"
      annotation(Evaluate = true);

    final parameter Real linearMassRate(unit = "kg/m") = rho * A "Mass swept per unit distance";

    OpenMass1D collector(
      m0 = m0,
      m_min = 0.5 * m0,
      g_axis = 0.0,
      s0 = 0.0,
      v0 = v0);

    SI.Velocity v_rel_sweep "Forward sweeping speed relative to medium (v - v_medium)";
    SI.Energy Q_dissipated "Cumulative kinetic energy dissipated into collected matter (-E_int)";
    discrete Boolean reversed(start = false, fixed = true);
    discrete SI.Time t_reverse(start = -1.0, fixed = true);

    // Schematic 3D visualization (scaled so 200 m -> 2 m in OMEdit view)
    protected
      constant Real visScale = 1e-2;
      MB.Visualizers.Advanced.Shape dustMedium(
        shapeType = "box",
        r = {0.0, 0.0, -0.25},
        lengthDirection = {1, 0, 0},
        widthDirection = {0, 1, 0},
        length = 3.0,
        width = 0.8,
        height = 0.05,
        color = {180, 180, 195}) if animate;
      MB.Visualizers.Advanced.Shape collectorBody(
        shapeType = "cylinder",
        r = {visScale * collector.s - 0.3, 0.0, 0.0},
        lengthDirection = {1, 0, 0},
        widthDirection = {0, 1, 0},
        length = 0.3,
        width = 0.2,
        height = 0.2,
        color = {45, 135, 220}) if animate;

  initial algorithm
    assert(v0 >= v_medium, "Initial velocity v0 must be at least v_medium for forward sweeping.");

  equation
    v_rel_sweep = collector.v - v_medium;
    collector.q = rho * A * max(v_rel_sweep, 0.0);
    collector.v_stream = v_medium;
    Q_dissipated = -collector.E_int;

    when v_rel_sweep < -1e-9 and not pre(reversed) then
      reversed = true;
      t_reverse = time;
      if stopOnReverse then
        terminate("Collector reversed relative to ambient medium; forward-sweep law invalid.");
      end if;
    end when;

    assert(stopOnReverse or not reversed, "Collector reversed relative to ambient medium.");

    annotation(experiment(StopTime = 30.0, Tolerance = 1e-10, Interval = 0.02));
  end SweptAccretion1D;

end OpenMass;
