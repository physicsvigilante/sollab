package GasProcesses "Ideal-gas processes arising solely from mechanical and thermal boundaries on Sollab.Thermo.IdealGasCylinder"
  import SI = Modelica.Units.SI;

  model Isochoric "Locked piston + fixed heat inflow"
    parameter SI.AmountOfSubstance n = 1.0;
    parameter SI.MolarHeatCapacity R = 8.314462618;
    parameter Real gamma = 5.0 / 3.0;
    parameter SI.Area A = 0.01;
    parameter SI.Volume V0 = 0.01;
    parameter SI.Temperature T0 = 300.0;
    parameter SI.AbsolutePressure p_amb = 101325.0;
    parameter SI.HeatFlowRate Q_in = 500.0;

    Modelica.Mechanics.Translational.Components.Fixed left(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Fixed right(s0 = 0.0);
    Sollab.Thermo.IdealGasCylinder gas(
      n = n, C_v = R / (gamma - 1.0), R = R, A = A, V_0 = V0, s_0 = 0.0,
      e = 1, p_amb = p_amb, T(start = T0, fixed = true));
    Modelica.Thermal.HeatTransfer.Sources.FixedHeatFlow heater(Q_flow = Q_in);
  equation
    connect(left.flange, gas.flange_a);
    connect(gas.flange_b, right.flange);
    connect(heater.port, gas.heatPort);
  end Isochoric;

  model Isobaric "Constant gauge load on massless piston + fixed heat inflow (exact isobaric)"
    parameter SI.AmountOfSubstance n = 1.0;
    parameter SI.MolarHeatCapacity R = 8.314462618;
    parameter Real gamma = 5.0 / 3.0;
    parameter SI.Area A = 0.01;
    parameter SI.Temperature T0 = 300.0;
    parameter SI.AbsolutePressure p_amb = 101325.0;
    parameter SI.Force F_load = 500.0 "Constant inward gauge load on piston";
    parameter SI.HeatFlowRate Q_in = 200.0;
    final parameter SI.AbsolutePressure p0 = p_amb + F_load / A;
    final parameter SI.Volume V0 = n * R * T0 / p0;

    Modelica.Mechanics.Translational.Components.Fixed base(s0 = 0.0);
    Modelica.Mechanics.Translational.Sources.Force load;
    Sollab.Thermo.IdealGasCylinder gas(
      n = n, C_v = R / (gamma - 1.0), R = R, A = A, V_0 = V0, s_0 = 0.0,
      e = 1, p_amb = p_amb, T(start = T0, fixed = true));
    Modelica.Thermal.HeatTransfer.Sources.FixedHeatFlow heater(Q_flow = Q_in);
  equation
    connect(base.flange, gas.flange_a);
    connect(gas.flange_b, load.flange);
    connect(heater.port, gas.heatPort);
  equation
    load.f = -F_load;
  end Isobaric;

  model Adiabatic "Insulated cylinder (unconnected heatPort => Q_flow = 0) compressed by a piston"
    parameter SI.AmountOfSubstance n = 1.0;
    parameter SI.MolarHeatCapacity R = 8.314462618;
    parameter Real gamma = 5.0 / 3.0;
    parameter SI.Area A = 0.01;
    parameter SI.Temperature T0 = 300.0;
    parameter SI.AbsolutePressure p_amb = 101325.0;
    parameter SI.Force F_drive = 1500.0 "Inward compressive gauge force";
    parameter SI.Mass m_piston = 2.0;
    final parameter SI.Volume V0 = n * R * T0 / p_amb;

    Modelica.Mechanics.Translational.Components.Fixed base(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Mass piston(
      m = m_piston, s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Sources.Force drive;
    Sollab.Thermo.IdealGasCylinder gas(
      n = n, C_v = R / (gamma - 1.0), R = R, A = A, V_0 = V0, s_0 = 0.0,
      e = 1, p_amb = p_amb, T(start = T0, fixed = true));
  equation
    connect(base.flange, gas.flange_a);
    connect(gas.flange_b, piston.flange_a);
    connect(piston.flange_b, drive.flange);
  equation
    drive.f = -F_drive;
  end Adiabatic;

  model Isothermal "Cylinder coupled directly to a fixed-temperature heat bath"
    parameter SI.AmountOfSubstance n = 1.0;
    parameter SI.MolarHeatCapacity R = 8.314462618;
    parameter Real gamma = 5.0 / 3.0;
    parameter SI.Area A = 0.01;
    parameter SI.Temperature T0 = 300.0;
    parameter SI.AbsolutePressure p_amb = 101325.0;
    parameter SI.Force F_drive = 1000.0 "Inward compressive gauge force";
    parameter SI.Mass m_piston = 2.0;
    final parameter SI.Volume V0 = n * R * T0 / p_amb;

    Modelica.Mechanics.Translational.Components.Fixed base(s0 = 0.0);
    Modelica.Mechanics.Translational.Components.Mass piston(
      m = m_piston, s(start = 0.0, fixed = true), v(start = 0.0, fixed = true));
    Modelica.Mechanics.Translational.Sources.Force drive;
    Sollab.Thermo.IdealGasCylinder gas(
      n = n, C_v = R / (gamma - 1.0), R = R, A = A, V_0 = V0, s_0 = 0.0,
      e = 1, p_amb = p_amb);
    Modelica.Thermal.HeatTransfer.Sources.FixedTemperature bath(T = T0);
  equation
    connect(base.flange, gas.flange_a);
    connect(gas.flange_b, piston.flange_a);
    connect(piston.flange_b, drive.flange);
    connect(bath.port, gas.heatPort);
  equation
    drive.f = -F_drive;
  end Isothermal;
end GasProcesses;
