package PhaseChangeWall "Solid-liquid melting plateau and coupled two-bath phase-change wall using Sollab.Thermo.PhaseChangeBody"
  import SI = Modelica.Units.SI;

  model SingleMelt "Single solid-liquid body heated across melting plateau into liquid"
    parameter SI.Mass m = 0.5;
    parameter SI.SpecificEnthalpy L = 334000.0;
    parameter SI.SpecificHeatCapacity c_s = 2100.0;
    parameter SI.SpecificHeatCapacity c_l = 4200.0;
    parameter SI.Temperature T_m = 273.15;
    parameter SI.Temperature T_init = 263.15;
    parameter SI.HeatFlowRate Q_in = 1000.0;

    Sollab.Thermo.PhaseChangeBody body(
      m = m, L = L, c_s = c_s, c_l = c_l, T_m = T_m,
      H(start = m * c_s * (T_init - T_m), fixed = true));
    Modelica.Thermal.HeatTransfer.Sources.FixedHeatFlow heater(Q_flow = Q_in);
  equation
    connect(heater.port, body.port);
  end SingleMelt;

  model CoupledPhaseWall "Two insulated phase-change baths exchanging heat through a series-parallel wall"
    // Parameterized to match the analytical two-bath walkthrough in sim_heat/docs/JEE_PHASE_WALL.md
    parameter SI.Mass m_hot_solid = 0.10;
    parameter SI.Mass m_hot_liq = 0.45;
    parameter SI.Mass m_cold_solid = 0.50;
    parameter SI.Mass m_cold_liq = 0.10;
    parameter SI.SpecificEnthalpy L_hot = 200000.0;
    parameter SI.SpecificEnthalpy L_cold = 334000.0;
    parameter SI.SpecificHeatCapacity c_hot = 2000.0;
    parameter SI.SpecificHeatCapacity c_cold = 4200.0;
    parameter SI.Temperature T_hot_m = 333.15;
    parameter SI.Temperature T_cold_m = 273.15;

    Sollab.Thermo.PhaseChangeBody hot(
      m = m_hot_solid + m_hot_liq, L = L_hot, c_s = c_hot, c_l = c_hot, T_m = T_hot_m,
      H(start = m_hot_liq * L_hot, fixed = true));
    Sollab.Thermo.PhaseChangeBody cold(
      m = m_cold_solid + m_cold_liq, L = L_cold, c_s = c_cold, c_l = c_cold, T_m = T_cold_m,
      H(start = m_cold_liq * L_cold, fixed = true));
    Modelica.Thermal.HeatTransfer.Components.ThermalConductor facing(G = 4.0);
    Modelica.Thermal.HeatTransfer.Components.ThermalConductor strip(G = 1.0);
    Modelica.Thermal.HeatTransfer.Components.ThermalConductor insert(G = 3.0);
    Modelica.Thermal.HeatTransfer.Sensors.HeatFlowSensor qFacing;
    Modelica.Thermal.HeatTransfer.Sensors.HeatFlowSensor qStrip;
    Modelica.Thermal.HeatTransfer.Sensors.HeatFlowSensor qInsert;
  equation
    connect(hot.port, qFacing.port_a);
    connect(qFacing.port_b, facing.port_a);
    connect(facing.port_b, qStrip.port_a);
    connect(qStrip.port_b, strip.port_a);
    connect(strip.port_b, cold.port);
    // Reversed insert sensor: positive direction points from cold vessel toward facing
    connect(cold.port, qInsert.port_a);
    connect(qInsert.port_b, insert.port_a);
    connect(insert.port_b, facing.port_b);
  end CoupledPhaseWall;
end PhaseChangeWall;
