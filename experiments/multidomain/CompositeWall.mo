model CompositeWall "Lumped two-material composite wall between two fixed-temperature reservoirs"
  import SI = Modelica.Units.SI;

  parameter SI.Area A = 1.0 "Wall cross-sectional area";
  parameter SI.ThermalConductivity k1 = 0.8 "Layer 1 thermal conductivity";
  parameter SI.Length d1 = 0.2 "Layer 1 thickness";
  parameter SI.ThermalConductivity k2 = 0.04 "Layer 2 thermal conductivity";
  parameter SI.Length d2 = 0.04 "Layer 2 thickness";
  parameter SI.HeatCapacity C_int = 500.0 "Lumped interface heat capacity";
  parameter SI.Temperature T_H = 350.0 "Hot reservoir temperature";
  parameter SI.Temperature T_C = 300.0 "Cold reservoir temperature";
  parameter SI.Temperature T0 = 300.0 "Initial interface temperature";

  Modelica.Thermal.HeatTransfer.Sources.FixedTemperature hot(T = T_H);
  Modelica.Thermal.HeatTransfer.Sources.FixedTemperature cold(T = T_C);
  Modelica.Thermal.HeatTransfer.Components.ThermalConductor layer1(G = k1 * A / d1);
  Modelica.Thermal.HeatTransfer.Components.ThermalConductor layer2(G = k2 * A / d2);
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor core(
    C = C_int,
    T(start = T0, fixed = true));
  Modelica.Thermal.HeatTransfer.Sensors.HeatFlowSensor qHot;
  Modelica.Thermal.HeatTransfer.Sensors.HeatFlowSensor qCold;

equation
  connect(hot.port, qHot.port_a);
  connect(qHot.port_b, layer1.port_a);
  connect(layer1.port_b, core.port);
  connect(core.port, layer2.port_a);
  connect(layer2.port_b, qCold.port_a);
  connect(qCold.port_b, cold.port);
end CompositeWall;
