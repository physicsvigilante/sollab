
model ElectrothermalFeedback
  "Ideal current bias, lumped thermal mass and linear cooling to a fixed bath"
  parameter Modelica.Units.SI.Current I = 1.4;
  parameter Modelica.Units.SI.Resistance R0 = 3.2;
  parameter Modelica.Units.SI.LinearTemperatureCoefficient alpha = 0.06;
  parameter Modelica.Units.SI.HeatCapacity C = 2.3;
  parameter Modelica.Units.SI.ThermalConductance G = 0.72;
  parameter Modelica.Units.SI.Temperature T0 = 293.0;

  Modelica.Electrical.Analog.Sources.ConstantCurrent supply(I=I);
  Modelica.Electrical.Analog.Basic.Resistor load(
    R=R0, T_ref=T0, alpha=alpha, useHeatPort=true);
  Modelica.Electrical.Analog.Basic.Ground ground;
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor body(
    C=C, T(start=T0, fixed=true));
  Modelica.Thermal.HeatTransfer.Components.ThermalConductor cooling(G=G);
  Modelica.Thermal.HeatTransfer.Sources.FixedTemperature bath(T=T0);
equation
  connect(supply.p, ground.p);
  connect(supply.n, load.p);
  connect(load.n, ground.p);
  connect(load.heatPort, body.port);
  connect(body.port, cooling.port_a);
  connect(cooling.port_b, bath.port);
end ElectrothermalFeedback;
