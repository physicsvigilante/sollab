model SwitchedRL "RL circuit switching from charging (Vs, R1) to discharging (R2) at t1 via IdealTwoWaySwitch"
  import SI = Modelica.Units.SI;

  parameter SI.Voltage Vs = 12.0 "DC supply voltage";
  parameter SI.Resistance R1 = 2.0 "Charging branch resistance";
  parameter SI.Resistance R2 = 0.8 "Discharging branch resistance";
  parameter SI.Inductance L = 0.4 "Inductance";
  parameter SI.Time t1 = 0.3 "Switching time";
  parameter SI.Current i0 = 0.0 "Initial inductor current";
  parameter SI.Resistance swRon = 0.0 "Switch closed resistance (0 = truly ideal)";
  parameter SI.Conductance swGoff = 0.0 "Switch open conductance (0 = truly ideal)";
  parameter SI.HeatCapacity C_cal = 1.0 "Calorimeter heat capacity";
  parameter SI.Temperature T0 = 300.0 "Initial calorimeter temperature";

  Modelica.Electrical.Analog.Sources.ConstantVoltage vs(V = Vs);
  Modelica.Electrical.Analog.Basic.Resistor r1(R = R1, useHeatPort = true);
  Modelica.Electrical.Analog.Basic.Resistor r2(R = R2, useHeatPort = true);
  Modelica.Electrical.Analog.Basic.Inductor ind(L = L, i(start = i0, fixed = true));
  Modelica.Electrical.Analog.Ideal.IdealTwoWaySwitch sw(
    Ron = swRon,
    Goff = swGoff,
    useHeatPort = true);
  Modelica.Blocks.Sources.BooleanStep step(startTime = t1, startValue = false);
  Modelica.Electrical.Analog.Basic.Ground gnd;
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor cal1(C = C_cal, T(start = T0, fixed = true));
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor cal2(C = C_cal, T(start = T0, fixed = true));
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor calSw(C = C_cal, T(start = T0, fixed = true));

equation
  connect(vs.p, r1.p);
  connect(r1.n, sw.n1);
  connect(sw.p, ind.p);
  connect(sw.n2, r2.p);
  connect(r2.n, gnd.p);
  connect(ind.n, gnd.p);
  connect(vs.n, gnd.p);
  connect(step.y, sw.control);
  connect(r1.heatPort, cal1.port);
  connect(r2.heatPort, cal2.port);
  connect(sw.heatPort, calSw.port);
end SwitchedRL;
