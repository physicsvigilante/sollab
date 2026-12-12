within ;
model Audit "Independent native regression harness for Sollab.Thermo.OpenPhaseChangeStore"
  import SI = Modelica.Units.SI;
  import B = Modelica.Blocks.Sources;
  import H = Modelica.Thermal.HeatTransfer;

  parameter SI.Mass M0 = 1.0 "Initial total mass";
  parameter SI.Energy H0 = -21000.0 "Initial total enthalpy relative to pure solid at T_m";
  parameter SI.SpecificEnthalpy L = 334000.0 "Specific latent heat of fusion";
  parameter SI.SpecificHeatCapacity c_s = 2100.0 "Solid specific heat capacity";
  parameter SI.SpecificHeatCapacity c_l = 4200.0 "Liquid specific heat capacity";
  parameter SI.Temperature T_m = 273.15 "Phase-change temperature";
  parameter SI.Temperature T_min = 200.0 "Lower admissible temperature guard";
  parameter SI.Temperature T_max = 400.0 "Upper admissible temperature guard";
  parameter SI.Mass m_min = 0.05 "Strict positive lower mass guard";

  parameter SI.MassFlowRate net0 = 0.0 "Initial net mass inflow rate";
  parameter SI.MassFlowRate netStep = 0.0 "Step change in net mass inflow rate at tNet";
  parameter SI.Time tNet = 1e9 "Step time for net mass inflow rate";

  parameter SI.Power adv0 = 0.0 "Initial net advected enthalpy rate";
  parameter SI.Power advStep = 0.0 "Step change in advected enthalpy rate at tAdv";
  parameter SI.Time tAdv = 1e9 "Step time for advected enthalpy rate";

  parameter SI.HeatFlowRate Q0 = 5000.0 "Initial prescribed heat flow into store port";
  parameter SI.HeatFlowRate QStep = 0.0 "Step change in prescribed heat flow at tQ";
  parameter SI.Time tQ = 1e9 "Step time for prescribed heat flow";

  parameter SI.ThermalConductance G = 0.0 "Conductance to constant-temperature bath";
  parameter SI.Temperature T_bath = 273.15 "Constant-temperature bath boundary";

  Sollab.Thermo.OpenPhaseChangeStore store(
    M0 = M0,
    H0 = H0,
    L = L,
    c_s = c_s,
    c_l = c_l,
    T_m = T_m,
    T_min = T_min,
    T_max = T_max,
    m_min = m_min);

  B.Step netSource(offset = net0, height = netStep, startTime = tNet);
  B.Step advSource(offset = adv0, height = advStep, startTime = tAdv);
  B.Step heatSource(offset = Q0, height = QStep, startTime = tQ);
  H.Sources.PrescribedHeatFlow heater;
  H.Sources.FixedTemperature bath(T = T_bath);
  H.Components.ThermalConductor conductor(G = G);
  H.Sensors.HeatFlowSensor qSensor;
  H.Sensors.TemperatureSensor tSensor;

  Real M_in(unit = "kg", start = 0.0, fixed = true) "Signed cumulative net mass inflow";
  SI.Energy Q_cum(start = 0.0, fixed = true) "Cumulative heat entering via store.port";
  SI.Energy H_adv_cum(start = 0.0, fixed = true) "Cumulative advected enthalpy entering";

equation
  store.net = netSource.y;
  store.advected = advSource.y;
  connect(heatSource.y, heater.Q_flow);
  connect(heater.port, qSensor.port_a);
  connect(bath.port, conductor.port_a);
  connect(conductor.port_b, qSensor.port_a);
  connect(qSensor.port_b, store.port);
  connect(tSensor.port, store.port);

  der(M_in) = netSource.y;
  der(Q_cum) = qSensor.Q_flow;
  der(H_adv_cum) = advSource.y;
end Audit;
