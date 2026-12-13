model FixedStart "Compile-time starting temperature and a locked piston"
  Sollab.Thermo.WetSteamCylinder gas(final T0=550,exterior=101325);
  Modelica.Mechanics.Translational.Components.Fixed lock;
  Modelica.Thermal.HeatTransfer.Sources.FixedHeatFlow heater(Q_flow=1000);
equation
  connect(gas.port,heater.port);
  connect(gas.flange,lock.flange);
end FixedStart;
