within ;
model Copper "SBT II 2.27 with directly attached native cup"
  import HT=Modelica.Thermal.HeatTransfer;
  import SI=Modelica.Units.SI;
  parameter SI.Time duration=300;
  parameter SI.ThermalConductance loss=0;
  SI.MassFlowRate q=if time<duration then .025/duration else 0;
  constant SI.SpecificEnthalpy fusion=336000;
  Sollab.Thermo.OpenPhaseChangeStore bath(M0=.5,H0=.45*fusion,L=fusion,c_s=2100,
    c_l=4200,T_m=273.15,T_min=260,T_max=370,net=q,advected=q*(fusion+420000+2260000));
  HT.Components.HeatCapacitor cup(C=70.2,T(start=273.15,fixed=false));
  HT.Components.ThermalConductor wall(G=loss);
  HT.Sources.FixedTemperature room(T=273.15);
  SI.TemperatureDifference dT=bath.T-273.15;
  SI.Energy leak(start=0,fixed=true);
equation
  assert(duration>0 and loss>=0,"Invalid cup");
  connect(cup.port,bath.port);
  connect(wall.port_a,bath.port);
  connect(wall.port_b,room.port);
  der(leak)=wall.Q_flow;
end Copper;
