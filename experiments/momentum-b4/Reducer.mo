within ;
model Reducer "90 degree bend followed by a concentric sudden contraction"
  import F=Modelica.Fluid;
  import SI=Modelica.Units.SI;
  import Water=Sollab.Examples.Momentum.Water;
  import loadAt=Sollab.Fluids.fittingLoad;
  inner F.System system;
  constant SI.Area A=Modelica.Constants.pi*.01^2;
  constant SI.Density rho=1000;
  parameter SI.MassFlowRate rate=.8;
  parameter SI.Pressure back=20000;
  F.Sources.MassFlowSource_T source(redeclare package Medium=Water,nPorts=1,m_flow=rate,T=293.15);
  F.Fittings.SimpleGenericOrifice bend(redeclare package Medium=Water,
      diameter=.02,zeta=.3,allowFlowReversal=false);
  F.Fittings.AbruptAdaptor stepDown(redeclare package Medium=Water,diameter_a=.02,diameter_b=.01);
  F.Sources.Boundary_pT sink(redeclare package Medium=Water,nPorts=1,p=system.p_ambient+back);
  SI.Pressure p=bend.port_a.p-system.p_ambient;
  SI.Pressure intermediate=bend.port_b.p-system.p_ambient;
  SI.Pressure exitGauge=stepDown.port_b.p-system.p_ambient;
  SI.Force whole[2],first[2],second[2];
  SI.Torque totalMoment,firstMoment,secondMoment;
equation
  connect(source.ports[1],bend.port_a);
  connect(bend.port_b,stepDown.port_a);
  connect(stepDown.port_b,sink.ports[1]);
  (whole,totalMoment)=loadAt(bend.m_flow,rho,A,A/4,p,exitGauge,{1,0},{0,1},{-.03,.04},{.05,.12});
  (first,firstMoment)=loadAt(bend.m_flow,rho,A,A,p,intermediate,{1,0},{0,1},{-.03,.04},{.05,.12});
  (second,secondMoment)=loadAt(stepDown.m_flow,rho,A,A/4,intermediate,exitGauge,{0,1},{0,1},{.05,.12},{.05,.12});
end Reducer;
