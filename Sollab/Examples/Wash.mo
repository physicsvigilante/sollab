within Sollab.Examples;
model Wash "Equal throughflow, three physical closures"
  import F=Modelica.Fluid;
  import HT=Modelica.Thermal.HeatTransfer;
  import SI=Modelica.Units.SI;
  import V=Sollab.Visualizers;
  constant SI.SpecificEnthalpy L=334960;
  model WaterIce
    extends Sollab.Thermo.OpenPhaseChangeStore(final L=334960,final c_s=2100,
      final c_l=4200,final T_m=273.15,final T_min=260,final T_max=320);
  end WaterIce;
  package Water=Modelica.Media.Water.ConstantPropertyLiquidWater(d_const=1000,cp_const=4200,cv_const=4200);
  constant SI.Temperature Tm=273.15;
  constant SI.Mass initialSolid=.1;
  parameter SI.MassFlowRate flowRate=.002;
  parameter SI.TemperatureDifference warm=40;
  parameter SI.ThermalConductance G=5;
  final parameter SI.SpecificEnthalpy hIn=L+4200*warm;
  WaterIce screened(final M0=.2,final H0=.1*L,net=0,advected=flowRate*(hIn-L-4200*(screened.T-Tm)));
  WaterIce slurry(final M0=.2,final H0=.1*L,net=0,advected=flowRate*(hIn-slurry.H/slurry.M));
  SI.Mass carry(start=0,fixed=true);
  inner F.System system;
  F.Vessels.OpenTank tank(redeclare package Medium=Water,nPorts=3,crossArea=.002,height=.2,
    level_start=.05,T_start=Tm,use_portsData=false,use_HeatTransfer=true,
    energyDynamics=F.Types.Dynamics.FixedInitial,massDynamics=F.Types.Dynamics.FixedInitial);
  F.Sources.MassFlowSource_T inlet(redeclare package Medium=Water,nPorts=1,m_flow=flowRate,T=Tm+warm);
  F.Sources.MassFlowSource_T drain(redeclare package Medium=Water,nPorts=1,m_flow=-flowRate,T=Tm);
  F.Sources.MassFlowSource_T melt(redeclare package Medium=Water,nPorts=1,use_m_flow_in=true,T=Tm);
  HT.Sources.FixedTemperature face(T=Tm);
  HT.Components.Convection film;
  SI.Mass melted(start=0,fixed=true);
  SI.Mass remaining=max(0,initialSolid-melted);
  SI.Energy through(start=0,fixed=true);
  SI.TemperatureDifference dT=tank.medium.T-Tm;
  SI.Mass ice[3]={screened.solid,slurry.solid,remaining};
  SI.Mass water[3]={screened.liquid,slurry.liquid,tank.level*tank.crossArea*Water.d_const};
  SI.Energy residual=4200*water[3]*dT+L*melted-through;
  constant SI.Position x[3]={-.32,0,.32};
  V.ProcessViews.Strip blue[3](x=x,each y=0,each width=.20,each vertical=true,
    span=2*water,value={(screened.T-Tm)/200,(slurry.T-Tm)/200,dT/200});
  V.ProcessViews.Strip solid[3](x=x,y=2*water,each width=.20,each vertical=true,span=2*ice,each value=.50);
  V.ProcessViews.Strip removed(x=.14,y=0,width=.04,vertical=true,span=2*carry,value=.8);
equation
  assert(G>0 and warm>0 and warm<=40 and flowRate>0,"Invalid wash");
  der(carry)=flowRate*slurry.solid/slurry.M;
  connect(inlet.ports[1],tank.ports[1]);
  connect(drain.ports[1],tank.ports[2]);
  connect(melt.ports[1],tank.ports[3]);
  connect(tank.heatPort,film.solid);
  connect(film.fluid,face.port);
  film.Gc=if melted<initialSolid then G else 0;
  melt.m_flow_in=film.Q_flow/L;
  der(melted)=melt.m_flow_in;
  der(through)=flowRate*4200*(warm-dT);
  annotation(Documentation(info="<html><p>Equal mass rates of warm feed and withdrawal. Each stack shows mass at 2 scene units per kg. Blue is liquid, gray is ice. Left retains ice, middle withdraws mixed slurry, and right retains ice with finite thermal conductance to a melting interface. Orange records exported solid. The phase stacks are not geometric layers. Try G=5 and 50 W/K.</p></html>"),
    experiment(StopTime=150,Interval=.05,Tolerance=1e-12));
end Wash;
