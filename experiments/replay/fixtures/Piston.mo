package Piston
 import M=Modelica.Mechanics.Translational;
 import H=Modelica.Thermal.HeatTransfer;
 model Run
  parameter Real m=14,A=.01,h=.5,gamma=1.4,R=8.314462618,p0=1e5,T0=300,loadF=137.34,amb=1e5,G=0,d=0,kick=0;
  parameter Boolean recycle=true;
  M.Components.Fixed base;
  M.Components.Mass disk(m=m,s(start=0,fixed=true),v(start=-kick,fixed=true));
  M.Sources.ConstantForce weight(f_constant=-loadF);
  M.Components.Damper loss(d=d,useHeatPort=true);
  Sollab.Thermo.IdealGasCylinder gas(n=p0*A*h/(R*T0),C_v=R/(gamma-1),R=R,A=A,V_0=A*h,s_0=0,e=1,p_amb=amb,T(start=T0,fixed=true));
  H.Components.ThermalConductor link(G=G);
  H.Sources.FixedTemperature bath(T=T0);
  Real x=disk.s,v=disk.v,temp=gas.T,p=gas.p,Q(start=0,fixed=true);
 equation
  connect(base.flange,gas.flange_a);
  connect(gas.flange_b,disk.flange_a);
  connect(disk.flange_b,weight.flange);
  connect(base.flange,loss.flange_a);
  connect(loss.flange_b,disk.flange_a);
  if recycle then
   connect(loss.heatPort,gas.heatPort);
  else
   connect(loss.heatPort,bath.port);
  end if;
  connect(link.port_a,gas.heatPort);
  connect(link.port_b,bath.port);
  der(Q)=bath.port.Q_flow;
 end Run;
 model Drain
  extends Run(recycle=false);
 end Drain;
end Piston;
