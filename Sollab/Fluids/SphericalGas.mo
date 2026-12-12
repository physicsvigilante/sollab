within Sollab.Fluids;
model SphericalGas "Quasi-static spherical SimpleAir inventory with imposed surface tension"
  import SI = Modelica.Units.SI;
  import F = Modelica.Fluid;
  import Air = Modelica.Media.Air.SimpleAir;
  import pi = Modelica.Constants.pi;
  outer F.System system;
  parameter SI.Radius initialRadius=0.005 "Initial radius";
  parameter SI.Radius minimumRadius=0.0001 "Stop before reaching the mouth or losing the spherical approximation";
  parameter Boolean doubleSurface=true "True for a thin soap film, false for a single interface";
  parameter Integer nPorts(min=0)=0 "Number of ideal gas ports";
  parameter SI.Temperature T_start=300 "Initial guess only, supply a thermal initial condition externally";
  input SI.SurfaceTension gamma "Tension per interface, supplied by the experiment";
  F.Interfaces.FluidPort_a ports[nPorts](redeclare each package Medium=Air);
  Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a heatPort "Heat into gas only";
  SI.Radius r(start=initialRadius,nominal=0.005,min=0);
  SI.Area area "Combined interfacial area";
  SI.Volume V "Gas volume";
  SI.Pressure jump "Internal minus ambient pressure";
  SI.AbsolutePressure p;
  SI.Temperature T;
  SI.Mass m;
protected
  constant SI.Area A=1e-4 "Arbitrary piston area defining a volume coordinate";
  final parameter SI.Volume V0=4*pi*initialRadius^3/3;
  final parameter Real faces=if doubleSurface then 2 else 1;
  F.Machines.SweptVolume gas(redeclare package Medium=Air,
    pistonCrossArea=A,clearance=0,nPorts=nPorts,use_portsData=false,use_HeatTransfer=true,
    massDynamics=F.Types.Dynamics.DynamicFreeInitial,energyDynamics=F.Types.Dynamics.DynamicFreeInitial,
    p_start=system.p_ambient,T_start=T_start,
    flange(s(start=V0/A,nominal=0.005,fixed=true,stateSelect=StateSelect.prefer)));
  Modelica.Mechanics.Translational.Sources.Force load;
equation
  assert(initialRadius>minimumRadius and minimumRadius>0 and system.p_ambient>0,"Invalid spherical gas parameters");
  assert(V>4*pi*minimumRadius^3/3 and gamma>0,"Outside positive film range");
  assert(T>=273.15 and T<=373.15,"Outside SimpleAir temperature range");
  connect(load.flange,gas.flange);
  connect(heatPort,gas.heatPort);
  for i in 1:nPorts loop
    connect(ports[i],gas.ports[i]);
  end for;
  V=gas.V;
  r=(3*noEvent(max(V,1e-30))/(4*pi))^(1/3);
  area=faces*4*pi*r^2;
  jump=2*faces*gamma/r;
  load.f=-A*jump;
  p=gas.medium.p;
  T=gas.medium.T;
  m=gas.m;
  annotation(Documentation(info="<html>
<p>Uniform ideal gas at p = system.p_ambient + jump. The MSL piston is a volume coordinate. Its load gives jump dV = gamma d(area). Use a constant exterior pressure. Ports have no entrance loss. Add external flow resistance.</p>
<p>Prescribe gamma per surface, including its domain of validity. Use a FixedTemperature for isothermal operation or initialize T once for a free thermal state. The heat port sees gas only. Supply film heat capacity and surface entropy separately. The piston wall area is not the interface area.</p>
<p>Requires a regular equilibrium branch. Excludes inertia, gravity deformation, rupture, evaporation and gas permeation. Set minimumRadius above the tube radius for connected bubbles.</p></html>"));
end SphericalGas;
