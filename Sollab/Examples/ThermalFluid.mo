within Sollab.Examples;
package ThermalFluid "Native-first experiments with optional passive views"
  import SI=Modelica.Units.SI;
  import H=Modelica.Thermal.HeatTransfer;
  import V=Sollab.Visualizers.ProcessViews;
  import M=Modelica.Mechanics.Translational;
  import C=Sollab.Thermo.ConductionPath;
  constant Real pi=Modelica.Constants.pi;

  model Calorimetry "Ice and water in thermal contact. Gauge shows liquid mass fraction"
    parameter Boolean animate=true;
    parameter SI.Temperature waterStart=313.15;
    H.Components.HeatCapacitor water(C=840,T(start=waterStart,fixed=true));
    H.Components.ThermalConductor contact(G=20);
    Sollab.Thermo.PhaseChangeBody ice(m=0.1,L=334000,c_s=2100,c_l=4200,T_m=273.15,
      H(start=-2100,fixed=true));
    V.Profile bodies(n=2,cold=263.15,hot=333.15,width=0.4,y=0.2,T={water.T,ice.T}) if animate;
    V.Gauge melted(x=1.15,fraction=ice.f_liq) if animate;
  equation
    assert(waterStart>=275.65 and waterStart<373.15,"Water must remain liquid");
    connect(water.port,contact.port_a);
    connect(contact.port_b,ice.port);
    annotation(experiment(StopTime=900,Interval=0.5,Tolerance=1e-9));
  end Calorimetry;

  model IcePulse "Finite heat input into pure ice at atmospheric pressure"
    parameter Boolean animate=true;
    parameter SI.Mass mass=0.008;
    parameter SI.Power power=42;
    Sollab.Thermo.PhaseChangeBody ice(m=mass,L=336000,c_s=2100,c_l=4200,T_m=273.15,
      H(start=-mass*2100*5,fixed=true));
    H.Sources.FixedHeatFlow heater(Q_flow=power);
    V.Gauge melted(fraction=ice.f_liq) if animate;
    V.Strip sampleView(x=-0.6,y=0.2,span=0.4,width=0.4,value=(ice.T-268.15)/5) if animate;
  equation
    connect(heater.port,ice.port);
    annotation(experiment(StopTime=10,Interval=0.01,Tolerance=1e-9));
  end IcePulse;

  model Exchange "Two finite heat capacities"
    parameter Boolean animate=true;
    parameter SI.ThermalConductance G=10;
    H.Components.HeatCapacitor a(C=200,T(start=373.15,fixed=true));
    H.Components.HeatCapacitor b(C=300,T(start=293.15,fixed=true));
    H.Components.ThermalConductor link(G=G);
    V.Profile blocks(n=2,width=0.4,T={a.T,b.T}) if animate;
  equation
    connect(a.port,link.port_a);
    connect(b.port,link.port_b);
    annotation(experiment(StopTime=80,Interval=0.05,Tolerance=1e-9));
  end Exchange;

  model Compression "Free piston under constant external load, insulated ideal gas"
    parameter Boolean animate=true;
    parameter SI.Force push=300;
    Sollab.Thermo.IdealGasCylinder gas(n=0.4,R=8.314,C_v=20.785,A=0.01,V_0=0.01,
      p_amb=99768,s_0=1,e=1,T(start=300,fixed=true));
    M.Components.Fixed base;
    M.Components.Mass piston(m=10,s(start=1,fixed=true),v(start=0,fixed=true));
    M.Sources.ConstantForce load(f_constant=-push);
    V.Bore bore(left=base.s0,right=base.s0+gas.V/gas.A,T=gas.T) if animate;
  equation
    connect(base.flange,gas.flange_a);
    connect(gas.flange_b,piston.flange_a);
    connect(piston.flange_b,load.flange);
    annotation(experiment(StopTime=1,Interval=0.001,Tolerance=1e-9));
  end Compression;

  model Equalization "MSL communicating tanks with normalized medium. Width and connection are schematic"
    extends Modelica.Thermal.FluidHeatFlow.Examples.TwoTanks;
    parameter Boolean animate=true;
    V.Vessel left(x=-0.4,level=level1,T=T1) if animate;
    V.Vessel right(x=0.4,level=level2,T=T2) if animate;
    Sollab.Visualizers.BoxView pipeView(x=0,y=0.04,length=0.26,height=0.025,depth=0.02) if animate;
    annotation(experiment(StopTime=1.5,Interval=0.001,Tolerance=1e-9));
  end Equalization;

  model Drainage "Bottom outlet discharging to ambient pressure"
    package Medium=Modelica.Media.Water.ConstantPropertyLiquidWater;
    parameter Boolean animate=true;
    parameter SI.Diameter diameter=0.04;
    parameter Real loss(min=0)=3;
    inner Modelica.Fluid.System system(g=10,energyDynamics=Modelica.Fluid.Types.Dynamics.FixedInitial);
    Modelica.Fluid.Vessels.OpenTank tank(redeclare package Medium=Medium,
      crossArea=0.1,height=1.1,level_start=1,nPorts=1,use_portsData=true,p_ambient=101325,
      portsData={Modelica.Fluid.Vessels.BaseClasses.VesselPortsData(diameter=diameter,zeta_out=loss)});
    Modelica.Fluid.Sources.Boundary_pT outside(redeclare package Medium=Medium,nPorts=1,p=101325);
    V.Vessel view(height=1.1,cold=293,hot=313,T=tank.medium.T,level=tank.level) if animate;
    Sollab.Visualizers.BoxView outlet(x=0,y=-0.05,length=diameter,height=0.1,depth=0.035) if animate;
  equation
    connect(tank.ports[1],outside.ports[1]);
    annotation(experiment(StopTime=30,Interval=0.02,Tolerance=1e-9));
  end Drainage;

  model Rise "Upright column. Transverse dimension magnified"
    parameter Boolean animate=true;
    parameter SI.Radius radius=0.0008 "Internal tube radius";
    parameter SI.SurfaceTension sigma=0.072;
    parameter SI.Acceleration gravity=9.81;
    parameter SI.Angle theta=0 "Wetting angle in radians";
    parameter SI.DynamicViscosity viscosity=0.001;
    parameter Real pickup(min=0)=1 "Zero for reversible exchange";
    parameter SI.Density density=1000;
    Sollab.Fluids.CapillaryColumn tube(final r=radius,final sigma=sigma,final g=gravity,
      final theta=theta,final mu=viscosity,final pickup=pickup,final rho=density);
    SI.Energy lost(start=0,fixed=true);
    V.Vessel view(height=max(2.1*tube.equilibrium,1.05*tube.h0),width=0.004,t=0.0004,level=noEvent(max(0,tube.h)),T=293.15) if animate;
    Sollab.Visualizers.BoxView mark(x=0.004,y=tube.equilibrium,length=0.002,
      height=0.0003,depth=0.0002) if animate;
  equation
    der(lost)=tube.dissipation;
    annotation(experiment(StopTime=0.4,Interval=0.0002,Tolerance=1e-9));
  end Rise;

  model HollowCylinder "Upper row radial, lower axial. Equal normalized path length"
    parameter Boolean animate=true;
    parameter Integer n=24;
    parameter SI.Radius r=0.01,R=0.10;
    parameter SI.Length L=0.1;
    parameter SI.ThermalConductivity k=10;
    parameter Real cv(unit="J/(m3.K)")=1e6;
    C radial(final n=n,final radial=true,final innerRadius=r,final outerRadius=R,final L=L,final k=k,final cv=cv);
    C axial(final n=n,final area=pi*(R^2-r^2),final L=L,final k=k,final cv=cv);
    H.Sources.FixedTemperature hot(T=313.15),cold(T=293.15);
    V.Profile top(n=n,y=0.1,hot=313.15,T=radial.cell.T) if animate;
    V.Profile bottom(n=n,y=-0.1,hot=313.15,T=axial.cell.T) if animate;
    SI.Energy difference(start=0,fixed=true) "Radial minus axial delivered heat";
  equation
    connect(hot.port,radial.a);
    connect(hot.port,axial.a);
    connect(cold.port,radial.b);
    connect(cold.port,axial.b);
    der(difference)=axial.b.Q_flow-radial.b.Q_flow;
    annotation(experiment(StopTime=1500,Interval=1,Tolerance=1e-9));
  end HollowCylinder;

  model Insulation "Spherical resistance with external convection, steady state"
    parameter Boolean animate=true;
    parameter SI.Radius a=0.005,b=0.02;
    parameter SI.ThermalConductivity k=0.16;
    parameter SI.CoefficientOfHeatTransfer h=16;
    H.Sources.FixedTemperature hot(T=400),air(T=300);
    H.Components.ThermalConductor shell(G=4*pi*k*a*b/(b-a));
    H.Components.ThermalConductor film(G=4*pi*b^2*h);
    SI.HeatFlowRate loss=film.Q_flow;
    V.Profile layers(n=3,cold=300,hot=400,T={hot.T,shell.port_b.T,air.T}) if animate;
  equation
    assert(a>0 and b>a and h>0 and k>0,"Invalid shell");
    connect(hot.port,shell.port_a);
    connect(shell.port_b,film.port_a);
    connect(film.port_b,air.port);
    annotation(experiment(StopTime=1,Interval=0.1));
  end Insulation;

  model Branches "Cold start, unfolded paths. Compare instantaneous and cumulative heat"
    parameter Boolean animate=true;
    parameter Integer n(min=2)=8;
    C plain(n=4*n,L=4,area=1,k=1,cv=1,initialT=273.15);
    C stem(n=2*n,L=2,area=1,k=1,cv=1,initialT=273.15);
    C mid(n=n,L=1,area=1,k=1,cv=1,initialT=273.15);
    C tip(n=n,L=1,area=1,k=1,cv=1,initialT=273.15);
    C big(n=3*n,L=3,area=1,k=1,cv=1,initialT=273.15);
    C small(n=div(3*n,2),L=1.5,area=1,k=1,cv=1,initialT=273.15);
    H.Sources.FixedTemperature hot(T=373.15),cold(T=273.15),ref(T=273.15);
    SI.Energy A(start=0,fixed=true),B(start=0,fixed=true),inputHeat(start=0,fixed=true);
    parameter SI.Energy gaugeLoad=133.9088 "Common latent load for both indicators";
    V.Gauge plainLeft(x=5.4,y=0,height=1,width=0.16,
      fraction=noEvent(max(0,1-A/gaugeLoad))) if animate;
    V.Gauge branchedLeft(x=5.8,y=0,height=1,width=0.16,
      fraction=noEvent(max(0,1-B/gaugeLoad))) if animate;
    SI.Energy balance=inputHeat-A-B-plain.stored-stem.stored-mid.stored-tip.stored-big.stored-small.stored;
    V.Profile straight(n=4*n,length=4,y=1,cold=273.15,T=plain.cell.T) if animate;
    V.Profile trunk(n=4*n,length=4,y=0,cold=273.15,T=cat(1,stem.cell.T,mid.cell.T,tip.cell.T)) if animate;
    V.Profile longBranch(n=3*n,x=2,y=0.3,length=3,cold=273.15,T=big.cell.T) if animate;
    V.Profile shortBranch(n=small.n,x=3,y=-0.3,length=1.5,cold=273.15,T=small.cell.T) if animate;
  equation
    assert(gaugeLoad>0,"Positive latent load required");
    connect(hot.port,plain.a);
    connect(plain.b,ref.port);
    connect(hot.port,stem.a);
    connect(stem.b,mid.a);
    connect(mid.b,tip.a);
    connect(tip.b,cold.port);
    connect(stem.b,big.a);
    connect(mid.b,small.a);
    connect(big.b,cold.port);
    connect(small.b,cold.port);
    der(A)=ref.port.Q_flow;
    der(B)=cold.port.Q_flow;
    der(inputHeat)=-hot.port.Q_flow;
    annotation(experiment(StopTime=10,Interval=0.005,Tolerance=1e-9));
  end Branches;

  model Hammer "Lossless pressure wave via normalized MSL transmission lines"
    import E=Modelica.Electrical.Analog;
    parameter Boolean animate=true;
    parameter Integer n(min=1)=20;
    parameter SI.Time closure=0.04;
    parameter SI.Time transit=0.01;
    parameter SI.Pressure rise=50000 "rho times wave speed times initial velocity";
    E.Lines.TLine line[n](each Z0=1,each TD=transit/n);
    E.Sources.SignalCurrent outlet;
    E.Basic.Ground reservoir;
    SI.Pressure dp[n]={rise*line[i].v2/oneVolt for i in 1:n};
    constant SI.Voltage oneVolt=1;
    constant SI.Current oneAmp=1;
    V.Strip segment[n](x={(i-1.0)/n for i in 1:n},each y=0,each span=1.0/n,
      each width=0.1,value={0.5+0.5*dp[i]/rise for i in 1:n}) if animate;
  equation
    assert(closure>0 and transit>0 and rise>0,"Positive wave scales required");
    outlet.i=-oneAmp*min(1,max(0,(time-0.001)/closure));
    connect(outlet.n,reservoir.p);
    connect(line[1].p1,reservoir.p);
    for i in 1:n loop
      connect(line[i].n1,reservoir.p);
      connect(line[i].n2,reservoir.p);
    end for;
    for i in 1:n-1 loop
      connect(line[i].p2,line[i+1].p1);
    end for;
    connect(line[n].p2,outlet.p);
    annotation(experiment(StopTime=0.12,Interval=0.00005,Tolerance=1e-9));
  end Hammer;
end ThermalFluid;
