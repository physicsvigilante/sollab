within Sollab.Examples;
package Conversion "Reversible average, finite-rate drive and a resolved cycle comparison"
  import SI=Modelica.Units.SI;
  import H=Modelica.Thermal.HeatTransfer;
  import R=Modelica.Mechanics.Rotational;
  import X=Modelica.Mechanics.Translational;
  import V=Sollab.Visualizers;
  import pi=Modelica.Constants.pi;

  model Cycle "Fixed piston geometry versus a separate averaged shaft"
    parameter SI.ThermalConductance G=10 "Contact conductance during each active stroke";
    parameter Integer direction=-1 "Use +1 for forward and -1 for reverse";
    constant SI.Time dt=1;
    constant SI.HeatCapacity gasR=1;
    constant SI.Area A=.01;
    constant SI.Volume V0=.01;
    constant SI.ThermalConductance design=10;
    constant Real ratio=2*(design-gasR*log(2)/dt)/(design+gasR*log(2)/dt);
    final parameter Real a=direction*log(2);
    constant Real b=1.5*log(ratio);
    H.Sources.FixedTemperature hot(T=600),cold(T=300);
    H.Components.Convection high,low;
    Sollab.Thermo.IdealGasCylinder gas(n=1/Modelica.Constants.R,C_v=1.5*Modelica.Constants.R,R=Modelica.Constants.R,
       A=A,V_0=V0,s_0=0,e=1,p_amb=10000,T(start=600,fixed=true));
    X.Components.Fixed base;
    X.Sources.Speed cam(exact=true,s(start=if direction<0 then V0/A else 0,fixed=true));
    Integer stage(start=1,fixed=true);
    Real rate(unit="1/s")=(if stage==1 then a else if stage==2 then b else if stage==3 then -a else -b)/dt;
    SI.Energy Qh(start=0,fixed=true) "Net heat drawn from hot bath by cylinder";
    SI.Energy Qc(start=0,fixed=true) "Net heat drawn from cold bath by cylinder";
    SI.Energy work(start=0,fixed=true) "Gauge work from cylinder to actuator";
    SI.Entropy produced(start=0,fixed=true);
    H.Components.ThermalConductor upper(final G=G/4),lower(final G=G/4);
    Sollab.Thermo.ReversibleConverter average(final k=gasR*log(2)/(2*pi));
    R.Sources.ConstantSpeed clockDrive(final w_fixed=direction*2*pi/(4*dt),phi(start=0,fixed=true));
    SI.Energy meanWork=average.power*time "Independent constant-power average";
    SI.Energy meanCold=average.b.Q_flow*time "Net heat extracted from the cold bath by the average";
    constant Real scale(unit="1/m2")=20;
    constant SI.Position x0=-.46;
    constant SI.Temperature Tmin=150;
    constant SI.TemperatureDifference spanT=750;
    V.ProcessViews.Strip chamber(x=x0,y=0,width=.22,span=scale*gas.V,value=(gas.T-Tmin)/spanT);
    V.BoxView back(x=x0-.015,y=0,length=.03,height=.26,depth=.05,color={70,80,98});
    V.BoxView head(x=x0+chamber.span+.02,y=0,length=.04,height=.26,depth=.05,color={220,179,87});
    V.ProcessViews.Strip contact(x=x0,y=.16,width=.03,
      span=if stage==1 or stage==3 then chamber.span else 0,value=if stage==1 then 1 else 0);
  equation
    assert(abs(direction)==1 and G>=3 and G<=30,"Use direction +/-1 and G between 3 and 30 W/K");
    when sample(dt,dt) then stage=mod(pre(stage),4)+1; end when;
    connect(base.flange,gas.flange_a);
    connect(cam.flange,gas.flange_b);
    cam.v_ref=rate*gas.V/A;
    connect(hot.port,high.solid);
    connect(cold.port,low.solid);
    connect(high.fluid,gas.heatPort);
    connect(low.fluid,gas.heatPort);
    high.Gc=if stage==1 then G else 0;
    low.Gc=if stage==3 then G else 0;
    der(Qh)=high.Q_flow;
    der(Qc)=low.Q_flow;
    der(work)=cam.flange.f*der(cam.s);
    der(produced)=high.Q_flow*(1/gas.T-1/hot.T)+low.Q_flow*(1/gas.T-1/cold.T);
    connect(hot.port,upper.port_a);
    connect(upper.port_b,average.a);
    connect(cold.port,lower.port_a);
    connect(lower.port_b,average.b);
    connect(average.flange,clockDrive.flange);
    annotation(experiment(StopTime=24,Interval=.005,Tolerance=1e-11),
      Documentation(info="<html><p>Two independent devices share ideal baths. A speed actuator
sets four one-second log-volume strokes on IdealGasCylinder. The piston retains the
geometry designed for forward operation at G=10 W/K. The bar shows volume and the
thin strip shows hot, cold or disconnected contact. Work uses gauge pressure.</p>
<p>The separate converter assumes fixed entropy per turn and conductance G/4 at
each port. Compare increments of Qc and meanCold over the final four seconds.
With direction=-1 try G=10 then 3 W/K. The resolved machine can heat the cold
bath while the average still predicts cooling. Inspect gas.p versus gas.V.</p></html>"));
  end Cycle;

  model Drive "Torque limited refrigeration with finite sink, friction and ambient leak"
    parameter SI.Torque torque=50 "Magnitude applied against positive rotation";
    parameter SI.HeatCapacity C=1000 "Finite sink capacity";
    parameter SI.ThermalConductance leak=0;
    parameter SI.AngularVelocity w0=0;
    parameter SI.Inertia J=1;
    parameter SI.Time releaseAt=1000 "Time to disconnect motor torque";
    constant SI.Mass mass=.1;
    constant SI.SpecificEnthalpy fusion=334720;
    parameter SI.Energy charge=mass*fusion "Initial latent inventory";
    Sollab.Thermo.ReversibleConverter core(final k=1);
    H.Components.HeatCapacitor a(C=10,T(start=300,fixed=true)),b(C=10,T(start=273,fixed=true)),sink(C=C,T(start=300,fixed=true));
    H.Components.ThermalConductor hot(G=100),cold(G=100),loss(G=leak);
    H.Sources.FixedTemperature room(T=300);
    Sollab.Thermo.PhaseChangeBody payload(final m=mass,final L=fusion,final c_s=2100,final c_l=4200,final T_m=273,H(start=charge,fixed=true));
    R.Sources.Torque motor;
    R.Components.Inertia wheel(J=J,w(start=w0,fixed=true),phi(start=0,fixed=true));
    R.Components.Damper brake(d=2,useHeatPort=true);
    R.Components.Fixed base;
    SI.AngularVelocity w=wheel.w;
    SI.Power inputPower=-motor.flange.tau*w "Positive from motor to shaft";
    SI.Energy driveWork(start=0,fixed=true) "Signed shaft input";
    SI.Energy ambientHeat(start=0,fixed=true) "Room leakage into load minus brake loss";
    SI.Energy dissipated(start=0,fixed=true) "Brake loss already counted in ambientHeat";
    SI.Entropy generated(start=0,fixed=true);
    SI.HeatFlowRate cooling=cold.Q_flow "Positive when heat leaves payload through cold contact";
    V.ProcessViews.Gauge liquid(x=-.48,y=-.25,height=.5,width=.14,fraction=payload.f_liq);
    V.BoxView rotor(x=-.02,y=0,length=.4,height=.04,depth=.04,phi=wheel.phi,color={90,111,155});
    V.BoxView tip(x=-.02,y=0,length=.06,height=.075,depth=.05,phi=wheel.phi,
      centerLocal={.23,0,0},color={238,174,45});
    V.ProcessViews.Gauge frozen(x=.46,y=-.25,height=.5,width=.14,fraction=1-payload.f_liq);
  equation
    assert(C>0 and leak>=0 and J>0 and torque>=0 and charge>0 and charge<=mass*fusion and releaseAt>=0,"Invalid drive controls");
    connect(sink.port,hot.port_a);
    connect(hot.port_b,a.port);
    connect(a.port,core.a);
    connect(core.b,b.port);
    connect(b.port,cold.port_b);
    connect(cold.port_a,payload.port);
    connect(room.port,loss.port_a);
    connect(loss.port_b,payload.port);
    connect(brake.heatPort,room.port);
    connect(motor.flange,wheel.flange_a);
    connect(core.flange,wheel.flange_b);
    connect(brake.flange_a,wheel.flange_b);
    connect(brake.flange_b,base.flange);
    motor.tau=if time<releaseAt then -torque else 0;
    der(driveWork)=inputPower;
    der(dissipated)=brake.lossPower;
    der(ambientHeat)=-room.port.Q_flow;
    der(generated)=hot.Q_flow*(1/a.T-1/sink.T)+cold.Q_flow*(1/b.T-1/payload.T)
      +loss.Q_flow*(1/payload.T-1/room.T)+brake.lossPower/room.T;
    annotation(experiment(StopTime=60,Interval=.01,Tolerance=1e-11),
      Documentation(info="<html><p>Positive torque parameter commands a negative motor torque.
The ideal source accepts returned work. Left and right gauges show liquid and solid
fractions. The pointer follows the shaft angle. Try torque=50 or 75 N.m and plot
w, payload.H and sink.T. The drive continues past freezing unless released.</p>
<p>The brake heats the room. ambientHeat already includes its loss and the room
leak. Contact storage delays heat reversal. There is no compressor valve, automatic
shutoff or resolved refrigerant cycle.</p></html>"));
  end Drive;
end Conversion;
