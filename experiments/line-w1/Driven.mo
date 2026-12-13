model Driven "Rebuild of Exp1 driven-string-power using Sollab.Mechanics.WaveLine1D"
  import Tr=Modelica.Mechanics.Translational;
  import SI=Modelica.Units.SI;
  constant Real pi=Modelica.Constants.pi;
  parameter Integer n=24 annotation(Evaluate=true);
  parameter Real ratio=1;
  constant SI.Force tension=100;
  constant SI.LinearDensity mu=4200*pi*.002^2;
  constant SI.Velocity c=sqrt(tension/mu);
  constant SI.Frequency f=10;
  constant SI.Time turnOn=.15;
  constant SI.Length amp=.0001;
  constant SI.TranslationalDampingConstant Z=sqrt(tension*mu);
  Sollab.Mechanics.WaveLine1D wire(n=n,K=tension,L=2*c/f,mu=mu);
  Tr.Components.Fixed ground;
  Tr.Sources.Position drive(exact=true);
  Tr.Components.Damper terminal(d=ratio*Z);
  Real envelope=if time<turnOn then (1-cos(pi*time/turnOn))/2 else 1;
  SI.Energy inputWork(start=0,fixed=true,nominal=1e-4);
  SI.Energy absorbed(start=0,fixed=true,nominal=1e-4);
  SI.Velocity point=wire.v[div(n,2)+1];
  SI.Power power=wire.a.f*der(wire.a.s);
initial equation
  wire.b.s=0;
  der(wire.b.s)=0;
equation
  drive.s_ref=amp*envelope*sin(2*pi*f*time);
  connect(drive.flange,wire.a);
  connect(wire.b,terminal.flange_a);
  connect(terminal.flange_b,ground.flange);
  der(inputWork)=power;
  der(absorbed)=terminal.lossPower;
  annotation(experiment(StopTime=1.5,Interval=.001,Tolerance=1e-10));
end Driven;
