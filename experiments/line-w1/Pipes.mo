model Pipes
  import SI=Modelica.Units.SI;
  constant Real pi=Modelica.Constants.pi;
  constant SI.Velocity c=330;
  constant SI.Density rho=1.2;
  constant SI.Area A=.002;
  constant SI.Length amp=1e-4;
  parameter SI.Frequency f=332.2;
  parameter Integer n=32 annotation(Evaluate=true);
  constant Integer m=32;
  Sollab.Mechanics.WaveLine1D closed(n=n,L=.75,K=rho*A*c^2,mu=rho*A,
    q0={amp*sin(1.5*pi*i/n) for i in 1:n-1});
  Sollab.Mechanics.WaveLine1D openPipe(n=m,L=c/f,K=rho*A*c^2,mu=rho*A,
    q0={amp*cos(2*pi*i/m) for i in 1:m-1});
  Modelica.Mechanics.Translational.Components.Fixed wall;
  SI.Pressure pc[n]=-rho*c^2*closed.extension/closed.dx;
  SI.Pressure po[m]=-rho*c^2*openPipe.extension/openPipe.dx;
  SI.Position u=closed.b.s,v=openPipe.a.s;
initial equation
  u=-amp;
  der(u)=0;
  v=amp;
  der(v)=0;
  openPipe.b.s=amp;
  der(openPipe.b.s)=0;
equation
  connect(wall.flange,closed.a);
  assert(f>0,"Invalid tone");
  annotation(experiment(StopTime=.025,Interval=.000025,Tolerance=1e-11));
end Pipes;

model Matched
  extends Pipes(final n=24);
end Matched;
