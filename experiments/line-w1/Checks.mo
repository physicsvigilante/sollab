model BarePulse
  extends Sollab.Examples.Waves.Pulse(final showLine=false);
end BarePulse;
model BareSpring
  extends Sollab.Examples.Waves.Spring(final showLine=false);
end BareSpring;
model Coarse
  extends Sollab.Examples.Waves.Pulse(final n=32,final m=16,final showLine=false);
end Coarse;
model Refined
  extends Sollab.Examples.Waves.Pulse(final n=64,final m=32,final showLine=false);
end Refined;
model Guard
  parameter Real length0(unit="m")=1,density(unit="kg/m")=1,stiffness0(unit="N")=1;
  Sollab.Mechanics.WaveLine1D line(n=4,L=length0,mu=density,K=stiffness0);
  Modelica.Mechanics.Translational.Components.Fixed wall;
equation
  connect(wall.flange,line.a);
  connect(wall.flange,line.b);
end Guard;
model PathTest
  parameter Real speed(unit="m/s")=.1;
  Sollab.Visualizers.PolylineView curve(n=4,
    points=[0,0,0;1,0,0;1,1,speed*time;0,1,0;0,1,1]);
  Sollab.Visualizers.PolylineView hidden(n=1, visible=false,
    points=[0,0,0;1,1,1]);
end PathTest;

model Return "Equal transit times, two fixed ends, no absorbing loads"
  import SI=Modelica.Units.SI;
  import Line=Sollab.Mechanics.WaveLine1D;
  constant Integer n=48;
  constant SI.Time transit=.1;
  constant SI.Time width=.025;
  constant SI.Length amplitude=.001;
  constant Real phase[n-1]={Modelica.Constants.pi*(transit*(1-i/n)-.045)/(2*width) for i in 1:n-1};
  Line left(n=n,L=5,mu=.04,K=100,
    q0={if abs(x)<Modelica.Constants.pi/2 then amplitude*cos(x)^4 else 0 for x in phase},
    u0={if abs(x)<Modelica.Constants.pi/2 then -2*Modelica.Constants.pi*amplitude/width*cos(x)^3*sin(x) else 0 for x in phase});
  Line right(n=n,L=2.5,mu=.16,K=100);
  Modelica.Mechanics.Translational.Components.Fixed ground;
initial equation
  left.s[n+1]=0;
  left.v[n+1]=0;
equation
  connect(ground.flange,left.a);
  connect(left.b,right.a);
  connect(right.b,ground.flange);
end Return;
