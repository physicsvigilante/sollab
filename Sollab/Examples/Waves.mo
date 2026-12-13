within Sollab.Examples;
package Waves "Distributed displacement and load reflections"
  import SI=Modelica.Units.SI;
  import Tr=Modelica.Mechanics.Translational;
  import Modelica.Constants.pi;

  import Line=Sollab.Mechanics.WaveLine1D;
  import PathView=Sollab.Visualizers.PolylineView;
protected
  function fundamental "Tip-loaded continuum, first mode only"
    input Real ratio;
    output Real phase;
  protected
    Real lo=0;
    Real hi=pi/2;
  algorithm
    for i in 1:55 loop
      phase:=(lo+hi)/2;
      if phase*sin(phase)<ratio*cos(phase) then lo:=phase; else hi:=phase; end if;
    end for;
  end fundamental;

public
  model Pulse "Returning pulse at a loaded junction"
    parameter Integer n(min=2)=48,m(min=2)=48 annotation(Evaluate=true);
    parameter Boolean showLine=true annotation(Evaluate=true);
    parameter SI.TranslationalDampingConstant Z=2 "Right continuum impedance";
    parameter SI.TranslationalDampingConstant load=2 "Right termination";
    parameter SI.TranslationalDampingConstant d=0 "Shunt damping at the join";
    parameter SI.TranslationalSpringConstant k=0 "Shunt stiffness at the join";
    constant SI.Time travel=.1,center=.045,width=.025;
    constant SI.Length amp=.001;
    constant SI.Length span=5;
    constant SI.Force tension=100;
    constant SI.LinearDensity mu=.04;
    constant SI.TranslationalDampingConstant fallback=2;
    final parameter SI.TranslationalDampingConstant impedance=if Z>0 then Z else fallback;
    final parameter Real a[n-1]={pi*(travel*(1-i/n)-center)/(2*width) for i in 1:n-1};
    Line left(n=n,L=span,mu=mu,K=tension,
      q0={if abs(a[i])<pi/2 then amp*cos(a[i])^4 else 0 for i in 1:n-1},
      u0={if abs(a[i])<pi/2 then -2*pi*amp/width*cos(a[i])^3*sin(a[i]) else 0 for i in 1:n-1});
    Line right(n=m,L=travel*tension/impedance,mu=impedance^2/tension,K=tension);
    Tr.Components.Fixed ground(s0=0);
    Tr.Components.Damper source(d=left.Z),sink(d=max(load,0)),loss(d=max(d,0));
    Tr.Components.Spring elastic(c=max(k,0));
    SI.Position q=left.b.s "Junction displacement";
    SI.Velocity v=der(q) "Material velocity at the junction";
    SI.Energy escaped(start=0,fixed=true),absorbed(start=0,fixed=true),lost(start=0,fixed=true);
    SI.Energy total=left.E+right.E+k*q^2/2+escaped+absorbed+lost;
    PathView first(n=n,
      points={{span/5*((i-1)/n-1),250*left.s[i],0} for i in 1:n+1}) if showLine;
    PathView second(n=m,color={239,156,70},
      points={{right.L/5*(i-1)/m,250*right.s[i],0} for i in 1:m+1}) if showLine;
  initial equation
    left.a.s=0;
    der(left.a.s)=0;
    q=0;
    v=0;
    right.b.s=0;
    der(right.b.s)=0;
  equation
    assert(Z>0 and load>=0 and d>=0 and k>=0,"Invalid passive network");
    connect(left.a,source.flange_a);
    connect(left.b,right.a);
    connect(left.b,loss.flange_a);
    connect(left.b,elastic.flange_a);
    connect(right.b,sink.flange_a);
    connect(source.flange_b,ground.flange);
    connect(sink.flange_b,ground.flange);
    connect(loss.flange_b,ground.flange);
    connect(elastic.flange_b,ground.flange);
    der(escaped)=source.lossPower;
    der(absorbed)=sink.lossPower;
    der(lost)=loss.lossPower;
    annotation(experiment(StopTime=.30,Interval=.00025,Tolerance=1e-10),
      Documentation(info="<html><p>At Z=2 compare load=2 and 0 N.s/m. Inspect q at 0.245 s
      for the free return. For an impedance step set Z and load to 4 together.
      k and d are a shunt spring and damper. Each span has a 0.1 s transit.
      Horizontal scale 1:5, transverse gain 250. Initial velocities approximate
      a right-moving pulse. Mesh dispersion gives small secondary waves.</p></html>"));
  end Pulse;

  model Spring "Massive spring with a movable tip mass"
    parameter Integer n(min=2)=12 annotation(Evaluate=true);
    parameter SI.Mass mass=1,tip=1;
    constant SI.Length amp=.07;
    parameter Boolean showLine=true annotation(Evaluate=true);
    final parameter Real phase=fundamental(if mass>0 and tip>0 then mass/tip else 1);
    constant SI.Length length0=1;
    Line line(n=n,L=length0,mu=if mass>0 then mass/length0 else 1,K=20,
      q0={amp*sin(phase*i/n)/sin(phase) for i in 1:n-1});
    Tr.Components.Fixed wall(s0=0);
    Tr.Components.Mass bob(m=if tip>0 then tip else 1,s(start=amp,fixed=true),v(start=0,fixed=true));
    SI.Energy total=line.E+tip*bob.v^2/2;
    PathView trace(n=n,
      colors={if mod(i,2)==1 then {53,170,204} else {239,156,70} for i in 1:n},
      points={{length0*((i-1)/n-.5)+3*line.s[i],0,0} for i in 1:n+1}) if showLine;
    Sollab.Visualizers.BoxView marker(x=length0/2+3*bob.s,y=0,length=.06,
      height=.08,depth=.06,color={230,175,69}) if showLine;
  equation
    connect(wall.flange,line.a);
    connect(line.b,bob.flange_a);
    assert(tip>0 and mass>0 and phase>0 and phase<=pi/2,"Invalid spring");
    annotation(experiment(StopTime=6,Interval=.002,Tolerance=1e-10),
      Documentation(info="<html><p>Compare mass=0.1 and 10 kg with a 1 kg tip.
      The continuum fundamental initializes the native chain. Alternating segments
      mark material intervals. Axial displacement is magnified threefold.</p></html>"));
  end Spring;
end Waves;
