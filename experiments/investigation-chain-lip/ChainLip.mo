model ChainLip "Uniform chain in a captive smooth right-angle guide, rough top"
  import T = Modelica.Mechanics.Translational;
  import SI = Modelica.Units.SI;
  parameter Integer n(min=2)=20 "Equal material cells";
  parameter SI.Length L(min=0)=2;
  parameter Real lambda(unit="kg/m", min=0)=1.5;
  parameter SI.Acceleration g(min=0)=10;
  parameter Real muS(min=0)=0.5, muK(min=0)=0.25;
  parameter SI.Length x0=0.8 "Initially hanging length";
  final parameter SI.Mass dm=lambda*L/n;
  // Every cell advances by the same path displacement. Flange coordinates
  // use the leading end as their common datum; material offsets appear below.
  T.Components.Mass bead[n](each m=dm, each L=0);
  T.Sources.Force tangent[n], transverse[n];
  T.Sensors.ForceSensor scale;
  T.Components.Fixed bench;
  T.Components.Brake top(mu_pos=[0,muK], peak=muS/muK, fn_max=lambda*L*g,
    useHeatPort=true);
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor calorimeter(
    C=1,T(start=300,fixed=true));
  SI.Length x=bead[1].s;
  SI.Velocity v=bead[1].v;
  SI.Force normal=scale.f "Downward load at the top support";
  Boolean hanging[n];
initial equation
  assert(L>0 and lambda>0 and g>0 and muS>=muK and muK>0 and x0>0 and x0<L,
    "Require positive scales, 0 < muK <= muS and an interior start");
  bead[1].s=x0;
  bead[1].v=0;
equation
  for i in 1:n loop
    hanging[i]=x >= (i-0.5)*L/n;
    tangent[i].f=if hanging[i] then dm*g else 0;
    transverse[i].f=if hanging[i] then 0 else dm*g;
    connect(tangent[i].flange,bead[i].flange_a);
    connect(bead[i].flange_b,top.flange_a);
    connect(transverse[i].flange,scale.flange_a);
  end for;
  connect(scale.flange_b,bench.flange);
  top.f_normalized=normal/top.fn_max;
  connect(top.heatPort,calorimeter.port);
  when x>=L then
    terminate("Chain tail left the top");
  end when;
  annotation(experiment(StopTime=2,Interval=0.002,Tolerance=1e-9));
end ChainLip;
