model Storage "Lossless oscillation between finite thermal stores and a flywheel"
  import SI=Modelica.Units.SI;
  import HT=Modelica.Thermal.HeatTransfer;
  parameter SI.HeatCapacity C=10;
  parameter SI.Inertia J=10;
  parameter Real k(unit="J/(K.rad)")=1;
  parameter SI.Temperature Ta=600,Tb=300;
  HT.Components.HeatCapacitor left(C=C,T(start=Ta,fixed=true));
  HT.Components.HeatCapacitor right(C=C,T(start=Tb,fixed=true));
  Modelica.Mechanics.Rotational.Components.Inertia wheel(
    J=J,w(start=0,fixed=true),phi(start=0,fixed=true));
  Sollab.Thermo.ReversibleConverter core(k=k);
equation
  connect(left.port,core.a);
  connect(right.port,core.b);
  connect(core.flange,wheel.flange_a);
end Storage;
