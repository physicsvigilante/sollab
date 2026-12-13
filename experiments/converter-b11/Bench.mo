model Bench "Algebraic fixed-speed operation, including rejection limits"
  import H=Modelica.Thermal.HeatTransfer;
  parameter Real k(unit="J/(K.rad)")=.1;
  parameter Modelica.Units.SI.AngularVelocity speed=1;
  parameter Modelica.Units.SI.Temperature Ta=600,Tb=300;
  H.Sources.FixedTemperature A(T=Ta),B(T=Tb);
  H.Components.ThermalConductor left(G=1),right(G=1);
  Sollab.Thermo.ReversibleConverter core(k=k);
  Modelica.Mechanics.Rotational.Sources.ConstantSpeed drive(
    w_fixed=speed,phi(start=0,fixed=true));
equation
  connect(A.port,left.port_a);
  connect(left.port_b,core.a);
  connect(B.port,right.port_a);
  connect(right.port_b,core.b);
  connect(core.flange,drive.flange);
end Bench;
