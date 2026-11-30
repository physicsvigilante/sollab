model StickSlip
  "Spring-driven block with native Coulomb friction and heat dissipation"
  parameter Modelica.Units.SI.Mass m=1;
  parameter Modelica.Units.SI.TranslationalSpringConstant k=4;
  parameter Modelica.Units.SI.Velocity V=0.25;
  parameter Modelica.Units.SI.Force Fk=2;
  parameter Real peak(min=1)=1.5;
  parameter Modelica.Units.SI.HeatCapacity Cth=5;
  parameter Modelica.Units.SI.Temperature T0=293.15;
  Modelica.Mechanics.Translational.Components.Mass massBody(
    m=m, s(start=0,fixed=true), v(start=0,fixed=true));
  Modelica.Mechanics.Translational.Components.Spring spring(c=k,s_rel0=0);
  Modelica.Mechanics.Translational.Components.SupportFriction friction(
    f_pos=[0,Fk; 1,Fk], peak=peak, useHeatPort=true);
  Modelica.Mechanics.Translational.Sources.Position drive(exact=true);
  Modelica.Blocks.Sources.RealExpression command(y=V*time);
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor calorimeter(
    C=Cth,T(start=T0,fixed=true));
  output Modelica.Units.SI.Position x=massBody.s;
  output Modelica.Units.SI.Velocity velocity=massBody.v;
  output Modelica.Units.SI.Force pullForce=k*(drive.s-x);
  output Modelica.Units.SI.Force frictionForce=friction.f;
  output Integer frictionMode=friction.mode;
  output Modelica.Units.SI.Temperature temperature=calorimeter.T;
  output Modelica.Units.SI.Energy inputWork(start=0,fixed=true);
  output Modelica.Units.SI.Energy mechanicalEnergy=m*velocity^2/2+k*(drive.s-x)^2/2;
  output Modelica.Units.SI.Energy heatEnergy=Cth*(temperature-T0);
equation
  connect(command.y,drive.s_ref);
  connect(drive.flange,spring.flange_a);
  connect(spring.flange_b,friction.flange_a);
  connect(friction.flange_b,massBody.flange_a);
  connect(friction.heatPort,calorimeter.port);
  der(inputWork)=pullForce*V;
end StickSlip;
