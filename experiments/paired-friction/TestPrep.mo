model TestPrep
  parameter Integer kind=0;
  parameter Real delta=1e-9, multiple=0.5;
  parameter Real ts=1e-5;
  Modelica.Mechanics.Translational.Components.Mass block1(m=1,s(start=0,fixed=true),v(start=-6*ts-multiple*delta,fixed=true));
  Modelica.Mechanics.Translational.Sources.Force pull;
  Sollab.Mechanics.PairedFriction.Contacts c(n=1,W=[1],S={5},K={3},zeroSpeed=delta);
  Real heat(start=0,fixed=true,nominal=1e-10);
  Integer phase;
equation
  phase=if kind>0 and time>=ts then 1 else 0;
  pull.f=if kind==2 and phase==1 then 4 else 3;
  c.stage=phase;
  c.free[1]=pull.f/block1.m;
  connect(block1.flange_a,pull.flange);
  connect(block1.flange_b,c.port[1]);
  der(heat)=c.loss[1];
end TestPrep;
