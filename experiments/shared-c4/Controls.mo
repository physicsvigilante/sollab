model Solo
  parameter Real A=.05,B=.01,H=.2,water=.01,z0=.1;
  Real z=z0+.3*time,h,d[1],reference;
equation
  (h,d)=Sollab.Fluids.sharedLevel(A,water,{B},{H},{z});
  reference=Sollab.Fluids.draftAt(water/A,B/A,H,z);
end Solo;

model Transfer
  import SI=Modelica.Units.SI;
  parameter SI.Area A=.2,b=.04;
  parameter SI.Mass m1=6,m2=6;
  parameter SI.Position z1=.50,z2=.32;
  parameter SI.Velocity launch=sqrt(.4);
  Sollab.Fluids.SharedBuoyancy1D tank(A=A,B={.04,b},H={.30,.30},V=.5*A,rim=.9,g=10);
  Modelica.Mechanics.Translational.Components.Mass body[2](m={m1,m2},
    s(start={z1,z2},each fixed=true),v(each start=launch,each fixed=true));
  Modelica.Mechanics.Translational.Sources.ConstantForce gravity[2](f_constant=-10*{m1,m2});
equation
  for i in 1:2 loop
    connect(tank.flange[i],body[i].flange_a);
    connect(gravity[i].flange,body[i].flange_b);
  end for;
end Transfer;

model Guard
  parameter Real A=.05,B=.01,H=.2,z=.1,V=.01,rho=1000,g=9.81,rim=.5;
  Sollab.Fluids.SharedBuoyancy1D tank(n=1,A=A,B={B},H={H},V=V,rho=rho,g=g,rim=rim);
  Modelica.Mechanics.Translational.Components.Fixed anchor(s0=z);
equation
  connect(anchor.flange,tank.flange[1]);
end Guard;
