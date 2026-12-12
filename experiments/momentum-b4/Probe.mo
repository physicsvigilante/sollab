within ;
model Probe "Independent section states for the library balance"
  import SI=Modelica.Units.SI;
  parameter SI.MassFlowRate rate=.8;
  parameter SI.Density rho=1000;
  parameter SI.Area A1=.0003,A2=.0001;
  parameter SI.Pressure p1=30000,p2=10000;
  parameter SI.Angle alpha=0,beta=1;
  parameter SI.Position x1=0,y1=.04,x2=.08,y2=.12;
  parameter Real scale1=1,scale2=1;
  SI.Force F[2],Fx=F[1],Fy=F[2],a[2],b[2];
  SI.Torque M;
equation
  (F,M,a,b)=Sollab.Fluids.fittingLoad(rate,rho,A1,A2,p1,p2,
    scale1*{cos(alpha),sin(alpha)},scale2*{cos(beta),sin(beta)},{x1,y1},{x2,y2});
end Probe;
