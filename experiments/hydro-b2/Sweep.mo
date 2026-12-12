within ;
model Sweep "Index only, full turn at prescribed centre elevation"
  parameter Real depth=0;
  parameter Real R=0.1,L=0.4;
  Real phi=2*Modelica.Constants.pi*time;
  Real vc,xc,yc,vp,xp,yp;
equation
  (vc,xc,yc)=Sollab.Fluids.submergedMoments(-depth,phi,R,L,true);
  (vp,xp,yp)=Sollab.Fluids.submergedMoments(-depth,phi,R,L,false,Modelica.Constants.pi*R/2);
end Sweep;
