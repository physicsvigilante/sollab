within ;
model Gravity
  import PM=PlanarMechanics;
  parameter Real gx=0,gy=-10,depth=.2,density=1000;
  inner PM.PlanarWorld planarWorld(enableAnimation=false,constantGravity={gx,gy});
  PM.Parts.Body body(m=4,I=.1,animate=false,r(start={0,0},each fixed=true),
    phi(start=0,fixed=true),v(start={0,0},each fixed=true),w(start=0,fixed=true));
  Sollab.Fluids.PlanarBuoyancy hull(R=.05,L=.4,roundBase=false,thickness=depth,rho=density);
equation
  connect(body.frame_a,hull.frame);
end Gravity;
