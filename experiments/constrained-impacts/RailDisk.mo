model RailDisk
  import P=PlanarMechanics;
  parameter Real y0=0, phi0=0, vy0=-1, omega0=-4;
  parameter Real normalProbe=0, tangentProbe=0;
  inner P.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
  P.Parts.Fixed ground;
  P.Joints.Prismatic rail(r={0,1},s(start=y0,fixed=true),v(start=vy0,fixed=true),stateSelect=StateSelect.always);
  P.Joints.Revolute pin(phi(start=phi0,fixed=true),w(start=omega0,fixed=true),stateSelect=StateSelect.always);
  P.Parts.Body disk(m=2,I=0.25);
  P.Parts.FixedTranslation point(r={-0.4,-0.3});
  P.Sources.WorldForce load(resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
  input Real fn,ft;
  Real vx=der(point.frame_b.x),vy=der(point.frame_b.y);
  output Real vn=0.8*vx+0.6*vy,vt=-0.6*vx+0.8*vy;
  Real an=der(vn), at=der(vt), supportX=rail.frame_a.fx;
equation
  connect(ground.frame,rail.frame_a);
  connect(rail.frame_b,pin.frame_a);
  connect(pin.frame_b,disk.frame_a);
  connect(disk.frame_a,point.frame_a);
  connect(point.frame_b,load.frame_b);
  load.force={0.8*(fn+normalProbe)-0.6*(ft+tangentProbe),0.6*(fn+normalProbe)+0.8*(ft+tangentProbe),0};
end RailDisk;