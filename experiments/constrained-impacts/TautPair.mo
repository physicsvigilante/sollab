model TautPair
  import P=PlanarMechanics;
  parameter Real q0=0.9, w0=1.7, probeForce=0;
  inner P.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
  P.Parts.Fixed left(r={-0.2,0}),right(r={0.2,0}),support(r={0,3});
  P.Joints.Prismatic a(r={0,1},useFlange=true,s(start=q0,fixed=true),v(start=w0,fixed=true),stateSelect=StateSelect.always);
  P.Joints.Prismatic b(r={0,1},s(start=1.1),v(start=-1.7));
  P.Parts.Body ma(m=2,I=0),mb(m=3,I=0);
  Sollab.Ropes.PlanarRope rope(useInitialLength=false,L_fixed=4+0.2*Modelica.Constants.pi,nPulleys=1,s={-1},R={0.2},animate=false);
  input Real push(unit="N");
  output Real rate(unit="m/s")=-a.v;
  Modelica.Mechanics.Translational.Sources.Force load;
  Real portAcceleration=der(rate);
equation
  connect(left.frame,a.frame_a);
  connect(right.frame,b.frame_a);
  connect(a.frame_b,ma.frame_a);
  connect(b.frame_b,mb.frame_a);
  connect(ma.frame_a,rope.frame_start);
  connect(support.frame,rope.frame_pulley[1]);
  connect(mb.frame_a,rope.frame_end);
  connect(a.flange_a,load.flange);
  load.f=-(push+probeForce);
end TautPair;
