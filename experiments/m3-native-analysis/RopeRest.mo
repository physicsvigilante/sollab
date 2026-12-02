model RopeRest
  import PM=PlanarMechanics;
  inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
  PM.Parts.Fixed l(r={-0.25,0}),r(r={0.25,0}),p(r={0,3});
  PM.Joints.Prismatic a(r={0,1},useFlange=true,s(start=1,fixed=false),v(start=0,fixed=true),stateSelect=StateSelect.always);
  PM.Joints.Prismatic b(r={0,1},s(start=1,fixed=false),v(start=0,fixed=false));
  PM.Parts.Body ma(m=2,I=0),mb(m=2.5,I=0);
  Modelica.Mechanics.Translational.Components.Spring spring(c=16,s_rel0=1);
  Sollab.Ropes.PlanarRope rope(useInitialLength=false,L_fixed=4+Modelica.Constants.pi/4,nPulleys=1,s={-1},R={0.25},animate=false,animateKinematicSpin=false);
initial equation
  der(a.v)=0;
equation
  connect(l.frame,a.frame_a);
  connect(r.frame,b.frame_a);
  connect(a.frame_b,ma.frame_a);
  connect(b.frame_b,mb.frame_a);
  connect(a.support,spring.flange_a);
  connect(a.flange_a,spring.flange_b);
  connect(ma.frame_a,rope.frame_start);
  connect(p.frame,rope.frame_pulley[1]);
  connect(mb.frame_a,rope.frame_end);
end RopeRest;
