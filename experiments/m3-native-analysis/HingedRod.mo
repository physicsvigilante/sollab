model HingedRod "Uniform rod and a coaxial fixed sheave in adjacent planes"
  import PM = PlanarMechanics;
  parameter Real seed=-1;
  parameter Real mass=2 "Hanging mass (kg)";
  inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
  PM.Parts.Fixed pivot, sheave, guide(r={-0.25,0});
  PM.Joints.Revolute hinge(phi(start=seed,fixed=false),w(start=0,fixed=true),
    stateSelect=StateSelect.always);
  PM.Parts.FixedTranslation mid(r={0.5,0}), tip(r={1,0});
  PM.Parts.Body rod(m=2,I=2/12,phi(start=seed));
  PM.Joints.Prismatic slide(r={0,1},s(start=-2,fixed=false),v(fixed=false));
  PM.Parts.Body load(m=mass,I=0);
  Sollab.Ropes.PlanarRope cable(nPulleys=1,R={0.25},s={1},
    useInitialLength=false,L_fixed=4,animate=false,animateKinematicSpin=false);
initial equation
  der(hinge.w)=0;
equation
  connect(pivot.frame,hinge.frame_a);
  connect(hinge.frame_b,mid.frame_a);
  connect(mid.frame_b,rod.frame_a);
  connect(hinge.frame_b,tip.frame_a);
  connect(tip.frame_b,cable.frame_start);
  connect(cable.frame_pulley[1],sheave.frame);
  connect(cable.frame_end,load.frame_a);
  connect(guide.frame,slide.frame_a);
  connect(slide.frame_b,load.frame_a);
end HingedRod;
