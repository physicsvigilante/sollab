model PendulumRest
  import PM=PlanarMechanics;
  parameter Real seed=1.5 "Initial guess in radians";
  inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81}, enableAnimation=false);
  PM.Parts.Fixed base;
  PM.Joints.Revolute joint(useFlange=true, phi(start=seed,fixed=false),
    w(start=0,fixed=true), stateSelect=StateSelect.always);
  PM.Parts.FixedTranslation rod(r={0,1});
  PM.Parts.Body bob(m=1,I=0,phi(start=seed));
  Modelica.Mechanics.Rotational.Components.Spring spring(c=7);
initial equation
  der(joint.w)=0;
equation
  connect(base.frame,joint.frame_a);
  connect(joint.frame_b,rod.frame_a);
  connect(rod.frame_b,bob.frame_a);
  connect(joint.flange_a,spring.flange_b);
  connect(joint.support,spring.flange_a);
end PendulumRest;
