model RodOnCart "Two-port snapshot of a hinged arm tip hitting a horizontally guided cart"
  import P = PlanarMechanics;
  inner P.PlanarWorld planarWorld(constantGravity={0,-10},enableAnimation=false);
  parameter Real omega=-2, speed=0.4, normalProbe=0, tangentProbe=0;
  P.Parts.Fixed pivot(r={0,0.6}), ground;
  P.Joints.Revolute hinge(phi(start=0,fixed=true),w(start=omega,fixed=true),stateSelect=StateSelect.always);
  P.Parts.FixedTranslation center(r={0.4,-0.3}), tip(r={0.8,-0.6});
  P.Parts.Body rod(m=2,I=0.5), cart(m=2,I=1);
  P.Joints.Prismatic guide(r={1,0},s(start=0,fixed=true),v(start=speed,fixed=true),stateSelect=StateSelect.always);
  P.Sources.WorldForce tipLoad(resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world),
    cartLoad(resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
  input Real fn(unit="N"), ft(unit="N");
  output Real vn=der(tip.frame_b.y)-cart.v[2], vt=der(tip.frame_b.x)-cart.v[1];
  output Real hingeX=pivot.frame.fx, hingeY=pivot.frame.fy, guideY=ground.frame.fy;
equation
  connect(pivot.frame,hinge.frame_a);
  connect(hinge.frame_b,center.frame_a);
  connect(hinge.frame_b,tip.frame_a);
  connect(center.frame_b,rod.frame_a);
  connect(tip.frame_b,tipLoad.frame_b);
  connect(ground.frame,guide.frame_a);
  connect(guide.frame_b,cart.frame_a);
  connect(cart.frame_a,cartLoad.frame_b);
  tipLoad.force={ft+tangentProbe,fn+normalProbe,0};
  cartLoad.force={1-ft-tangentProbe,-fn-normalProbe,0};
end RodOnCart;
