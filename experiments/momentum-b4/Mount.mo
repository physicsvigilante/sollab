within ;
model Mount "Compare combined load with distributed loads at the two sections"
  import P=PlanarMechanics;
  extends Sollab.Examples.Momentum.Bend;
  final parameter Real rot[2,2]=[cos(yaw),-sin(yaw);sin(yaw),cos(yaw)];
  P.Parts.Fixed checkRoot(phi=yaw);
  P.Parts.FixedTranslation armA(r=ra,animate=false),armB(r=rb,animate=false);
  P.Sources.WorldForce pointA(animation=false,resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
  P.Sources.WorldForce pointB(animation=false,resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
equation
  connect(checkRoot.frame,armA.frame_a);
  connect(checkRoot.frame,armB.frame_a);
  connect(armA.frame_b,pointA.frame_b);
  connect(armB.frame_b,pointB.frame_b);
  pointA.force[1:2]=rot*inlet;
  pointB.force[1:2]=rot*outlet;
  pointA.force[3]=0;
  pointB.force[3]=0;
end Mount;
