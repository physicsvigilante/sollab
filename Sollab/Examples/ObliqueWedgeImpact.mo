within Sollab.Examples;
model ObliqueWedgeImpact "Oblique tip impact on a horizontally guided massive face"
  import P = PlanarMechanics;
  import SI = Modelica.Units.SI;
  parameter Boolean animate=true;
  parameter SI.Angle slope=0.4;
  parameter SI.Position height=0.12;
  parameter SI.Length tipOffset=0;
  parameter SI.AngularVelocity spin=0;
  parameter SI.TranslationalSpringConstant stiffness=2e5;
  parameter SI.TranslationalDampingConstant damping=80;
  inner P.PlanarWorld planarWorld(constantGravity={0,0}, enableAnimation=animate,
    animateWorld=false, animateGravity=false);
  P.Parts.Fixed ground;
  P.Joints.Prismatic slide(r={1,0}, s(start=0,fixed=true), v(start=0,fixed=true));
  P.Parts.Body wedge(m=4,I=1);
  P.Parts.FixedRotation face(alpha=slope);
  P.Parts.Body body(m=2,I=0.2,stateSelect=StateSelect.always,r(start={0,height},each fixed=true),
    v(start={1,-2},each fixed=true),phi(start=0,fixed=true),w(start=spin,fixed=true));
  P.Parts.FixedTranslation tip(r={tipOffset,0},animate=false);
  Sollab.Visualizers.BoxView surface(length=0.7,height=0.03,depth=0.09,
    centerLocal={0,-0.015,0},x=face.frame_b.x,y=face.frame_b.y,phi=face.frame_b.phi) if animate;
  Sollab.Mechanics.PointLinePort port;
  Modelica.Mechanics.Translational.Components.ElastoGap contact(c=stiffness,d=damping,stateSelect=StateSelect.avoid);
equation
  connect(ground.frame,slide.frame_a);
  connect(slide.frame_b,wedge.frame_a);
  connect(wedge.frame_a,face.frame_a);
  connect(face.frame_b,port.line);
  connect(body.frame_a,tip.frame_a);
  connect(tip.frame_b,port.point);
  connect(port.datum,contact.flange_a);
  connect(port.normal,contact.flange_b);
  annotation(experiment(StopTime=0.2, Interval=0.00002, Tolerance=1e-9));
end ObliqueWedgeImpact;
