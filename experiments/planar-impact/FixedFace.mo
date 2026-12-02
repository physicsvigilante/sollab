model FixedFace "Oblique impact on a stationary straight face"
  import P = PlanarMechanics;
  parameter Real slope=0, stiffness=2e5, damping=80, height=0.12;
  inner P.PlanarWorld planarWorld(constantGravity={0,0},enableAnimation=false);
  P.Parts.Fixed face(phi=slope);
  P.Parts.Body body(m=2,I=0.2,stateSelect=StateSelect.always,r(start={0,height},each fixed=true),
    v(start={1,-2},each fixed=true),phi(start=0,fixed=true),w(start=0,fixed=true));
  Sollab.Mechanics.PointLinePort port;
  Modelica.Mechanics.Translational.Components.ElastoGap contact(c=stiffness,d=damping,stateSelect=StateSelect.avoid);
equation
  connect(face.frame,port.line);
  connect(body.frame_a,port.point);
  connect(port.datum,contact.flange_a);
  connect(port.normal,contact.flange_b);
end FixedFace;
