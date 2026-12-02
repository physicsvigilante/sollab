model RotatingFace "Eccentric normal reaction spins a freely rotating face"
  import P = PlanarMechanics;
  inner P.PlanarWorld planarWorld(constantGravity={0,0},enableAnimation=false);
  P.Parts.Body plate(m=4,I=.3,stateSelect=StateSelect.always,
    r(start={0,0},each fixed=true),v(start={0,0},each fixed=true),
    phi(start=0,fixed=true),w(start=.5,fixed=true));
  P.Parts.Body bead(m=2,I=.2,stateSelect=StateSelect.always,
    r(start={.2,.12},each fixed=true),v(start={1,-2},each fixed=true),
    phi(start=0,fixed=true),w(start=0,fixed=true));
  Sollab.Mechanics.PointLinePort port;
  Modelica.Mechanics.Translational.Components.ElastoGap contact(c=2e5,d=80,stateSelect=StateSelect.avoid);
equation
  connect(plate.frame_a,port.line);
  connect(bead.frame_a,port.point);
  connect(port.datum,contact.flange_a);
  connect(port.normal,contact.flange_b);
end RotatingFace;
