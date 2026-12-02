model CartChannel "One particle crossing between opposite faces of a sliding cart"
  extends Sollab.Examples.ObliqueWedgeImpact(animate=false,damping=0);
  PlanarMechanics.Parts.FixedTranslation width(r={0,0.17});
  PlanarMechanics.Parts.FixedRotation reverse(alpha=Modelica.Constants.pi);
  Sollab.Mechanics.PointLinePort other;
  Modelica.Mechanics.Translational.Components.ElastoGap upper(c=stiffness,d=damping,stateSelect=StateSelect.avoid);
equation
  connect(face.frame_b,width.frame_a);
  connect(width.frame_b,reverse.frame_a);
  connect(reverse.frame_b,other.line);
  connect(tip.frame_b,other.point);
  connect(other.datum,upper.flange_a);
  connect(other.normal,upper.flange_b);
end CartChannel;
