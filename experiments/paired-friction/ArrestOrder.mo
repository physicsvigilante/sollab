model ArrestOrder "A second contact stops while the first is still sliding"
  parameter Real offset=5e-10 "Remaining signed speed at nominal second arrest";
  parameter Real direction=1;
  parameter Boolean swap=false;
  parameter Real ts=1e-4;
  extends Sollab.Examples.SharedPlank.Apparatus(final rider=1,final factor=1,
    left(v(start=direction*(0.5*ts+offset))),right(v(start=direction*4*ts)));
  PlanarMechanics.Sources.WorldForce pullA(animation=false),pullB(animation=false);
  Sollab.Mechanics.PairedFriction.DryPair pair(
    W=[4/3,1/3;1/3,4/3],S={5,5},K={3,3},stage=0,swap=swap,
    free=direction*{4.5,1});
  Real heat[2](each start=0,each fixed=true);
equation
  connect(A.frame_a,pullA.frame_b);
  connect(B.frame_a,pullB.frame_b);
  connect(pair.port[1],left.flange_a);
  connect(pair.port[2],right.flange_a);
  drive.force={0,0,0};
  pullA.force={-4.5*direction,0,0};
  pullB.force={-direction,0,0};
  der(heat)=pair.loss;
end ArrestOrder;
