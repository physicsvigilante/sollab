
model SharedNode
  extends HeldOut;
  PlanarMechanics.Parts.Body spare(m=0.3,I=0,animate=false);
equation
  connect(track.frame_b,spare.frame_a);
end SharedNode;
