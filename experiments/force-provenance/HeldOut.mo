model HeldOut
    import PM = PlanarMechanics;
    import Tr = Modelica.Mechanics.Translational.Components;
    parameter Boolean mounted=true;
    parameter Real M=2;
    parameter Real m=0.5;
    parameter Real L=0.8;
    parameter Real k=12;
    inner PM.PlanarWorld planarWorld(enableAnimation=false, constantGravity={0,-9.81});
    PM.Parts.Fixed base;
    PM.Joints.Prismatic track(r={1,0},useFlange=mounted,animate=false,
      s(start=0.15,fixed=true),v(start=0,fixed=true));
    PM.Parts.Body carrier(m=M,I=0,animate=false);
    PM.Joints.Revolute pivot(animate=false,phi(start=0.45,fixed=true),w(start=0,fixed=true));
    PM.Parts.FixedTranslation link(r={0,-L},animate=false);
    PM.Parts.Body payload(m=m,I=0.04,animate=false);
    Tr.Spring returnElement(c=k,s_rel0=0) if mounted;
    PM.Parts.FixedTranslation standoff(r={0.25,0.20},animate=false);
  equation
    connect(base.frame,track.frame_a);
    connect(track.frame_b,carrier.frame_a);
    connect(track.frame_b,standoff.frame_a);
    connect(standoff.frame_b,pivot.frame_a);
    connect(pivot.frame_b,link.frame_a);
    connect(link.frame_b,payload.frame_a);
    connect(track.support,returnElement.flange_a);
    connect(track.flange_a,returnElement.flange_b);
  end HeldOut;