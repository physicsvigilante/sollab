package CompositeBody
  import PM = PlanarMechanics;
  import Tr = Modelica.Mechanics.Translational.Components;

  model Pendulum
    parameter Real rP[2]={0.18,-0.38};
    parameter Real rB[2]={0.43,-0.21};
    parameter Real rLoad[2]={-0.24,-0.19};
    parameter Real rHinge[2]={0.19,-0.46};
    parameter Real rD[2]={0.16,-0.33};
    parameter Real applied[2]={3.1,-1.2};
    parameter Real g[2]={0,-9.81};
    inner PM.PlanarWorld planarWorld(constantGravity=g,enableAnimation=false);
    PM.Parts.Fixed ground;
    PM.Joints.Revolute pivot(phi(start=0.38,fixed=true),w(start=0.21,fixed=true));
    PM.Parts.FixedTranslation toP(r=rP);
    PM.Parts.Body A(m=1.2,I=0.08);
    PM.Parts.Body B(m=0.8,I=0.045);
    PM.Parts.Body C(m=0.45,I=0.024);
    PM.Parts.FixedTranslation toB(r=rB);
    PM.Parts.FixedTranslation toLoad(r=rLoad);
    PM.Sources.WorldForce push(
      resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world,
      force={applied[1],applied[2],0});
    PM.Parts.FixedTranslation toHinge(r=rHinge);
    PM.Joints.Revolute hinge(phi(start=-0.52,fixed=true),w(start=0.31,fixed=true));
    PM.Parts.FixedTranslation toD(r=rD);
    PM.Parts.Body D(m=0.7,I=0.036);
  equation
    connect(ground.frame,pivot.frame_a);
    connect(pivot.frame_b,toP.frame_a);
    connect(toP.frame_b,A.frame_a);
    connect(A.frame_a,C.frame_a);
    connect(A.frame_a,toB.frame_a);
    connect(toB.frame_b,B.frame_a);
    connect(A.frame_a,toLoad.frame_a);
    connect(toLoad.frame_b,push.frame_b);
    connect(A.frame_a,toHinge.frame_a);
    connect(toHinge.frame_b,hinge.frame_a);
    connect(hinge.frame_b,toD.frame_a);
    connect(toD.frame_b,D.frame_a);
  end Pendulum;

  model SharedFlange
    Tr.Fixed wall;
    Tr.Mass first(m=1.2,s(start=0.21,fixed=true),v(start=0.1,fixed=true));
    Tr.Mass second(m=0.8);
    Tr.Spring spring(c=13,s_rel0=0);
    Tr.Damper damper(d=0.9);
  equation
    connect(wall.flange,spring.flange_a);
    connect(wall.flange,damper.flange_a);
    connect(first.flange_a,second.flange_a);
    connect(first.flange_a,spring.flange_b);
    connect(first.flange_a,damper.flange_b);
  end SharedFlange;
end CompositeBody;
