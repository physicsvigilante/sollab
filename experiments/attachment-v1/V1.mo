package V1
  import PM = PlanarMechanics;
  import V = Sollab.Visualizers;

  model Recoil
    PM.Parts.Fixed base(r={0,0},phi=0);
    PM.Joints.Prismatic rail(r={1,0},s(start=0,fixed=true),v(start=0,fixed=true));
    PM.Parts.Body cart(m=2,I=0,animate=false);
    PM.Joints.Revolute pin(phi(start=0.6,fixed=true),w(start=0,fixed=true));
    PM.Parts.FixedTranslation link(r={0,-1},animate=false);
    PM.Parts.Body bob(m=1,I=0.01,animate=false);
  equation
    connect(base.frame,rail.frame_a);
    connect(rail.frame_b,cart.frame_a);
    connect(cart.frame_a,pin.frame_a);
    connect(pin.frame_b,link.frame_a);
    connect(link.frame_b,bob.frame_a);
  end Recoil;

  model Display
    extends Recoil;
    V.MountedBox box(length=0.2,height=0.2);
    V.MountedRod rod;
    V.MountedBox arm(length=0.04,height=1,centerLocal={0,-0.5,0});
  equation
    connect(bob.frame_a,box.frame);
    connect(pin.frame_b,rod.frame_a);
    connect(bob.frame_a,rod.frame_b);
    connect(pin.frame_b,arm.frame);
  end Display;

  model Compare
    inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81},animateWorld=false,animateGravity=false);
    Recoil bare;
    Display mounted;
    Real errX=mounted.box.x-mounted.bob.r[1];
    Real errY=mounted.box.y-mounted.bob.r[2];
    Real errAngle=mounted.box.phi-mounted.bob.phi;
    Real errMotion=bare.pin.phi-mounted.pin.phi;
    Real errCart=bare.rail.s-mounted.rail.s;
    Real errFx=bare.bob.frame_a.fx-mounted.bob.frame_a.fx;
    Real errFy=bare.bob.frame_a.fy-mounted.bob.frame_a.fy;
    Real errRoot=mounted.rod.A[1]-mounted.rail.s;
    Real errRootY=mounted.rod.A[2];
    Real errEnd=mounted.rod.B[1]-mounted.bob.r[1];
    Real errEndY=mounted.rod.B[2]-mounted.bob.r[2];
    Real errMidX=mounted.arm.boxShape.r[1]+0.5*mounted.arm.length*cos(mounted.pin.phi)-(mounted.cart.r[1]+mounted.bob.r[1])/2;
    Real errMidY=mounted.arm.boxShape.r[2]+0.5*mounted.arm.length*sin(mounted.pin.phi)-mounted.bob.r[2]/2;
  end Compare;

  model Rolling
    extends Sollab.Examples.RopePulledCylinderOnPlank(animate=false);
    V.MountedDisk wheel(radius=R);
    V.MountedBox plank(length=L_p,height=t_p);
    Real errX=wheel.disc.r[1]-cylBody.r[1];
    Real errY=wheel.disc.r[2]-cylBody.r[2];
    Real errSpinX=wheel.spoke.lengthDirection[1]-cos(cylBody.phi);
    Real errSpinY=wheel.spoke.lengthDirection[2]-sin(cylBody.phi);
    Real errSurface=wheel.y-R-plank.y-t_p/2;
  equation
    connect(cylBody.frame_a,wheel.frame);
    connect(plankBody.frame_a,plank.frame);
  end Rolling;
end V1;
