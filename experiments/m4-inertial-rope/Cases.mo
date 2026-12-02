package Cases
  import PM=PlanarMechanics;
  import R=Modelica.Mechanics.Rotational;
  import Rope=Sollab.Ropes.PlanarRope;

  model Atwood
    parameter Real massA=4, massB=2, radius=0.25, J=0.125, g=9.81;
    parameter Real mu=0.8 "Static rope-on-sheave coefficient";
    parameter Real drag=0 "Viscous bearing coefficient";
    inner PM.PlanarWorld planarWorld(constantGravity={0,-g},enableAnimation=false);
    PM.Parts.Fixed left(r={-radius,0}),right(r={radius,0});
    PM.Joints.Prismatic a(r={0,-1},useFlange=true);
    PM.Joints.Prismatic b(r={0,-1},useFlange=true);
    PM.Parts.Body ma(m=massA,I=0),mb(m=massB,I=0);
    R.Components.Inertia shaft(J=J,phi(start=0,fixed=true),w(start=0,fixed=true));
    R.Components.IdealGearR2T ga(ratio=1/radius),gb(ratio=-1/radius);
    R.Components.Damper bearing(d=drag);
    R.Components.Fixed ground;
    Real Ta=ga.flangeT.f,Tb=gb.flangeT.f;
  equation
    connect(left.frame,a.frame_a);
    connect(right.frame,b.frame_a);
    connect(a.frame_b,ma.frame_a);
    connect(b.frame_b,mb.frame_a);
    connect(a.flange_a,ga.flangeT);
    connect(b.flange_a,gb.flangeT);
    connect(ga.flangeR,shaft.flange_a);
    connect(gb.flangeR,shaft.flange_b);
    connect(bearing.flange_a,shaft.flange_b);
    connect(bearing.flange_b,ground.flange);
    assert(min(Ta,Tb)>0,"slack");
    assert(max(Ta,Tb)<=exp(mu*Modelica.Constants.pi)*min(Ta,Tb),"sheave slip");
  end Atwood;

  model Reference
    extends Atwood(massA=2,massB=3,radius=0.5,J=0.5,g=10);
  end Reference;

  model Bearing
    extends Atwood(drag=0.0625);
  end Bearing;

  model DryBearing
    extends Atwood;
    R.Components.BearingFriction dry(tau_pos=[0,1],peak=1.2);
  equation
    connect(shaft.flange_b,dry.flange_a);
  end DryBearing;

  model HeldBearing
    extends DryBearing(massA=2.4);
  end HeldBearing;

  model PullCylinder
    "Top tangent on a rough plane with force applied to the straight string"
    import T=Modelica.Mechanics.Translational;
    inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
    PM.Parts.Fixed ground(r={0,0});
    PM.Joints.Prismatic roll(r={1,0},useFlange=true,s(start=0,fixed=true),v(start=0,fixed=true));
    PM.Parts.Body hub(m=2,I=0);
    R.Components.IdealGearR2T rolling(ratio=-2), payout(ratio=-2,useSupportT=true);
    R.Components.Inertia cylinder(J=0.25);
    T.Sources.Force pull;
    Real friction=-rolling.flangeT.f;
  equation
    pull.f=4;
    connect(ground.frame,roll.frame_a);
    connect(roll.frame_b,hub.frame_a);
    connect(roll.flange_a,rolling.flangeT);
    connect(roll.flange_a,payout.supportT);
    connect(payout.flangeT,pull.flange);
    connect(payout.flangeR,cylinder.flange_a);
    connect(rolling.flangeR,cylinder.flange_b);
    assert(abs(friction)<0.8*2*9.81,"rolling infeasible");
  end PullCylinder;

  model Oblique
    "Moving horizontal slider, fixed idler, massive fixed sheave, hanging load"
    inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
    PM.Parts.Fixed track(r={-2,-2}), idler(r={0,0}), hub(r={2,0});
    PM.Parts.FixedTranslation rail(r={0.25,-2});
    PM.Joints.Prismatic a(r={1,0},s(start=0,fixed=true),v(start=0,fixed=true));
    PM.Joints.Prismatic b(r={0,-1},useFlange=true,s(start=0,fixed=true));
    PM.Parts.Body ma(m=4,I=0), mb(m=2,I=0);
    Rope rope(nPulleys=2,s={-1,-1},R={0.25,0.25},animate=false);
    PM.Joints.Revolute shaft(useFlange=true);
    PM.Parts.Body wheel(m=4,I=0.125);
    R.Components.IdealGearR2T gear(ratio=-4);
    Real Tleft=rope.T, Tright=rope.T+gear.flangeT.f;
    Real ropePower=Tleft*rope.u[1,1]*a.v-Tright*b.v
      -0.25*(Tright-Tleft)*shaft.w;
  equation
    assert(Tright>0,"slack at hanging end");
    assert(max(Tleft,Tright)<=exp(0.8*rope.wrap[2])*min(Tleft,Tright),"sheave slip");
    connect(hub.frame,shaft.frame_a);
    connect(shaft.frame_b,wheel.frame_a);
    connect(track.frame,a.frame_a);
    connect(a.frame_b,ma.frame_a);
    connect(a.frame_b,rope.frame_start);
    connect(idler.frame,rope.frame_pulley[1]);
    connect(hub.frame,rope.frame_pulley[2]);
    connect(hub.frame,rail.frame_a);
    connect(rail.frame_b,b.frame_a);
    connect(b.frame_b,rope.frame_end);
    connect(b.frame_b,mb.frame_a);
    connect(b.flange_a,gear.flangeT);
    connect(gear.flangeR,shaft.flange_a);
  end Oblique;

  model SplitSheave
    "Two migrating contacts on one massive sheave, represented by two virtual racks"
    inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
    PM.Parts.Fixed hub(r={0,0}), track(r={-2,-2}), rail(r={2,-2});
    PM.Joints.Prismatic a(r={1,0},s(start=0,fixed=true),v(start=0,fixed=true));
    PM.Joints.Prismatic b(r={0,-1},s(start=0,fixed=true));
    PM.Parts.Body left(m=4,I=0), right(m=2,I=0);
    PM.Parts.FixedTranslation east(r={0.25,-2}),west(r={-0.25,-2});
    PM.Joints.Prismatic tailA(r={0,-1},useFlange=true),tailB(r={0,-1},useFlange=true);
    R.Components.IdealGearR2T ga(ratio=-4), gb(ratio=4);
    PM.Joints.Revolute shaft(useFlange=true,phi(start=0,fixed=true));
    PM.Parts.Body wheel(m=4,I=0.125);
    Rope incoming(s={-1},R={0.25},animate=false),outgoing(s={-1},R={0.25},animate=false);
    Real physicalWrap=incoming.wrap[1]+outgoing.wrap[1]-Modelica.Constants.pi;
    Real ropePower=incoming.T*incoming.u[1,1]*a.v+outgoing.T*outgoing.u[2,2]*b.v
      -0.25*(outgoing.T-incoming.T)*shaft.w;
  equation
    assert(physicalWrap>0.001 and physicalWrap<2*Modelica.Constants.pi-0.001,"physical wrap boundary");
    assert(max(incoming.T,outgoing.T)<=exp(0.8*physicalWrap)*min(incoming.T,outgoing.T),"sheave slip");
    connect(hub.frame,shaft.frame_a);
    connect(shaft.frame_b,wheel.frame_a);
    connect(track.frame,a.frame_a);
    connect(a.frame_b,left.frame_a);
    connect(a.frame_b,incoming.frame_start);
    connect(hub.frame,incoming.frame_pulley[1]);
    connect(hub.frame,outgoing.frame_pulley[1]);
    connect(hub.frame,east.frame_a);
    connect(hub.frame,west.frame_a);
    connect(east.frame_b,tailA.frame_a);
    connect(west.frame_b,tailB.frame_a);
    connect(tailA.frame_b,incoming.frame_end);
    connect(tailB.frame_b,outgoing.frame_start);
    connect(rail.frame,b.frame_a);
    connect(b.frame_b,right.frame_a);
    connect(b.frame_b,outgoing.frame_end);
    connect(tailA.flange_a,ga.flangeT);
    connect(tailB.flange_a,gb.flangeT);
    connect(ga.flangeR,shaft.flange_a);
    connect(gb.flangeR,shaft.flange_a);
  end SplitSheave;

  model Yoyo
    inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
    PM.Parts.Fixed anchor(r={-0.25,3}), rail(r={0,0});
    PM.Joints.Prismatic drop(r={0,-1},s(start=0,fixed=true),v(start=0,fixed=true));
    PM.Parts.Body hub(m=2,I=0.0625);
    PM.Parts.FixedTranslation offset(r={2,-0.25});
    PM.Joints.Prismatic tail(r={1,0},useFlange=true,s(start=0,fixed=true));
    R.Components.IdealGearR2T gear(ratio=4);
    PM.Joints.Revolute shaft(useFlange=true);
    Rope rope(R={0.25},s={1},animate=false);
    Real ropePower=-rope.T*(drop.v+0.25*shaft.w);
    Real woundLength=rope.L_seg[2]+0.25*rope.wrap[1];
  equation
    connect(anchor.frame,rope.frame_start);
    connect(rail.frame,drop.frame_a);
    connect(drop.frame_b,shaft.frame_a);
    connect(shaft.frame_b,hub.frame_a);
    connect(drop.frame_b,rope.frame_pulley[1]);
    connect(drop.frame_b,offset.frame_a);
    connect(offset.frame_b,tail.frame_a);
    connect(tail.frame_b,rope.frame_end);
    connect(tail.flange_a,gear.flangeT);
    connect(gear.flangeR,shaft.flange_a);
  end Yoyo;

  model Hoist
    inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
    PM.Parts.Fixed rail(r={0,0});
    PM.Joints.Prismatic lift(r={0,1},useFlange=true,s(start=0,fixed=true),v(start=0,fixed=true));
    PM.Parts.Body load(m=2,I=0);
    R.Components.Inertia drum(J=0.125);
    R.Components.IdealGearR2T gear(ratio=4);
    parameter Real torque=8;
    R.Sources.Torque drive;
    Real tension=-gear.flangeT.f;
    Real ropePower=tension*(lift.v-0.25*drum.w);
  equation
    drive.tau=torque;
    assert(tension>0,"slack at hoist");
    connect(rail.frame,lift.frame_a);
    connect(lift.frame_b,load.frame_a);
    connect(lift.flange_a,gear.flangeT);
    connect(gear.flangeR,drum.flange_a);
    connect(drive.flange,drum.flange_b);
  end Hoist;

  model Spool
    parameter Real guideHeight=0 "Zero for horizontal common tangent";
    inner PM.PlanarWorld planarWorld(constantGravity={0,-9.81},enableAnimation=false);
    PM.Parts.Fixed floorRail(r={0,0}),guide(r={4,guideHeight}),rail(r={4.25,-2});
    PM.Joints.Prismatic roll(r={1,0},useFlange=true,s(start=0,fixed=true),v(start=0,fixed=true));
    PM.Parts.Body hub(m=2,I=0),load(m=1,I=0);
    R.Components.IdealGearR2T rolling(ratio=-2), winding(ratio=4);
    R.Components.Inertia spool(J=0.25);
    PM.Parts.FixedTranslation offset(r={-0.25,-2});
    PM.Joints.Prismatic tail(r={0,-1},useFlange=true);
    PM.Joints.Prismatic drop(r={0,-1},s(start=0,fixed=true));
    Rope rope(nPulleys=2,s={1,1},R={0.25,0.25},animate=false);
    Real normal=2*9.81+rope.T*rope.u[2,2];
    Real friction=-rolling.flangeT.f;
    Real woundLength=rope.L_seg[3]+0.25*rope.wrap[2];
    Real ropePower=rope.T*(-drop.v-rope.u[2,1]*roll.v-0.25*spool.w);
  equation
    connect(floorRail.frame,roll.frame_a);
    connect(roll.frame_b,hub.frame_a);
    connect(roll.frame_b,offset.frame_a);
    connect(roll.frame_b,rope.frame_pulley[2]);
    connect(offset.frame_b,tail.frame_a);
    connect(tail.frame_b,rope.frame_end);
    connect(tail.flange_a,winding.flangeT);
    connect(roll.flange_a,rolling.flangeT);
    connect(rolling.flangeR,spool.flange_a);
    connect(winding.flangeR,spool.flange_b);
    connect(rail.frame,drop.frame_a);
    connect(drop.frame_b,load.frame_a);
    connect(drop.frame_b,rope.frame_start);
    connect(guide.frame,rope.frame_pulley[1]);
    assert(normal>0 and abs(friction)<0.8*normal,"rolling infeasible");
  end Spool;
  model ElevatedSpool
    extends Spool(guideHeight=2);
  end ElevatedSpool;
end Cases;
