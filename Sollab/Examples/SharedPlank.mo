within Sollab.Examples;
package SharedPlank "Pull two riders on a common plank"
  import PairedFriction=Sollab.Mechanics.PairedFriction;
  partial model Apparatus
    import P=PlanarMechanics;
    parameter Real factor=1;
    parameter Real rider=2;
    inner P.PlanarWorld planarWorld(constantGravity={0,-10},enableAnimation=false);
    P.Parts.Fixed ground;
    P.Joints.Prismatic base(r={1,0},s(start=0,fixed=true),v(start=0,fixed=true),animate=false);
    P.Joints.Prismatic left(r={-1,0},useFlange=true,s(start=0,fixed=true),v(start=0,fixed=true),animate=false);
    P.Joints.Prismatic right(r={-1,0},useFlange=true,s(start=0,fixed=true),v(start=0,fixed=true),animate=false);
    P.Parts.FixedTranslation L(r={-.35,.15},animate=false),R(r={.35,.15},animate=false);
    P.Parts.Body A(m=factor,I=0,animate=false),B(m=rider*factor,I=0,animate=false),deck(m=3*factor,I=0,animate=false);
    P.Sources.WorldForce drive(animation=false);
    Real normal[2]={-left.frame_b.fy,-right.frame_b.fy};
  equation
    connect(ground.frame,base.frame_a);
    connect(base.frame_b,deck.frame_a);
    connect(deck.frame_a,drive.frame_b);
    connect(deck.frame_a,L.frame_a);
    connect(deck.frame_a,R.frame_a);
    connect(L.frame_b,left.frame_a);
    connect(R.frame_b,right.frame_a);
    connect(left.frame_b,A.frame_a);
    connect(right.frame_b,B.frame_a);
    assert(factor>0 and rider>0,"Invalid masses");
  end Apparatus;
  model Open
    extends Apparatus;
    extends PairedFriction.Probe;
  equation
    drive.force={F,0,0};
    connect(test1.flange,left.flange_a);
    connect(test2.flange,right.flange_a);
  end Open;
  partial model Driven
    extends Apparatus;
    extends PairedFriction.Calibrated(limits=factor*{2,4*rider},sliding=factor*{1,3*rider});
    parameter Real direction=1,middle=18,high=36,last=0;
    Real work(start=0,fixed=true),imp(start=0,fixed=true);
    Real balance=factor*(A.v[1]^2+rider*B.v[1]^2+3*deck.v[1]^2)/2+sum(heat)-work;
    Real momentum=factor*(A.v[1]+rider*B.v[1]+3*deck.v[1])-imp;
  equation
    stage=if time<.1 then 0 else if time<.2 then 1 else if time<.3 then 2 else if time<.4 then 3 else 4;
    F=factor*direction*(if stage==0 then 6 else if stage==1 then middle else if stage==2 then high else if stage==3 then last else 0);
    drive.force={F,0,0};
    connect(contact.port[1],left.flange_a);
    connect(contact.port[2],right.flange_a);
    der(work)=drive.force[1]*deck.v[1];
    der(imp)=drive.force[1];
    annotation(experiment(StopTime=1.2,Interval=.001,Tolerance=1e-10));
  end Driven;

  model Motion "Two riders on a pulled plank, calibrated for 1, 2 and 3 kg"
    extends Driven(final factor=1, final rider=2,
      final wA=4/3, final wB=1/3, final wC=5/6,
      final bA=1/3, final bB=1/3, final cA=0, final cB=0);
    import Box=Sollab.Visualizers.BoxView;
    Box plank(x=deck.r[1],y=0,length=2.4,height=.10,depth=.22,color={231,174,85});
    Box riderA(x=A.r[1],y=.15,length=.28,height=.20,depth=.2,color={31,160,155});
    Box riderB(x=B.r[1],y=.15,length=.36,height=.20,depth=.2,color={151,96,195});
    Modelica.Units.SI.Acceleration slipRateA=deck.a[1]-A.a[1];
    Modelica.Units.SI.Acceleration slipRateB=deck.a[1]-B.a[1];
    Modelica.Units.SI.Force netDeck=F-f1-f2;
    annotation(experiment(StopTime=1.2,Interval=.001,Tolerance=1e-10),
      Documentation(info="<html><p>At 0.15 s compare middle=18, 21 and 21.01 N. Rider B can hold while 2(middle-1)/5 is at most 8 N after A departs. The declared policy favors sticking. At the default 0.425 s transition f2 changes from 6 N to -0.4 N.</p>
<p>f1 and f2 act on A and B. The plank feels F-f1-f2. Geometry is schematic with independent ideal guides. No collisions, edges or tipping. Close the work ledger with balance and inspect both heat channels.</p></html>"));
  end Motion;
end SharedPlank;
