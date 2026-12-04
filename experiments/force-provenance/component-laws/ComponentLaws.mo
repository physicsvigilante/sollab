package ComponentLaws
  import T = Modelica.Mechanics.Translational.Components;
  model Original
    parameter Real m=2, L=0.2, k=12, rest=0.1, d=1.7;
    T.Fixed wall;
    T.Spring spring(c=k,s_rel0=rest);
    T.Damper damper(d=d);
    T.Mass body(m=m,L=L,s(start=0.4,fixed=true),v(start=0,fixed=true));
  equation
    connect(wall.flange,spring.flange_a);
    connect(wall.flange,damper.flange_a);
    connect(spring.flange_b,body.flange_a);
    connect(damper.flange_b,body.flange_a);
  end Original;

  partial model Pair
    parameter Real m1=2,m2=3,L1=0.2,L2=0.4,k=12,kc=7,rest=0.1,restc=-0.3,d=1.7,baseX=-0.2;
    T.Fixed base(s0=baseX);
    T.Spring anchor(c=k,s_rel0=rest);
    T.Damper drag(d=d);
    T.Mass first(m=m1,L=L1,s(start=0.4,fixed=true),v(start=0,fixed=true));
    T.Mass second(m=m2,L=L2,s(start=1.1,fixed=true),v(start=0,fixed=true));
    T.Spring link(c=kc,s_rel0=restc);
  equation
    connect(base.flange,anchor.flange_a);
    connect(base.flange,drag.flange_a);
    connect(anchor.flange_b,first.flange_a);
    connect(first.flange_b,link.flange_b);
    connect(link.flange_a,second.flange_a);
  end Pair;

  model Modified
    extends Pair;
  equation
    connect(drag.flange_b,first.flange_a);
  end Modified;

  model DamperMoved
    extends Pair;
  equation
    connect(drag.flange_b,second.flange_b);
  end DamperMoved;
end ComponentLaws;
