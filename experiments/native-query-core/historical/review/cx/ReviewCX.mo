package ReviewCX "Counterexamples for the native-query-core review (scratch)"
  import PM = PlanarMechanics;
  model CondInactive "Disabled conditional source with a connect() to it (legal Modelica)"
    parameter Boolean usePush = false annotation(Evaluate=true);
    inner PM.PlanarWorld planarWorld;
    PM.Parts.Fixed base;
    PM.Joints.Prismatic rail(r={1,0}, s(start=0,fixed=true), v(start=0,fixed=true));
    PM.Parts.Body cart(m=1, I=0.1);
    PM.Sources.WorldForce push(force={1,0,0}) if usePush;
  equation
    connect(base.frame, rail.frame_a);
    connect(rail.frame_b, cart.frame_a);
    connect(push.frame_b, cart.frame_a);
  end CondInactive;
  model ForChain "Connections written in for-loops over component arrays"
    inner PM.PlanarWorld planarWorld;
    PM.Parts.Fixed base;
    PM.Joints.Revolute pivot(phi(start=0.3,fixed=true), w(start=0,fixed=true));
    PM.Parts.FixedTranslation link[3](each r={0.2,0});
    PM.Parts.Body mass[3](each m=0.5, each I=0.01);
  equation
    connect(base.frame, pivot.frame_a);
    connect(pivot.frame_b, link[1].frame_a);
    for i in 1:2 loop
      connect(link[i].frame_b, link[i+1].frame_a);
    end for;
    for i in 1:3 loop
      connect(link[i].frame_b, mass[i].frame_a);
    end for;
  end ForChain;
  model MassyArm "User component hiding a Body behind its own frame"
    PM.Interfaces.Frame_a frame_a;
    PM.Interfaces.Frame_b frame_b;
    PM.Parts.FixedTranslation half(r={0.25,0});
    PM.Parts.FixedTranslation rest(r={0.25,0});
    PM.Parts.Body body(m=2, I=0.05);
  equation
    connect(frame_a, half.frame_a);
    connect(half.frame_b, body.frame_a);
    connect(half.frame_b, rest.frame_a);
    connect(rest.frame_b, frame_b);
  end MassyArm;
  model HiddenMass "Nested mass plus a Body whose gravity is disabled by an instance modifier"
    inner PM.PlanarWorld planarWorld;
    PM.Parts.Fixed base;
    PM.Joints.Revolute pivot(phi(start=0.4,fixed=true), w(start=0,fixed=true));
    MassyArm arm;
    PM.Parts.Body tip(m=1, I=0.01, enableGravity=false);
  equation
    connect(base.frame, pivot.frame_a);
    connect(pivot.frame_b, arm.frame_a);
    connect(arm.frame_b, tip.frame_a);
  end HiddenMass;
  model FlangeInside "Prismatic drive flange loaded by a 1-D spring"
    inner PM.PlanarWorld planarWorld;
    PM.Parts.Fixed base;
    PM.Joints.Prismatic rail(r={1,0}, useFlange=true, s(start=0.1,fixed=true), v(start=0,fixed=true));
    PM.Parts.Body cart(m=1, I=0.1);
    Modelica.Mechanics.Translational.Components.Spring spring(c=10);
  equation
    connect(base.frame, rail.frame_a);
    connect(rail.frame_b, cart.frame_a);
    connect(rail.support, spring.flange_a);
    connect(rail.flange_a, spring.flange_b);
  end FlangeInside;
end ReviewCX;
