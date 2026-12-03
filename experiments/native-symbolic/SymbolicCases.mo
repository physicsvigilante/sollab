package SymbolicCases
  model SpringMass
    import T = Modelica.Mechanics.Translational.Components;
    parameter Real m = 2;
    parameter Real k = 12;
    parameter Real d = 0.8;
    T.Fixed wall;
    T.Mass body(m=m, s(start=0.1, fixed=true), v(start=0, fixed=true));
    T.Spring spring(c=k);
    T.Damper damper(d=d);
  equation
    connect(wall.flange, spring.flange_a);
    connect(wall.flange, damper.flange_a);
    connect(body.flange_a, spring.flange_b);
    connect(body.flange_a, damper.flange_b);
  end SpringMass;

  model SeriesRLC
    import E = Modelica.Electrical.Analog.Basic;
    parameter Real resistance = 0.6;
    parameter Real inductance = 2;
    parameter Real capacitance = 0.2;
    E.Resistor resistor(R=resistance);
    E.Inductor coil(L=inductance, i(start=0, fixed=true));
    E.Capacitor cap(C=capacitance, v(start=0.1, fixed=true));
    E.Ground ground;
  equation
    connect(ground.p, cap.n);
    connect(ground.p, resistor.p);
    connect(resistor.n, coil.p);
    connect(coil.n, cap.p);
  end SeriesRLC;

  model Pendulum
    import PM = PlanarMechanics;
    parameter Real m = 2;
    parameter Real L = 0.9;
    parameter Real g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity={0,-g}, enableAnimation=false);
    PM.Parts.Fixed base;
    PM.Joints.Revolute hinge(phi(start=0.02, fixed=true), w(start=0, fixed=true),
      stateSelect=StateSelect.always);
    PM.Parts.FixedTranslation arm(r={0,-L});
    PM.Parts.Body bob(m=m,I=0);
  equation
    connect(base.frame, hinge.frame_a);
    connect(hinge.frame_b, arm.frame_a);
    connect(arm.frame_b, bob.frame_a);
  end Pendulum;

  model CartPendulum
    import PM = PlanarMechanics;
    parameter Real M = 3;
    parameter Real m = 2;
    parameter Real L = 0.9;
    parameter Real g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity={0,-g}, enableAnimation=false);
    PM.Parts.Fixed base;
    PM.Joints.Prismatic slide(r={1,0}, s(start=0, fixed=true), v(start=0, fixed=true),
      stateSelect=StateSelect.always);
    PM.Parts.Body cart(m=M,I=0);
    PM.Joints.Revolute hinge(phi(start=0.02, fixed=true), w(start=0, fixed=true),
      stateSelect=StateSelect.always);
    PM.Parts.FixedTranslation arm(r={0,-L});
    PM.Parts.Body bob(m=m,I=0);
  equation
    connect(base.frame, slide.frame_a);
    connect(slide.frame_b, cart.frame_a);
    connect(slide.frame_b, hinge.frame_a);
    connect(hinge.frame_b, arm.frame_a);
    connect(arm.frame_b, bob.frame_a);
  end CartPendulum;

  model DoublePendulum
    import PM = PlanarMechanics;
    parameter Real M = 3;
    parameter Real m = 2;
    parameter Real L = 0.9;
    parameter Real ell = 0.7;
    parameter Real g = 9.81;
    inner PM.PlanarWorld planarWorld(constantGravity={0,-g}, enableAnimation=false);
    PM.Parts.Fixed base;
    PM.Joints.Revolute first(phi(start=0.02, fixed=true), w(start=0, fixed=true),
      stateSelect=StateSelect.always);
    PM.Joints.Revolute second(phi(start=0.03, fixed=true), w(start=0, fixed=true),
      stateSelect=StateSelect.always);
    PM.Parts.FixedTranslation arm1(r={0,-L}), arm2(r={0,-ell});
    PM.Parts.Body upper(m=M,I=0), lower(m=m,I=0);
  equation
    connect(base.frame, first.frame_a);
    connect(first.frame_b, arm1.frame_a);
    connect(arm1.frame_b, upper.frame_a);
    connect(arm1.frame_b, second.frame_a);
    connect(second.frame_b, arm2.frame_a);
    connect(arm2.frame_b, lower.frame_a);
  end DoublePendulum;

  model Folded
    import T = Modelica.Mechanics.Translational.Components;
    parameter Real selected = 2 annotation(Evaluate=true);
    final parameter Real finalMass = 3;
    parameter Real structural = 4;
    T.Mass body(m=selected+finalMass, s(start=0.1, fixed=true), v(start=0, fixed=true));
    T.Fixed wall;
    T.Spring spring(c=structural);
    T.Damper damper(d=1) if structural > 1;
  equation
    connect(body.flange_a, spring.flange_b);
    connect(wall.flange, spring.flange_a);
    connect(wall.flange, damper.flange_a);
    connect(body.flange_a, damper.flange_b);
  end Folded;
end SymbolicCases;
