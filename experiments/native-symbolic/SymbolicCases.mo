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
    parameter Real torque = 0;
    parameter Real push = 0;
    inner PM.PlanarWorld planarWorld(constantGravity={0,-g}, enableAnimation=false);
    PM.Parts.Fixed base;
    PM.Joints.Prismatic slide(useFlange=true, r={1,0}, s(start=0, fixed=true), v(start=0, fixed=true),
      stateSelect=StateSelect.always);
    PM.Parts.Body cart(m=M,I=0);
    PM.Joints.Revolute hinge(useFlange=true, phi(start=0.02, fixed=true), w(start=0, fixed=true),
      stateSelect=StateSelect.always);
    PM.Parts.FixedTranslation arm(r={0,-L});
    PM.Parts.Body bob(m=m,I=0);
    Modelica.Mechanics.Rotational.Sources.ConstantTorque drive(tau_constant=torque);
    Modelica.Mechanics.Translational.Sources.ConstantForce force(f_constant=push);
  equation
    connect(drive.flange, hinge.flange_a);
    connect(force.flange, slide.flange_a);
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
    parameter Real torque1 = 0;
    parameter Real torque2 = 0;
    inner PM.PlanarWorld planarWorld(constantGravity={0,-g}, enableAnimation=false);
    PM.Parts.Fixed base;
    PM.Joints.Revolute first(useFlange=true, phi(start=0.02, fixed=true), w(start=0, fixed=true),
      stateSelect=StateSelect.always);
    PM.Joints.Revolute second(useFlange=true, phi(start=0.03, fixed=true), w(start=0, fixed=true),
      stateSelect=StateSelect.always);
    PM.Parts.FixedTranslation arm1(r={0,-L}), arm2(r={0,-ell});
    PM.Parts.Body upper(m=M,I=0), lower(m=m,I=0);
    Modelica.Mechanics.Rotational.Sources.ConstantTorque drive1(tau_constant=torque1);
    Modelica.Mechanics.Rotational.Sources.ConstantTorque drive2(tau_constant=torque2);
  equation
    connect(drive1.flange, first.flange_a);
    connect(drive2.flange, second.flange_a);
    connect(base.frame, first.frame_a);
    connect(first.frame_b, arm1.frame_a);
    connect(arm1.frame_b, upper.frame_a);
    connect(arm1.frame_b, second.frame_a);
    connect(second.frame_b, arm2.frame_a);
    connect(arm2.frame_b, lower.frame_a);
  end DoublePendulum;

  model TwoMassChain
    import T = Modelica.Mechanics.Translational.Components;
    parameter Real m1 = 2;
    parameter Real m2 = 3;
    parameter Real k1 = 12;
    parameter Real k2 = 18;
    final parameter Real scaled[2] = {2*k1, 3*k2};
    parameter Real push1 = 0;
    parameter Real push2 = 0;
    T.Fixed wall;
    T.Mass first(m=m1, s(start=0.1, fixed=true), v(start=0, fixed=true));
    T.Mass second(m=m2, s(start=-0.02, fixed=true), v(start=0, fixed=true));
    T.Spring ground(c=scaled[1]), coupling(c=scaled[2]);
    Modelica.Mechanics.Translational.Sources.ConstantForce force1(f_constant=push1);
    Modelica.Mechanics.Translational.Sources.ConstantForce force2(f_constant=push2);
  equation
    connect(wall.flange, ground.flange_a);
    connect(ground.flange_b, first.flange_a);
    connect(first.flange_b, coupling.flange_a);
    connect(coupling.flange_b, second.flange_a);
    connect(force1.flange, first.flange_a);
    connect(force2.flange, second.flange_a);
  end TwoMassChain;

  model GearProbe
    parameter Real effort = 1;
    parameter Real ratio = 2;
    Modelica.Mechanics.Rotational.Sources.ConstantTorque drive(tau_constant=effort);
    Modelica.Mechanics.Rotational.Components.IdealGear gear(ratio=ratio);
    Modelica.Mechanics.Rotational.Components.Inertia rotor(
      J=1, phi(start=0, fixed=true), w(start=0, fixed=true), stateSelect=StateSelect.always);
  equation
    connect(drive.flange, gear.flange_a);
    connect(gear.flange_b, rotor.flange_a);
  end GearProbe;

  model ReversedProbe
    extends GearProbe(final ratio=-1);
  end ReversedProbe;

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
