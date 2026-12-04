package EffortIsolation
  "Controls for the effort-probe isolation contract of tools/native_symbolic.py"
  import T = Modelica.Mechanics.Translational;

  model Single "One ConstantForce probe on a spring-mass; admitted"
    parameter Modelica.Units.SI.Force u = 1;
    parameter Modelica.Units.SI.Mass m = 2;
    parameter Modelica.Units.SI.TranslationalSpringConstant k = 3;
    T.Components.Fixed anchor;
    T.Components.Spring spring(c=k, s_rel0=0);
    T.Components.Mass body(m=m, s(start=0, fixed=true), v(start=0, fixed=true));
    T.Sources.ConstantForce drive(f_constant=u, useSupport=false);
  equation
    connect(anchor.flange, spring.flange_a);
    connect(spring.flange_b, body.flange_a);
    connect(drive.flange, body.flange_a);
  end Single;

  model Echo "A second source reuses the probe through the source parameter"
    extends Single;
    T.Sources.Force echo(useSupport=false);
  equation
    echo.f = drive.f_constant;
    connect(echo.flange, body.flange_a);
  end Echo;

  model DirectEcho "A second source reuses the independent parameter itself"
    extends Single;
    T.Sources.Force echo(useSupport=false);
  equation
    echo.f = u;
    connect(echo.flange, body.flange_a);
  end DirectEcho;

  model HalfViaFlange "A second source reads the probe through the source flange force"
    extends Single;
    T.Sources.Force extra(useSupport=false);
  equation
    extra.f = 0.5*drive.flange.f;
    connect(extra.flange, body.flange_a);
  end HalfViaFlange;

  model ReversedTwice "A second source makes the total probe coefficient -1"
    extends Single;
    T.Sources.Force extra(useSupport=false);
  equation
    extra.f = -2*drive.f_constant;
    connect(extra.flange, body.flange_a);
  end ReversedTwice;

  model EchoElsewhere "A second source reuses the probe on another body"
    extends Single;
    T.Components.Mass other(m=m, s(start=0, fixed=true), v(start=0, fixed=true));
    T.Components.Spring tether(c=k, s_rel0=0);
    T.Sources.Force echo(useSupport=false);
  equation
    echo.f = drive.f_constant;
    connect(body.flange_b, tether.flange_a);
    connect(tether.flange_b, other.flange_a);
    connect(echo.flange, other.flange_a);
  end EchoElsewhere;

  model CalculatedEcho "A calculated parameter carries the probe to a second source"
    extends Single;
    final parameter Modelica.Units.SI.Force copy = 3*drive.f_constant;
    T.Sources.Force extra(useSupport=false);
  equation
    extra.f = copy;
    connect(extra.flange, body.flange_a);
  end CalculatedEcho;

  model ScaledCartPendulum "Two-degree-of-freedom case: both probes echoed by second sources"
    extends SymbolicCases.CartPendulum;
    Modelica.Mechanics.Rotational.Sources.Torque driveExtra(useSupport=false);
    Modelica.Mechanics.Translational.Sources.Force forceExtra(useSupport=false);
  equation
    driveExtra.tau = drive.tau_constant;
    forceExtra.f = force.f_constant;
    connect(driveExtra.flange, hinge.flange_a);
    connect(forceExtra.flange, slide.flange_a);
  end ScaledCartPendulum;
end EffortIsolation;
