model HingedRod
  import P = PlanarMechanics;
  parameter Real q0=0.3, w0=-2, arm=1.05, probeForce=0;
  inner P.PlanarWorld planarWorld(enableAnimation=false, constantGravity={0,-9.81});
  P.Parts.Fixed base;
  P.Joints.Revolute hinge(stateSelect=StateSelect.always,
    phi(start=q0,fixed=true), w(start=w0,fixed=true));
  P.Parts.FixedTranslation center(r={0.6,0}), strike(r={arm,0});
  P.Parts.Body rod(m=3,I=0.36);
  input Real push(unit="N");
  output Real rate(unit="m/s")=der(strike.frame_b.y);
  P.Sources.WorldForce load(resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
  Real portAcceleration=der(rate);
equation
  connect(base.frame,hinge.frame_a);
  connect(hinge.frame_b,center.frame_a);
  connect(hinge.frame_b,strike.frame_a);
  connect(center.frame_b,rod.frame_a);
  connect(load.frame_b,strike.frame_b);
  load.force={0,push+probeForce,0};
end HingedRod;
