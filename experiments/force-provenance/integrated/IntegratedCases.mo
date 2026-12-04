within;
package IntegratedCases
  import P = PlanarMechanics;

  model Coupled
    extends SpringRider(animate=false, k=32, muStatic=0.25, muKinetic=0.17,
      riderGuide(useRoughSwitch=smooth, isRough=false));
    parameter Boolean smooth=false annotation(Evaluate=true);
    parameter Boolean hasPendulum=true annotation(Evaluate=true);
    parameter Boolean sprung=false annotation(Evaluate=true);
    parameter Boolean pushed=false annotation(Evaluate=true);
    parameter Real hangingMass(unit="kg")=1.5;
    parameter Real pulleyY(unit="m")=-0.25;
    parameter Real bobMass(unit="kg")=1.2;
    parameter Real arm(unit="m")=0.45;
    parameter Real hingeStiffness(unit="N.m/rad")=2.3;
    parameter Real pushForce(unit="N")=3;

    P.Parts.Fixed pulley(r={2.5,pulleyY});
    P.Parts.Fixed hangingBase(r={2.75,-1.6});
    P.Joints.Prismatic hangingGuide(r={0,-1}, animate=false,
      s(start=0,fixed=true), v(start=0,fixed=false));
    P.Parts.Body hanging(m=hangingMass,I=0,animate=false);
    Sollab.Ropes.PlanarRope rope(R={0.25},s={-1},animate=false);

    P.Joints.Revolute hinge(useFlange=sprung,animate=false,
      phi(start=0.35,fixed=true),w(start=0,fixed=true)) if hasPendulum;
    P.Parts.FixedTranslation rod(r={0,-arm},animate=false) if hasPendulum;
    P.Parts.Body bob(m=bobMass,I=0,animate=false) if hasPendulum;
    Modelica.Mechanics.Rotational.Components.Spring hingeSpring(c=hingeStiffness)
      if hasPendulum and sprung;
    P.Sources.WorldForce push(force={pushForce,0,0},animation=false) if pushed;
  equation
    connect(hangingBase.frame,hangingGuide.frame_a);
    connect(hangingGuide.frame_b,hanging.frame_a);
    connect(cart.frame_a,rope.frame_start);
    connect(pulley.frame,rope.frame_pulley[1]);
    connect(hanging.frame_a,rope.frame_end);
    connect(cart.frame_a,hinge.frame_a);
    connect(hinge.frame_b,rod.frame_a);
    connect(rod.frame_b,bob.frame_a);
    connect(hingeSpring.flange_a,hinge.support);
    connect(hingeSpring.flange_b,hinge.flange_a);
    connect(push.frame_b,cart.frame_a);
  end Coupled;

  model Sprung
    extends Coupled(sprung=true);
  end Sprung;

  model NoPendulum
    extends Sprung(hasPendulum=false);
  end NoPendulum;

  model Pushed
    extends NoPendulum(pushed=true);
  end Pushed;

  model Shifted
    extends Pushed(pulleyY=-0.08);
  end Shifted;

  model Smooth
    extends Shifted(smooth=true);
  end Smooth;
end IntegratedCases;
